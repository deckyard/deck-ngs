# SPDX-License-Identifier: LGPL-3.0-only
# SPDX-FileCopyrightText: Copyright (C) 2026 mplx <mplx@jennifer-lang.dev>
# pragma-jennifer-version: >=0.29.0

/**
 * Running external tools, Snakemake-lite. Describe each step as a `Job` with
 * its argv, inputs and outputs; the module skips it when it is up to date,
 * runs it, checks its exit status, and fans independent jobs out with `spawn`.
 *
 * - **Up-to-date checks.** A job whose outputs all exist and are newer than
 *   every input is skipped, so re-running a pipeline resumes it. A job that
 *   failed or was interrupted runs again, whatever it left behind.
 * - **Fan-out with a cap.** `runParallel` runs jobs in waves of at most N,
 *   for when each job is itself a multi-threaded aligner.
 *
 * ```jennifer
 * def jobs as list of pipeline.Job init [];
 * for (def s in $samples) {
 *     def j as pipeline.Job init pipeline.job($s, ["bwa", "mem", "ref.fa", $s + ".fq"]);
 *     $jobs[] = pipeline.producing(pipeline.needing($j, [$s + ".fq"]), [$s + ".bam"]);
 * }
 * def results as list of pipeline.Result init pipeline.runParallel($jobs, 4);
 * pipeline.checkAll($results);
 * ```
 *
 * Running jobs needs the `exec` capability (the default `jennifer` binary).
 * Each job's stdout and stderr are captured in memory whole.
 *
 * @module pipeline
 * @since 0.1.0
 */
use os;
use fs;
use io;
use task;
use meta;
use path;
use strings;
use convert;
use encoding;
use hash;
import "./core.j" as core;

# Ending of the marker file that says a job has started and not succeeded.
def const INCOMPLETE as string init ".ngs-incomplete";

# Longest name in bytes put into a marker as it is; a file name holds 255.
def const MAX_LABEL as int init 200;

/**
 * One step of a pipeline.
 *
 * @field name {string} label used in results and `summary`
 * @field argv {list of string} command and arguments, run without a shell
 * @field inputs {list of string} files the job reads
 * @field outputs {list of string} files the job produces
 * @field stdin {string} text fed to standard input, "" for none
 * @field allowFailure {bool} whether a non-zero exit is reported but not fatal
 */
export def struct Job {
    name as string,
    argv as list of string,
    inputs as list of string,
    outputs as list of string,
    stdin as string,
    allowFailure as bool
};

/**
 * What running a job produced.
 *
 * @field name {string} job label
 * @field exitCode {int} process exit code, 0 when skipped
 * @field stdout {string} captured standard output, "" when skipped
 * @field stderr {string} captured standard error, "" when skipped
 * @field skipped {bool} whether the job was already up to date
 * @field allowFailure {bool} copied from the job
 */
export def struct Result {
    name as string,
    exitCode as int,
    stdout as string,
    stderr as string,
    skipped as bool,
    allowFailure as bool
};

/**
 * Build a job from a name and an argv.
 *
 * The command runs without a shell, so arguments need no quoting and cannot be
 * read as shell syntax.
 *
 * @param name {string} label used in results and `summary`
 * @param argv {list of string} command and arguments
 * @return {Job} a job with no inputs, outputs or stdin
 * @throws {Error} kind "ngs.pipeline" when `argv` is empty
 */
export func job(name as string, argv as list of string) as Job {
    if (len($argv) == 0) {
        core.fail("pipeline", "job " + $name + " has an empty argv");
    }
    def none as list of string init [];
    return Job{
        name: $name,
        argv: $argv,
        inputs: $none,
        outputs: $none,
        stdin: "",
        allowFailure: false
    };
}

/**
 * Build a job that runs a shell command line.
 *
 * For shell features only: pipes, redirection, globbing. Interpolating
 * untrusted values into `cmdline` is command injection; use `job` with an
 * argv, or quote each value with `core.shellQuote`.
 *
 * @param name {string} label used in results and `summary`
 * @param cmdline {string} POSIX `sh` command line
 * @return {Job} a job that runs `sh -c cmdline`
 */
export func shell(name as string, cmdline as string) as Job {
    return job($name, ["sh", "-c", $cmdline]);
}

/**
 * A copy of the job that declares the files it reads.
 *
 * @param j {Job} the job
 * @param inputs {list of string} files the job reads, replacing any set before
 * @return {Job} a copy with `inputs` set
 */
export func needing(j as Job, inputs as list of string) as Job {
    def out as Job init $j;
    $out.inputs = $inputs;
    return $out;
}

/**
 * A copy of the job that declares the files it produces.
 *
 * @param j {Job} the job
 * @param outputs {list of string} files the job writes, replacing any set before
 * @return {Job} a copy with `outputs` set
 */
export func producing(j as Job, outputs as list of string) as Job {
    def out as Job init $j;
    $out.outputs = $outputs;
    return $out;
}

/**
 * A copy of the job with text to feed to its standard input.
 *
 * @param j {Job} the job
 * @param text {string} data written to the process's stdin
 * @return {Job} a copy with `stdin` set
 */
export func feeding(j as Job, text as string) as Job {
    def out as Job init $j;
    $out.stdin = $text;
    return $out;
}

/**
 * A copy of the job whose failure is reported but not fatal.
 *
 * @param j {Job} the job
 * @return {Job} a copy with `allowFailure` set
 */
export func tolerant(j as Job) as Job {
    def out as Job init $j;
    $out.allowFailure = true;
    return $out;
}

/**
 * Whether a job still needs to run.
 *
 * A job with no declared outputs always runs. Otherwise it runs when an output
 * is missing, when an output still carries the marker of a run that did not
 * succeed (see `run`), or when an input's mtime is at or after the oldest
 * output's: a tie counts as stale, since coarse filesystem timestamps make ties
 * common.
 *
 * @param j {Job} the job
 * @return {bool} true when the job is out of date
 * @throws {Error} kind "ngs.pipeline" when a declared input does not exist and
 *   the job has outputs
 */
export func needsRun(j as Job) as bool {
    if (len($j.outputs) == 0) {
        return true;
    }
    for (def want in $j.inputs) {
        if (not fs.exists($want)) {
            core.fail("pipeline", "job " + $j.name + " needs missing input: " + $want);
        }
    }
    def oldest as int init -1;
    for (def made in $j.outputs) {
        if (not fs.exists($made) or isIncomplete($made)) {
            return true;
        }
        def stamp as int init fs.stat($made).mtimeNanos;
        if ($oldest < 0 or $stamp < $oldest) {
            $oldest = $stamp;
        }
    }
    for (def want in $j.inputs) {
        # `>=`, not `>`. An input stamped the same as the oldest output cannot
        # be shown to predate it, so the output cannot be shown to have been
        # built from it - and on a filesystem whose timestamps are coarser than
        # the time a job takes, that is the common case rather than a rare tie.
        # Re-running a job that was in fact current costs time; skipping one
        # that was stale ships a wrong result quietly, so the tie breaks
        # towards running.
        if (fs.stat($want).mtimeNanos >= $oldest) {
            return true;
        }
    }
    return false;
}

/**
 * Run one job, skipping it when `needsRun` says it is up to date. A non-zero
 * exit is returned, not raised; pass the result to `check`.
 *
 * Before the command starts, each declared output gets a marker file beside it,
 * `.<name>.ngs-incomplete`, removed when the command exits 0. A run that fails,
 * with `allowFailure` too, or is interrupted leaves the marker, and the job runs
 * again. The outputs themselves are never removed.
 *
 * @param j {Job} job to run
 * @return {Result} what happened
 * @throws {Error} kind "ngs.pipeline" without the `exec` capability, when an
 *   input is missing or when a marker cannot be written
 */
export func run(j as Job) as Result {
    requireExec();
    if (not needsRun($j)) {
        return Result{
            name: $j.name,
            exitCode: 0,
            stdout: "",
            stderr: "",
            skipped: true,
            allowFailure: $j.allowFailure
        };
    }
    markIncomplete($j);
    def r as os.Result init execute($j);
    if ($r.exitCode == 0) {
        clearIncomplete($j);
    } else {
        # again: the command may have replaced the directory holding a marker
        markIncomplete($j);
    }
    return Result{
        name: $j.name,
        exitCode: $r.exitCode,
        stdout: $r.stdout,
        stderr: $r.stderr,
        skipped: false,
        allowFailure: $j.allowFailure
    };
}

/**
 * Run jobs one after another, stopping at the first real failure.
 *
 * @param jobs {list of Job} jobs in dependency order
 * @return {list of Result} one result per job, in order
 * @throws {Error} kind "ngs.pipeline" on the first job that fails without
 *   `allowFailure`; the results so far are lost
 */
export func runAll(jobs as list of Job) as list of Result {
    def out as list of Result init [];
    for (def j in $jobs) {
        def res as Result init run($j);
        $out[] = $res;
        check($res);
    }
    return $out;
}

/**
 * Run jobs concurrently, at most `width` at a time.
 *
 * Jobs run in waves: a wave finishes before the next begins. For independent
 * per-sample work; it does not resolve dependencies between jobs. Failures are
 * returned, not raised; pass the results to `checkAll`.
 *
 * @param jobs {list of Job} independent jobs
 * @param width {int} most jobs running at once; 0 or less for `os.NCPU`
 * @return {list of Result} results in the order of `jobs`
 * @throws {Error} kind "ngs.pipeline" without the `exec` capability or when a
 *   job's input is missing
 */
export func runParallel(jobs as list of Job, width as int) as list of Result {
    requireExec();
    def lanes as int init $width;
    if ($lanes < 1) {
        $lanes = os.NCPU;
    }
    def out as list of Result init [];
    def at as int init 0;
    while ($at < len($jobs)) {
        def stop as int init $at + $lanes;
        if ($stop > len($jobs)) {
            $stop = len($jobs);
        }
        def wave as list of task of Result init [];
        for (def i in $at..$stop) {
            $wave[] = launch($jobs[$i]);
        }
        for (def res in task.waitAll($wave)) {
            $out[] = $res;
        }
        $at = $stop;
    }
    return $out;
}

/**
 * Start one job in its own task.
 *
 * @param one {Job} the job to run
 * @return {task of Result} the running job
 */
func launch(one as Job) {
    return spawn {
        return run($one);
    };
}

/**
 * Raise when a result represents a real failure.
 *
 * @param res {Result} result to inspect
 * @throws {Error} kind "ngs.pipeline" when the job exited non-zero without
 *   `allowFailure`; the message carries the job's stderr
 */
export func check(res as Result) as null {
    if ($res.exitCode == 0 or $res.allowFailure) {
        return;
    }
    def code as string init convert.toString($res.exitCode);
    core.fail("pipeline", "job " + $res.name + " failed with code " + $code + ": " + $res.stderr);
}

/**
 * Raise on the first real failure in a batch of results.
 *
 * @param results {list of Result} results to inspect
 * @throws {Error} kind "ngs.pipeline" on the first job that failed without
 *   `allowFailure`
 */
export func checkAll(results as list of Result) as null {
    for (def res in $results) {
        check($res);
    }
}

/**
 * Whether every result succeeded or was tolerated: `checkAll` without raising.
 *
 * @param results {list of Result} results to inspect
 * @return {bool} true when no real failure is present
 */
export func allOk(results as list of Result) as bool {
    for (def res in $results) {
        if ($res.exitCode != 0 and not $res.allowFailure) {
            return false;
        }
    }
    return true;
}

/**
 * Whether a program is on `PATH`; see `core.hasTool`. Works without `exec`,
 * and checks only that a regular file exists, not that it is executable.
 *
 * @param name {string} program name, or a path containing a separator
 * @return {bool} true when a regular file of that name is found
 */
export func hasTool(name as string) as bool {
    return core.hasTool($name);
}

/**
 * Raise unless every named tool is available.
 *
 * Call it at the top of a pipeline so a missing dependency fails before the
 * first job, not halfway through.
 *
 * @param names {list of string} program names the pipeline needs
 * @throws {Error} kind "ngs.pipeline" listing every missing tool
 */
export func requireTools(names as list of string) as null {
    def missing as list of string init [];
    for (def name in $names) {
        if (not hasTool($name)) {
            $missing[] = $name;
        }
    }
    if (len($missing) > 0) {
        core.fail("pipeline", "missing required tools on PATH: " + strings.join($missing, ", "));
    }
}

/**
 * A fresh scratch directory under the system temp directory. The caller
 * removes it, usually with `defer pipeline.cleanUp(dir)`.
 *
 * @param tag {string} directory name prefix
 * @return {string} path of the new directory
 */
export func workDir(tag as string) as string {
    return fs.makeTempDir("", $tag);
}

/**
 * Remove a directory and everything under it.
 *
 * Pair with `workDir` under a `defer`. Refuses "", `.`, `..` and the
 * filesystem root by name, then compares real paths (symlinks and `..`
 * resolved) and refuses the root, the working directory and every ancestor of
 * it, so a mistyped variable cannot become a recursive delete of something
 * that matters. Anything else is removed without further checks; a path that
 * is not a directory is left alone.
 *
 * @param dir {string} directory to remove
 * @throws {Error} kind "ngs.pipeline" for a refused target
 */
export func cleanUp(dir as string) as null {
    def target as string init path.clean($dir);
    if (len($dir) == 0 or $target == "." or $target == ".." or $target == os.DIRSEP) {
        core.fail("pipeline", "refusing to recursively remove \"" + $dir + "\"");
    }
    if (not fs.isDir($target)) {
        return;
    }
    def real as string init fs.realpath($target);
    def here as string init fs.realpath(os.cwd());
    if ($real == os.DIRSEP) {
        core.fail("pipeline", "refusing to recursively remove the filesystem root (" + $dir + ")");
    }
    if ($real == $here or strings.startsWith($here, $real + os.DIRSEP)) {
        core.fail(
            "pipeline",
            "refusing to recursively remove " + $dir +
                ": it is the working directory or contains it");
    }
    fs.removeAll($target);
}

/**
 * Render results as one `<status> <name>` line per job; status is `skip`,
 * `ok` (padded to four characters), `warn` for a tolerated failure, or
 * `fail`.
 *
 * @param results {list of Result} results to report
 * @return {string} the lines, each newline-terminated
 */
export func summary(results as list of Result) as string {
    def lines as list of string init [];
    for (def i in 0..len($results)) {
        $lines[] = io.sprintf("%s %s\n", statusOf($results[$i]), $results[$i].name);
    }
    return strings.join($lines, "");
}

/**
 * The places an output's marker can be: beside the output, then in each
 * directory above, with the path from there joined by `%`. The marker goes to
 * the first directory that exists, since the job may create the others. A name
 * over `MAX_LABEL` bytes is replaced by its SHA-256.
 *
 * @param output {string} a declared output
 * @return {list of string} marker paths, nearest directory first
 */
func markerPaths(output as string) {
    def target as string init path.clean($output);
    def dir as string init path.dir($target);
    def label as string init path.base($target);
    def out as list of string init [];
    while (true) { # lint-disable: L105
        def named as string init $label;
        def raw as bytes init encoding.encode("utf-8", $label);
        if (len($raw) > MAX_LABEL) {
            $named = encoding.toText("hex", hash.compute("sha256", $raw));
        }
        $out[] = path.join($dir, "." + $named + INCOMPLETE);
        def up as string init path.dir($dir);
        if ($up == $dir) {
            break;
        }
        $label = path.base($dir) + "%" + $label;
        $dir = $up;
    }
    return $out;
}

/**
 * Whether an output carries the marker of a run that did not succeed.
 *
 * @param output {string} a declared output
 * @return {bool} true when a marker exists
 */
func isIncomplete(output as string) {
    for (def marker in markerPaths($output)) {
        if (fs.exists($marker)) {
            return true;
        }
    }
    return false;
}

/**
 * Write the marker of every declared output that has none.
 *
 * @param j {Job} the job about to run, or that failed
 * @throws {Error} kind "ngs.pipeline" when a marker cannot be written
 */
func markIncomplete(j as Job) {
    for (def made in $j.outputs) {
        if (isIncomplete($made)) {
            continue;
        }
        for (def marker in markerPaths($made)) {
            if (not fs.isDir(path.dir($marker))) {
                continue;
            }
            try {
                fs.writeString($marker, "job " + $j.name + " has not finished " + $made + "\n");
            } catch (e) {
                core.fail(
                    "pipeline",
                    "job " + $j.name + " cannot write its marker " + $marker + ": " + $e.message);
            }
            break;
        }
    }
}

/**
 * Remove the markers of a job that succeeded.
 *
 * @param j {Job} the job
 */
func clearIncomplete(j as Job) {
    for (def made in $j.outputs) {
        for (def marker in markerPaths($made)) {
            if (fs.exists($marker)) {
                fs.remove($marker);
            }
        }
    }
}

/**
 * Run a job's process, with or without stdin.
 *
 * @param j {Job} job to execute
 * @return {os.Result} the captured process result
 */
func execute(j as Job) {
    if (len($j.stdin) == 0) {
        return os.run($j.argv);
    }
    return os.run($j.argv, $j.stdin);
}

/**
 * The one-word status of a result.
 *
 * @param res {Result} the result
 * @return {string} "skip", "ok  " (padded to four characters), "warn" or "fail"
 */
func statusOf(res as Result) {
    if ($res.skipped) {
        return "skip";
    }
    if ($res.exitCode == 0) {
        return "ok  ";
    }
    if ($res.allowFailure) {
        return "warn";
    }
    return "fail";
}

/**
 * Raise when the interpreter cannot start processes.
 *
 * @throws {Error} without the `exec` capability
 */
func requireExec() {
    if (not meta.hasCapability("exec")) {
        core.fail(
            "pipeline",
            "running external tools needs the `exec` capability (default jennifer binary)");
    }
}
