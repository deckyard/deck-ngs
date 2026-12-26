# SPDX-License-Identifier: LGPL-3.0-only
# SPDX-FileCopyrightText: Copyright (C) 2026 mplx <mplx@jennifer-lang.dev>
# pragma-jennifer-version: >=0.29.0

/**
 * White-box tests for the pipeline orchestration module.
 * Run with: jennifer test pipeline_test.j
 */
use testing;
use lists;

func nowMillis() {
    def r as os.Result init os.run(["date", "+%s%3N"]);
    return convert.toInt(strings.trim($r.stdout));
}

func testJobRunsAndCaptures() {
    def res as Result init run(job("echo", ["echo", "hello"]));
    testing.assertEqual($res.exitCode, 0);
    testing.assertEqual($res.skipped, false);
    testing.assertEqual(strings.trim($res.stdout), "hello");
}

func testJobArgvIsNotShellInterpreted() {
    def res as Result init run(job("literal", ["echo", "a; echo injected"]));
    testing.assertEqual(strings.trim($res.stdout), "a; echo injected");
}

func testEmptyArgvRejected() {
    testing.assertThrows("emptyArgvJob", "ngs.pipeline");
}

func emptyArgvJob() {
    def none as list of string init [];
    return job("bad", $none);
}

func testJobStdin() {
    def j as Job init feeding(job("cat", ["cat"]), "piped\n");
    def res as Result init run($j);
    testing.assertEqual(strings.trim($res.stdout), "piped");
}

func testShellJobUsesShell() {
    def res as Result init run(shell("pipe", "echo one two | tr ' ' '-'"));
    testing.assertEqual(strings.trim($res.stdout), "one-two");
}

func testFailingJobRaisesOnCheck() {
    testing.assertThrows("failingJob", "ngs.pipeline");
}

func failingJob() {
    def res as Result init run(job("false", ["false"]));
    check($res);
    return $res;
}

func testTolerantJobDoesNotRaise() {
    def res as Result init run(tolerant(job("false", ["false"])));
    check($res);
    testing.assertEqual($res.exitCode, 1);
    testing.assertEqual(allOk([$res]), true);
}

func testAllOkDetectsRealFailure() {
    def res as Result init run(job("false", ["false"]));
    testing.assertEqual(allOk([$res]), false);
}

# Stage a file's modification time exactly, so a staleness test does not depend
# on how fine the filesystem's timestamps are or on how fast the machine is.
# Wall-clock ordering is precisely what these tests must not rely on: a whole
# job can land inside one timestamp tick.
func stamp(path as string, at as string) {
    def res as os.Result init os.run(["touch", "-d", $at, $path]);
    testing.assertEqual($res.exitCode, 0);
}

func testUpToDateJobIsSkippedThenRerun() {
    def input as string init fs.makeTempFile("", "ngsin", ".txt");
    fs.writeString($input, "in\n");
    def output as string init fs.makeTempFile("", "ngsout", ".txt");
    def cmd as string init "cat " + core.shellQuote($input) + " > " + core.shellQuote($output);
    def j as Job init producing(needing(shell("copy", $cmd), [$input]), [$output]);

    # Output strictly newer than input: current, so nothing runs.
    stamp($input, "2020-01-01 00:00:00");
    stamp($output, "2020-01-01 00:00:01");
    def first as Result init run($j);
    testing.assertEqual($first.skipped, true);

    # Input touched after the output: stale, so it runs and rewrites the output.
    fs.writeString($input, "changed\n");
    stamp($output, "2020-01-01 00:00:01");
    stamp($input, "2020-01-01 00:00:02");
    def second as Result init run($j);
    testing.assertEqual($second.skipped, false);
    testing.assertEqual($second.exitCode, 0);
    testing.assertEqual(fs.readString($output), "changed\n");

    # The run just rewrote the output, so it is current again.
    stamp($input, "2020-01-01 00:00:00");
    stamp($output, "2020-01-01 00:00:01");
    def third as Result init run($j);
    fs.remove($input);
    fs.remove($output);
    testing.assertEqual($third.skipped, true);
}

func testEqualTimestampsCountAsStale() {
    # The tie-break that matters. An input stamped the same as the output cannot
    # be shown to predate it, so the job is stale rather than current - which is
    # the common case, not a rare race, whenever a pipeline finishes inside one
    # timestamp tick.
    def input as string init fs.makeTempFile("", "ngsin", ".txt");
    fs.writeString($input, "in\n");
    def output as string init fs.makeTempFile("", "ngsout", ".txt");
    def cmd as string init "cat " + core.shellQuote($input) + " > " + core.shellQuote($output);
    def j as Job init producing(needing(shell("copy", $cmd), [$input]), [$output]);

    stamp($input, "2020-01-01 00:00:00");
    stamp($output, "2020-01-01 00:00:00");
    testing.assertEqual(needsRun($j), true);

    def res as Result init run($j);
    fs.remove($input);
    fs.remove($output);
    testing.assertEqual($res.skipped, false);
}

func testMissingOutputForcesRun() {
    def input as string init fs.makeTempFile("", "ngsin", ".txt");
    fs.writeString($input, "in\n");
    def output as string init "/tmp/ngs-deck-never-created.txt";
    def j as Job init producing(needing(job("x", ["true"]), [$input]), [$output]);
    def stale as bool init needsRun($j);
    fs.remove($input);
    testing.assertEqual($stale, true);
}

func testJobWithoutOutputsAlwaysRuns() {
    testing.assertEqual(needsRun(job("always", ["true"])), true);
}

func testMissingInputRaises() {
    testing.assertThrows("missingInputJob", "ngs.pipeline");
}

func missingInputJob() {
    def j as Job init producing(
        needing(job("x", ["true"]), ["/nonexistent/ngs/input.txt"]),
        ["/tmp/ngs-deck-never-created.txt"]);
    return needsRun($j);
}

func testRunAllReturnsResultsInOrder() {
    def results as list of Result init runAll([
        job("first", ["echo", "1"]),
        job("second", ["echo", "2"])
    ]);
    testing.assertEqual(len($results), 2);
    testing.assertEqual($results[0].name, "first");
    testing.assertEqual(strings.trim($results[1].stdout), "2");
}

func testRunAllStopsAtFailure() {
    testing.assertThrows("runAllWithFailure", "ngs.pipeline");
}

func runAllWithFailure() {
    return runAll([job("ok", ["true"]), job("bad", ["false"]), job("never", ["true"])]);
}

func testRunParallelKeepsOrderAndRunsConcurrently() {
    def jobs as list of Job init [
        job("one", ["sh", "-c", "sleep 0.4; echo one"]),
        job("two", ["sh", "-c", "sleep 0.4; echo two"]),
        job("three", ["sh", "-c", "sleep 0.4; echo three"]),
        job("four", ["sh", "-c", "sleep 0.4; echo four"])
    ];
    def started as int init nowMillis();
    def results as list of Result init runParallel($jobs, 4);
    def elapsed as int init nowMillis() - $started;
    testing.assertEqual(len($results), 4);
    testing.assertEqual($results[0].name, "one");
    testing.assertEqual($results[3].name, "four");
    testing.assertEqual(strings.trim($results[2].stdout), "three");
    testing.assertEqual(allOk($results), true);
    testing.assertEqual($elapsed < 1200, true);
}

func testRunParallelWidthOneSerialises() {
    def jobs as list of Job init [
        job("a", ["sh", "-c", "sleep 0.3"]),
        job("b", ["sh", "-c", "sleep 0.3"])
    ];
    def started as int init nowMillis();
    def results as list of Result init runParallel($jobs, 1);
    def elapsed as int init nowMillis() - $started;
    testing.assertEqual(len($results), 2);
    testing.assertEqual($elapsed >= 600, true);
}

func testRunParallelHandlesUnevenWaves() {
    def jobs as list of Job init [
        job("a", ["echo", "a"]),
        job("b", ["echo", "b"]),
        job("c", ["echo", "c"]),
        job("d", ["echo", "d"]),
        job("e", ["echo", "e"])
    ];
    def results as list of Result init runParallel($jobs, 2);
    testing.assertEqual(len($results), 5);
    testing.assertEqual($results[4].name, "e");
    testing.assertEqual(strings.trim($results[4].stdout), "e");
}

func testHasToolFindsShell() {
    testing.assertEqual(hasTool("sh"), true);
    testing.assertEqual(hasTool("definitelyNotARealToolXyz"), false);
}

func testHasToolAcceptsPath() {
    testing.assertEqual(hasTool("/nonexistent/binary"), false);
}

func testRequireToolsRaisesOnMissing() {
    testing.assertThrows("requireMissingTool", "ngs.pipeline");
}

func requireMissingTool() {
    return requireTools(["sh", "definitelyNotARealToolXyz"]);
}

func testRequireToolsPassesWhenPresent() {
    requireTools(["sh"]);
    testing.assertEqual(true, true);
}

func testSummaryRendersStatuses() {
    def results as list of Result init runAll([job("ok", ["true"])]);
    testing.assertEqual(strings.contains(summary($results), "ok"), true);
}

func testWorkDirLifecycle() {
    def dir as string init workDir("ngswork");
    testing.assertEqual(fs.isDir($dir), true);
    cleanUp($dir);
    testing.assertEqual(fs.exists($dir), false);
    cleanUp($dir);
}

func testCleanUpRefusesDangerousTargets() {
    testing.assertThrows("cleanRoot", "ngs.pipeline");
    testing.assertThrows("cleanCwd", "ngs.pipeline");
    testing.assertThrows("cleanDot", "ngs.pipeline");
}

func cleanRoot() {
    return cleanUp("/");
}

func cleanCwd() {
    return cleanUp(os.cwd());
}

func cleanDot() {
    return cleanUp(".");
}

func testCleanUpStillRemovesAWorkDir() {
    def dir as string init workDir("ngsguard");
    fs.writeString(path.join($dir, "scratch.txt"), "x");
    cleanUp($dir);
    testing.assertEqual(fs.exists($dir), false);
}

func result(code as int, tolerated as bool) {
    return Result{
        name: "step",
        exitCode: $code,
        stdout: "",
        stderr: "boom",
        skipped: false,
        allowFailure: $tolerated
    };
}

func testCheckAllPassesSuccessesAndToleratedFailures() {
    checkAll([]);
    checkAll([result(0, false), result(3, true), result(0, true)]);
}

func testCheckAllRaisesOnARealFailure() {
    testing.assertThrows("checkAllWithFailure", "ngs.pipeline");
}

func checkAllWithFailure() {
    return checkAll([result(0, false), result(3, true), result(2, false)]);
}

func testCleanUpRefusesTheWorkingDirectoryByAnotherName() {
    # "../<cwd name>" cleans to itself, not ".", so only a real-path comparison
    # sees that it is the working directory.
    def here as string init os.cwd();
    testing.assertThrows("cleanCwdViaParent", "ngs.pipeline");
    testing.assertThrows("cleanParentOfCwd", "ngs.pipeline");
    testing.assertThrows("cleanCwdViaSymlink", "ngs.pipeline");
    testing.assertEqual(fs.isDir($here), true);
}

func cleanCwdViaParent() {
    return cleanUp(path.join("..", path.base(os.cwd())));
}

func cleanParentOfCwd() {
    return cleanUp(path.dir(os.cwd()));
}

func cleanCwdViaSymlink() {
    def dir as string init workDir("ngslink");
    defer fs.removeAll($dir);
    def link as string init path.join($dir, "here");
    fs.symlink(os.cwd(), $link);
    return cleanUp($link);
}

func testSummaryRendersOneLinePerResult() {
    def skipped as Result init result(0, false);
    $skipped.skipped = true;
    def got as string init summary([result(0, false), result(3, true), result(2, false), $skipped]);
    # Status padded to four characters, a space, the job name.
    testing.assertEqual($got, "ok   step\nwarn step\nfail step\nskip step\n");
}

# A job that appends a line to `log` and then runs `rest` in a shell.
func logged(log as string, rest as string, outputs as list of string) {
    def line as string init "echo x >> " + core.shellQuote($log) + "; " + $rest;
    return producing(shell("logged", $line), $outputs);
}

func testAFailedJobThatWroteItsOutputRunsAgain() {
    def dir as string init workDir("ngsfail");
    defer cleanUp($dir);
    def out as string init path.join($dir, "out.bam");
    def log as string init path.join($dir, "log");
    def write as string init "echo part > " + core.shellQuote($out);
    def bad as Job init tolerant(logged($log, $write + "; exit 3", [$out]));
    for (def i in 0..2) {
        def res as Result init run($bad);
        testing.assertEqual([$res.exitCode, strings.count(fs.readString($log), "x")], [3, $i + 1]);
        testing.assertEqual($res.skipped, false);
    }
    # the partial output is kept, and a success clears the marker
    testing.assertEqual(fs.readString($out), "part\n");
    def good as Job init logged($log, $write, [$out]);
    testing.assertEqual(run($good).skipped, false);
    testing.assertEqual(run($good).skipped, true);
    testing.assertEqual(lists.sort(fs.list($dir)), ["log", "out.bam"]);
}

func testAFailureLeavesAnOlderOutputAlone() {
    def dir as string init workDir("ngsfail");
    defer cleanUp($dir);
    def input as string init path.join($dir, "in");
    def out as string init path.join($dir, "out");
    fs.writeString($out, "earlier");
    fs.writeString($input, "new");
    stamp($out, "2024-01-01T00:00:00Z");
    stamp($input, "2024-01-01T00:00:01Z");
    def j as Job init needing(producing(job("false", ["false"]), [$out]), [$input]);
    testing.assertEqual(run($j).exitCode, 1);
    testing.assertEqual(fs.readString($out), "earlier");
    # stale input or not, the failed run still counts
    stamp($out, "2024-01-01T00:00:02Z");
    testing.assertEqual(needsRun($j), true);
}

func testAnInterruptedJobRunsAgain() {
    # the state a runner killed while its command ran leaves: outputs written,
    # some in a directory that did not exist when the job started
    def dir as string init workDir("ngskill");
    defer cleanUp($dir);
    def outs as list of string init [path.join($dir, "a"), path.join($dir, "new/sub/b")];
    def j as Job init producing(job("true", ["true"]), $outs);
    markIncomplete($j);
    fs.mkdirAll(path.join($dir, "new/sub"));
    for (def o in $outs) {
        fs.writeString($o, "x");
        testing.assertEqual(needsRun(producing($j, [$o])), true);
    }
    testing.assertEqual(run($j).skipped, false);
    testing.assertEqual(run($j).skipped, true);
    testing.assertEqual(lists.sort(fs.list($dir)), ["a", "new"]);
}

func testAFailedJobThatReplacedItsDirectoryRunsAgain() {
    def dir as string init workDir("ngsdir");
    defer cleanUp($dir);
    def sub as string init path.join($dir, "sub");
    fs.mkdirAll($sub);
    def q as string init core.shellQuote($sub);
    def j as Job init producing(
        shell("dir", "rm -rf " + $q + "; mkdir " + $q + "; echo x > " + $q + "/o; exit 1"),
        [path.join($sub, "o")]);
    testing.assertEqual(run($j).exitCode, 1);
    testing.assertEqual(needsRun($j), true);
}

func unmarkable() {
    return run(producing(job("true", ["true"]), ["/proc/ngs-out"]));
}

func testAMarkerThatCannotBeWrittenRaises() {
    testing.assertThrows("unmarkable", "ngs.pipeline");
}

func testLongOutputPathsAreMarked() {
    def dir as string init workDir("ngslong");
    defer cleanUp($dir);
    def long as string init path.join(
        $dir,
        strings.replicate("d", 200),
        strings.replicate("e", 200));
    def out as string init path.join($long, strings.replicate("f", 250));
    def j as Job init producing(job("touch", ["touch", $out]), [$out]);
    markIncomplete($j);
    fs.mkdirAll($long);
    testing.assertEqual(run($j).exitCode, 0);
    testing.assertEqual(run($j).skipped, true);
    testing.assertEqual(len(fs.list($long)), 1);
}
