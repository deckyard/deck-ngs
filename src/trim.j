# SPDX-License-Identifier: LGPL-3.0-only
# SPDX-FileCopyrightText: Copyright (C) 2026 mplx <mplx@jennifer-lang.dev>
# pragma-jennifer-version: >=0.29.0

/**
 * Read trimming, filtering and subsampling over FASTQ, fastp-lite.
 *
 * `run`, `subsampleEvery` and `subsampleFraction` stream one record at a time,
 * so memory does not grow with the input. Output is gzipped when the target
 * name ends in `.gz`. All three refuse an output path that resolves to the
 * input, and write to a temporary file in the output's directory that is
 * renamed over the output only on success; on failure it is removed and an
 * existing output is left as it was. An output hard-linked to the input
 * therefore gets a new inode, and the input is never truncated.
 *
 * The trimming steps run in fastp's order, each also exported on its own:
 *
 * 1. fixed clipping from either end (`clipFixed`)
 * 2. adapter removal from the 3' end (`clipAdapters`)
 * 3. sliding-window quality trimming (`clipQuality`)
 * 4. length capping (`truncate`)
 *
 * The filters (`keeps`) then apply to the trimmed record: minimum length,
 * maximum N bases, minimum mean quality.
 *
 * @module trim
 * @since 0.1.0
 */
use strings;
use convert;
use math;
use fs;
use path;
use maps;
use regex;
use encoding;
import "./core.j" as core;
import "./source.j" as source;
import "./fastq.j" as fastq;
import "./qc.j" as qc;

/** Default sliding window width for quality trimming, in bases. */
export def const DEFAULT_WINDOW as int init 4;

/** Shortest partial adapter match accepted at a read's 3' end. */
export def const DEFAULT_OVERLAP as int init 6;

/** Regex class matching any character that is not Phred+33 quality, `!`..`~`. */
def const PHRED33_INVALID as string init "[^!-~]";

/**
 * How to trim and filter.
 *
 * The zero value trims nothing and applies no filter except `maxAmbiguous`
 * 0, which drops every read holding an N; set `maxAmbiguous` to -1 to disable
 * it. `options` returns the recommended defaults.
 *
 * @field trimFront {int} bases to remove from the 5' end
 * @field trimTail {int} bases to remove from the 3' end
 * @field adapters {list of string} adapters to clip; empty disables clipping,
 *   `qc.defaultAdapters()` is the built-in set; an empty string is rejected,
 *   duplicates are dropped
 * @field minOverlap {int} shortest partial adapter accepted at the 3' end;
 *   0 for `DEFAULT_OVERLAP`
 * @field qualityThreshold {int} sliding-window mean Phred quality below which
 *   the read is cut; 0 disables quality trimming
 * @field windowSize {int} sliding window width; 0 for `DEFAULT_WINDOW`
 * @field maxLength {int} cap on read length; 0 for no cap
 * @field minLength {int} shortest read kept after trimming; 0 keeps all
 * @field maxAmbiguous {int} most N bases a kept read may hold; -1 disables the
 *   check, 0 drops any read with an N
 * @field minMeanQuality {int} lowest mean Phred quality a kept read may have;
 *   0 disables the check
 * @field offset {int} quality encoding; 0 for `fastq.PHRED33`
 */
export def struct Options {
    trimFront as int,
    trimTail as int,
    adapters as list of string,
    minOverlap as int,
    qualityThreshold as int,
    windowSize as int,
    maxLength as int,
    minLength as int,
    maxAmbiguous as int,
    minMeanQuality as int,
    offset as int
};

/**
 * What a run did.
 *
 * A record dropped for several reasons is counted under the first that
 * applies, in the order `tooShort`, `tooAmbiguous`, `lowQuality`.
 *
 * @field readsIn {int} records read
 * @field readsOut {int} records written
 * @field basesIn {int} bases read
 * @field basesOut {int} bases written
 * @field adapterTrimmed {int} records shortened by adapter clipping
 * @field qualityTrimmed {int} records shortened by quality trimming
 * @field tooShort {int} records dropped by `minLength`
 * @field tooAmbiguous {int} records dropped by `maxAmbiguous`
 * @field lowQuality {int} records dropped by `minMeanQuality`
 */
export def struct Stats {
    readsIn as int,
    readsOut as int,
    basesIn as int,
    basesOut as int,
    adapterTrimmed as int,
    qualityTrimmed as int,
    tooShort as int,
    tooAmbiguous as int,
    lowQuality as int
};

/**
 * Recommended options: built-in adapters with `DEFAULT_OVERLAP`, sliding-window
 * quality trimming at Q20 over `DEFAULT_WINDOW` bases, reads under 25 bases
 * dropped, no N limit, Phred+33.
 *
 * @return {Options} a populated option set to adjust and pass to `run`
 */
export func options() as Options {
    return Options{
        trimFront: 0,
        trimTail: 0,
        adapters: qc.defaultAdapters(),
        minOverlap: DEFAULT_OVERLAP,
        qualityThreshold: 20,
        windowSize: DEFAULT_WINDOW,
        maxLength: 0,
        minLength: 25,
        maxAmbiguous: -1,
        minMeanQuality: 0,
        offset: fastq.PHRED33
    };
}

/**
 * Stream a FASTQ file through `trimRead` and the filters into a new file.
 *
 * A truncated or corrupt gzip input raises, and no output is left.
 *
 * @param inPath {string} input FASTQ, optionally gzipped
 * @param outPath {string} output FASTQ; gzipped when the name ends in `.gz`
 * @param opts {Options} what to trim and filter; see `Options` for the zero value
 * @return {Stats} what the run did
 * @throws {Error} kind "ngs.trim" when `inPath` and `outPath` are the same file,
 *   an adapter is empty, `offset` is neither 33 nor 64, a quality string's
 *   byte length differs from its sequence or a quality byte is outside
 *   `offset`..126, the temporary output cannot be created, or the compressor
 *   exits non-zero; as `fastq.open`, `fastq.next`, `fastq.closeStrict`,
 *   `fastq.meanQuality` and `source.create` otherwise
 */
export func run(inPath as string, outPath as string, opts as Options) as Stats {
    refuseSameFile($inPath, $outPath);
    def cfg as Options init normalize($opts);
    def tmp as string init stagingPath($outPath);
    errdefer quietRemove($tmp);
    def r as fastq.Reader init fastq.open($inPath);
    errdefer quietClose($r);
    def k as source.Sink init source.create($tmp);
    errdefer quietCloseSink($k);
    def st as Stats init Stats{
        readsIn: 0,
        readsOut: 0,
        basesIn: 0,
        basesOut: 0,
        adapterTrimmed: 0,
        qualityTrimmed: 0,
        tooShort: 0,
        tooAmbiguous: 0,
        lowQuality: 0
    };

    while (fastq.hasNext($r)) {
        def rec as fastq.Read init fastq.next($r);
        $st.readsIn = $st.readsIn + 1;
        $st.basesIn = $st.basesIn + len($rec.seq);

        def work as fastq.Read init clipFixed($rec, $cfg.trimFront, $cfg.trimTail);
        def afterFixed as int init len($work.seq);
        $work = clipAdapters($work, $cfg.adapters, $cfg.minOverlap);
        if (len($work.seq) < $afterFixed) {
            $st.adapterTrimmed = $st.adapterTrimmed + 1;
        }
        def afterAdapter as int init len($work.seq);
        $work = clipQuality($work, $cfg.qualityThreshold, $cfg.windowSize, $cfg.offset);
        if (len($work.seq) < $afterAdapter) {
            $st.qualityTrimmed = $st.qualityTrimmed + 1;
        }
        $work = truncate($work, $cfg.maxLength);

        # `judge` already applies every filter to record why a read was dropped,
        # so asking `keeps` the same question would re-run them - including the
        # ambiguous-base count and the per-base mean quality.
        def kept as int init $st.readsOut;
        $st = judge($st, $work, $cfg);
        if ($st.readsOut > $kept) {
            fastq.write($k, $work);
        }
    }
    fastq.closeStrict($r);
    commit($k, $tmp, $outPath);
    return $st;
}

/**
 * Apply every configured trimming step to one record; no filtering.
 *
 * @param rec {Read} record to trim
 * @param opts {Options} what to trim; the zero value returns the record unchanged
 * @return {fastq.Read} the trimmed record, possibly empty
 * @throws {Error} kind "ngs.trim" as `clipAdapters` and `clipQuality`
 */
export func trimRead(rec as fastq.Read, opts as Options) as fastq.Read {
    def cfg as Options init normalize($opts);
    def work as fastq.Read init clipFixed($rec, $cfg.trimFront, $cfg.trimTail);
    $work = clipAdapters($work, $cfg.adapters, $cfg.minOverlap);
    $work = clipQuality($work, $cfg.qualityThreshold, $cfg.windowSize, $cfg.offset);
    return truncate($work, $cfg.maxLength);
}

/**
 * Remove a fixed number of bases from each end.
 *
 * @param rec {Read} the record
 * @param front {int} bases to remove from the 5' end; negative counts as 0
 * @param tail {int} bases to remove from the 3' end; negative counts as 0
 * @return {fastq.Read} the clipped record, empty when the cuts overlap
 */
export func clipFixed(rec as fastq.Read, front as int, tail as int) as fastq.Read {
    if ($front <= 0 and $tail <= 0) {
        return $rec;
    }
    def start as int init $front;
    if ($start < 0) {
        $start = 0;
    }
    def cut as int init $tail;
    if ($cut < 0) {
        $cut = 0;
    }
    def stop as int init len($rec.seq) - $cut;
    if ($stop < $start) {
        $stop = $start;
    }
    if ($start > len($rec.seq)) {
        $start = len($rec.seq);
        $stop = $start;
    }
    return fastq.subseq($rec, $start, $stop);
}

/**
 * Clip the read at the earliest adapter start (see `adapterStart`), keeping
 * the 5' part.
 *
 * @param rec {Read} the record
 * @param adapters {list of string} adapter sequences; empty disables clipping
 * @param minOverlap {int} shortest partial adapter accepted at the 3' end; 0
 *   or less for `DEFAULT_OVERLAP`
 * @return {fastq.Read} the clipped record, unchanged when no adapter is found
 * @throws {Error} kind "ngs.trim" when an adapter is the empty string
 */
export func clipAdapters(
    rec as fastq.Read,
    adapters as list of string,
    minOverlap as int) as fastq.Read {
    if (len($adapters) == 0 or len($rec.seq) == 0) {
        return $rec;
    }
    def cut as int init adapterStart($rec.seq, $adapters, $minOverlap);
    if ($cut < 0) {
        return $rec;
    }
    return fastq.subseq($rec, 0, $cut);
}

/**
 * The earliest position at which an adapter starts in a sequence.
 *
 * Each adapter is first searched as an exact substring anywhere in the read
 * (a native scan); failing that, its prefixes are tested against the read's
 * 3' end, longest first, down to `minOverlap` bases. Matching is exact and
 * case-sensitive, with no mismatches allowed.
 *
 * @param seq {string} sequence to scan
 * @param adapters {list of string} adapter sequences
 * @param minOverlap {int} shortest partial adapter accepted at the 3' end; 0
 *   or less for `DEFAULT_OVERLAP`
 * @return {int} zero-based cut position, -1 when no adapter is found
 * @throws {Error} kind "ngs.trim" when an adapter is the empty string, which
 *   would match at position 0 and clip every read to nothing
 */
export func adapterStart(seq as string, adapters as list of string, minOverlap as int) as int {
    def overlap as int init $minOverlap;
    if ($overlap < 1) {
        $overlap = DEFAULT_OVERLAP;
    }
    def best as int init -1;
    for (def probe in $adapters) {
        if (len($probe) == 0) {
            core.fail("trim", "empty adapter sequence");
        }
        def at as int init strings.indexOf($seq, $probe);
        if ($at < 0) {
            $at = partialAt($seq, $probe, $overlap);
        }
        if ($at >= 0 and ($best < 0 or $at < $best)) {
            $best = $at;
        }
    }
    return $best;
}

/**
 * Trim the 3' end where a sliding window's mean quality falls below a threshold.
 *
 * The Trimmomatic / fastp sliding-window rule: scan windows from the 5' end
 * and cut at the start of the first window whose mean quality is below the
 * threshold.
 *
 * @param rec {Read} the record
 * @param threshold {int} mean Phred quality a window must reach; 0 disables
 * @param window {int} window width; 0 for `DEFAULT_WINDOW`
 * @param offset {int} quality encoding offset, e.g. `fastq.PHRED33`
 * @return {fastq.Read} the trimmed record
 * @throws {Error} kind "ngs.trim" when the quality and sequence lengths
 *   differ, or as `qualityKeepLength`; together the two checks make the
 *   quality's length in bytes equal the sequence length
 */
export func clipQuality(
    rec as fastq.Read,
    threshold as int,
    window as int,
    offset as int) as fastq.Read {
    if ($threshold <= 0 or len($rec.qual) == 0) {
        return $rec;
    }
    if (len($rec.qual) != len($rec.seq)) {
        core.fail("trim", "quality and sequence lengths differ in read " + $rec.id);
    }
    def keep as int init qualityKeepLength($rec.qual, $threshold, $window, $offset);
    if ($keep >= len($rec.seq)) {
        return $rec;
    }
    return fastq.subseq($rec, 0, $keep);
}

/**
 * How many bases survive sliding-window quality trimming.
 *
 * A window wider than the read shrinks to the read length. One score per
 * byte; the whole string is range-checked first with one native regex match.
 *
 * @param qual {string} raw quality string
 * @param threshold {int} mean Phred quality a window must reach
 * @param window {int} window width; 0 for `DEFAULT_WINDOW`
 * @param offset {int} quality encoding offset
 * @return {int} number of bases to keep from the 5' end
 * @throws {Error} kind "ngs.trim" when `offset` is neither 33 nor 64, or a
 *   character is below `offset` or above 126, `~` (wrong offset, or not a
 *   FASTQ quality character)
 */
export func qualityKeepLength(
    qual as string,
    threshold as int,
    window as int,
    offset as int) as int {
    checkOffset($offset);
    def width as int init $window;
    if ($width < 1) {
        $width = DEFAULT_WINDOW;
    }
    def pattern as string init PHRED33_INVALID;
    if ($offset != fastq.PHRED33) {
        $pattern = "[^" + regex.escape(convert.fromCodepoint($offset)) + "-~]";
    }
    if (regex.matches($pattern, $qual)) {
        def bad as regex.Match init regex.find($pattern, $qual);
        core.fail(
            "trim",
            "quality character \"" + $bad.text + "\" at " + convert.toString($bad.start) +
                " outside " + convert.toString($offset) + "..126 for offset " +
                convert.toString($offset) + "; wrong offset?");
    }
    def raw as bytes init encoding.encode("utf-8", $qual);
    def n as int init len($raw);
    if ($n == 0) {
        return 0;
    }
    if ($width > $n) {
        $width = $n;
    }
    def running as int init 0;
    for (def i in 0..$width) {
        $running = $running + ($raw[$i] - $offset);
    }
    def limit as int init $threshold * $width;
    if ($running < $limit) {
        return 0;
    }
    for (def start in 1..($n - $width + 1)) {
        $running = $running - ($raw[$start - 1] - $offset) + ($raw[$start + $width - 1] - $offset);
        if ($running < $limit) {
            return $start;
        }
    }
    return $n;
}

/**
 * Cap a record's length, keeping the 5' end.
 *
 * @param rec {Read} the record
 * @param maxLength {int} maximum length; 0 or less for no cap
 * @return {fastq.Read} the capped record
 */
export func truncate(rec as fastq.Read, maxLength as int) as fastq.Read {
    if ($maxLength <= 0 or len($rec.seq) <= $maxLength) {
        return $rec;
    }
    return fastq.subseq($rec, 0, $maxLength);
}

/**
 * Whether a trimmed record passes `minLength`, `maxAmbiguous` and
 * `minMeanQuality`.
 *
 * @param rec {Read} trimmed record
 * @param opts {Options} filters to apply; see `Options` for the zero value
 * @return {bool} true when the record should be kept
 * @throws {Error} kind "ngs.trim" when an adapter in `opts` is the empty string
 *   or its offset neither 33 nor 64; as `fastq.meanQuality` otherwise
 */
export func keeps(rec as fastq.Read, opts as Options) as bool {
    def cfg as Options init normalize($opts);
    if (len($rec.seq) < $cfg.minLength) {
        return false;
    }
    if ($cfg.maxAmbiguous >= 0 and fastq.ambiguousCount($rec) > $cfg.maxAmbiguous) {
        return false;
    }
    if ($cfg.minMeanQuality > 0 and fastq.meanQuality($rec, $cfg.offset) < $cfg.minMeanQuality) {
        return false;
    }
    return true;
}

/**
 * Copy every Nth record of a FASTQ file to a new file.
 *
 * Deterministic: keeps records 1, 1 + N, 1 + 2N, ... The input is closed with
 * `close`, so a truncated gzip input is not reported.
 *
 * @param inPath {string} input FASTQ, optionally gzipped
 * @param outPath {string} output FASTQ; gzipped when the name ends in `.gz`
 * @param everyNth {int} keep one read in every N; 1 or less keeps every read
 * @param maxReads {int} stop after writing this many reads; 0 for no limit
 * @return {Stats} read and written counts; the trimming counters stay 0
 * @throws {Error} kind "ngs.trim" when `inPath` and `outPath` are the same file,
 *   the temporary output cannot be created, or the compressor exits non-zero;
 *   as `fastq.open`, `fastq.next`, `source.create` and, when the input was read
 *   to its end, `fastq.closeStrict` otherwise
 */
export func subsampleEvery(
    inPath as string,
    outPath as string,
    everyNth as int,
    maxReads as int) as Stats {
    refuseSameFile($inPath, $outPath);
    def step as int init $everyNth;
    if ($step < 1) {
        $step = 1;
    }
    def tmp as string init stagingPath($outPath);
    errdefer quietRemove($tmp);
    def r as fastq.Reader init fastq.open($inPath);
    errdefer quietClose($r);
    def k as source.Sink init source.create($tmp);
    errdefer quietCloseSink($k);
    def seen as int init 0;
    def kept as int init 0;
    def basesIn as int init 0;
    def basesOut as int init 0;
    def stopped as bool init false;
    while (fastq.hasNext($r)) {
        def rec as fastq.Read init fastq.next($r);
        $seen = $seen + 1;
        $basesIn = $basesIn + len($rec.seq);
        if (($seen - 1) % $step != 0) {
            continue;
        }
        if ($maxReads > 0 and $kept >= $maxReads) {
            $stopped = true;
            break;
        }
        fastq.write($k, $rec);
        $kept = $kept + 1;
        $basesOut = $basesOut + len($rec.seq);
    }
    if ($stopped) {
        fastq.close($r);
    } else {
        fastq.closeStrict($r);
    }
    commit($k, $tmp, $outPath);
    return countsOnly($seen, $kept, $basesIn, $basesOut);
}

/**
 * Copy a random fraction of a FASTQ file to a new file.
 *
 * Each read is kept independently with probability `fraction`, using
 * `math.rand`; seed it with `math.randSeed` first for a reproducible sample.
 * A truncated or corrupt gzip input raises, and no output is left.
 *
 * @param inPath {string} input FASTQ, optionally gzipped
 * @param outPath {string} output FASTQ; gzipped when the name ends in `.gz`
 * @param fraction {float} probability of keeping each read, in (0, 1]
 * @return {Stats} read and written counts; the trimming counters stay 0
 * @throws {Error} kind "ngs.trim" when `fraction` is outside (0, 1], `inPath`
 *   and `outPath` are the same file, the temporary output cannot be created,
 *   or the compressor exits non-zero; as `fastq.open`, `fastq.next`,
 *   `fastq.closeStrict` and `source.create` otherwise
 */
export func subsampleFraction(inPath as string, outPath as string, fraction as float) as Stats {
    if ($fraction <= 0.0 or $fraction > 1.0) {
        core.fail("trim", "subsample fraction must be in (0, 1]");
    }
    refuseSameFile($inPath, $outPath);
    def tmp as string init stagingPath($outPath);
    errdefer quietRemove($tmp);
    def r as fastq.Reader init fastq.open($inPath);
    errdefer quietClose($r);
    def k as source.Sink init source.create($tmp);
    errdefer quietCloseSink($k);
    def seen as int init 0;
    def kept as int init 0;
    def basesIn as int init 0;
    def basesOut as int init 0;
    while (fastq.hasNext($r)) {
        def rec as fastq.Read init fastq.next($r);
        $seen = $seen + 1;
        $basesIn = $basesIn + len($rec.seq);
        if (math.rand() >= $fraction) {
            continue;
        }
        fastq.write($k, $rec);
        $kept = $kept + 1;
        $basesOut = $basesOut + len($rec.seq);
    }
    fastq.closeStrict($r);
    commit($k, $tmp, $outPath);
    return countsOnly($seen, $kept, $basesIn, $basesOut);
}

/**
 * Fill in the zero value's implicit defaults.
 *
 * @param opts {Options} caller-supplied options
 * @return {Options} the options with `offset`, `windowSize` and `minOverlap`
 *   defaults filled in and duplicate adapters dropped
 * @throws {Error} kind "ngs.trim" when an adapter is the empty string or the
 *   offset neither 33 nor 64
 */
func normalize(opts as Options) {
    def cfg as Options init $opts;
    $cfg.adapters = uniqueProbes($opts.adapters);
    if ($cfg.offset == 0) {
        $cfg.offset = fastq.PHRED33;
    }
    checkOffset($cfg.offset);
    if ($cfg.windowSize < 1) {
        $cfg.windowSize = DEFAULT_WINDOW;
    }
    if ($cfg.minOverlap < 1) {
        $cfg.minOverlap = DEFAULT_OVERLAP;
    }
    return $cfg;
}

/**
 * Raise on a quality offset no FASTQ encoding uses.
 *
 * @param offset {int} quality encoding offset
 * @throws {Error} kind "ngs.trim" unless it is 33 or 64
 */
func checkOffset(offset as int) {
    if ($offset != fastq.PHRED33 and $offset != fastq.PHRED64) {
        core.fail("trim", "quality offset must be 33 or 64, got " + convert.toString($offset));
    }
}

/**
 * Adapters in first-seen order without duplicates.
 *
 * @param probes {list of string} adapters as configured
 * @return {list of string} each distinct adapter once
 * @throws {Error} kind "ngs.trim" when an adapter is the empty string
 */
func uniqueProbes(probes as list of string) {
    def seen as map of string to bool init {};
    def out as list of string init [];
    for (def probe in $probes) {
        if (len($probe) == 0) {
            core.fail("trim", "empty adapter sequence");
        }
        if (not maps.has($seen, $probe)) {
            $seen[$probe] = true;
            $out[] = $probe;
        }
    }
    return $out;
}

/**
 * Raise when two paths resolve to the same file.
 *
 * @param inPath {string} input path
 * @param outPath {string} output path
 * @throws {Error} kind "ngs.trim" when they resolve to the same file
 */
func refuseSameFile(inPath as string, outPath as string) {
    if (core.sameFile($inPath, $outPath)) {
        core.fail("trim", "input and output are the same file (" + $outPath + ")");
    }
}

/**
 * Create the temporary file an output is written to before the rename.
 *
 * It sits in the output's directory, so the rename stays on one filesystem,
 * and keeps a `.gz` suffix so `source.create` compresses it.
 *
 * @param outPath {string} final output path
 * @return {string} path of the new, empty temporary file
 * @throws {Error} kind "ngs.trim" when the file cannot be created
 */
func stagingPath(outPath as string) {
    def suffix as string init "";
    if (strings.endsWith($outPath, ".gz")) {
        $suffix = ".gz";
    }
    try {
        return fs.makeTempFile(path.dir($outPath), "." + path.base($outPath) + ".", $suffix);
    } catch (e) {
        core.fail(
            "trim",
            "cannot create a temporary output beside " + $outPath + ": " + $e.message);
    }
    return "";
}

/**
 * Close the sink and move the temporary file over the output.
 *
 * The temporary file is created owner-only; it is set to 0644, the mode
 * `fs.open` gives a new file, before the rename.
 *
 * @param k {source.Sink} sink writing `tmp`
 * @param tmp {string} temporary file
 * @param outPath {string} final output path
 * @throws {Error} kind "ngs.trim" when the compressor exits non-zero
 */
func commit(k as source.Sink, tmp as string, outPath as string) {
    def code as int init source.closeSink($k);
    if ($code != 0) {
        core.fail(
            "trim",
            "compressor for " + $outPath + " exited with code " + convert.toString($code));
    }
    fs.chmod($tmp, 0o644);
    fs.rename($tmp, $outPath);
}

/**
 * Remove a temporary output on a failing path, without raising.
 *
 * @param tmp {string} file to remove; a missing file is ignored
 * @return {bool} true when a file was removed
 */
func quietRemove(tmp as string) {
    try {
        if (fs.exists($tmp)) {
            fs.remove($tmp);
            return true;
        }
    } catch (e) {
        return false;
    }
    return false;
}

/**
 * Count a trimmed read as kept, or under the first filter that drops it.
 *
 * @param st {Stats} statistics so far
 * @param rec {Read} trimmed record
 * @param cfg {Options} normalized options
 * @return {Stats} the updated statistics
 */
func judge(st as Stats, rec as fastq.Read, cfg as Options) {
    def out as Stats init $st;
    if (len($rec.seq) < $cfg.minLength) {
        $out.tooShort = $out.tooShort + 1;
        return $out;
    }
    if ($cfg.maxAmbiguous >= 0 and fastq.ambiguousCount($rec) > $cfg.maxAmbiguous) {
        $out.tooAmbiguous = $out.tooAmbiguous + 1;
        return $out;
    }
    if ($cfg.minMeanQuality > 0 and fastq.meanQuality($rec, $cfg.offset) < $cfg.minMeanQuality) {
        $out.lowQuality = $out.lowQuality + 1;
        return $out;
    }
    $out.readsOut = $out.readsOut + 1;
    $out.basesOut = $out.basesOut + len($rec.seq);
    return $out;
}

/**
 * Build a `Stats` for an operation that only copies records.
 *
 * @param seen {int} records read
 * @param kept {int} records written
 * @param basesIn {int} bases read
 * @param basesOut {int} bases written
 * @return {Stats} the counts, every trimming counter 0
 */
func countsOnly(seen as int, kept as int, basesIn as int, basesOut as int) {
    return Stats{
        readsIn: $seen,
        readsOut: $kept,
        basesIn: $basesIn,
        basesOut: $basesOut,
        adapterTrimmed: 0,
        qualityTrimmed: 0,
        tooShort: 0,
        tooAmbiguous: 0,
        lowQuality: 0
    };
}

/**
 * Position of the longest proper adapter prefix that matches the read's 3'
 * end.
 *
 * @param seq {string} the sequence
 * @param probe {string} the adapter
 * @param overlap {int} shortest prefix accepted
 * @return {int} zero-based cut position, -1 when nothing matches
 */
func partialAt(seq as string, probe as string, overlap as int) {
    if ($overlap > len($probe) - 1 or $overlap > len($seq)) {
        return -1;
    }
    # A match of length k starts at len(seq) - k with the probe's first
    # `overlap` bases, so a native search for that seed visits only the
    # candidates, longest first.
    def seed as string init $probe[..$overlap];
    def from as int init len($seq) - len($probe) + 1;
    if ($from < 0) {
        $from = 0;
    }
    def at as int init strings.indexOf($seq, $seed, $from);
    while ($at >= 0) {
        if (strings.startsWith($probe, $seq[$at..len($seq)])) {
            return $at;
        }
        $at = strings.indexOf($seq, $seed, $at + 1);
    }
    return -1;
}

/**
 * Close a reader on a path that is already failing, without raising: a
 * deferred throw would supersede the pending error.
 *
 * @param r {fastq.Reader} reader to close
 * @return {int} the close result, -1 when closing itself failed
 */
func quietClose(r as fastq.Reader) {
    try {
        return fastq.close($r);
    } catch (e) {
        return -1;
    }
}

/**
 * Close a sink on a path that is already failing, without raising.
 *
 * @param k {source.Sink} sink to close
 * @return {int} the close result, -1 when closing itself failed
 */
func quietCloseSink(k as source.Sink) {
    try {
        return source.closeSink($k);
    } catch (e) {
        return -1;
    }
}
