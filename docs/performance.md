# Performance

The tree-walking interpreter pays a cost per statement. Line I/O is cheap;
loops that touch every base are what make Jennifer code slow. `fs.readLine`
and `convert.bytesFromString` run in Go, so reading lines and converting
qualities is far faster than a per-base loop over the same bases, and
`qc.analyze` with `perBase: true` is many times slower than with the default
options.

## Count in Go

`core.countIn(haystack, needle)` is `strings.count($haystack, $needle)`, with
0 for an empty needle (`strings.count` raises on one). It is one native scan
that allocates nothing, where
`(len($haystack) - len(strings.replace($haystack, $needle, ""))) // len($needle)`
builds a copy of the haystack per call. [`qc`](qc.md) buffers a batch of
records and then counts:

- GC and N content - `core.gcCount` and `core.nCount`, four and two scans per
  batch
- adapters - one scan per probe per batch
- the quality histogram - one scan per Phred score, stopping once every
  character in the batch is accounted for: about forty scans for typical
  Illumina™ data instead of the whole printable-ASCII range

The counts are exact.

## What is still per-base

| operation | why it cannot batch |
| --- | --- |
| `qc` with `perBase: true` | position *i* of every read is not a character count |
| `trim.qualityKeepLength` | a sliding window is positional |
| `fastq.qualities` / `meanQuality` / `minQuality` | each score is decoded individually |

150 steps per read is negligible for a few reads and significant across 150
million.

## Budgeting a run

A full QC pass over a 30x human WGS run of about 150 M reads takes hours.
Subsampling is fast and gives stable statistics:

```jennifer
def opts as qc.Options init qc.options();
$opts.everyNth = 20;         # spread across the whole file
$opts.maxReads = 200000;     # and stop at 200k
```

Trimming has no such shortcut, since every read has to be written. For a large
run, have [`pipeline`](pipelines.md) call `fastp` and parse its report.

## Memory is bounded by the batch

Streaming keeps the file out of memory, but the QC batch is held in memory.
A batch bounded only by its record count (`DEFAULT_BATCH`, 2000) is small for
short reads and grows with the read length: 2000 long reads hold a lot of
bases. `qc.Options.maxBatchBases` (`DEFAULT_BATCH_BASES`, 4 000 000 bases)
also closes a batch at a number of bases, which keeps memory flat for long
reads; results are the same either way. When buffering records for Go, bound
the buffer in bytes: read lengths span three orders of magnitude.

## Struct copies in hot loops

Assignment and argument passing copy. A parameter the body never writes is
borrowed where the copy cannot be observed, but not every read-only parameter
qualifies. `jennifer profile --allocs` on one `intervals.intersect` call over
2 000 queries and 2 000 targets reports three whole copies of each list: the
parameter binding, the argument to `intervals.sort`, and the sorted local,
plus one copy of the small active-target list
per query. `countOverlaps` copies the same. The copies are linear in the
input, not free. A struct built up per record costs more, because it is copied
per record.

Accumulating into the `Report` struct would deep-copy a 94-element histogram
and two maps per record, so `qc.analyze` keeps the hot counters in locals and
builds the `Report` at the end. In a per-record loop, accumulate into scalars
and locals; batch-level state can live in a struct, copied 2000x less often.

## Building lists

```jennifer
$xs[] = item;                      # amortised O(n) for n appends
$xs = lists.push($xs, item);       # O(n^2) - copies the whole list every pass
```

`binary.concat` in a loop is O(n^2) too. The deck accumulates a
`list of string` and joins once.

## Parallelism

`pipeline.runParallel` fans external processes across cores; that is where
throughput comes from, since the work runs in optimised native code.

`spawn` runs Jennifer concurrently. It copies the enclosing locals its body
names at launch, so there are no shared accumulators. It suits per-sample
work that returns a small summary; it does not make a per-base loop fast.
Name only what the task needs inside the `spawn` body: a large local the
body names is copied into every task.

## Profiler findings

`jennifer profile` reports hits and wall-clock time per source position;
`--allocs` reports every deep copy. These are the costs they show on the
deck's per-record paths.

### Binding a list element copies the struct

```jennifer
for (def i in 1..len($ivs)) {
    def current as Interval init $ivs[$i];   # deep-copies the struct, every pass
    if ($current.start < $limit) { ... }
}
```

Such a line copies once per pass. Reading fields off the indexed element means the same and allocates nothing:

```jennifer
for (def i in 1..len($ivs)) {
    if ($ivs[$i].start < $limit) { ... }
}
```

`for (def iv in $xs)` over a list of structs also copies per element. It
matters on per-record paths, not over small lists or lists of ints.

### One exception frame per record

Wrapping `convert.toInt` in a function with a `try` makes it more than twice
as costly as the bare call, so a `try` per column adds up. SAM has five
numeric columns. Wrapping the whole record parse in one `try` and
re-raising through `core.reraise` costs one frame, and the message names the
record rather than the column.

### Calls into another module

A call into another module costs more than a local one, and in a line loop more
than the read itself. The readers call `fs.readLine` and `fs.eof` on the open
handle instead of `source.nextLine` and `source.hasNext`, which makes reading
FASTQ records and skipping comment lines in the BED reader markedly faster.

### Helper calls in the innermost loop

`core.field($f, 3, "")` at two calls per record was measurably slower than an
inline `if (len($f) > 3)`. The format parsers inline their column reads, with a
comment saying why.

### Check before sorting

`intervals.sort` builds one zero-padded key per element for `lists.sortBy`. BED
and GFF files usually arrive sorted, and every set operation sorts its inputs,
so `sort` first scans for order, comparing fields with no allocation, and stops
at the first pair out of order. A sorted file skips the key building, so
read-merge-measure over it is faster and allocates less than over the same
file shuffled.

## Where to spend effort

1. Read less: subsample, or filter early in the stream.
2. Count in Go: `core.countIn`, `strings.indexOf`, `strings.split`.
3. Do not copy in the hot loop: index list elements, keep per-record
   accumulators in scalars.
4. Profile first and measure after. Three changes that look obviously good do
   not pay: a cheaper sort key buys little, building the key with
   `strings.join` is slower than concatenation, and a single-character
   pre-filter in the adapter matcher, skipping a slice-and-compare three times
   in four, is slower because its own slice costs as much as the one it
   avoids. Doing less work and running fewer
   statements are different claims, and only the second is reliably faster
   here.
5. Use the native tool when the work is per-base over a whole run;
   [`pipeline`](pipelines.md) drives it.
