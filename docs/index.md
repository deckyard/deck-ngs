# @deckyard/ngs

Streaming file formats, read QC, trimming, interval arithmetic and pipeline
orchestration for next-generation sequencing data, written in
[Jennifer](https://jennifer-lang.dev/).

This deck is part of [Deckyard](https://github.com/deckyard), community decks for [Jennifer](https://jennifer-lang.dev/).

## The modules

Each module is imported on its own; importing `fastq.j` does not load the
pipeline layer.

| module | what it does |
| --- | --- |
| [`source`](streaming.md) | streaming line sources and sinks, gzip in both directions |
| [`fastq`](formats.md#fastq) | FASTQ records, reader, writer, per-record accessors |
| [`bed`](formats.md#bed) | BED features as `intervals.Interval` |
| [`gff`](formats.md#gff3-and-gtf) | GFF3 and GTF features, 1-based to 0-based conversion |
| [`sam`](formats-sam-vcf.md#sam) | SAM alignments, FLAG and CIGAR handling |
| [`vcf`](formats-sam-vcf.md#vcf) | VCF variants, INFO and per-sample FORMAT access |
| [`intervals`](intervals.md) | overlap, merge, intersect, subtract, coverage, complement, slop |
| [`qc`](qc.md) | one-pass FastQC-style statistics |
| [`trim`](preprocessing.md) | fastp-style trimming, filtering and subsampling |
| [`pipeline`](pipelines.md) | run, skip, check and fan out external tools |
| `core` | errors, field parsing, Go-speed counting, shell quoting |
| `ngs` | the entry module: name, host capability check |

Every export is in the [cheatsheet](cheatsheet.md).

What the readers do and what they leave to other tools is on [Scope](scope.md).

## Example

```jennifer
use io;
import "@deckyard/ngs/fastq.j" as fastq;
import "@deckyard/ngs/qc.j" as qc;

def report as qc.Report init qc.analyze("sample.fastq.gz", qc.options());
io.printf("%s", qc.summary($report));

def r as fastq.Reader init fastq.open("sample.fastq.gz");
while (fastq.hasNext($r)) {
    def rec as fastq.Read init fastq.next($r);
    io.printf("%s\t%d\t%f|prec=1\n", $rec.id, fastq.length($rec), fastq.gcPercent($rec));
}
fastq.closeStrict($r);
```

Read [Coordinate systems](coordinates.md) before writing interval code, and
[Installing and importing](getting-started.md) for what the host needs.

## Licence

LGPL-3.0-only.

## Trademarks

Illumina™, TruSeq™, Nextera™, NovaSeq™ and NextSeq™ are trademarks of
Illumina, Inc. NEBNext™ is a trademark of New England Biolabs, Inc. GATK™ is
a trademark of The Broad Institute, Inc. Other product and company names may
be trademarks of their respective owners. They are used only to identify the
products this deck works with. This deck is an independent project, not
affiliated with, sponsored or endorsed by Illumina, Inc., New England
Biolabs, Inc. or The Broad Institute, Inc.
