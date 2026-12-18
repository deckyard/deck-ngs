<!-- SPDX-License-Identifier: LGPL-3.0-only -->
<!-- SPDX-FileCopyrightText: Copyright (C) 2026 mplx <mplx@jennifer-lang.dev> -->

# Scope

Every reader is a pull cursor over one line at a time, and nothing in the deck
loads a sequencing file into memory: a 50 GB input costs the same memory as a
50 MB one.

A tree-walking interpreter is orders of magnitude too slow to replace
SIMD-optimised C, so the deck is the glue and light-I/O layer of a pipeline:
string handling, bookkeeping and process management.

| area | what you get |
| --- | --- |
| [Format I/O](formats.md) | FASTQ, SAM, VCF, BED, GFF3/GTF: parse, filter and convert as a stream |
| [QC](qc.md) | quality, length and GC distributions, adapter counts, in one pass |
| [Preprocessing](preprocessing.md) | adapter and quality trimming, length and content filters, subsampling |
| [Interval operations](intervals.md) | overlap, intersect, merge, subtract, coverage, complement |
| [Pipeline orchestration](pipelines.md) | run the standard tools, skip finished steps, fan out over samples |

## Out of scope

Drive these through [`pipeline`](pipelines.md) and parse their text output:

- read alignment (BWA, Bowtie2, minimap2)
- de-novo assembly (SPAdes)
- variant calling (GATK™)
- BAM and CRAM. These also need BGZF (blocked gzip with random access), which
  the `compress` library does not provide; pipe `samtools view -h` output into
  the [SAM reader](formats-sam-vcf.md#sam) instead.
