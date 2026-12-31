# Reading and writing formats

Every reader is opened the same way, streams, decompresses gzip transparently
and can read standard input.

| module | format | record type | coordinates as stored |
| --- | --- | --- | --- |
| `fastq` | FASTQ | `fastq.Read` | n/a |
| `bed` | BED | `intervals.Interval` | 0-based, half-open |
| `gff` | GFF3 and GTF | `gff.Feature` | 1-based, inclusive |
| `sam` | SAM | `sam.Record` | 1-based (`pos`) |
| `vcf` | VCF | `vcf.Variant` | 1-based (`pos`) |

Records keep their file's coordinates; [Coordinate systems](coordinates.md)
covers converting them.

## Two cursor shapes

FASTQ has no comment lines and every record is four lines, so its reader uses
`hasNext` / `next`:

```jennifer
def r as fastq.Reader init fastq.open("reads.fastq.gz");
while (fastq.hasNext($r)) {
    def rec as fastq.Read init fastq.next($r);
    io.printf("%s %d\n", $rec.id, fastq.length($rec));
}
fastq.closeStrict($r);
```

The tab-delimited formats can carry comments, headers and directives between
records: a `track` line in BED, a `###` directive or a trailing `##FASTA`
section in GFF3. Skipping them can consume the last line of the file, and a
reader cannot un-read a line ([why](streaming.md#value-semantics-and-handles)),
so a `hasNext` peek cannot answer correctly. These readers return a `Next` enum
instead:

```jennifer
def r as bed.Reader init bed.open("peaks.bed");
def going as bool init true;
while ($going) {
    def step as bed.Next init bed.next($r);
    match ($step) {
        when Feature(f) { io.printf("%s\n", intervals.toBed3($f.value)); }
        when Done { $going = false; }
    }
}
bed.closeStrict($r);
```

The `match` subject must be a variable of the enum type; `match (bed.next($r))`
is rejected. The record variant is `bed.Next.Feature`, `gff.Next.Record`,
`sam.Next.Alignment` or `vcf.Next.Record`; the record is in its `value` field.

## FASTQ

`fastq.Read` holds `id`, `desc`, `seq` and `qual`. The header is split at the
first space or tab: `@r1 length=150` gives `id` `r1` and `desc` `length=150`.
`format` writes one space there.

```jennifer
def rec as fastq.Read init fastq.parse("@r1 note", "ACGTN", "+", "IIII#");

fastq.length($rec);                       # 5
fastq.gcPercent($rec);                    # 40.0
fastq.ambiguousCount($rec);               # 1
fastq.meanQuality($rec, fastq.PHRED33);   # arithmetic mean Phred, as FastQC and fastp
fastq.minQuality($rec, fastq.PHRED33);    # -1 for an empty read
fastq.qualities($rec, fastq.PHRED33);     # list of int, one per base

fastq.subseq($rec, 1, 4);                 # 0-based, half-open; slices seq and qual
fastq.reverseComplement($rec);            # reverses qual to match
fastq.format($rec);                       # four lines, newline-terminated
fastq.toFasta($rec);                      # two-line FASTA
```

`fastq.PHRED33` (33) is the Sanger / Illumina™ 1.8+ offset; `fastq.PHRED64` (64)
is legacy Illumina 1.3-1.7. `qualities`, `meanQuality` and `minQuality` decode
one base per interpreter step; for whole-file statistics use [`qc`](qc.md).
They raise `ngs.fastq` on any other offset and on a quality byte below it.

`parse` and `next` raise `ngs.fastq` on a header not starting with `@`, a
separator not starting with `+`, a quality byte outside `!`..`~` (ASCII
33..126), a sequence and quality of different byte lengths, an empty read id,
whitespace in the sequence, or a truncated
record; `next` past the end raises `ngs.fastq` too. Blank lines are skipped:
`hasNext` reads ahead to the next non-blank line and keeps it for `next`, so a
file ending in empty lines ends cleanly.

`format` always writes the separator as a bare `+`. It raises `ngs.fastq` on a
record that would not read back as itself: an empty `id`, whitespace in `id` or
`seq`, a line break in `desc` (a tab is kept, as `samtools fastq -T` writes
tags there), a bad quality byte or a length mismatch.

[Recipes](recipes.md#convert-fastq-to-fasta) has a streaming FASTQ-to-FASTA
conversion.

## BED

BED records are `intervals.Interval` values, so they go straight into the
[interval engine](intervals.md). The first six columns are read; thickStart,
blocks and later columns are ignored. A missing name reads as `""` and a missing
strand as `"."`; `bed.format` writes both back as `.`, and a whole-number score
without a decimal part.

```jennifer
def iv as intervals.Interval init bed.parse("chr1\t100\t200\tpeak1\t55\t-");
bed.format($iv);                # chr1  100  200  peak1  55  -
```

Annotation is usually small next to sequencing data, so the whole-file calls
are the common path:

```jennifer
def peaks as list of intervals.Interval init bed.readAll("peaks.bed");
bed.writeAll("out.bed.gz", $peaks);    # gzipped because of the name
```

Readers skip blank lines, `#` comments and `track` / `browser` lines (the word
followed by a space or alone, so a chromosome `tracker1` is read). A record
with fewer than three columns, or a non-numeric coordinate, raises `ngs.bed`;
negative or inverted coordinates, or a strand other than `+`, `-` or `.`, raise
`ngs.intervals`. `bed.write` appends one interval to an open sink. `bed.format`
raises `ngs.bed` when a chromosome, name or strand contains a tab or line
break, and keeps a score of 10^15 or more in float notation.

## GFF3 and GTF

One module reads both. They share nine tab-delimited columns and differ in the
ninth: GFF3 writes `key=value;key=value` with percent-escaping, GTF writes
`key "value"; key "value";`. `gff.parse` detects the style per record from the
first pair. A GTF value written unquoted, as GENCODE does for `level 2`, is
still read as GTF.

```jennifer
def f as gff.Feature init gff.parse($line);

$f.seqid; $f.origin; $f.kind;      # the seqid, source and type columns
$f.start; $f.end;                  # 1-based, inclusive, as written
$f.strand; $f.phase;               # phase is -1 when absent
$f.score;                          # 0.0 when absent

gff.attribute($f, "gene_id", "");
gff.identifier($f);                # ID, else transcript_id, else gene_id
gff.name($f);                      # Name, else gene_name, else identifier
```

GFF3 values are percent-decoded on read; a `%` without two hex digits after it,
or bytes that are not UTF-8, raise `ngs.gff`. On write, only the characters GFF3
reserves are escaped: tab, newline, carriage return and `%`, plus `;`, `=` and
`&` in column 9. `,` is not escaped: it separates the values of a multi-valued
attribute, so `Parent=t1,t2` round-trips as two parents. Spaces stay as they
are. An empty attribute map, or a ninth column of `.`, is written as `.`. A
score of `0.0` is written as `.`.

A multi-valued attribute is one string joined with `,`. A key that appears
more than once - GTF's `tag "basic"; tag "CCDS";`, a GFF3 `Dbxref` written
twice - reads as its values joined with `,` in file order (`"basic,CCDS"`); a
GTF write emits that as one quoted value, not as repeated keys. A decoded
`%2C` cannot be told from the separator. GTF attributes are split on `;`
outside double quotes, so `note "a; b"` stays one value.

`gff.format` raises `ngs.gff` on a style other than the two constants, a tab or line break in columns 1-8, an
attribute key that is empty or contains `;`, `=`, `"` or whitespace, and a GTF
value containing `"`, a tab or a line break, which GTF has no escape for.
`gff.toInterval` maps the GFF3 strand `?` (relevant but unknown) to `.`.

```jennifer
def exons as list of intervals.Interval init gff.readIntervals("genes.gff3", "exon");
def all as list of intervals.Interval init gff.readIntervals("genes.gff3", "");
```

Readers stop at a `##FASTA` section. `gff.parse` raises `ngs.gff` unless a
record has nine columns, `1 <= start <= end`, a strand of `+`, `-`, `.` or `?`,
a phase of `0`, `1`, `2` or `.`, and a key for every attribute. `gff.readAll` closes its reader with `close`, not
`closeStrict`, so a truncated `.gz` annotation is not reported.

SAM and VCF are on [SAM and VCF](formats-sam-vcf.md).
