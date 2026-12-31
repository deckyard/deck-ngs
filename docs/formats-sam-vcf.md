# SAM and VCF

## SAM

SAM only; read BAM or CRAM [through `samtools view -h`](recipes.md#read-bam-through-samtools).

```jennifer
def rec as sam.Record init sam.parse($line);

sam.isUnmapped($rec);
sam.isReverse($rec);
sam.isSecondary($rec);
sam.isSupplementary($rec);
sam.isDuplicate($rec);
sam.isPrimary($rec);          # mapped, not secondary, not supplementary
sam.strandOf($rec);           # "+", "-", or "." when unmapped
sam.hasFlag($rec, sam.FLAG_PROPER_PAIR);   # true when any bit of the mask is set

sam.tagValue($rec, "NM", "");  # value with its TAG:TYPE: prefix stripped
```

The flag constants, `sam.FLAG_PAIRED` (`0x1`) to `sam.FLAG_SUPPLEMENTARY`
(`0x800`), are the SAM specification's FLAG bits. A record needs at
least eleven columns; columns after the eleventh are kept verbatim in `tags`.

`sam.parseCigar` splits a CIGAR into `sam.CigarOp` values and raises `ngs.sam`
on a malformed string: an operation code outside `M I D N S H P = X` (lower
case included), an operation without a length, or a length without an
operation. The two span functions raise on the same strings:

```jennifer
sam.referenceLength("10M5D10M");   # 25 - counts M D N = X
sam.queryLength("10M2I5S");        # 17 - counts M I S = X
```

`sam.toInterval` derives the end from `referenceLength`, so a spliced or
deleted alignment gets its reference span rather than its read length
([details](coordinates.md#what-samtointerval-does-with-cigar)). A CIGAR of `*`,
or one that consumes no reference bases, gives a one-base interval at POS, as
htslib's `bam_endpos` does. `sam.format` raises `ngs.sam` when a field or tag
contains a tab or line break.

`sam.parse` raises `ngs.sam` on a FLAG outside 0-65535, a MAPQ outside 0-255,
a negative POS or PNEXT or one past `intervals.MAX_COORDINATE`, SEQ and QUAL of
different lengths (unless one is `*`), and an optional column that is not
`TAG:TYPE:VALUE`.

### The header

`sam.open` reads the `@` header block with a separate short pass over the
front of the file and keeps it on `Reader.header`; the record stream then
starts at byte zero and skips the `@` lines. `sam.referenceSizes` turns the
`@SQ` lines into the chromosome-size map
[`intervals.complement`](intervals.md#complement) takes:

```jennifer
def r as sam.Reader init sam.open("aln.sam");
def sizes as map of string to int init sam.referenceSizes($r);
```

On standard input `header` is empty: a stream cannot be re-read, and reading
the header first would consume the first alignment. `sam.headerOf(path)` reads
only the header of a file; it closes with `close`, since stopping early makes a
gzip decompressor exit on `SIGPIPE`.

## VCF

```jennifer
def v as vcf.Variant init vcf.parse($line);

$v.chrom; $v.pos; $v.id; $v.ref;
$v.alt;                        # list of string, empty when "."
$v.qual;                       # -1.0 when the column is "."
$v.filter;                     # verbatim

vcf.passed($v);                # FILTER is PASS, "." or empty
vcf.isSnv($v);                 # REF and every ALT one of A C G T N (upper case)
vcf.isIndel($v);               # an ALT of different length, symbolic and breakend ALTs excluded
vcf.info($v, "DP", "0");
vcf.hasInfo($v, "DB");         # a bare flag maps to ""
```

`vcf.parseInfo` and `vcf.formatInfo` convert the INFO column to and from a
map; a value runs from the first `=` to the end of the entry. Values are
percent-encoded on write and decoded on read as VCF 4.3 specifies (`%` `:` `;`
`=` CR LF tab; `%2C` is decoded too), so a value may contain `;`. `,` is not
encoded: a multi-valued field such as `AF=0.1,0.2` is one string. A key that
appears twice raises `ngs.vcf`, as does writing an empty key or one containing
`;`, `=` or whitespace. `vcf.parse` also raises on an empty REF or ALT allele
and on a POS that is negative or past `intervals.MAX_COORDINATE`.

Per-sample values are read by index into the reader's `samples` list:

```jennifer
def r as vcf.Reader init vcf.open("calls.vcf.gz");
for (def i in 0..len($r.samples)) {
    io.printf("%s %s\n", $r.samples[$i], vcf.genotype($v, $i));   # "./." when absent
}
vcf.sampleValue($v, 0, "DP", ".");
```

`vcf.open` captures `meta` (the `##` lines) and `samples` (from the `#CHROM`
line) with a separate pass, as `sam.open` does; on standard input both are
empty. A record with fewer than eight columns raises `ngs.vcf`.

`vcf.format` reproduces a parsed record, minimal eight-column records included,
with one exception: QUAL is re-rendered from a float, so an integer QUAL such
as `60` is written as `60.0`. An empty FILTER is written `.`, and an empty
FORMAT is written `.` when the record has sample columns, so they stay in
place. A tab or line break in any other column raises `ngs.vcf`.
