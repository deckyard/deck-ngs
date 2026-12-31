# SPDX-License-Identifier: LGPL-3.0-only
# SPDX-FileCopyrightText: Copyright (C) 2026 mplx <mplx@jennifer-lang.dev>
# pragma-jennifer-version: >=0.29.0

/**
 * Streaming GFF3 and GTF reading and writing.
 *
 * GFF3 and GTF share nine tab-delimited columns and differ in the ninth:
 * GFF3 writes `key=value;key=value` with percent-escaping, GTF writes
 * `key "value"; key "value";`. `parse` detects the style per record.
 *
 * **Coordinates.** `Feature` keeps the file's 1-based inclusive coordinates.
 * `toInterval` converts to the 0-based half-open convention of `intervals`;
 * use it rather than subtracting one by hand.
 *
 * @module gff
 * @since 0.1.0
 */
use strings;
use convert;
use fs;
use maps;
use encoding;
use regex;
import "./core.j" as core;
import "./source.j" as source;
import "./intervals.j" as intervals;

/** Placeholder for an absent column. */
export def const MISSING as string init ".";

# An attribute key character that would break the ninth column on write.
def const BAD_KEY as string init "[;=\"\\s]";

# A `;` after an odd number of quotes, i.e. inside a quoted GTF value.
def const SEMICOLON_IN_QUOTES as string init "^(?:[^\"]*\"[^\"]*\")*[^\"]*\"[^\"]*;";

/** Attribute style: `key=value;` pairs, percent-escaped. */
export def const STYLE_GFF3 as string init "gff3";

/** Attribute style: `key "value";` pairs. */
export def const STYLE_GTF as string init "gtf";

/**
 * One GFF3 or GTF feature.
 *
 * @field seqid {string} reference sequence name
 * @field origin {string} `source` column: what produced the feature
 * @field kind {string} `type` column: gene, exon, CDS, ...
 * @field start {int} 1-based inclusive start
 * @field end {int} 1-based inclusive end
 * @field score {float} feature score, 0.0 when absent
 * @field strand {string} "+", "-" or "."
 * @field phase {int} CDS phase 0-2, -1 when absent
 * @field attributes {map of string to string} parsed ninth column, in file order
 */
export def struct Feature {
    seqid as string,
    origin as string,
    kind as string,
    start as int,
    end as int,
    score as float,
    strand as string,
    phase as int,
    attributes as map of string to string
};

/**
 * A streaming GFF/GTF cursor.
 *
 * @field src {source.Source} underlying line source
 */
export def struct Reader {
    src as source.Source
};

/**
 * The result of advancing a GFF cursor.
 *
 *   `Record`  the next feature, a `Feature`, in `value`
 *   `Done`    the end of the stream
 */
export def enum Next {
    Record{value as Feature},
    Done
};

/**
 * Open a GFF3 or GTF file for streaming, decompressing gzip transparently.
 *
 * @param path {string} `.gff`, `.gff3`, `.gtf` or gzipped equivalent
 * @return {Reader} an open cursor
 * @throws {Error} kind "ngs.source" when the file is missing
 */
export func open(path as string) as Reader {
    return Reader{src: source.open($path)};
}

/**
 * Open standard input as a GFF/GTF stream. See `source.openStdin` for when
 * that fails.
 *
 * @return {Reader} an open cursor over stdin
 */
export func openStdin() as Reader {
    return Reader{src: source.openStdin()};
}

/**
 * Advance the cursor to the next feature.
 *
 * Skips blank lines and `#` lines, and stops at a `##FASTA` section.
 *
 * @param r {Reader} an open cursor
 * @return {Next} `Record` with the feature, or `Done` at end of stream or
 *   `##FASTA`
 * @throws {Error} as `parse`
 */
export func next(r as Reader) as Next {
    # `fs` directly rather than `source.hasNext`/`nextLine`: in this loop a
    # call into another module costs more than the read itself.
    while (not fs.eof($r.src.file)) {
        def line as string init fs.readLine($r.src.file);
        if (strings.startsWith($line, "##FASTA")) {
            return Next.Done;
        }
        if (not core.isSkippable($line, "#")) {
            return Next.Record{value: parse($line)};
        }
    }
    return Next.Done;
}

/**
 * Close the cursor and release its decompressor. See `source.close`.
 *
 * @param r {Reader} cursor to close
 * @return {int} the decompressor's exit code, 0 when uncompressed
 */
export func close(r as Reader) as int {
    return source.close($r.src);
}

/**
 * Close a fully-consumed cursor, raising if its decompressor failed.
 *
 * @param r {Reader} cursor to close, already read to exhaustion
 * @throws {Error} kind "ngs.source" on a truncated or corrupt gzip stream
 */
export func closeStrict(r as Reader) as null {
    source.closeStrict($r.src);
}

/**
 * Parse one GFF3 or GTF record.
 *
 * @param line {string} one nine-column record, newline already stripped
 * @return {Feature} the parsed feature, coordinates left 1-based
 * @throws {Error} kind "ngs.gff" unless the line has nine columns,
 *   `1 <= start <= end`, a numeric score or ".", a strand of "+", "-", "." or
 *   "?" and a phase of 0, 1, 2 or "."; as `parseAttributes`
 */
export func parse(line as string) as Feature {
    try {
        return parseRow($line);
    } catch (e) {
        return core.reraise("gff", $line, $e);
    }
}

/**
 * Parse a GFF/GTF record; the caller wraps it for error reporting.
 *
 * @param line {string} one nine-column record, newline already stripped
 * @return {Feature} the parsed feature, coordinates left 1-based
 * @throws {Error} kind "ngs.gff" as `parse`, but conversion errors unwrapped
 */
func parseRow(line as string) {
    def f as list of string init core.splitTab($line);
    if (len($f) != 9) {
        def got as string init convert.toString(len($f));
        core.fail("gff", "GFF/GTF record needs 9 columns, got " + $got + ": " + $line);
    }
    def score as float init 0.0;
    if ($f[5] != MISSING and len($f[5]) > 0) {
        $score = convert.toFloat($f[5]);
    }
    def phase as int init -1;
    if ($f[7] != MISSING) {
        $phase = convert.toInt($f[7]);
        if ($phase < 0 or $phase > 2) {
            core.fail("gff", "phase must be 0, 1, 2 or \".\", got " + $f[7] + ": " + $line);
        }
    }
    def start as int init convert.toInt($f[3]);
    def end as int init convert.toInt($f[4]);
    if ($start < 1 or $end < $start) {
        core.fail("gff", "coordinates must satisfy 1 <= start <= end: " + $line);
    }
    def strand as string init $f[6];
    if ($strand != "+" and $strand != "-" and $strand != MISSING and $strand != "?") {
        core.fail(
            "gff",
            "strand must be \"+\", \"-\", \".\" or \"?\", got \"" + $strand + "\": " + $line);
    }
    return Feature{
        seqid: $f[0],
        origin: $f[1],
        kind: $f[2],
        start: $start,
        end: $end,
        score: $score,
        strand: $strand,
        phase: $phase,
        attributes: parseAttributes($f[8])
    };
}

/**
 * Parse a ninth-column attribute string in either GFF3 or GTF style.
 *
 * The style comes from `styleOf`. GFF3 values are percent-decoded; a GFF3
 * entry without `=` maps to "". An empty or "." column yields no attributes.
 *
 * Multi-valued attributes are one string joined with `,`, the GFF3 convention:
 * `Parent=t1,t2` stays "t1,t2", and a key that appears more than once (GTF's
 * repeated `tag "basic"; tag "CCDS";`, a GFF3 `Dbxref` written twice) has its
 * values joined with `,` in file order. A decoded `%2C` is indistinguishable
 * from that separator. GTF entries are split on `;` outside double quotes.
 *
 * @param text {string} raw ninth column
 * @return {map of string to string} attribute keys to values, in file order
 * @throws {Error} kind "ngs.gff" on an empty key, a GFF3 value with a `%` not
 *   followed by two hex digits or decoding to invalid UTF-8, or an unbalanced
 *   quote in GTF
 */
export func parseAttributes(text as string) as map of string to string {
    def out as map of string to string init {};
    if (len(strings.trim($text)) == 0 or strings.trim($text) == MISSING) {
        return $out;
    }
    if (styleOf($text) == STYLE_GTF) {
        return parseGtfAttributes($text);
    }
    def againKeys as list of string init [];
    def againValues as list of string init [];
    for (def pair in strings.split($text, ";")) {
        def trimmed as string init strings.trim($pair);
        if (len($trimmed) == 0) {
            continue;
        }
        def cut as int init strings.indexOf($trimmed, "=");
        if ($cut < 0) {
            if (not maps.has($out, $trimmed)) {
                $out[$trimmed] = "";
            }
            continue;
        }
        if ($cut == 0) {
            core.fail("gff", "attribute without a key: " + $trimmed);
        }
        def key as string init $trimmed[..$cut];
        def value as string init percentDecode($key, $trimmed[$cut + 1..]);
        # Written in place, not through a helper: passing the map would copy it.
        if (maps.has($out, $key)) {
            $againKeys[] = $key;
            $againValues[] = $value;
        } else {
            $out[$key] = $value;
        }
    }
    if (len($againKeys) == 0) {
        return $out;
    }
    return joinRepeated($out, $againKeys, $againValues);
}

/**
 * Append the values of repeated keys, joined with `,` in file order. Each
 * key's values are joined once, so the cost is linear in the entries.
 *
 * @param first {map of string to string} every key's first value
 * @param keys {list of string} the keys of the later entries, in file order
 * @param values {list of string} their values, index-aligned with `keys`
 * @return {map of string to string} `first` with the later values appended
 */
func joinRepeated(
    first as map of string to string,
    keys as list of string,
    values as list of string) {
    # A chain of indices per key: `after[i]` is the next entry with the key of
    # entry i, -1 at the end.
    def out as map of string to string init $first;
    def head as map of string to int init {};
    def tail as map of string to int init {};
    def after as list of int init [];
    for (def i in 0..len($keys)) {
        $after[] = -1;
        if (maps.has($head, $keys[$i])) {
            $after[$tail[$keys[$i]]] = $i;
        } else {
            $head[$keys[$i]] = $i;
        }
        $tail[$keys[$i]] = $i;
    }
    for (def key in $head) {
        def parts as list of string init [$out[$key]];
        def i as int init $head[$key];
        while ($i >= 0) {
            $parts[] = $values[$i];
            $i = $after[$i];
        }
        $out[$key] = strings.join($parts, ",");
    }
    return $out;
}

/**
 * Which attribute style a ninth column uses, judged from its first entry: an
 * `=` before any quote is GFF3; a quote, or `key value` with no `=` (GENCODE's
 * `level 2`), is GTF; anything else is GFF3.
 *
 * @param text {string} raw ninth column
 * @return {string} `STYLE_GFF3` or `STYLE_GTF`
 */
export func styleOf(text as string) as string {
    def first as string init strings.trim(strings.split($text, ";")[0]);
    if (len($first) == 0) {
        return STYLE_GFF3;
    }
    def eq as int init strings.indexOf($first, "=");
    def quote as int init strings.indexOf($first, "\"");
    if ($eq >= 0 and ($quote < 0 or $eq < $quote)) {
        return STYLE_GFF3;
    }
    if ($quote >= 0) {
        return STYLE_GTF;
    }
    # No `=` and no quote: a `key value` pair is GTF with an unquoted value,
    # which GENCODE uses for numeric attributes such as `level 2`.
    if ($eq < 0 and strings.indexOf($first, " ") > 0) {
        return STYLE_GTF;
    }
    return STYLE_GFF3;
}

/**
 * Read an attribute, or a fallback when it is absent.
 *
 * @param f {Feature} the feature
 * @param key {string} attribute name
 * @param fallback {string} value for a missing key
 * @return {string} the attribute value, or `fallback`
 */
export func attribute(f as Feature, key as string, fallback as string) as string {
    if (not maps.has($f.attributes, $key)) {
        return $fallback;
    }
    return $f.attributes[$key];
}

/**
 * The feature's identifier: GFF3 `ID`, else GTF `transcript_id`, else `gene_id`.
 *
 * @param f {Feature} the feature
 * @return {string} the identifier, "" when none is present
 */
export func identifier(f as Feature) as string {
    def gff as string init attribute($f, "ID", "");
    if (len($gff) > 0) {
        return $gff;
    }
    def tx as string init attribute($f, "transcript_id", "");
    if (len($tx) > 0) {
        return $tx;
    }
    return attribute($f, "gene_id", "");
}

/**
 * The feature's display name: GFF3 `Name`, else `gene_name`, else `identifier`.
 *
 * @param f {Feature} the feature
 * @return {string} the name, "" when none is present
 */
export func name(f as Feature) as string {
    def n as string init attribute($f, "Name", "");
    if (len($n) > 0) {
        return $n;
    }
    def gene as string init attribute($f, "gene_name", "");
    if (len($gene) > 0) {
        return $gene;
    }
    return identifier($f);
}

/**
 * Convert a feature to a 0-based half-open interval: `start - 1`, `end`
 * unchanged. The GFF3 strand `?` (relevant but unknown) becomes ".", the only
 * unknown strand an interval holds.
 *
 * @param f {Feature} the feature
 * @return {intervals.Interval} the interval, named by `name`, with score and strand
 * @throws {Error} kind "ngs.intervals" when the coordinates are inverted,
 *   start is below 1, or the strand is not +, -, . or ?
 */
export func toInterval(f as Feature) as intervals.Interval {
    def strand as string init $f.strand;
    if ($strand == "?") {
        $strand = MISSING;
    }
    return intervals.named($f.seqid, $f.start - 1, $f.end, name($f), $f.score, $strand);
}

/**
 * Build a feature from a 0-based half-open interval: `start + 1`, `end`
 * unchanged.
 *
 * @param iv {Interval} the interval
 * @param origin {string} `source` column
 * @param kind {string} `type` column
 * @return {Feature} the feature, phase -1, `ID` set from the interval's name
 *   when it has one
 */
export func fromInterval(iv as intervals.Interval, origin as string, kind as string) as Feature {
    def attrs as map of string to string init {};
    if (len($iv.name) > 0) {
        $attrs["ID"] = $iv.name;
    }
    return Feature{
        seqid: $iv.chrom,
        origin: $origin,
        kind: $kind,
        start: $iv.start + 1,
        end: $iv.end,
        score: $iv.score,
        strand: $iv.strand,
        phase: -1,
        attributes: $attrs
    };
}

/**
 * Render a feature as a nine-column record. A score of 0.0 and a phase of -1
 * are written ".".
 *
 * @param f {Feature} the feature
 * @param style {string} `STYLE_GFF3` or `STYLE_GTF`
 * @return {string} one tab-delimited record, no trailing newline
 * @throws {Error} kind "ngs.gff" on any other style, when one of the first
 *   eight columns contains a tab, CR or LF, or as `formatAttributes`
 */
export func format(f as Feature, style as string) as string {
    def phase as string init MISSING;
    if ($f.phase >= 0) {
        $phase = convert.toString($f.phase);
    }
    def score as string init MISSING;
    if ($f.score != 0.0) {
        $score = convert.toString($f.score);
    }
    def columns as list of string init [
        $f.seqid,
        $f.origin,
        $f.kind,
        core.padNum($f.start, 1),
        core.padNum($f.end, 1),
        $score,
        $f.strand,
        $phase,
        formatAttributes($f.attributes, $style)
    ];
    def line as string init strings.join($columns, core.TAB);
    if (strings.count($line, core.TAB) != 8 or strings.indexOf($line, "\n") >= 0 or
        strings.indexOf($line, "\r") >= 0) {
        core.fail("gff", "a column contains a tab or line break in feature: " + identifier($f));
    }
    return $line;
}

/**
 * Render an attribute map in GFF3 style (percent-escaped, see
 * `percentEncode`) or GTF style (quoted, not escaped).
 *
 * A value holding several `,`-joined values is written as it is: GFF3 reads it
 * back as a multi-value, GTF as one quoted string (a key repeated on read is
 * not split back into repeated keys).
 *
 * @param attrs {map of string to string} attributes in output order
 * @param style {string} `STYLE_GFF3` or `STYLE_GTF`
 * @return {string} the ninth column, "." when there are no attributes
 * @throws {Error} kind "ngs.gff" on any other style, an empty key or one
 *   containing `;`, `=`, `"` or whitespace, and for GTF on a value containing `"`, tab, CR or LF,
 *   which GTF cannot escape
 */
export func formatAttributes(attrs as map of string to string, style as string) as string {
    if ($style != STYLE_GFF3 and $style != STYLE_GTF) {
        core.fail("gff", "attribute style must be \"gff3\" or \"gtf\", got \"" + $style + "\"");
    }
    def parts as list of string init [];
    for (def key in $attrs) {
        if (len($key) == 0 or regex.matches(BAD_KEY, $key)) {
            core.fail("gff", "attribute key empty or with ';', '=', '\"' or whitespace: " + $key);
        }
        if ($style == STYLE_GTF) {
            if (regex.matches("[\"\\t\\r\\n]", $attrs[$key])) {
                core.fail("gff", "GTF value of " + $key + " contains a quote, tab or line break");
            }
            $parts[] = $key + " \"" + $attrs[$key] + "\"";
        } else {
            $parts[] = $key + "=" + percentEncode($attrs[$key]);
        }
    }
    if (len($parts) == 0) {
        # GFF3 replaces an undefined field with ".", and an empty ninth column
        # is not valid in either dialect.
        return MISSING;
    }
    if ($style == STYLE_GTF) {
        return strings.join($parts, "; ") + ";";
    }
    return strings.join($parts, ";");
}

/**
 * Read a whole annotation file into memory, up to any `##FASTA` section.
 *
 * Closes with `close`, not `closeStrict`, so a truncated gzip input is not
 * reported.
 *
 * @param path {string} GFF3/GTF file, optionally gzipped
 * @return {list of Feature} every feature, in file order
 * @throws {Error} kind "ngs.source" when the file is missing; as `parse` on a
 *   malformed record
 */
export func readAll(path as string) as list of Feature {
    def r as Reader init open($path);
    errdefer quietClose($r);
    def out as list of Feature init [];
    # Reads lines directly rather than driving the `Next` cursor, which would
    # copy every feature into an enum payload and back out of it again.
    while (not fs.eof($r.src.file)) {
        def line as string init fs.readLine($r.src.file);
        if (strings.startsWith($line, "##FASTA")) {
            break;
        }
        if (not core.isSkippable($line, "#")) {
            $out[] = parse($line);
        }
    }
    close($r);
    return $out;
}

/**
 * Read an annotation file as 0-based half-open intervals, via `readAll` and
 * `toInterval`.
 *
 * @param path {string} GFF3/GTF file, optionally gzipped
 * @param kind {string} feature type to keep, "" for all
 * @return {list of intervals.Interval} converted features, in file order
 * @throws {Error} as `readAll` and `toInterval`
 */
export func readIntervals(path as string, kind as string) as list of intervals.Interval {
    def out as list of intervals.Interval init [];
    for (def f in readAll($path)) {
        if (len($kind) == 0 or $f.kind == $kind) {
            $out[] = toInterval($f);
        }
    }
    return $out;
}

/**
 * Parse GTF-style `key "value";` attributes.
 *
 * @param text {string} raw ninth column
 * @return {map of string to string} keys to unquoted values, in file order
 * @throws {Error} kind "ngs.gff" on an unbalanced quote
 */
func parseGtfAttributes(text as string) {
    def out as map of string to string init {};
    # A `;` inside a quoted value does not end the entry: pieces are glued back
    # together until their quotes balance. One regex scan of the column decides
    # whether that is needed, so the usual record skips the per-piece counting.
    def glue as bool init regex.matches(SEMICOLON_IN_QUOTES, $text);
    # Only the new piece is counted and the pieces are joined once, so a value
    # with many `;` stays linear.
    def pending as list of string init [];
    def againKeys as list of string init [];
    def againValues as list of string init [];
    for (def piece in strings.split($text, ";")) {
        def pair as string init $piece;
        if ($glue) {
            def flips as bool init strings.count($piece, "\"") % 2 == 1;
            if (len($pending) > 0) {
                $pending[] = $piece;
                if (not $flips) {
                    continue;
                }
                $pair = strings.join($pending, ";");
                $pending = [];
            } elseif ($flips) {
                $pending[] = $piece;
                continue;
            }
        }
        def trimmed as string init strings.trim($pair);
        if (len($trimmed) == 0) {
            continue;
        }
        def cut as int init strings.indexOf($trimmed, " ");
        if ($cut < 0) {
            if (not maps.has($out, $trimmed)) {
                $out[$trimmed] = "";
            }
            continue;
        }
        def key as string init $trimmed[..$cut];
        def value as string init unquote(strings.trim($trimmed[$cut + 1..]));
        if (maps.has($out, $key)) {
            $againKeys[] = $key;
            $againValues[] = $value;
        } else {
            $out[$key] = $value;
        }
    }
    if (len($pending) > 0) {
        core.fail("gff", "unbalanced quote in GTF attributes: " + $text);
    }
    if (len($againKeys) == 0) {
        return $out;
    }
    return joinRepeated($out, $againKeys, $againValues);
}

/**
 * Strip surrounding double quotes from a GTF attribute value.
 *
 * @param s {string} raw value
 * @return {string} the value without its quotes
 */
func unquote(s as string) {
    if (len($s) >= 2 and strings.startsWith($s, "\"") and strings.endsWith($s, "\"")) {
        return $s[1..len($s) - 1];
    }
    return $s;
}

/**
 * Percent-decode a GFF3 attribute value.
 *
 * @param key {string} the attribute, for the message
 * @param s {string} raw value
 * @return {string} the decoded value
 * @throws {Error} kind "ngs.gff" on a `%` not followed by two hex digits, or
 *   bytes that are not UTF-8
 */
func percentDecode(key as string, s as string) {
    if (strings.indexOf($s, "%") < 0) {
        return $s;
    }
    try {
        return encoding.decode("utf-8", encoding.fromText("uri-percent", $s));
    } catch (e) {
        return core.reraise("gff", $key + "=" + $s, $e);
    }
}

/**
 * Percent-encode the characters GFF3 reserves in an attribute value.
 *
 * Escapes `%` first so it is not double-escaped: tab, newline, carriage
 * return and `%` (the GFF3 spec's global rule), plus `;`, `=` and `&`
 * (reserved in column 9). `,` is not escaped: it separates the values of a
 * multi-valued attribute held as one string (`Parent=t1,t2`). The spec says
 * "no other characters may be encoded", so spaces stay unescaped.
 *
 * @param s {string} value to escape
 * @return {string} the escaped value
 */
func percentEncode(s as string) {
    def out as string init strings.replace($s, "%", "%25");
    $out = strings.replace($out, ";", "%3B");
    $out = strings.replace($out, "=", "%3D");
    $out = strings.replace($out, "&", "%26");
    $out = strings.replace($out, core.TAB, "%09");
    $out = strings.replace($out, "\r", "%0D");
    return strings.replace($out, "\n", "%0A");
}

/**
 * Close a cursor on a path that is already failing, without raising.
 *
 * @param r {Reader} cursor to close
 * @return {int} the close result, -1 when closing itself failed
 */
func quietClose(r as Reader) {
    try {
        return close($r);
    } catch (e) {
        return -1;
    }
}
