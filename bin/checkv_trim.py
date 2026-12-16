#!/usr/bin/env python3
"""Cut each provirus down to the part CheckV calls viral, and record what moved.

geNomad over-reads an element's end: scored against a measured att core, the mean absolute
edge error is 7,593 bp, and applying CheckV's host/viral regions brings it to 2,272 bp.
Clustering inherits that error, because two genomes calling one element with different
boundaries do not reach the alignment fraction a species needs, so they become two entries.
Trimming therefore happens before clustering, not after.

CheckV reports its regions relative to the sequence it was handed, so the trimmed interval
has to be put back on the contig using the offset in the geNomad header:

    A01F4_bin1~k141_123|provirus_1_29841

A sequence CheckV leaves alone keeps its coordinates. One it splits into host and viral
regions is cut to the viral span, outermost viral region to outermost viral region, since an
element is one interval and a middle host call usually means an annotation gap rather than
two elements.

The output header carries the NEW coordinates, so anything downstream that parses it gets the
trimmed interval and not the one geNomad called.
"""
import argparse
import csv
import re


def read_fasta(path):
    name, buf = None, []
    for line in open(path):
        if line.startswith(">"):
            if name:
                yield name, "".join(buf)
            name, buf = line[1:].strip(), []
        else:
            buf.append(line.strip())
    if name:
        yield name, "".join(buf)


def viral_span(row):
    """Outermost viral region of one CheckV contamination row, or None."""
    types = (row.get("region_types") or "").split(",")
    coords = (row.get("region_coords_bp") or "").split(",")
    if len(types) != len(coords) or not types[0]:
        return None
    spans = []
    for t, c in zip(types, coords):
        if t.strip() != "viral":
            continue
        m = re.match(r"(\d+)-(\d+)", c.strip())
        if m:
            spans.append((int(m.group(1)), int(m.group(2))))
    if not spans:
        return None
    return min(s for s, _ in spans), max(e for _, e in spans)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--contamination", required=True)
    ap.add_argument("--out-fasta", required=True)
    ap.add_argument("--out-table", required=True)
    a = ap.parse_args()

    trim = {}
    for r in csv.DictReader(open(a.contamination), delimiter="\t"):
        span = viral_span(r)
        if span:
            trim[r["contig_id"]] = span

    out_f = open(a.out_fasta, "w")
    w = csv.writer(open(a.out_table, "w", newline=""), delimiter="\t", lineterminator="\n")
    w.writerow(["seq_name", "contig", "old_start", "old_end", "old_len",
                "new_start", "new_end", "new_len", "trimmed_bp", "verdict"])

    n_trim = n_keep = n_miss = 0
    for name, seq in read_fasta(a.fasta):
        key = name.split()[0]
        m = re.match(r"(.+)\|provirus_(\d+)_(\d+)$", key)
        contig, off, old_end = (m.group(1), int(m.group(2)), int(m.group(3))) if m \
            else (key, 1, len(seq))
        old_len = len(seq)
        if key in trim:
            s, e = trim[key]
            s = max(1, min(s, old_len))
            e = max(s, min(e, old_len))
            sub = seq[s - 1:e]
            new_start, new_end = off + s - 1, off + e - 1
            verdict = "trimmed" if (s > 1 or e < old_len) else "unchanged"
            n_trim += 1 if verdict == "trimmed" else 0
        else:
            sub, new_start, new_end = seq, off, old_end
            verdict = "no host region"
            n_miss += 1
        if verdict != "trimmed":
            n_keep += 1
        out_f.write(">%s|provirus_%d_%d\n%s\n" % (contig, new_start, new_end, sub))
        w.writerow([key, contig, off, old_end, old_len, new_start, new_end,
                    len(sub), old_len - len(sub), verdict])
    out_f.close()
    print("trimmed %d, unchanged %d, no host region %d" % (n_trim, n_keep, n_miss))


if __name__ == "__main__":
    main()
