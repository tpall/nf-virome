#!/usr/bin/env python3
"""Read the excision quantities off one library's mapping to the junction constructs.

    j_left, j_right   reads spanning the two att junctions on `integrated`: chromosomes with it
    e_site            reads spanning the rejoined site on `empty`: chromosomes that excised it
    circ              reads spanning the attP join on `circular`: excised, circularised elements
    P_depth           median depth inside the element: every copy, integrated or free
    H_span, H_depth   the same measures over the host region: chromosomes, either way

Every count is a spanning count -- an alignment crossing the named site with aligned sequence on
both sides of it, at MAPQ 20 or better. That is what a qPCR amplicon needs, template either side
rather than merely nearby, and it makes positions comparable without a read-length correction
because the same window applies to all of them.

WHAT A READ MUST SPAN DEPENDS ON WHETHER THE CORE IS KNOWN. Without a core the junction is a
point, and OVERHANG bp either side of it is right. With one it is not: the core is sequence that
the constructs share, so a window anchored OVERHANG bp from a core-adjacent position can lie
entirely inside shared sequence, bwa cannot place the read, and a MAPQ filter counts it as
absent. In one library 74 of the 75 reads over an attL window had MAPQ 0 and the junction read
as 1 for an element that was plainly integrated. What makes a read placeable is spanning the
WHOLE core and landing in the sequence on both sides: host, core, element exists only in the
integrated construct, and element-end, core, element-start only in the circular one.

A SIDE THAT COULD NOT BE BUILT IS BLANK, NEVER ZERO. An element at a contig end has no flank on
that side, so that junction is not measurable; reporting it as a measured zero halves f_int by
averaging a phantom side into it.

THE DECISIVE CHECK NEEDS NO DENOMINATOR. A circle cannot exist without the element that
circularised, so junction or circle counts with no depth inside the element are a mapping
artefact -- a conserved repeat at the element's edge recruiting reads from a relative that lacks
it. One library gave 1,574 junction reads and 34 circular reads at zero element depth and zero
host coverage, where every check built on a host denominator stayed silent.
"""
import argparse
import csv
import os
import statistics
import subprocess
import sys

OVERHANG = 25
MIN_FLANK = 300
MIN_MAPQ = 20


def faidx_lengths(path):
    return {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(path + ".fai")}


def _alignments(bam, region):
    cmd = ["samtools", "view", "-q", str(MIN_MAPQ), bam, region]
    out = subprocess.run(cmd, capture_output=True, text=True, check=True).stdout
    for line in out.splitlines():
        f = line.split("\t")
        num, ref_len = "", 0
        for ch in f[5]:
            if ch.isdigit():
                num += ch
            else:
                if ch in "MDN=X":
                    ref_len += int(num)
                num = ""
        start = int(f[3])
        yield start, start + ref_len - 1


def spanning(bam, contig, pos):
    """Alignments crossing `pos` with at least OVERHANG bp either side."""
    lo, hi = pos - OVERHANG, pos + OVERHANG
    return sum(1 for s, e in _alignments(bam, "%s:%d-%d" % (contig, lo, hi))
               if s <= lo and e >= hi)


def spanning_window(bam, contig, lo, hi):
    """Alignments covering the whole window, inclusive."""
    return sum(1 for s, e in _alignments(bam, "%s:%d-%d" % (contig, lo, hi))
               if s <= lo and e >= hi)


def median_depth(bam, contig, a, b):
    cmd = ["samtools", "depth", "-a", "-Q", str(MIN_MAPQ),
           "-r", "%s:%d-%d" % (contig, a, b), bam]
    d = [int(l.split("\t")[2]) for l in
         subprocess.run(cmd, capture_output=True, text=True, check=True).stdout.splitlines()]
    return statistics.median(d) if d else 0.0


COLS = ["library", "element", "host_species", "source_sample", "element_kb", "flank_l_r",
        "core_len", "j_left", "j_right", "e_site", "circ", "H_span", "P_depth", "H_depth",
        "f_int", "f_empty", "f_circ", "r_tot", "ratio", "note"]


def measure(bam, library, m, lengths):
    el = m["element"]
    integrated, empty, circular, host = ("%s|%s" % (el, p) for p in
                                         ("integrated", "empty", "circular", "host"))
    lflank, rflank = int(m["flank_l"]), int(m["flank_r"])
    core_len = int(m["core_len"] or 0)
    elem_len = int(m["element_bp"])

    if core_len:
        j_left = (spanning_window(bam, integrated, lflank - OVERHANG,
                                  lflank + core_len + OVERHANG)
                  if lflank >= MIN_FLANK else None)
        j_right = (spanning_window(bam, integrated,
                                   lflank + elem_len - core_len - OVERHANG,
                                   lflank + elem_len + OVERHANG)
                   if rflank >= MIN_FLANK else None)
        e_site = (spanning_window(bam, empty, lflank - OVERHANG, lflank + core_len + OVERHANG)
                  if (empty in lengths and min(lflank, rflank) >= MIN_FLANK) else None)
    else:
        j_left = spanning(bam, integrated, lflank) if lflank >= MIN_FLANK else None
        j_right = (spanning(bam, integrated, lflank + elem_len)
                   if rflank >= MIN_FLANK else None)
        e_site = (spanning(bam, empty, lflank)
                  if (empty in lengths and min(lflank, rflank) >= MIN_FLANK) else None)

    anchor = int(m["circ_anchor"] or 0)
    if circular not in lengths:
        circ = 0
    elif core_len:
        circ = spanning_window(bam, circular, anchor - OVERHANG, anchor + core_len + OVERHANG)
    else:
        circ = spanning(bam, circular, anchor)

    hl = lengths.get(host, 0)
    H = (statistics.median([spanning(bam, host, int(hl * f))
                            for f in (0.2, 0.35, 0.5, 0.65, 0.8)]) if hl else 0.0)
    # keep 500 bp clear of each junction so the depth is the element's own, not the anchor's
    p_dep = (median_depth(bam, integrated, lflank + 500, lflank + elem_len - 500)
             if elem_len > 1200 else median_depth(bam, integrated, lflank, lflank + elem_len))
    h_dep = median_depth(bam, host, 200, hl - 200) if hl > 400 else 0.0

    sides = [v for v in (j_left, j_right) if v is not None]
    J = statistics.mean(sides) if sides else float("nan")
    nan = float("nan")
    f_int = J / H if H else nan
    f_empty = (e_site / H) if (H and e_site is not None) else nan
    f_circ = circ / H if H else nan
    r_tot = p_dep / h_dep if h_dep else nan
    ratio = (r_tot - f_int) / f_int if (f_int == f_int and f_int) else nan

    note = []
    if H < 5:
        note.append("host coverage too low to normalise (H=%g)" % H)
    elif p_dep and h_dep and min(p_dep, h_dep) < 5:
        note.append("shallow depth")
    if H >= 5 and f_int == f_int and f_int < 0.05 and r_tot == r_tot and r_tot < 0.05:
        note.append("element absent from this library")
    if H >= 5 and f_int == f_int and f_int >= 0.05 and r_tot == r_tot and r_tot < 0.05:
        note.append("junction reads without element depth: the flank is conserved, so this is "
                    "not this element's site; ignore the ratio")
    if p_dep == 0 and (circ or (j_left or 0) or (j_right or 0)):
        note.append("NO DEPTH INSIDE THE ELEMENT (P_depth=0): these junction and circle counts "
                    "are artefacts, not this element")
    if len(sides) < 2:
        note.append("element at a contig end: %s integrated junction not measurable (%d bp of "
                    "flank)" % ("left" if j_left is None else "right",
                                lflank if j_left is None else rflank))
    if len(sides) == 2 and min(sides) == 0 and max(sides) >= 5:
        note.append("only one of the two junctions has reads (%d vs %d)" % (j_left, j_right))
    if f_int == f_int and f_empty == f_empty and H >= 5:
        tot = f_int + f_empty
        if not 0.6 <= tot <= 1.6:
            note.append("f_int+f_empty=%.2f, not about 1: strain mixture or a variant under one "
                        "primer site" % tot)

    blank = lambda v: "" if v is None else v
    fmt = lambda v: "" if v != v else "%.3f" % v
    return [library, el, m.get("host_species", ""), m.get("source_sample", ""),
            "%.1f" % (elem_len / 1000.0), "%d/%d" % (lflank, rflank), core_len,
            blank(j_left), blank(j_right), blank(e_site), circ,
            "%g" % H, "%g" % p_dep, "%g" % h_dep,
            fmt(f_int), fmt(f_empty), fmt(f_circ), fmt(r_tot), fmt(ratio), "; ".join(note)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bam", required=True)
    ap.add_argument("--reference", required=True, help="the construct fasta, with its .fai")
    ap.add_argument("--meta", required=True, help="construct_meta.tsv")
    ap.add_argument("--library", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    lengths = faidx_lengths(a.reference)
    rows = [r for r in csv.DictReader(open(a.meta), delimiter="\t")
            if "%s|integrated" % r["element"] in lengths]
    if not rows:
        raise SystemExit("no element of %s is in %s" % (a.meta, a.reference))

    with open(a.out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(COLS)
        for m in rows:
            # Every element in the reference gets a row, including those this library does not
            # carry: a zero is a measurement, and dropping it makes absence indistinguishable
            # from an element the screen never tried.
            w.writerow(measure(a.bam, a.library, m, lengths))
    print("%s: %d element(s) measured" % (a.library, len(rows)), file=sys.stderr)


if __name__ == "__main__":
    main()
