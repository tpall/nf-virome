#!/usr/bin/env python3
"""Build the junction constructs that make excision measurable by read mapping.

Excision cannot be read off a mapping to the element itself: an integrated copy and a free
circular copy give the same depth over the same sequence. What distinguishes them is a join, and
each state has its own. So each element becomes a small reference of four contigs, and the
counts are of reads that span a named join:

    integrated   flank | attL core | element | attR core | flank    chromosomes carrying it
    empty        flank | core | flank                               chromosomes that excised it
    circular     element end | core | element start                 the excised element, closed
    host         5 kb elsewhere in the same genome                  chromosomes, either way

The circular contig is the one that detects excision directly, because its join exists in no
chromosome. It also covers what the empty contig cannot: if induction is lytic the cell dies and
the empty chromosome is never sequenced, while the circular genome survives and is amplified.

THE CORE IS CARRIED ONCE BY THE CIRCLE AND TWICE BY THE ELEMENT. The integrated element runs
from the first base of attL's core to the last base of attR's core, so it holds the core twice.
Excision recombines the two: the chromosome keeps one copy, which is the empty contig, and the
circle keeps the other, as attP. Joining the element's end to its own start without dropping a
copy puts the core in twice -- a sequence that exists nowhere -- and a read spanning the real
attP junction then aligns with a core-length deletion instead of counting.

BOUNDARIES COME FROM THE ATT CORE WHERE ONE IS KNOWN, not from the caller's edges, because the
called edges sit INSIDE the cores. Across the 175 elements where a core was found, the left core
begins a median 444 bp before the called start and the right core ends a median 362 bp past the
called end; the two offsets together are under 50 bp for none of them and over 1 kb for 45 per
cent. Joining the two called flanks therefore places hundreds of bases of element sequence --
both cores among them -- across the join a read has to span, and leaves no core at the join at
all, where an excised chromosome carries host, one core, host. The construct matches nothing and
the empty site reads zero in every library. See docs/images/att-core-boundaries.svg. Without a core the caller's edges are kept, which still measures the integrated
junctions and total depth.

ONE REFERENCE PER ELEMENT BY DEFAULT. Mapping every element against one combined reference lets
members of a mosaic family take each other's reads: measured on one library, 34 circular reads
under a combined reference fell to 3 under a split one, and 383 right junctions against no left
ones at 2.5-fold carriage read as relative cross-mapping rather than carriage. Combine only when
the reads must be streamed past once, with --combined, and read the result knowing that.
"""
import argparse
import collections
import csv
import os
import re
import sys

WANT_FLANK = 2000
HOST_LEN = 5000
HOST_GAP = 10000          # keep the host region clear of the element and its flanks
MIN_FLANK = 300


def rc(x):
    return x.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


class Genomes:
    """Random access to a FASTA by its .fai index, without samtools.

    One subprocess per region would be thousands of them for a real catalogue, and the index
    already says exactly where a base lives: offset, bases per line and bytes per line are all
    the arithmetic needs. The index is written if absent, in samtools' own format.
    """

    def __init__(self, path):
        self.path = path
        fai = path + ".fai"
        if not os.path.exists(fai):
            self._write_index(fai)
        self.idx = {}
        for line in open(fai):
            f = line.rstrip("\n").split("\t")
            self.idx[f[0]] = tuple(int(x) for x in f[1:5])   # length, offset, bases, width
        self.fh = open(path, "rb")

    def _write_index(self, fai):
        rows, name, length, offset, bases, width = [], None, 0, 0, 0, 0
        with open(self.path, "rb") as fh:
            pos = 0
            for raw in fh:
                n = len(raw)
                if raw.startswith(b">"):
                    if name is not None:
                        rows.append((name, length, offset, bases, width))
                    name = raw[1:].split()[0].decode()
                    length, offset, bases, width = 0, pos + n, 0, 0
                elif name is not None:
                    seq = len(raw.rstrip(b"\r\n"))
                    if not bases:
                        bases, width = seq, n
                    length += seq
                pos += n
        if name is not None:
            rows.append((name, length, offset, bases, width))
        with open(fai, "w") as out:
            for r in rows:
                out.write("\t".join(str(x) for x in r) + "\n")

    def lengths(self):
        return {k: v[0] for k, v in self.idx.items()}

    def region(self, contig, start, end):
        """1-based inclusive, like samtools faidx."""
        length, offset, bases, width = self.idx[contig]
        start, end = max(1, start), min(length, end)
        if end < start:
            return ""
        first = offset + (start - 1) // bases * width + (start - 1) % bases
        last = offset + (end - 1) // bases * width + (end - 1) % bases
        self.fh.seek(first)
        return self.fh.read(last - first + 1).decode().replace("\n", "").replace("\r", "")


def pick_host(contig, clen, a, b, flank, bin_contigs, busy):
    """A single-copy 5 kb region to normalise against.

    Preferably on the element's own contig, far enough away not to overlap its flanks. A short
    contig forces the fallback: the longest contig of the same genome carrying no provirus at
    all, which is a different coverage context but still the same genome.
    """
    lo = b + flank + HOST_GAP
    if lo + HOST_LEN <= clen:
        return contig, lo, lo + HOST_LEN - 1, "same contig, downstream"
    hi = a - flank - HOST_GAP
    if hi - HOST_LEN >= 1:
        return contig, hi - HOST_LEN, hi - 1, "same contig, upstream"
    for other, olen in bin_contigs:
        if other != contig and other not in busy and olen >= HOST_LEN + 2000:
            mid = olen // 2 - HOST_LEN // 2
            return other, mid, mid + HOST_LEN - 1, "another contig of the same genome"
    return None, 0, 0, "no host region available"


def snap_to_core(g, contig, clen, start, end, core, window):
    """Move the element's edges onto the att core copies that flank it.

    attL and attR carry the same core, so the integrated element runs from the first base of the
    left copy to the last base of the right copy. The copy nearest each called edge is taken,
    searched within the window either side; a core may be stored in either orientation, so the
    reverse complement is tried too. Returns the called edges unchanged if either copy is
    missing, because half a correction is worse than none.
    """
    lo = max(1, start - window)
    hi = min(clen, end + window)
    left_hi = min(clen, start + window)
    roff = max(1, end - window)
    if roff <= left_hi:
        # A window wide enough to overlap the two search ranges could match attR inside the left
        # window and invert the element. Refuse rather than guess.
        raise SystemExit("snap window %d bp overlaps itself on a %d bp element; use a smaller one"
                         % (window, end - start + 1))
    left_win = g.region(contig, lo, left_hi).upper()
    right_win = g.region(contig, roff, hi).upper()
    for cand in (core, rc(core)):
        li = [m.start() for m in re.finditer("(?=%s)" % re.escape(cand), left_win)]
        ri = [m.start() for m in re.finditer("(?=%s)" % re.escape(cand), right_win)]
        if not li or not ri:
            continue
        l_best = min(li, key=lambda i: abs(lo + i - start))
        r_best = min(ri, key=lambda i: abs(roff + i - end))
        new_start = lo + l_best
        new_end = roff + r_best + len(cand) - 1
        if new_start < new_end:
            return new_start, new_end, cand
    return start, end, ""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--genomes", required=True, help="the genomes the elements were called in")
    ap.add_argument("--members", required=True, help="element_members.tsv")
    ap.add_argument("--elements", help="comma-separated element ids; default every element")
    ap.add_argument("--att-cores", help="att_core_summary.tsv; boundaries then come from the core")
    ap.add_argument("--snap-window", type=int, default=800,
                    help="how far from a called edge to look for an att core copy")
    ap.add_argument("--source", default="",
                    help="pin the source copy as element=genome, comma separated. Use when the "
                         "copy with the most flank is one whose assembly breaks inside the "
                         "element, so its two core copies land on different contigs.")
    ap.add_argument("--combined", action="store_true",
                    help="one reference holding every element, instead of one per element")
    ap.add_argument("--outdir", default=".")
    ap.add_argument("--meta", required=True)
    a = ap.parse_args()

    pinned = {}
    for item in (x.strip() for x in a.source.split(",") if x.strip()):
        el, _, g = item.partition("=")
        if not g:
            raise SystemExit("--source wants element=genome, got %r" % item)
        pinned[el.strip()] = g.strip()

    cores = {}
    if a.att_cores:
        for r in csv.DictReader(open(a.att_cores), delimiter="\t"):
            if r.get("above_chance_floor") == "yes" and r.get("core"):
                cores[r["element"]] = r["core"].upper()
        print("att cores given for %d elements" % len(cores), file=sys.stderr)

    g = Genomes(a.genomes)
    L = g.lengths()
    bin_contigs = collections.defaultdict(list)
    for name, n in L.items():
        bin_contigs[name.split("~")[0]].append((name, n))
    for v in bin_contigs.values():
        v.sort(key=lambda kv: -kv[1])

    want = ([c.strip() for c in a.elements.split(",") if c.strip()] if a.elements else None)

    # every contig carrying a provirus, so a host region never lands on one
    busy, members = set(), collections.defaultdict(list)
    for r in csv.DictReader(open(a.members), delimiter="\t"):
        contig = r["seq_name"].split("|")[0]
        busy.add(contig)
        if want is None or r["element"] in want:
            members[r["element"]].append((contig, r))
    if want is None:
        want = sorted(members)

    os.makedirs(a.outdir, exist_ok=True)
    combined = open(os.path.join(a.outdir, "constructs.fna"), "w") if a.combined else None
    mw = csv.writer(open(a.meta, "w", newline=""), delimiter="\t", lineterminator="\n")
    mw.writerow(["element", "reference", "host_species", "source_sample", "source_bin",
                 "source_contig", "start", "end", "element_bp", "flank_l", "flank_r",
                 "host_contig", "host_start", "host_end", "host_choice", "att_core", "core_len",
                 "called_start", "called_end", "circ_anchor", "has_empty"])

    built, skipped = 0, collections.Counter()
    for element in want:
        best, pin = None, pinned.get(element)
        for contig, r in members.get(element, []):
            clen = L.get(contig)
            if clen is None:
                continue
            if pin and contig.split("~")[0] != pin:
                continue
            start, end = int(r["start"]), int(r["end"])
            lf, rf = start - 1, clen - end
            # Prefer a copy with flank on BOTH sides; fall back to the best one-sided copy,
            # which still supports the circular junction and one integrated junction.
            score = (min(lf, rf), max(lf, rf))
            if best is None or score > best[0]:
                best = (score, contig, clen, start, end, r)
        if best is None:
            skipped["no copy on an indexed contig"] += 1
            print("%s: no copy with a contig in the genome index" % element, file=sys.stderr)
            continue

        _score, contig, clen, start, end, r = best
        cstart, cend = start, end
        core, core_len = "", 0
        if element in cores:
            start, end, core = snap_to_core(g, contig, clen, start, end,
                                            cores[element], a.snap_window)
            core_len = len(core)
            if not core:
                print("%s: att core not found near either boundary, using the called edges"
                      % element, file=sys.stderr)

        # Flank is measured per side. An element at a contig end has none on that side, which
        # costs that integrated junction and the empty contig, not the circular one.
        lflank = min(WANT_FLANK, start - 1)
        rflank = min(WANT_FLANK, clen - end)
        if max(lflank, rflank) < MIN_FLANK:
            skipped["too little flank to anchor any junction"] += 1
            print("%s: %d bp left and %d bp right of flank, too little to anchor a junction"
                  % (element, start - 1, clen - end), file=sys.stderr)
            continue

        hc, h1, h2, choice = pick_host(contig, clen, start, end,
                                       max(lflank, rflank),
                                       bin_contigs[contig.split("~")[0]], busy)
        if hc is None:
            skipped["no host region"] += 1
            print("%s: %s" % (element, choice), file=sys.stderr)
            continue

        integrated = g.region(contig, start - lflank, end + rflank)
        left = g.region(contig, start - lflank, start - 1) if lflank else ""
        right = g.region(contig, end + 1, end + rflank) if rflank else ""
        host = g.region(hc, h1, h2)
        # Excision leaves one core copy in the chromosome, so the empty contig carries it and the
        # informative join is core-to-host, not flank-to-flank. With flank on one side only there
        # is no empty contig to build.
        empty = (left + core + right) if (lflank and rflank) else None
        elem = g.region(contig, start, end)
        circ_seq = elem[:-core_len] if core_len else elem
        anchor = min(WANT_FLANK, len(circ_seq) // 2)
        circular = circ_seq[-anchor:] + circ_seq[:anchor]

        ref = "constructs" if a.combined else element
        fa = combined or open(os.path.join(a.outdir, "%s.fna" % element), "w")
        fa.write(">%s|integrated\n%s\n" % (element, integrated))
        if empty is not None:
            fa.write(">%s|empty\n%s\n" % (element, empty))
        fa.write(">%s|circular\n%s\n" % (element, circular))
        fa.write(">%s|host\n%s\n" % (element, host))
        if not a.combined:
            fa.close()

        mw.writerow([element, ref, r.get("host_species", ""), r.get("sample", ""),
                     r.get("bin", ""), contig, start, end, end - start + 1, lflank, rflank,
                     hc, h1, h2, choice, core, core_len, cstart, cend, anchor,
                     "yes" if empty is not None else "no"])
        built += 1
        print("%-12s from %-10s flank %d/%d  core %s  host: %s"
              % (element, r.get("sample", "?"), lflank, rflank, core or "none", choice),
              file=sys.stderr)

    if combined:
        combined.close()
    print("constructs built %d, skipped %s" % (built, dict(skipped)), file=sys.stderr)


if __name__ == "__main__":
    main()
