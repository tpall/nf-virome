#!/usr/bin/env python3
"""Cut the host sequence flanking each element: the query that selects reference genomes.

A reference panel cannot be chosen by counting. One host species holds thousands of strains --
470,418 assemblies for Escherichia coli, 10,336 of them complete -- and whether a given strain
shares the element's integration site is a property of that strain's chromosome, not of its
species. Picking N strains is a lottery, and downloading all of them is not possible.

So the element picks its own strains. The host sequence either side of the element is the
query: the genomes that carry the flank are the panel, and among them carriers and
non-carriers separate by whether the element sits between the two flanks. The size of the
panel then becomes a property of the result instead of a parameter.

Two things decide whether a flank is usable, and both are recorded rather than assumed.

WHERE THE FLANK STARTS. A called boundary can sit up to 1,002 bp inside the element, so
cutting from it would put element sequence in the query, and element sequence selects carriers
only -- the one thing the panel must not presuppose. Where the att core search placed the true
boundary, the flank is cut from outside the core; otherwise from the called boundary, and
flank_from says which. The second kind is still useful, because a flank that is partly element
still finds the locus, but it cannot be read as evidence about non-carriers.

HOW MUCH THERE IS. 548 of 922 copies in one cohort sit within 1,200 bp of a contig edge,
because a lower-coverage genome is not intact enough in a bin. The copy used per element is the
one with the most room on both sides, and the amount actually available is reported, so a short
flank is visible as a short flank and not as a weak result.
"""
import argparse
import collections
import csv
import gzip
import os
import re
import sys


def open_maybe_gz(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def load_fasta(path, wanted):
    seqs, name, buf = {}, None, []
    with open_maybe_gz(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name in wanted:
                    seqs[name] = "".join(buf).upper()
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line.strip())
    if name in wanted:
        seqs[name] = "".join(buf).upper()
    return seqs


def safe(name):
    return re.sub(r"[^A-Za-z0-9._-]+", "_", name).strip("_") or "unknown"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--members", required=True)
    ap.add_argument("--genomes", nargs="+", required=True)
    ap.add_argument("--att-cores", help="att_core_summary.tsv: which core is the element's")
    ap.add_argument("--att-candidates", help="att_core_candidates.tsv: where that core sits")
    ap.add_argument("--flank-bp", type=int, default=2000)
    ap.add_argument("--min-flank-bp", type=int, default=300,
                    help="below this a flank is not written; it selects on too little")
    ap.add_argument("--outdir", default="flanks")
    ap.add_argument("--out-table", required=True)
    a = ap.parse_args()

    rows = list(csv.DictReader(open(a.members), delimiter="\t"))
    key_of = {r["seq_name"]: (("%s~%s" % (r["bin"], r["contig"])) if r["bin"] else r["contig"])
              for r in rows}
    seqs = {}
    for path in a.genomes:
        seqs.update(load_fasta(path, set(key_of.values())))

    # The core's length does not place the boundary; its position does. The summary says which
    # repeat is the element's core, the candidate table says where that copy of it sits, and
    # the two together give the true boundary for the copy actually used as the query.
    chosen_core = {}
    if a.att_cores:
        for r in csv.DictReader(open(a.att_cores), delimiter="\t"):
            if r["above_chance_floor"] == "yes" and r["core"]:
                chosen_core[r["element"]] = r["core"]
    offsets = {}
    if a.att_candidates:
        for r in csv.DictReader(open(a.att_candidates), delimiter="\t"):
            if chosen_core.get(r["element"]) == r["core"]:
                offsets[(r["element"], r["seq_name"])] = (
                    int(r["offset_from_start"]), int(r["offset_from_end"]), int(r["core_len"]))

    # One copy per element: the one with the most room on both sides. Copies of one element are
    # the same site seen in different genomes, so the best-covered copy is the right query and
    # the others add nothing a reference search can use.
    best = {}
    for r in rows:
        s = seqs.get(key_of[r["seq_name"]])
        if not s:
            continue
        start, end = int(r["start"]) - 1, int(r["end"])
        room = min(start, len(s) - end)
        if r["element"] not in best or room > best[r["element"]][0]:
            best[r["element"]] = (room, r, s, start, end)

    os.makedirs(a.outdir, exist_ok=True)
    per_species = collections.defaultdict(list)
    table = []
    for el in sorted(best):
        room, r, s, start, end = best[el]
        # Cut from outside the att core where this copy carries one, so the query is host
        # sequence and not the element's inner end. attL begins where the left copy of the core
        # begins; host sequence resumes where the right copy of it ends.
        off = offsets.get((el, r["seq_name"]))
        if off:
            d_start, d_end, clen = off
            l_hi = max(0, min(len(s), start + d_start))
            r_lo = max(0, min(len(s), end + d_end + clen))
            frm, margin = "att_core", clen
        else:
            l_hi, r_lo = start, end
            frm, margin = "called_boundary", 0
        l_lo = max(0, l_hi - a.flank_bp)
        r_hi = min(len(s), r_lo + a.flank_bp)
        left, right = s[l_lo:l_hi], s[r_lo:r_hi]
        species = r["host_species"]
        rec = {
            "element": el, "species": species, "seq_name": r["seq_name"],
            "bin": r["bin"], "contig": r["contig"],
            "flank_from": frm, "core_len": margin,
            "left_bp": len(left), "right_bp": len(right),
            "both_usable": "yes" if len(left) >= a.min_flank_bp and len(right) >= a.min_flank_bp else "no",
        }
        table.append(rec)
        if not species:
            continue
        for side, seq in (("L", left), ("R", right)):
            if len(seq) >= a.min_flank_bp:
                per_species[species].append((">%s_%s\n%s\n" % (el, side, seq)))

    for species, recs in per_species.items():
        with open(os.path.join(a.outdir, "%s.fna" % safe(species)), "w") as fh:
            fh.write("".join(recs))

    with open(a.out_table, "w", newline="") as fh:
        fields = ["element", "species", "seq_name", "bin", "contig", "flank_from",
                  "core_len", "left_bp", "right_bp", "both_usable"]
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(table)

    both = sum(1 for t in table if t["both_usable"] == "yes")
    from_core = sum(1 for t in table if t["flank_from"] == "att_core")
    print("elements with a flank %d, both sides usable %d, cut from an att core %d, "
          "species files %d" % (len(table), both, from_core, len(per_species)),
          file=sys.stderr)


if __name__ == "__main__":
    main()
