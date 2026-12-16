#!/usr/bin/env python3
"""Turn flank hits into the reference panel each element selected for itself.

The input is one BLAST result per host species, of that species' element flanks against the
public sequences of that species. The output is, per element, the sequences that carry its
flanking host region -- the strains in which its integration site exists and can therefore be
read as occupied or empty. Nothing is downloaded before this: the query chose the panel.

Three rules, each of which exists because the obvious alternative is wrong.

BOTH FLANKS, OR SAY SO. A sequence hit by one flank only shares one side of the site. It cannot
settle whether the element is there, because the gap between the flanks is what settles that,
and there is no gap with one flank. Such hits are kept and marked, not counted as panel
members, so a thin panel is visible as a thin panel.

JUDGE BY THE WEAKER SIDE. A reference is only as good as its poorer flank match: a perfect left
flank next to a marginal right one gives a site whose far boundary is in doubt. Averaging the
two would hide exactly that, so the thresholds apply to the minimum.

FILL THE CAP ACROSS THE RANGE, NOT FROM ITS TOP. Identity is a threshold here, not a ranking,
and the reason is narrower than it first appears. Flank identity does not predict carriage:
measured on one element across 50 references, the 36 carriers ran 99.95 to 100 per cent and the
14 empty sites ran 99.95 to 100 per cent, indistinguishable -- which follows from the flank
being host sequence, with no part of the element in it. So spreading does not buy non-carriers.
What it avoids is a clonal slice: 172 sequences carried both flanks of that element and almost
all sat at 100 per cent, so the top of the list is not a sample of the species. On that element
the spread happened to pick the same 50 the top would have, and it cost nothing to be right
about it where the identities are spread out.

REPORT THE DENOMINATOR. A conserved locus can be hit by thousands of strains and a rare one by
five. n_candidates keeps "5 genomes" from being read as "5 genomes exist" when it was "5 of 300
were taken".
"""
import argparse
import collections
import csv
import os
import re
import sys

# blastn -outfmt 6 with the fields the module asks for
FIELDS = ["qseqid", "sseqid", "pident", "length", "qlen", "slen",
          "qstart", "qend", "sstart", "send", "evalue", "bitscore", "stitle"]


def species_of(path):
    return re.sub(r"\.(tsv|txt|out)$", "", os.path.basename(path)).replace("_", " ")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--hits", nargs="+", required=True,
                    help="one BLAST tabular file per species, named <species>.tsv")
    ap.add_argument("--flank-table", required=True)
    ap.add_argument("--min-pident", type=float, default=95.0)
    ap.add_argument("--min-qcov", type=float, default=70.0,
                    help="per cent of the flank that must align")
    ap.add_argument("--max-per-element", type=int, default=50)
    ap.add_argument("--out", required=True)
    ap.add_argument("--out-accessions", required=True)
    a = ap.parse_args()

    flank = {r["element"]: r for r in csv.DictReader(open(a.flank_table), delimiter="\t")}

    # best hit per (element, side, subject): BLAST reports local alignments, and one flank can
    # align in pieces against the same subject
    best = {}
    for path in a.hits:
        sp = species_of(path)
        with open(path) as fh:
            for line in fh:
                if not line.strip() or line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                r = dict(zip(FIELDS, f))
                m = re.match(r"^(.*)_([LR])$", r["qseqid"])
                if not m:
                    continue
                el, side = m.group(1), m.group(2)
                try:
                    pid = float(r["pident"])
                    qcov = 100.0 * int(r["length"]) / int(r["qlen"])
                except (ValueError, ZeroDivisionError):
                    continue
                if pid < a.min_pident or qcov < a.min_qcov:
                    continue
                key = (el, side, r["sseqid"])
                score = float(r["bitscore"])
                if key not in best or score > best[key][0]:
                    best[key] = (score, pid, qcov, sp, r)

    # join the two sides per (element, subject)
    joined = collections.defaultdict(dict)
    for (el, side, subj), v in best.items():
        joined[(el, subj)][side] = v

    rows = []
    for (el, subj), sides in joined.items():
        sp = next(iter(sides.values()))[3]
        has_both = "L" in sides and "R" in sides
        pids = [v[1] for v in sides.values()]
        qcovs = [v[2] for v in sides.values()]
        rows.append({
            "element": el,
            "species": sp,
            "subject": subj,
            "sides_hit": "".join(sorted(sides)),
            "both_flanks": "yes" if has_both else "no",
            # the weaker side decides: a site is only as well located as its poorer flank
            "min_pident": round(min(pids), 2),
            "min_qcov": round(min(qcovs), 2),
            "left_sstart": sides["L"][4]["sstart"] if "L" in sides else "",
            "left_send": sides["L"][4]["send"] if "L" in sides else "",
            "right_sstart": sides["R"][4]["sstart"] if "R" in sides else "",
            "right_send": sides["R"][4]["send"] if "R" in sides else "",
            "stitle": next(iter(sides.values()))[4].get("stitle", ""),
        })

    by_el = collections.defaultdict(list)
    for r in rows:
        by_el[r["element"]].append(r)

    out = []
    for el in sorted(by_el):
        cands = [r for r in by_el[el] if r["both_flanks"] == "yes"]
        one_sided = [r for r in by_el[el] if r["both_flanks"] == "no"]
        cands.sort(key=lambda r: (-r["min_pident"], -r["min_qcov"], r["subject"]))
        n = len(cands)
        if n <= a.max_per_element:
            picked = list(range(n))
        else:
            # even spacing down the ranked list: first, last, and max_per_element - 2 between
            step = (n - 1) / float(a.max_per_element - 1)
            picked = sorted({int(round(i * step)) for i in range(a.max_per_element)})
        for rank, i in enumerate(picked, start=1):
            r = cands[i]
            r["rank"] = rank
            r["identity_rank"] = i + 1
            r["n_candidates"] = n
            r["selected"] = "yes"
            out.append(r)
        for r in one_sided:
            r["rank"] = ""
            r["identity_rank"] = ""
            r["n_candidates"] = n
            r["selected"] = "no"
            out.append(r)

    fields = ["element", "species", "subject", "sides_hit", "both_flanks", "min_pident",
              "min_qcov", "rank", "identity_rank", "n_candidates", "selected",
              "left_sstart", "left_send", "right_sstart", "right_send", "stitle"]
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(out)

    # One accession per line, for the fetch step that runs after this one.
    sel = sorted({r["subject"] for r in out if r["selected"] == "yes"})
    with open(a.out_accessions, "w") as fh:
        fh.write("".join("%s\n" % s for s in sel))

    picked = sum(1 for r in out if r["selected"] == "yes")
    with_panel = len({r["element"] for r in out if r["selected"] == "yes"})
    print("elements with a flank %d, elements with a panel %d, sequences selected %d "
          "(%d distinct), one-sided hits %d"
          % (len(flank), with_panel, picked, len(sel),
             sum(1 for r in out if r["selected"] == "no")), file=sys.stderr)


if __name__ == "__main__":
    main()
