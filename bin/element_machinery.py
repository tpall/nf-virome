#!/usr/bin/env python3
"""Which phage functions each element encodes, and whether it can still be a phage.

This is the step that decides whether an element is a phage or the remnant of one, which is
the difference between a sequence that can leave its host and a stretch of chromosome that
cannot. Counting it by hand on a shortlist is what produced three wrong columns before: an
element with 269 circular-junction reads was recorded as having no integrase, so the column
was measuring the annotation and not the element.

Five functions, from one annotation of the trimmed catalogue:

  integrase    PHROGs "integrase" or "recombinase", widened by the Pfam scan of tyrosine and
               serine recombinase families, which catches machinery PHROGs leaves unnamed.
  excisionase  PHROGs "excisionase", widened by the Pfam Exc family. A single narrow family
               cannot cover the recombination directionality factors on its own.
  terminase    PHROGs "terminase".
  capsid       PHROGs "major head protein". Searching for the word "capsid" is what made this
               column read zero nearly everywhere: PHROGs does not use it.
  lysis        the PHROGs "lysis" category.

Taking the union of the two methods is the right direction for a presence claim and the
conservative one for an absence claim: an element counted as having no recombinase has none
under either method.

Each count is the number of member copies carrying at least one such gene, not the number of
genes, because a count of genes scales with how many genomes happen to carry the element and
makes a 31-copy element look better equipped than a 2-copy one for no biological reason.

tier reduces the five to the call the analysis uses:

  lysogenic         an integrase together with a terminase or a capsid: recombinase to leave,
                    and a structural module to leave in.
  likely_lysogenic  one of those halves and not the other.
  cryptic           none of the five. Not a phage; a part of its host's chromosome.
"""
import argparse
import collections
import csv
import re

TYR = {"Phage_integrase", "Phage_int_SAM_1", "Phage_int_SAM_3", "Phage_int_SAM_5",
       "Arm-DNA-bind_3", "Integrase_DNA"}
SER = {"Resolvase", "Recombinase", "Zn_ribbon_recom"}
EXC = {"Exc"}

TERMS = {
    "integrase":   re.compile(r"integrase|recombinase", re.I),
    "excisionase": re.compile(r"excisionase", re.I),
    "terminase":   re.compile(r"terminase", re.I),
    "capsid":      re.compile(r"major head protein", re.I),
}
LYSIS_CATEGORY = "lysis"
COLS = ["integrase", "excisionase", "terminase", "capsid", "lysis"]


def tier(got):
    if not got & set(COLS):
        return "cryptic"
    structural = bool(got & {"terminase", "capsid"})
    if "integrase" in got and structural:
        return "lysogenic"
    return "likely_lysogenic"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--members", required=True)
    ap.add_argument("--pharokka", required=True,
                    help="pharokka *_cds_final_merged_output.tsv")
    ap.add_argument("--domtbl", help="hmmsearch --domtblout of the recombinase families")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    members = collections.defaultdict(list)
    host = {}
    for r in csv.DictReader(open(a.members), delimiter="\t"):
        members[r["element"]].append(r)
        host.setdefault(r["element"], r["host_species"])

    phrogs = collections.defaultdict(set)
    with open(a.pharokka) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            c = r["contig"]
            annot = r.get("annot") or ""
            for key, rx in TERMS.items():
                if rx.search(annot):
                    phrogs[c].add(key)
            if (r.get("category") or "").strip().lower() == LYSIS_CATEGORY:
                phrogs[c].add("lysis")

    pfam = collections.defaultdict(set)
    if a.domtbl:
        with open(a.domtbl) as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.split()
                if len(f) < 4:
                    continue
                # prodigal and pharokka both name a gene <contig>_<n> or <contig>_CDS_<n>
                c = re.sub(r"_(CDS_)?\d+$", "", f[0])
                prof = f[3]
                if prof in TYR or prof in SER:
                    pfam[c].add("integrase")
                elif prof in EXC:
                    pfam[c].add("excisionase")

    tiers = collections.Counter()
    with open(a.out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["element", "host_species", "copies", "copies_annotated"]
                   + COLS + ["tier"])
        for el in sorted(members):
            n_ann = 0
            tally = collections.Counter()
            any_function = set()
            for m in members[el]:
                c = m["seq_name"]
                if c not in phrogs and c not in pfam:
                    continue
                n_ann += 1
                got = phrogs.get(c, set()) | pfam.get(c, set())
                any_function |= got
                for k in got:
                    tally[k] += 1
            t = tier(any_function)
            tiers[t] += 1
            w.writerow([el, host.get(el, ""), len(members[el]), n_ann]
                       + [tally[k] for k in COLS] + [t])

    print("elements %d, tiers %s" % (len(members), dict(tiers)))


if __name__ == "__main__":
    main()
