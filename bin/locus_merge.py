#!/usr/bin/env python3
"""Group elements that are one chromosomal locus seen in different genomes.

The species boundary used for clustering asks for high identity AND a high alignment
fraction. A prophage locus carried by several genomes fails the second half of that: the
genomes carry different module combinations, so the shorter sequence aligns over only part of
the longer one and one locus becomes several elements. Measured on one such locus, pairwise
identity stays at 96-99 per cent -- well inside a species -- while the alignment fraction
falls to 37 per cent on the shorter side. The consequence is quantitative, not cosmetic:
reads from a carrier split across the several references, none reaches a detection threshold,
and prevalence is reported as 0 or 1 genomes when the locus is in 14.

This step repairs that without loosening the species boundary itself, because the boundary is
right for a catalogue and wrong only for this question. Two elements join one locus when
either holds:

  co-location  two copies sit in the same bin, on the same contig, at overlapping
               coordinates. Within one genome a locus is a position, so this needs no
               sequence comparison at all and is the strongest evidence available.
  mosaic       a pair of copies reaches --ani identity over at least --af of the shorter
               sequence. The default --af is far below the species threshold and far above
               what unrelated sequence shares, which is the band this problem lives in.
               Restricted to one host species when the species is known, so an element shared
               between two host genera is not merged on a conserved module alone.

Grouping is single-linkage: a locus is a connected component of those edges. That is the
right rule for a position (A overlaps B, B overlaps C, so all three are the locus) and the
wrong one for a species, which is why this output never replaces the catalogue. Elements keep
their own ids; the locus is an extra grouping to report prevalence over.
"""
import argparse
import collections
import csv


class Union:
    def __init__(self):
        self.parent = {}

    def find(self, x):
        self.parent.setdefault(x, x)
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.parent[rb] = ra


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--members", required=True)
    ap.add_argument("--skani", required=True)
    ap.add_argument("--ani", type=float, default=95.0)
    ap.add_argument("--af", type=float, default=20.0)
    ap.add_argument("--out-groups", required=True)
    ap.add_argument("--out-summary", required=True)
    a = ap.parse_args()

    rows = list(csv.DictReader(open(a.members), delimiter="\t"))
    element_of = {r["seq_name"]: r["element"] for r in rows}
    species_of = {r["element"]: r["host_species"] for r in rows}
    samples_of = collections.defaultdict(set)
    for r in rows:
        samples_of[r["element"]].add(r["sample"])

    u = Union()
    for r in rows:
        u.find(r["element"])

    why = collections.defaultdict(set)

    # 1. co-location within one genome
    by_contig = collections.defaultdict(list)
    for r in rows:
        if r["bin"]:
            by_contig[(r["bin"], r["contig"])].append(r)
    for group in by_contig.values():
        for i in range(len(group)):
            for j in range(i + 1, len(group)):
                x, y = group[i], group[j]
                if x["element"] == y["element"]:
                    continue
                if int(x["start"]) <= int(y["end"]) and int(y["start"]) <= int(x["end"]):
                    u.union(x["element"], y["element"])
                    why[frozenset((x["element"], y["element"]))].add("co-location")

    # 2. mosaic pairs below the species alignment fraction
    for r in csv.DictReader(open(a.skani), delimiter="\t"):
        ref, qry = r.get("Ref_name"), r.get("Query_name")
        if not ref or not qry or ref == qry:
            continue
        ea, eb = element_of.get(ref), element_of.get(qry)
        if ea is None or eb is None or ea == eb:
            continue
        try:
            ani = float(r["ANI"])
            af = max(float(r["Align_fraction_ref"]), float(r["Align_fraction_query"]))
        except (KeyError, ValueError):
            continue
        if ani < a.ani or af < a.af:
            continue
        sa, sb = species_of.get(ea, ""), species_of.get(eb, "")
        if sa and sb and sa != sb:
            continue
        u.union(ea, eb)
        why[frozenset((ea, eb))].add("mosaic")

    # Name each locus after its lowest-numbered element, so the id is stable across reruns.
    comp = collections.defaultdict(list)
    for e in sorted(species_of):
        comp[u.find(e)].append(e)
    locus_id = {}
    for i, root in enumerate(sorted(comp, key=lambda r: sorted(comp[r])[0]), start=1):
        locus_id[root] = "locus_%04d" % i

    with open(a.out_groups, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["element", "locus", "locus_size"])
        for root, elements in comp.items():
            for e in sorted(elements):
                w.writerow([e, locus_id[root], len(elements)])

    merged = 0
    with open(a.out_summary, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["locus", "n_elements", "elements", "host_species",
                    "n_samples_union", "max_n_samples_single", "evidence"])
        for root in sorted(comp, key=lambda r: locus_id[r]):
            elements = sorted(comp[root])
            if len(elements) > 1:
                merged += 1
            samples = set()
            for e in elements:
                samples |= samples_of[e]
            ev = set()
            for pair, kinds in why.items():
                if pair <= set(elements):
                    ev |= kinds
            w.writerow([locus_id[root], len(elements), ",".join(elements),
                        next((species_of[e] for e in elements if species_of[e]), ""),
                        len(samples), max(len(samples_of[e]) for e in elements),
                        ",".join(sorted(ev))])

    print("elements %d -> loci %d, of which %d merge more than one element"
          % (len(species_of), len(comp), merged))


if __name__ == "__main__":
    main()
