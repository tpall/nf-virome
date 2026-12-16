#!/usr/bin/env python3
"""One row per provirus copy: which element it belongs to, and where it sits.

Every downstream question about an element -- how many genomes carry it, in which host
species, at which chromosomal position -- is answered from this table, so the parsing of the
sequence name happens here once and nowhere else.

A trimmed provirus is named

    <bin>~<contig>|provirus_<start>_<end>

where the bin prefix was added before geNomad ran, because contig names from per-sample
assemblies repeat across samples and would otherwise collide. The separator "~" is absent
from both bin ids and assembler contig names, so the split is unambiguous.

The sample id is the bin name up to "_bin", which is how the assembly workflow names bins.
Host species comes from an optional bin -> species table; without one the column is empty and
every later step that groups by host simply has nothing to group on.
"""
import argparse
import csv
import re

NAME = re.compile(r"^(?P<bin>[^~]+)~(?P<contig>.+)\|provirus_(?P<start>\d+)_(?P<end>\d+)$")
BARE = re.compile(r"^(?P<contig>.+)\|provirus_(?P<start>\d+)_(?P<end>\d+)$")


def parse_name(name):
    m = NAME.match(name) or BARE.match(name)
    if not m:
        return None
    d = m.groupdict()
    d.setdefault("bin", "")
    return d


def fasta_lengths(path):
    lengths, name, n = {}, None, 0
    for line in open(path):
        if line.startswith(">"):
            if name:
                lengths[name] = n
            name, n = line[1:].split()[0], 0
        else:
            n += len(line.strip())
    if name:
        lengths[name] = n
    return lengths


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--clusters", required=True,
                    help="TSV with representative and member columns")
    ap.add_argument("--fasta", required=True, help="trimmed provirus FASTA")
    ap.add_argument("--taxonomy", help="TSV: bin, species (header required)")
    ap.add_argument("--prefix", default="e",
                    help="element id prefix, e.g. e99 for a 99 per cent catalogue")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    lengths = fasta_lengths(a.fasta)

    species = {}
    if a.taxonomy:
        for r in csv.DictReader(open(a.taxonomy), delimiter="\t"):
            key = next((k for k in r if k.lower() in ("bin", "bin_id", "genome", "user_genome")), None)
            val = next((k for k in r if k.lower() in ("species", "host_species", "classification")), None)
            if key and val:
                species[r[key]] = r[val]

    # Representatives are numbered in a stable order, so an element id means the same thing
    # on a rerun of the same input.
    members = {}
    for r in csv.DictReader(open(a.clusters), delimiter="\t"):
        members.setdefault(r["representative"], []).append(r["member"])
    element_of = {}
    for i, rep in enumerate(sorted(members), start=1):
        element_of[rep] = "%s_%04d" % (a.prefix, i)

    skipped = 0
    with open(a.out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["element", "seq_name", "bin", "sample", "contig",
                    "start", "end", "length_bp", "host_species", "is_representative"])
        for rep in sorted(members):
            for mem in sorted(members[rep]):
                d = parse_name(mem)
                if d is None:
                    skipped += 1
                    continue
                sample = d["bin"].split("_bin")[0] if "_bin" in d["bin"] else d["bin"]
                w.writerow([element_of[rep], mem, d["bin"], sample, d["contig"],
                            d["start"], d["end"], lengths.get(mem, ""),
                            species.get(d["bin"], ""), "yes" if mem == rep else "no"])
    print("elements %d, copies %d, unparsed names %d"
          % (len(members), sum(len(v) for v in members.values()), skipped))


if __name__ == "__main__":
    main()
