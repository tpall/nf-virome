#!/usr/bin/env python3
"""Select catalogue genomes by CheckV quality and rename them to short ids (gs00001...).

Annotation tools mangle long ids and the '|' in geNomad provirus names (Pharokka, TransTermHP),
so the selected genomes are renamed and id_map.tsv keeps the original ids.
Usage: select_genomes.py catalog.fa quality_summary.tsv "High-quality,Complete" (or "all")
"""
import csv
import gzip
import sys

fasta, quality, keep = sys.argv[1:4]
with open(quality) as fh:
    q = {r["contig_id"]: r["checkv_quality"] for r in csv.DictReader(fh, delimiter="\t")}
wanted = None if keep == "all" else set(keep.split(","))
opener = gzip.open if fasta.endswith(".gz") else open
n = 0
with opener(fasta, "rt") as fh, open("selected.fna", "w") as out, open("id_map.tsv", "w") as m:
    m.write("gs_id\toriginal_id\n")
    write = False
    for line in fh:
        if line.startswith(">"):
            cid = line[1:].split()[0]
            write = wanted is None or q.get(cid) in wanted
            if write:
                n += 1
                gs = f"gs{n:05d}"
                m.write(f"{gs}\t{cid}\n")
                out.write(f">{gs}\n")
        elif write:
            out.write(line)
print(f"selected {n} of {len(q)} genomes ({keep})", file=sys.stderr)
if n == 0:
    sys.exit("no genome passed the quality selection; set --characterize_quality all to annotate every sequence")
