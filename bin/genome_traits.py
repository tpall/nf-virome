#!/usr/bin/env python3
"""Per-genome structural traits for a phage catalogue (CHARACTERIZE stage).

Joins geNomad, CheckV and, when given, Pharokka, Infernal/Rfam and TransTermHP outputs into
one row per catalogue sequence. Standard library only, so it runs in a plain python image.

Traits from geNomad/CheckV are reported for every sequence. Gene-architecture traits are
reported for every sequence too, but carry the `selected` flag: only genomes passing the
quality selection were annotated, and only they should be compared, because a fragment's
ends cut genes and spacers. Annotation counts (tRNA, tmRNA, CRISPR, Rfam, terminators,
PHROG categories) are NA for unselected sequences.

Outputs: <prefix>_traits.tsv and, with --rfam, <prefix>_rfam_hits.tsv.
"""
import argparse
import csv
import gzip
import re
import sys
from collections import Counter, defaultdict

PROVIRUS_SUFFIX = re.compile(r"\|provirus_\d+_\d+$")


def opener(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def read_fasta(path):
    seqs, name, buf = {}, None, []
    with opener(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line)
    if name is not None:
        seqs[name] = "".join(buf)
    return seqs


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def catalogue_id(seq_name, ids):
    """geNomad appends |provirus_<start>_<end> when it finds a prophage inside a sequence;
    map such a name back to the catalogue id (catalogue ids may carry that suffix already)."""
    if seq_name in ids:
        return seq_name
    stripped = PROVIRUS_SUFFIX.sub("", seq_name)
    return stripped if stripped in ids else None


def gene_architecture(genes, length):
    """genes: list of (start, end, strand, has_rbs). Coding density from the union of gene
    spans; spacers are non-negative gaps between consecutive genes (overlaps count as 0)."""
    genes = sorted(genes)
    coded, cur_s, cur_e = 0, None, None
    for s, e, _, _ in genes:
        if cur_e is None or s > cur_e + 1:
            if cur_e is not None:
                coded += cur_e - cur_s + 1
            cur_s, cur_e = s, e
        else:
            cur_e = max(cur_e, e)
    if cur_e is not None:
        coded += cur_e - cur_s + 1
    gaps = sorted(max(b[0] - a[1] - 1, 0) for a, b in zip(genes, genes[1:]))
    if gaps:
        m = len(gaps) // 2
        spacer = gaps[m] if len(gaps) % 2 else (gaps[m - 1] + gaps[m]) / 2
    else:
        spacer = None
    switches = sum(a[2] != b[2] for a, b in zip(genes, genes[1:]))
    return {
        "n_genes": len(genes),
        "coding_density": coded / length if length else None,
        "spacer_bp_median": spacer,
        "switch_per10kb": 1e4 * switches / length if length else None,
        "rbs_frac": sum(g[3] for g in genes) / len(genes) if genes else None,
    }


def parse_gff_attrs(field):
    out = {}
    for kv in field.split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            out[k] = v
    return out


def rfam_class(desc):
    d = desc.lower()
    if "riboswitch" in d:
        return "riboswitch"
    if "intron" in d:
        return "intron"
    if "ribozyme" in d or "hammerhead" in d:
        return "ribozyme"
    if d.startswith("trna") or "tmrna" in d:
        return "trna_like"
    return "other"


def parse_cmscan(path):
    """Infernal --fmt 2 tblout (1.1.5: 28 fixed columns, the last two being model and sequence
    length, then the description). The description may contain spaces, so split on the first
    28 separators only."""
    hits = []
    with opener(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.split(None, 28)
            hits.append({"model": f[1], "rfam_acc": f[2], "seq": f[3], "start": int(f[9]),
                         "end": int(f[10]), "strand": f[11], "score": float(f[16]),
                         "evalue": f[17], "inc": f[18], "olp": f[19],
                         "description": f[28].strip() if len(f) > 28 else ""})
    # --oskip already drops hits overlapped by a better one; keep inclusion-threshold hits
    return [h for h in hits if h["inc"] == "!"]


def parse_transterm(path):
    counts, seq = Counter(), None
    with open(path) as fh:
        for line in fh:
            if line.startswith("SEQUENCE "):
                seq = line.split()[1]
            elif line.lstrip().startswith("TERM ") and seq is not None:
                counts[seq] += 1
    return counts


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", required=True, help="catalogue FASTA (original ids)")
    ap.add_argument("--genomad-summary", required=True)
    ap.add_argument("--genomad-genes", required=True)
    ap.add_argument("--checkv", required=True, help="CheckV quality_summary.tsv")
    ap.add_argument("--id-map", required=True, help="gs_id<TAB>original id of the selected genomes")
    ap.add_argument("--pharokka-gff")
    ap.add_argument("--rfam", help="cmscan --fmt 2 tblout, plain or gzipped (concatenated chunks)")
    ap.add_argument("--transterm", help="TransTermHP output")
    ap.add_argument("--prefix", default="catalog")
    a = ap.parse_args()

    seqs = read_fasta(a.fasta)
    ids = set(seqs)
    rows = {i: {"id": i, "length": len(s)} for i, s in seqs.items()}
    for i, s in seqs.items():
        s = s.upper()
        acgt = sum(s.count(b) for b in "ACGT")
        rows[i]["gc"] = (s.count("G") + s.count("C")) / acgt if acgt else None

    # geNomad: one record per catalogue id; keep the longest if several proviruses were called
    gsum = {}
    for r in read_tsv(a.genomad_summary):
        cid = catalogue_id(r["seq_name"], ids)
        if cid is None:
            continue
        if cid not in gsum or int(r["length"]) > int(gsum[cid]["length"]):
            gsum[cid] = r
    for cid, r in gsum.items():
        rows[cid].update({"genomad_called": True, "genetic_code": r["genetic_code"],
                          "topology": r["topology"], "virus_score": r["virus_score"],
                          "genomad_taxonomy": r["taxonomy"]})
    kept_names = {r["seq_name"] for r in gsum.values()}
    genes = defaultdict(list)
    for r in read_tsv(a.genomad_genes):
        seq_name = r["gene"].rsplit("_", 1)[0]
        if seq_name in kept_names:
            cid = catalogue_id(seq_name, ids)
            genes[cid].append((int(r["start"]), int(r["end"]), int(r["strand"]), r["rbs_motif"] != "None"))
    for cid, g in genes.items():
        region = int(gsum[cid]["length"])  # geNomad length = called region, not whole contig
        rows[cid].update(gene_architecture(g, region))

    for r in read_tsv(a.checkv):
        if r["contig_id"] in rows:
            rows[r["contig_id"]].update({"checkv_quality": r["checkv_quality"],
                                         "completeness": r["completeness"],
                                         "checkv_provirus": r["provirus"]})
    for i, row in rows.items():
        row["provirus"] = bool(PROVIRUS_SUFFIX.search(i)) or row.get("checkv_provirus") == "Yes" \
            or row.get("topology") == "Provirus"
        code = row.get("genetic_code")
        row["recoded"] = None if code is None else code != "11"

    gs2id = {r["gs_id"]: r["original_id"] for r in read_tsv(a.id_map)}
    for i in gs2id.values():
        rows[i]["selected"] = True
    sel = lambda gs: gs2id.get(gs)  # noqa: E731

    ann_cols = []
    if a.pharokka_gff:
        feat, phrog = defaultdict(Counter), defaultdict(Counter)
        with open(a.pharokka_gff) as fh:
            for line in fh:
                if line.startswith("##FASTA"):
                    break
                if line.startswith("#") or not line.strip():
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 9 or sel(f[0]) is None:
                    continue
                feat[sel(f[0])][f[2]] += 1
                if f[2] == "CDS":
                    fn = parse_gff_attrs(f[8]).get("function", "unknown function")
                    phrog[sel(f[0])][fn] += 1
        cats = sorted({c for v in phrog.values() for c in v})
        for i in gs2id.values():
            rows[i]["n_trna"] = feat[i]["tRNA"]
            rows[i]["n_tmrna"] = feat[i]["tmRNA"]
            rows[i]["n_crispr"] = feat[i]["repeat_region"]
            for c in cats:
                rows[i]["phrog_" + re.sub(r"\W+", "_", c).strip("_")] = phrog[i][c]
        ann_cols += ["n_trna", "n_tmrna", "n_crispr"] + ["phrog_" + re.sub(r"\W+", "_", c).strip("_") for c in cats]

    if a.rfam:
        hits = [h for h in parse_cmscan(a.rfam) if sel(h["seq"]) is not None]
        by = defaultdict(Counter)
        for h in hits:
            h["id"] = sel(h["seq"])
            h["class"] = rfam_class(h["description"])
            by[h["id"]][h["class"]] += 1
        classes = ["riboswitch", "intron", "ribozyme", "trna_like", "other"]
        for i in gs2id.values():
            for c in classes:
                rows[i]["rfam_" + c] = by[i][c]
        ann_cols += ["rfam_" + c for c in classes]
        with open(f"{a.prefix}_rfam_hits.tsv", "w", newline="") as out:
            cols = ["id", "model", "rfam_acc", "class", "start", "end", "strand", "score", "evalue", "description"]
            w = csv.DictWriter(out, cols, delimiter="\t", extrasaction="ignore")
            w.writeheader()
            w.writerows(hits)

    if a.transterm:
        tt = parse_transterm(a.transterm)
        for gs, i in gs2id.items():
            rows[i]["n_terminators"] = tt[gs]
            ng = rows[i].get("n_genes")
            rows[i]["terminators_per_gene"] = tt[gs] / ng if ng else None
        ann_cols += ["n_terminators", "terminators_per_gene"]

    base = ["id", "length", "gc", "genomad_called", "genetic_code", "recoded", "topology", "provirus",
            "virus_score", "genomad_taxonomy", "checkv_quality", "completeness", "selected",
            "n_genes", "coding_density", "spacer_bp_median", "switch_per10kb", "rbs_frac"]
    cols = base + ann_cols
    with open(f"{a.prefix}_traits.tsv", "w", newline="") as out:
        w = csv.writer(out, delimiter="\t")
        w.writerow(cols)
        for r in rows.values():
            r.setdefault("genomad_called", False)
            r.setdefault("selected", False)
            w.writerow(["NA" if r.get(c) is None else (f"{r[c]:.6g}" if isinstance(r.get(c), float) else r[c])
                        if c in r else "NA" for c in cols])
    print(f"{len(rows)} sequences, {sum(r['selected'] for r in rows.values())} selected, "
          f"{sum(1 for r in rows.values() if r['genomad_called'])} called by geNomad", file=sys.stderr)


if __name__ == "__main__":
    main()
