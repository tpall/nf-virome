#!/usr/bin/env python3
"""Read each element's integration site in the references that carry it: occupied, or empty.

This is what the flank search was for. In a strain that carries the element, the two flanks sit
about one element length apart. In a strain that does not, they sit next to each other, and the
sequence left between them is the att core -- one copy, where the chromosome rejoined after
excision. An empty site is therefore the only direct read of the core: in a carrier the core is
present twice and neither copy can be told from the other, and in our own bins the core has to
be inferred from a repeat at two boundaries that are themselves uncertain.

Each reference is classified by the gap between the inner ends of the two flank alignments:

  empty_site       gap of at most --max-empty bp. The element is absent and the gap sequence is
                   the rejoined junction.
  carrier          gap within --carrier-tolerance of the element's own length.
  other_occupant   a gap too large to be empty and too far from the element's length to be this
                   element. Another element, or an insertion sequence, holds the site.
  rearranged       the flanks are on opposite strands, or in the wrong order along the subject.
                   The locus exists but is not collinear with ours, so no gap means anything.

A gap sequence that contains the att core found in our own genomes is the confirmation that the
two methods found the same site. core_in_gap reports it per reference, so a core that nothing
outside our cohort supports is visible as exactly that.
"""
import argparse
import collections
import csv
import sys


def read_fasta(path):
    seqs, name, buf = {}, None, []
    for line in open(path):
        if line.startswith(">"):
            if name:
                seqs[name] = "".join(buf).upper()
            name, buf = line[1:].strip(), []
        else:
            buf.append(line.strip())
    if name:
        seqs[name] = "".join(buf).upper()
    return seqs


def rc(s):
    return s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--panel", required=True)
    ap.add_argument("--windows", required=True, help="FASTA from fetch_references.py")
    ap.add_argument("--window-table", required=True)
    ap.add_argument("--members", required=True, help="for each element's own length")
    ap.add_argument("--att-cores", help="att_core_summary.tsv, to confirm the core in the gap")
    ap.add_argument("--max-empty", type=int, default=200,
                    help="gap at or below this is an empty site")
    ap.add_argument("--carrier-tolerance", type=float, default=0.2,
                    help="fraction of the element's length the gap may differ by")
    ap.add_argument("--out", required=True)
    ap.add_argument("--out-summary", required=True)
    a = ap.parse_args()

    # Element length: the longest copy, since a shorter copy is usually a truncated one.
    length = {}
    for r in csv.DictReader(open(a.members), delimiter="\t"):
        try:
            n = int(r["length_bp"])
        except (KeyError, ValueError):
            continue
        if n > length.get(r["element"], 0):
            length[r["element"]] = n

    core = {}
    if a.att_cores:
        for r in csv.DictReader(open(a.att_cores), delimiter="\t"):
            if r["above_chance_floor"] == "yes" and r["core"]:
                core[r["element"]] = r["core"]

    windows = {}
    for name, seq in read_fasta(a.windows).items():
        f = name.split("|")
        if len(f) >= 3:
            start = int(f[2].split("-")[0])
            windows[(f[0], f[1])] = (start, seq)

    rows = []
    for r in csv.DictReader(open(a.panel), delimiter="\t"):
        if r["selected"] != "yes":
            continue
        el, subj = r["element"], r["subject"]
        try:
            ls, le = int(r["left_sstart"]), int(r["left_send"])
            rs, re_ = int(r["right_sstart"]), int(r["right_send"])
        except (KeyError, ValueError):
            continue

        # BLAST reports a minus-strand alignment with sstart > send. The site is collinear with
        # ours only if both flanks run the same way and in the same order as in our genome.
        l_fwd, r_fwd = le >= ls, re_ >= rs
        if l_fwd != r_fwd:
            cls, gap, gapseq = "rearranged", "", ""
        else:
            if l_fwd:
                inner_l, inner_r = max(ls, le), min(rs, re_)      # ...left] gap [right...
            else:
                inner_l, inner_r = max(rs, re_), min(ls, le)
            gap = inner_r - inner_l - 1
            if gap < 0:
                cls, gapseq = "rearranged", ""
            else:
                elen = length.get(el, 0)
                if gap <= a.max_empty:
                    cls = "empty_site"
                elif elen and abs(gap - elen) <= a.carrier_tolerance * elen:
                    cls = "carrier"
                else:
                    cls = "other_occupant"
                gapseq = ""
                if cls == "empty_site":
                    w = windows.get((el, subj))
                    if w:
                        wstart, seq = w
                        i, j = inner_l - wstart + 1, inner_r - wstart
                        if 0 <= i <= j <= len(seq):
                            gapseq = seq[i:j]
                            if not l_fwd:
                                gapseq = rc(gapseq)

        c = core.get(el, "")
        rows.append({
            "element": el, "subject": subj, "species": r["species"],
            "strand": "same" if l_fwd == r_fwd else "opposite",
            "gap_bp": gap, "element_bp": length.get(el, ""),
            "class": cls, "gap_seq": gapseq,
            "core_in_gap": ("yes" if c and gapseq and (c in gapseq or rc(c) in gapseq)
                            else ("no" if c and gapseq else "")),
            "min_pident": r["min_pident"], "n_candidates": r["n_candidates"],
        })

    fields = ["element", "subject", "species", "strand", "gap_bp", "element_bp", "class",
              "gap_seq", "core_in_gap", "min_pident", "n_candidates"]
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n",
                           extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

    by_el = collections.defaultdict(list)
    for r in rows:
        by_el[r["element"]].append(r)

    with open(a.out_summary, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["element", "species", "n_references", "n_carrier", "n_empty_site",
                    "n_other_occupant", "n_rearranged", "empty_site_seq",
                    "empty_sites_agreeing", "core_confirmed"])
        for el in sorted(by_el):
            rs = by_el[el]
            cnt = collections.Counter(r["class"] for r in rs)
            empties = [r["gap_seq"] for r in rs if r["class"] == "empty_site" and r["gap_seq"]]
            agree = collections.Counter(empties)
            seq, n_agree = (agree.most_common(1)[0] if agree else ("", 0))
            w.writerow([el, rs[0]["species"], len(rs), cnt["carrier"], cnt["empty_site"],
                        cnt["other_occupant"], cnt["rearranged"], seq, n_agree,
                        "yes" if any(r["core_in_gap"] == "yes" for r in rs) else
                        ("no" if any(r["core_in_gap"] == "no" for r in rs) else "")])

    cnt = collections.Counter(r["class"] for r in rows)
    print("references read %d, %s; elements with an empty site %d"
          % (len(rows), dict(cnt),
             len({r["element"] for r in rows if r["class"] == "empty_site"})),
          file=sys.stderr)


if __name__ == "__main__":
    main()
