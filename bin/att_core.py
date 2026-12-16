#!/usr/bin/env python3
"""Find each element's att core: the direct repeat that attL and attR share.

An integrated prophage reads host...attL[element]attR...host, and attL and attR carry the same
short core, because the core is where site-specific recombination cut and rejoined. Excision
leaves one copy behind in the chromosome, so an assay for the empty site has to bracket the
core and not the called element edge: primers placed at a geNomad boundary read zero.

The search takes a window each side of each copy's two boundaries and reports every maximal
exact match between them. A real core appears as one match of roughly 10-40 bp close to both
boundaries. Noise appears as matches far from the boundaries, or as long matches from an IS
element or a tRNA duplicated nearby, so every candidate carries its distance from its own
boundary and nothing is reported as the answer on length alone.

Two numbers decide what the search can see, and both are measured rather than chosen:

  --window  has to cover how wrong the boundary is. On copies where the true boundary is
            known, the called start sits up to 1,002 bp inside the element, so a 600 bp window
            cannot reach a core that far in. Widening costs specificity, which is why the
            offsets are reported per candidate.
  --min-core is the floor below which a match says nothing: two random windows of this size
            share 8 to 12 bp, so --chance-floor marks the length at which a repeat starts to
            be evidence. Shorter candidates are kept in the table and flagged, not dropped,
            because an element with only chance-level repeats is a different statement from an
            element nothing was searched for.

This runs on the genomes, not on the catalogue: the core sits in the host sequence flanking the
element, which a trimmed element no longer carries.

Candidates are found per copy and then summarised per element, because copies of one element in
different genomes are independent looks at the same site. A core that the copies agree on is
evidence; one that a single copy shows is a candidate.
"""
import argparse
import collections
import csv
import gzip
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


def shared_runs(left, right, seed, min_core):
    """Every maximal exact match of at least min_core between the two windows."""
    index = collections.defaultdict(list)
    for i in range(len(left) - seed + 1):
        index[left[i:i + seed]].append(i)
    seen, out = set(), []
    for j in range(len(right) - seed + 1):
        for i in index.get(right[j:j + seed], ()):
            a, b = i, j
            while a > 0 and b > 0 and left[a - 1] == right[b - 1]:
                a -= 1
                b -= 1
            a2, b2 = i + seed, j + seed
            while a2 < len(left) and b2 < len(right) and left[a2] == right[b2]:
                a2 += 1
                b2 += 1
            if (a, b, a2) in seen:
                continue
            seen.add((a, b, a2))
            if a2 - a >= min_core:
                out.append((a2 - a, a, b, left[a:a2]))
    out.sort(key=lambda t: -t[0])
    kept = []
    for L, a, b, s in out:
        # drop a match contained in a longer one at the same place
        if any(s in ks and L < kl for kl, _, _, ks in kept):
            continue
        kept.append((L, a, b, s))
    return kept


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--members", required=True)
    ap.add_argument("--genomes", nargs="+", required=True,
                    help="FASTA of the genomes the elements were called in, contigs named <bin>~<contig>")
    ap.add_argument("--window", type=int, default=1200)
    ap.add_argument("--min-core", type=int, default=8)
    ap.add_argument("--chance-floor", type=int, default=13)
    ap.add_argument("--seed", type=int, default=8)
    ap.add_argument("--max-report", type=int, default=4)
    ap.add_argument("--out-candidates", required=True)
    ap.add_argument("--out-summary", required=True)
    a = ap.parse_args()

    rows = list(csv.DictReader(open(a.members), delimiter="\t"))
    # The genomes carry <bin>~<contig>; the members table keeps the two apart.
    key_of = {}
    for r in rows:
        key_of[r["seq_name"]] = ("%s~%s" % (r["bin"], r["contig"])) if r["bin"] else r["contig"]
    wanted = set(key_of.values())

    seqs = {}
    for path in a.genomes:
        seqs.update(load_fasta(path, wanted))

    cand = []
    missing = 0
    for r in rows:
        s = seqs.get(key_of[r["seq_name"]])
        if not s:
            missing += 1
            continue
        start, end = int(r["start"]) - 1, int(r["end"])      # 1-based inclusive -> 0-based half-open
        # The two windows must not overlap. An element shorter than twice the window would
        # otherwise have its own middle in both, and the overlap is identical to itself: the
        # search then returns a match hundreds of bp long that is the element, not a core.
        mid = (start + end) // 2
        lo = max(0, start - a.window)
        hi = min(len(s), end + a.window)
        left_hi = min(start + a.window, mid)
        right_lo = max(end - a.window, mid)
        if left_hi <= lo or hi <= right_lo:
            continue
        left = s[lo:left_hi]
        right = s[right_lo:hi]
        loff, roff = lo, right_lo
        for L, i, j, core in shared_runs(left, right, a.seed, a.min_core)[:a.max_report]:
            dl = (loff + i) - start
            dr = (roff + j) - end
            cand.append({
                "element": r["element"], "seq_name": r["seq_name"],
                "bin": r["bin"], "contig": r["contig"],
                "elem_start": start + 1, "elem_end": end,
                "core_len": L, "core": core,
                "left_copy_pos": loff + i + 1, "right_copy_pos": roff + j + 1,
                "offset_from_start": dl, "offset_from_end": dr,
                "boundary_error_bp": abs(dl) + abs(dr),
                "above_chance_floor": "yes" if L >= a.chance_floor else "no",
            })

    with open(a.out_candidates, "w", newline="") as fh:
        fields = ["element", "seq_name", "bin", "contig", "elem_start", "elem_end",
                  "core_len", "core", "left_copy_pos", "right_copy_pos",
                  "offset_from_start", "offset_from_end", "boundary_error_bp",
                  "above_chance_floor"]
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(cand)

    # Per element: a candidate at or above the chance floor first, then the one the most copies
    # agree on, then the longest, and only then the closest to both boundaries.
    #
    # Proximity cannot lead. Where a called boundary is 1,002 bp inside the element the true
    # core is 1,002 bp away from it, and a chance-level 11 bp repeat sitting on the called edge
    # is nearer than the core every time. Length cannot lead either, because an IS element or a
    # duplicated tRNA near the element is longer than any core; those are left in the candidate
    # table with their offsets, which is where a reader checks them.
    by_el = collections.defaultdict(list)
    for c in cand:
        by_el[c["element"]].append(c)
    copies = collections.Counter(r["element"] for r in rows)

    n_called = 0
    with open(a.out_summary, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["element", "copies", "copies_searched", "core_len", "core",
                    "copies_agreeing", "median_boundary_error_bp", "above_chance_floor"])
        for el in sorted(copies):
            cs = by_el.get(el, [])
            searched = len({c["seq_name"] for c in cs})
            if not cs:
                w.writerow([el, copies[el], searched, 0, "", 0, "", "no"])
                continue
            agree = collections.Counter()
            for c in cs:
                agree[c["core"]] += 1
            best = sorted(
                agree,
                key=lambda core: (0 if len(core) >= a.chance_floor else 1,
                                  -agree[core],
                                  -len(core),
                                  min(c["boundary_error_bp"] for c in cs if c["core"] == core))
            )[0]
            errs = sorted(c["boundary_error_bp"] for c in cs if c["core"] == best)
            med = errs[len(errs) // 2]
            above = "yes" if len(best) >= a.chance_floor else "no"
            n_called += 1 if above == "yes" else 0
            w.writerow([el, copies[el], searched, len(best), best,
                        agree[best], med, above])

    print("copies searched %d, copies with no genome sequence %d, candidates %d, "
          "elements with a core above the chance floor %d of %d"
          % (len(rows) - missing, missing, len(cand), n_called, len(copies)),
          file=sys.stderr)


if __name__ == "__main__":
    main()
