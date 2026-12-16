#!/usr/bin/env python3
"""One row per element: does it excise, in how many libraries, and is the answer readable.

A single library saying yes is not enough. Circular reads appear from cross-mapping as readily
as from excision, and the library that gave the largest count under a combined reference gave
three under a split one. So the summary reports the libraries that could be measured at all
separately from those that show circles, and never collapses the two.

measurable counts libraries where the element has depth, because a count without depth inside the
element is an artefact of a conserved edge, not an observation of this element. Libraries flagged
that way by junction_count.py are excluded from every count here except n_libraries.
"""
import argparse
import collections
import csv


def num(x, default=0.0):
    try:
        return float(x)
    except (TypeError, ValueError):
        return default


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--counts", nargs="+", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    by_el = collections.defaultdict(list)
    for path in a.counts:
        for r in csv.DictReader(open(path), delimiter="\t"):
            by_el[r["element"]].append(r)

    with open(a.out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["element", "host_species", "n_libraries", "n_measurable",
                    "n_with_circles", "max_circles", "median_f_int", "max_f_circ",
                    "excises", "artefact_libraries"])
        for el in sorted(by_el):
            rs = by_el[el]
            artefact = [r for r in rs if "NO DEPTH INSIDE THE ELEMENT" in r["note"]]
            ok = [r for r in rs if r not in artefact and num(r["P_depth"]) > 0]
            circ = [r for r in ok if num(r["circ"]) > 0]
            f_ints = [num(r["f_int"]) for r in ok if r["f_int"]]
            # "yes" takes more than one library: one is indistinguishable from cross-mapping.
            verdict = ("yes" if len(circ) > 1 else
                       "one library only" if len(circ) == 1 else
                       "no" if ok else "not measurable")
            w.writerow([el, rs[0].get("host_species", ""), len(rs), len(ok), len(circ),
                        int(max([num(r["circ"]) for r in ok], default=0)),
                        "%.3f" % (sorted(f_ints)[len(f_ints) // 2]) if f_ints else "",
                        "%.3f" % max([num(r["f_circ"]) for r in ok], default=0.0) if ok else "",
                        verdict, len(artefact)])
    print("elements summarised: %d" % len(by_el))


if __name__ == "__main__":
    main()
