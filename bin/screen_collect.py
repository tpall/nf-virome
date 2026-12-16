#!/usr/bin/env python3
"""Gather the per-run screen tables into one table per measurement, and call carriage.

The per-run tables are keyed on the run alone. Sample metadata -- infant, day of life, case
status, day of onset -- stays in the cohort's own sample sheet and is joined on read: repeating
it on every panel row of every run would be a second copy of that sheet, free to go stale
against the first. The only metadata carried through here is what the screen itself produced.

CARRIAGE IS CALLED ON BREADTH, NOT DEPTH. Breadth is the fraction of the element's length
covered, and an element is either present in a genome or not; mean depth over a short element
rises with one repeated gene, so a depth threshold calls a shared module a carried element. The
threshold is applied here rather than in the per-run task because the reads are deleted when that
task ends: a cut made there could never be revisited, while a cut made on these tables stays a
choice. Both the call and the breadth it was made from are written out.

The subsampled table is the only one two cohorts may be set side by side, because breadth rises
with depth and cohorts differ in depth by more than tenfold. Both are collected, and which one a
question needs is stated with the question.
"""

import argparse
import collections
import csv
import sys


def read_rows(paths):
    """Read the per-run tables, taking the header from the first and checking the rest match."""
    header = None
    rows = []
    for p in paths:
        with open(p, newline="") as fh:
            r = csv.reader(fh, delimiter="\t")
            try:
                h = next(r)
            except StopIteration:
                continue
            if header is None:
                header = h
            elif h != header:
                sys.exit(f"{p}: columns {h} do not match {header}")
            rows.extend(dict(zip(header, line)) for line in r if line)
    return header, rows


def write_rows(path, header, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=header, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--breadth", nargs="*", default=[], help="per-run full-depth tables")
    ap.add_argument("--breadth-sub", nargs="*", default=[], help="per-run subsampled tables")
    ap.add_argument("--replication", nargs="*", default=[], help="per-run ori/ter tables")
    ap.add_argument("--min-breadth", type=float, default=50.0,
                    help="percent of the element covered for carriage (default 50)")
    ap.add_argument("--prefix", default="screen")
    args = ap.parse_args()

    carriage = {}

    for name, paths in (("breadth", args.breadth), ("breadth_sub", args.breadth_sub)):
        if not paths:
            continue
        header, rows = read_rows(paths)
        if not rows:
            continue
        for row in rows:
            row["carried"] = "yes" if float(row["breadth_pct"]) >= args.min_breadth else "no"
        write_rows(f"{args.prefix}.{name}.tsv", header + ["carried"], rows)
        carriage[name] = rows

    if args.replication:
        header, rows = read_rows(args.replication)
        if rows:
            write_rows(f"{args.prefix}.replication.tsv", header, rows)

    # One row per run: how many of the panel it carries, at each depth. The denominator is
    # written beside the count, because a panel that grew between two screens would otherwise
    # make the counts look comparable when they are not.
    summary = {}
    for name, rows in carriage.items():
        per_run = collections.defaultdict(lambda: [0, 0])
        for row in rows:
            cell = per_run[row["run"]]
            cell[1] += 1
            cell[0] += row["carried"] == "yes"
        for run, (carried, tried) in per_run.items():
            summary.setdefault(run, {"run": run})[f"{name}_carried"] = carried
            summary[run][f"{name}_elements_tried"] = tried

    if summary:
        cols = ["run"]
        for name in ("breadth", "breadth_sub"):
            cols += [f"{name}_carried", f"{name}_elements_tried"]
        write_rows(f"{args.prefix}.carriage_summary.tsv", cols,
                   [summary[k] for k in sorted(summary)])
        print(f"{len(summary)} runs, carriage at >= {args.min_breadth:g} % breadth",
              file=sys.stderr)


if __name__ == "__main__":
    main()
