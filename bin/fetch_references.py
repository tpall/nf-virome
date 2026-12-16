#!/usr/bin/env python3
"""Fetch only the site, not the genome.

The panel can run to tens of thousands of sequences across a catalogue, and these are bacterial
chromosomes of three to five megabases each. Downloading them would be terabytes for a question
that concerns a few kilobases per sequence: where the two flanks landed, and what lies between
them.

The flank search already reported those coordinates, so each reference enters as a window --
the span from the outer end of one flank alignment to the outer end of the other, plus a
margin. That is a few kb instead of a few Mb, and it is the whole of what the site analysis
reads.

Windows are fetched through E-utilities, which is where an NCBI API key earns its keep: it
raises the allowed rate from 3 to 10 requests a second. The key is read from NCBI_API_KEY or
NCBI_APIKEY in the environment, never from an argument, and goes to NCBI and nowhere else.

A window that cannot be fetched is skipped and counted, not retried forever: one missing
reference costs one observation of the site, while a stalled run costs all of them.
"""
import argparse
import collections
import csv
import os
import sys
import time
import urllib.parse
import urllib.request

EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
TOOL = "nf-virome"


def api_key():
    for name in ("NCBI_API_KEY", "NCBI_APIKEY"):
        v = (os.environ.get(name) or "").strip()
        if v:
            return v
    return None


def fetch_window(acc, start, stop, timeout, key):
    params = {"db": "nuccore", "id": acc, "rettype": "fasta", "retmode": "text",
              "seq_start": str(start), "seq_stop": str(stop), "tool": TOOL}
    if key:
        params["api_key"] = key
    req = urllib.request.Request(EFETCH, data=urllib.parse.urlencode(params).encode(),
                                 headers={"User-Agent": TOOL})
    with urllib.request.urlopen(req, timeout=timeout) as fh:
        return fh.read().decode("utf-8", "replace")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--panel", required=True)
    ap.add_argument("--margin", type=int, default=3000,
                    help="bp added each side of the span the two flanks cover")
    ap.add_argument("--max-window", type=int, default=200000,
                    help="a span wider than this is not a site; the flanks landed far apart")
    ap.add_argument("--rate", type=float, default=0.0,
                    help="seconds between requests; 0 picks 0.11 with an API key, 0.34 without")
    ap.add_argument("--timeout", type=int, default=120)
    ap.add_argument("--out-fasta", required=True)
    ap.add_argument("--out-table", required=True)
    a = ap.parse_args()

    key = api_key()
    delay = a.rate if a.rate > 0 else (0.11 if key else 0.34)
    print("api key: %s, %.2fs between requests" % ("yes" if key else "no", delay),
          file=sys.stderr)

    rows = [r for r in csv.DictReader(open(a.panel), delimiter="\t")
            if r["selected"] == "yes"]

    windows = {}
    skipped = collections.Counter()
    for r in rows:
        try:
            coords = [int(r[k]) for k in ("left_sstart", "left_send",
                                          "right_sstart", "right_send")]
        except (KeyError, ValueError):
            skipped["no coordinates"] += 1
            continue
        lo, hi = min(coords), max(coords)
        if hi - lo > a.max_window:
            skipped["flanks too far apart"] += 1
            continue
        start, stop = max(1, lo - a.margin), hi + a.margin
        # One window per (subject, span): two elements rarely share one, but when they do the
        # sequence is fetched once.
        windows.setdefault((r["subject"], start, stop), []).append(r["element"])

    out = open(a.out_fasta, "w")
    tab = csv.writer(open(a.out_table, "w", newline=""), delimiter="\t", lineterminator="\n")
    tab.writerow(["element", "subject", "window_start", "window_stop", "window_bp", "status"])

    ok = 0
    for (acc, start, stop), elements in sorted(windows.items()):
        text, status = "", "ok"
        for attempt in (1, 2, 3):
            try:
                text = fetch_window(acc, start, stop, a.timeout, key)
                break
            except Exception as exc:
                status = "failed: %s" % type(exc).__name__
                time.sleep(delay * 10 * attempt)
        if text.startswith(">"):
            body = "".join(text.split("\n", 1)[1:])
            # One record per (element, subject): the site analysis is keyed on the pair, and the
            # same window serving two elements must not collide on one name.
            for el in sorted(set(elements)):
                out.write(">%s|%s|%d-%d\n%s\n" % (el, acc, start, stop, body))
            ok += 1
            status = "ok"
        else:
            status = status if status != "ok" else "empty response"
        for el in sorted(set(elements)):
            tab.writerow([el, acc, start, stop, stop - start + 1, status])
        time.sleep(delay)

    out.close()
    print("windows requested %d, fetched %d, skipped %s"
          % (len(windows), ok, dict(skipped)), file=sys.stderr)


if __name__ == "__main__":
    main()
