#!/usr/bin/env python3
"""Search one host species' public sequence for the flanks of that species' elements.

The search runs at NCBI and nothing is downloaded to perform it, which is the whole point: a
species holds thousands of strains -- 470,418 Escherichia coli assemblies, 10,336 of them
complete -- and only the ones that share an element's integration site are worth fetching. The
flank is the query, so the panel selects itself and the fetch happens afterwards.

This drives NCBI's BLAST URL API directly rather than `blastn -remote`. The command-line client
failed outright on one cluster and then hung past ten minutes on the retry, with no result and
no diagnosis available from this side; the URL API is the documented interface, needs only
HTTPS, and leaves submission, polling and retry under local control where they can be made
polite and resumable.

Politeness, per NCBI's usage guidelines for this API: polling no more often than every --poll
seconds and a tool name on every request. No email address is sent.

An API key raises the rate NCBI allows, and is read from NCBI_API_KEY or NCBI_APIKEY in the
environment -- never from an argument, so it cannot reach a command line, a process listing or a
saved task script. It is sent to NCBI and to nowhere else, and never printed, not even in an
error message.

Output is BLAST tabular with the same columns the rest of the pipeline reads, so a result from
here and a result from a local blastn are interchangeable.
"""
import argparse
import re
import sys
import time
import os
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

URL = "https://blast.ncbi.nlm.nih.gov/Blast.cgi"
TOOL = "nf-virome"


def api_key():
    for name in ("NCBI_API_KEY", "NCBI_APIKEY"):
        v = (os.environ.get(name) or "").strip()
        if v:
            return v
    return None


def with_key(params):
    k = api_key()
    if k:
        params = dict(params, api_key=k)
    return params
FIELDS = ["qseqid", "sseqid", "pident", "length", "qlen", "slen",
          "qstart", "qend", "sstart", "send", "evalue", "bitscore", "stitle"]


def post(params, timeout):
    data = urllib.parse.urlencode(with_key(params)).encode()
    req = urllib.request.Request(URL, data=data, headers={"User-Agent": TOOL})
    with urllib.request.urlopen(req, timeout=timeout) as fh:
        return fh.read().decode("utf-8", "replace")


def get(params, timeout):
    req = urllib.request.Request(URL + "?" + urllib.parse.urlencode(with_key(params)),
                                 headers={"User-Agent": TOOL})
    with urllib.request.urlopen(req, timeout=timeout) as fh:
        return fh.read().decode("utf-8", "replace")


def submit(query, database, entrez_query, hitlist, timeout):
    params = {
        "CMD": "Put", "PROGRAM": "blastn", "MEGABLAST": "on",
        "DATABASE": database, "QUERY": query,
        "HITLIST_SIZE": str(hitlist), "FORMAT_TYPE": "XML", "TOOL": TOOL,
    }
    if entrez_query:
        params["ENTREZ_QUERY"] = entrez_query
    body = post(params, timeout)
    m = re.search(r"^\s*RID = (\S+)", body, re.M)
    if not m:
        said = body[:400].replace("\n", " ")
        k = api_key()
        if k:
            said = said.replace(k, "<api key>")
        raise RuntimeError("no RID returned; NCBI said: %s" % said)
    return m.group(1)


def wait(rid, poll, limit, timeout):
    waited = 0
    while True:
        time.sleep(poll)
        waited += poll
        body = get({"CMD": "Get", "FORMAT_OBJECT": "SearchInfo", "RID": rid, "TOOL": TOOL},
                   timeout)
        status = re.search(r"Status=(\w+)", body)
        status = status.group(1) if status else "UNKNOWN"
        if status == "READY":
            hits = re.search(r"ThereAreHits=(\w+)", body)
            return hits.group(1) == "yes" if hits else True
        if status in ("FAILED", "UNKNOWN"):
            raise RuntimeError("search %s after %ds (RID %s)" % (status, waited, rid))
        if waited >= limit:
            raise RuntimeError("search still %s after %ds (RID %s)" % (status, waited, rid))


def fetch(rid, timeout):
    return get({"CMD": "Get", "FORMAT_TYPE": "XML", "RID": rid, "TOOL": TOOL}, timeout)


def to_tabular(xml_text):
    """BLAST XML -> the tabular columns the pipeline reads. One row per HSP."""
    rows = []
    root = ET.fromstring(xml_text)
    for it in root.iter("Iteration"):
        qid = (it.findtext("Iteration_query-def") or "").split()[0]
        qlen = it.findtext("Iteration_query-len") or "0"
        for hit in it.iter("Hit"):
            acc = hit.findtext("Hit_accession") or hit.findtext("Hit_id") or ""
            slen = hit.findtext("Hit_len") or "0"
            stitle = (hit.findtext("Hit_def") or "").replace("\t", " ")
            for hsp in hit.iter("Hsp"):
                ident = int(hsp.findtext("Hsp_identity") or 0)
                alen = int(hsp.findtext("Hsp_align-len") or 0)
                pident = (100.0 * ident / alen) if alen else 0.0
                rows.append([
                    qid, acc, "%.3f" % pident, str(alen), qlen, slen,
                    hsp.findtext("Hsp_query-from") or "", hsp.findtext("Hsp_query-to") or "",
                    hsp.findtext("Hsp_hit-from") or "", hsp.findtext("Hsp_hit-to") or "",
                    hsp.findtext("Hsp_evalue") or "", hsp.findtext("Hsp_bit-score") or "",
                    stitle,
                ])
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--query", required=True, help="FASTA of one species' flanks")
    ap.add_argument("--out", required=True)
    ap.add_argument("--database", default="core_nt")
    ap.add_argument("--entrez-query", default="")
    ap.add_argument("--hitlist", type=int, default=500)
    ap.add_argument("--poll", type=int, default=30)
    ap.add_argument("--limit", type=int, default=3600, help="seconds to wait for one search")
    ap.add_argument("--timeout", type=int, default=180, help="seconds per HTTP request")
    ap.add_argument("--attempts", type=int, default=3)
    a = ap.parse_args()

    print("api key: %s" % ("yes" if api_key() else "no"), file=sys.stderr)
    query = open(a.query).read()
    if not query.strip():
        open(a.out, "w").close()
        print("empty query, nothing searched", file=sys.stderr)
        return

    last = None
    for attempt in range(1, a.attempts + 1):
        try:
            rid = submit(query, a.database, a.entrez_query, a.hitlist, a.timeout)
            print("RID %s (attempt %d)" % (rid, attempt), file=sys.stderr)
            if not wait(rid, a.poll, a.limit, a.timeout):
                open(a.out, "w").close()
                print("search finished with no hits", file=sys.stderr)
                return
            rows = to_tabular(fetch(rid, a.timeout))
            with open(a.out, "w") as fh:
                fh.write("".join("\t".join(r) + "\n" for r in rows))
            print("%d HSP rows" % len(rows), file=sys.stderr)
            return
        except Exception as exc:                      # network, NCBI, or parse
            last = exc
            print("attempt %d failed: %s" % (attempt, exc), file=sys.stderr)
            if attempt < a.attempts:
                time.sleep(60 * attempt)
    raise SystemExit("all %d attempts failed; last: %s" % (a.attempts, last))


if __name__ == "__main__":
    main()
