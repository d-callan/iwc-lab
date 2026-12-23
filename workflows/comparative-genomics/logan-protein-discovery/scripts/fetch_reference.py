#!/usr/bin/env python3
"""Fetch a canonical reference-protein fasta from UniProt for use as the
workflow's "Reference proteins" input.

Source:  UniProt Knowledgebase REST API (https://rest.uniprot.org)
Format:  FASTA, one record per UniProtKB entry matching the query
Transforms applied (all documented here, none elsewhere):
  - sequences are written as-is (UniProt canonical isoform, no filtering)
  - record headers are UniProt's own, unchanged
  - the query is passed verbatim to the UniProtKB search syntax; use the
    query builder at https://www.uniprot.org/ to develop it, then paste here

What counts as "known" is a scientific decision per family. Suggested
queries as starting points (review before use):
  Cas12a:  (protein_name:cas12a) AND (reviewed:true)
  PETase:  (gene:petase) OR (protein_name:"poly(ethylene terephthalate) hydrolase")
Broaden or narrow deliberately; the resulting fasta IS the novelty boundary.

Usage:
  python3 fetch_reference.py --query '(protein_name:cas12a) AND (reviewed:true)' \
      --out cas12a_reference.fasta
"""
import argparse
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

API = "https://rest.uniprot.org/uniprotkb/stream"


def fetch(query, out_path, max_entries):
    params = urllib.parse.urlencode({
        "query": query,
        "format": "fasta",
        "size": max_entries,
    })
    url = f"{API}?{params}"
    req = urllib.request.Request(url, headers={"User-Agent": "iwc-lab-logan-workflow/0.2"})
    # UniProt rate-limits bursts with HTTP 429 and asks clients to back off
    # (https://www.uniprot.org/help/api); retry with exponential backoff.
    payload = None
    for attempt in range(6):
        try:
            with urllib.request.urlopen(req, timeout=300) as resp:
                payload = resp.read()
            break
        except urllib.error.HTTPError as e:
            if e.code != 429 or attempt == 5:
                raise
            wait = 10 * (attempt + 1)
            print(f"rate-limited (429), retrying in {wait}s ...", file=sys.stderr)
            time.sleep(wait)
    if not payload.startswith(b">"):
        sys.exit(f"error: UniProt returned no FASTA for query: {query}\n"
                 f"first bytes: {payload[:200]!r}")
    n = payload.count(b"\n>") + 1
    with open(out_path, "wb") as fh:
        fh.write(payload)
    print(f"wrote {n} entries to {out_path}", file=sys.stderr)
    if n >= max_entries:
        print(f"WARNING: hit --max-entries cap ({max_entries}); the query may match "
              f"more records. Raise the cap or narrow the query.", file=sys.stderr)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--query", required=True,
                    help="UniProtKB search syntax query, verbatim")
    ap.add_argument("--out", required=True, help="output fasta path")
    ap.add_argument("--max-entries", type=int, default=10000)
    args = ap.parse_args()
    fetch(args.query, args.out, args.max_entries)


if __name__ == "__main__":
    main()
