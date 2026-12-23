#!/usr/bin/env python3
"""uniprot_reference_builder — decide and fetch a UniProtKB reference set
for one seed protein, using the generator/judge split from BioNym:

  - an LLM (OpenAI-compatible chat endpoint) PROPOSES candidate UniProt
    queries; it never decides which one wins.
  - deterministic gates (no model) reject degenerate candidates: empty,
    oversized, or missing the seed itself.
  - a decision model (SystemOne `jev` dialect: noul/choice/score over a
    python-assembled evidence bundle) JUDGES the survivors and picks the
    winner. It never writes query syntax.

When credentials are absent the tool degrades to gates-only mode: a
heuristic query is built from the seed header, deterministic gates still
apply, and the report is marked UNJUDGED so downstream consumers can tell.

Refusal contract: if every candidate fails gates or the judge rejects all
of them, the tool exits nonzero and writes the report anyway — a missing
reference set is safer than a wrong novelty boundary.

Data sources (recorded per project conventions):
  - UniProtKB REST API, https://rest.uniprot.org/uniprotkb/stream,
    format=fasta; sequences and headers passed through unchanged.
  - Query decisions: LLM-proposed, decision-model-judged, both recorded
    verbatim in the report output.

Credentials (bring-your-own, never hardcoded):
  LLM_BASE_URL / LLM_API_KEY / LLM_MODEL   — generator (chat completions)
  JEV_BASE_URL / TYPESAFE_API_KEY / JEV_MODEL — judge (systemone dialect)
"""
import argparse
import json
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

UNIPROT_STREAM = "https://rest.uniprot.org/uniprotkb/stream"
UNIPROT_SEARCH = "https://rest.uniprot.org/uniprotkb/search"
MAX_ENTRIES = 10000          # above this a reference set is uselessly broad
SAMPLE_SIZE = 15             # evidence-sample records fetched per candidate
JEV_TIMEOUT = 120.0


# ---------------------------------------------------------------- io -----

def read_seed(path):
    """Return (header, sequence) of the first fasta record."""
    header, seq = None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if header is not None:
                    break
                header = line[1:]
            elif header is not None:
                seq.append(line)
    if header is None:
        sys.exit(f"error: no fasta record in {path}")
    return header, "".join(seq)


def parse_seed_hints(header):
    """Extract family hints from a (typically UniProt-style) fasta header.

    UniProt header shape: db|accession|entry_name ProteinName OS=Org GN=Gene
    Everything is best-effort — missing pieces simply yield fewer hints.
    """
    hints = {"header": header, "accession": None, "protein_name": None,
             "gene": None, "organism": None}
    m = re.match(r"(?:sp|tr)\|([^|]+)\|(\S+)\s+(.*)", header)
    rest = m.group(3) if m else header
    if m:
        hints["accession"] = m.group(1)
    def field(tag):
        mm = re.search(tag + r"=(.+?)(?:\s+\w\w=|$)", rest)
        return mm.group(1).strip() if mm else None
    hints["organism"] = field("OS")
    hints["gene"] = field("GN")
    # protein name = text before the first tag, minus accession prefix
    name = re.split(r"\s+\w\w=", rest)[0].strip()
    if name and name != header.split()[0]:
        hints["protein_name"] = name
    return hints


def http_json(url, payload=None, headers=None, timeout=60.0, retries=3):
    data = json.dumps(payload).encode() if payload is not None else None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, data=data, headers=headers or {})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return json.loads(resp.read())
        except (urllib.error.URLError, urllib.error.HTTPError, TimeoutError) as e:
            if attempt == retries - 1:
                raise
            time.sleep(2 * (attempt + 1))


def uniprot_fetch(query, size):
    """Fetch up to `size` fasta records for a query, with 429 backoff.
    Returns (payload, headers, total_count). total_count is the size of
    the full result set, from /search X-Total-Results (/stream does not
    return it)."""
    params = urllib.parse.urlencode({"query": query, "format": "fasta", "size": size})
    url = f"{UNIPROT_STREAM}?{params}"
    req = urllib.request.Request(url, headers={"User-Agent": "uniprot-reference-builder/0.1"})
    for attempt in range(6):
        try:
            with urllib.request.urlopen(req, timeout=300) as resp:
                payload = resp.read().decode(errors="replace")
            break
        except urllib.error.HTTPError as e:
            if e.code != 429 or attempt == 5:
                raise
            time.sleep(10 * (attempt + 1))
    headers = [l for l in payload.splitlines() if l.startswith(">")]
    return payload, headers, uniprot_count(query)


def uniprot_count(query):
    """Result-set size without downloading records: /search size=1,
    count from X-Total-Results (absent on /stream)."""
    params = urllib.parse.urlencode({"query": query, "format": "json", "size": 1})
    url = f"{UNIPROT_SEARCH}?{params}"
    req = urllib.request.Request(url, headers={"User-Agent": "uniprot-reference-builder/0.1"})
    for attempt in range(6):
        try:
            with urllib.request.urlopen(req, timeout=60) as resp:
                return int(resp.headers.get("X-Total-Results") or 0)
        except urllib.error.HTTPError as e:
            if e.code != 429 or attempt == 5:
                raise
            time.sleep(10 * (attempt + 1))


def seed_self_match(query, accession):
    """Cheap exact check: is the seed's own entry inside the candidate's
    result set? Expressed as a conjunctive count query — 1 means yes."""
    return uniprot_count(f"(accession:{accession}) AND ({query})") == 1


# ----------------------------------------------------- deterministic gates

def gate_candidate(evidence):
    """Deterministic, model-free checks over the evidence bundle.
    Returns (pass: bool, reasons: list).

    Gates:
      1. non-empty result set
      2. below MAX_ENTRIES breadth cap
      3. seed self-inclusion: with a UniProt accession, an exact
         accession-AND query must hit; otherwise at least one sampled
         header must share a family token with the seed.
    """
    reasons = []
    n = evidence["n_entries"]
    if n == 0:
        reasons.append("empty result set")
    if n >= MAX_ENTRIES:
        reasons.append(f"too broad ({n}+ entries)")
    if evidence.get("self_match") is not None:
        if not evidence["self_match"]:
            reasons.append("seed accession absent from result set")
    else:
        blob = " ".join(evidence["sample_headers"]).lower()
        tokens = evidence.get("family_tokens") or set()
        if not (tokens and any(t in blob for t in tokens)):
            reasons.append("no family token overlap with seed in sampled headers")
    return (len(reasons) == 0), reasons


def accession_list(payload):
    return [m.group(1) for m in re.finditer(r"^>(?:sp|tr)\|([^|]+)\|", payload, re.M)]


# ------------------------------------------------------------------ llm --

def llm_propose(hints):
    """Ask the generator for 3 candidate queries of varying breadth."""
    base = os.environ.get("LLM_BASE_URL", "").rstrip("/")
    key = os.environ.get("LLM_API_KEY", "")
    model = os.environ.get("LLM_MODEL", "")
    if not (base and key and model):
        return None
    prompt = (
        "You are helping define a REFERENCE SET of already-known proteins for a "
        "homolog-discovery study. Given the seed protein metadata below, propose "
        "exactly 3 candidate UniProtKB search queries (valid UniProt search syntax) "
        "that would capture the characterized members of this protein family: one "
        "narrow, one medium, one broad. Output JSON only: "
        '{"candidates": [{"label": "narrow|medium|broad", "query": "...", "rationale": "..."}]}\n\n'
        f"Seed metadata:\n{json.dumps(hints, indent=2)}\n\n"
        "Rules: use only documented UniProt query fields (protein_name, gene, "
        "family, organism, accession, reviewed). Prefer protein_name/gene terms "
        "over free text. The query must match the seed protein's own entry."
    )
    body = {
        "model": model,
        "messages": [{"role": "user", "content": prompt}],
        "temperature": 0.2,
    }
    resp = http_json(
        f"{base}/chat/completions", payload=body,
        headers={"Authorization": f"Bearer {key}", "Content-Type": "application/json"},
        timeout=120.0,
    )
    text = resp["choices"][0]["message"]["content"]
    m = re.search(r"\{.*\}", text, re.S)
    if not m:
        return None
    try:
        parsed = json.loads(m.group(0))
        cands = parsed.get("candidates") or []
        return [c for c in cands if c.get("query")][:4] or None
    except (ValueError, AttributeError):
        return None


# Generic words that carry no family specificity — querying on these alone
# floods results (e.g. "CRISPR-associated" matches every Cas protein).
STOPWORDS = {
    "protein", "associated", "endonuclease", "family", "type", "domain",
    "containing", "putative", "probable", "predicted", "hypothetical",
    "uncharacterized", "like", "related",
}


def distinctive_name_tokens(name):
    """Rank protein-name words by family specificity: tokens bearing digits
    (cas12a, petase-like names) are nearly always family names; generic
    stopwords are dropped entirely."""
    words = re.findall(r"[A-Za-z0-9]{3,}", name)
    words = [w for w in words if w.lower() not in STOPWORDS]
    digit = [w for w in words if re.search(r"\d", w)]
    return digit or words[:2]


def heuristic_candidates(hints):
    """No-LLM fallback: build narrow + broad queries from header hints.

    Narrow: exact protein-name phrase OR gene — safe when name tokens are
    generic chemistry words (e.g. PET hydrolase) because the full phrase
    is still family-specific. Broad: distinctive token OR — captures
    spelling/annotation variants but can flood on generic tokens. Gates
    arbitrate."""
    out = []
    name = hints.get("protein_name")
    gene = hints.get("gene")
    narrow_parts, broad_parts = [], []
    if name:
        narrow_parts.append(f'(protein_name:"{name}")')
        toks = distinctive_name_tokens(name)
        if toks:
            broad_parts.append("(" + " OR ".join(f"(protein_name:{t})" for t in toks) + ")")
    if gene:
        narrow_parts.append(f"(gene:{gene})")
        broad_parts.append(f"(gene:{gene})")
    if narrow_parts:
        out.append({"label": "heuristic-narrow",
                    "query": " OR ".join(narrow_parts),
                    "rationale": "exact protein-name phrase + gene from seed header (no LLM)"})
    if broad_parts and broad_parts != narrow_parts:
        out.append({"label": "heuristic-broad",
                    "query": " OR ".join(broad_parts),
                    "rationale": "distinctive protein-name tokens + gene from seed header (no LLM)"})
    return out or None


# ------------------------------------------------------------------ jev --

def jev_ask(state, questions):
    """Minimal vendored SystemOne client (bionym jev.py contract):
    POST {base}/v1/systemone {state, model, questions} -> answers dict."""
    base = os.environ.get("JEV_BASE_URL", "https://api.typesafe.ai").rstrip("/")
    url = base if base.endswith("/v1/systemone") else f"{base}/v1/systemone"
    key = os.environ.get("TYPESAFE_API_KEY", "")
    model = os.environ.get("JEV_MODEL", "jev-latest")
    if not key:
        return None
    body = {"state": state, "model": model, "questions": questions}
    resp = http_json(
        url, payload=body,
        headers={"Authorization": f"Bearer {key}", "Content-Type": "application/json"},
        timeout=JEV_TIMEOUT,
    )
    return resp.get("answers", {})


def build_judge_questions(labels):
    criteria = {l: f"Candidate query labelled '{l}'." for l in labels}
    criteria["none"] = (
        "None of the candidates is an appropriate novelty boundary for this "
        "family — all are too narrow, too broad, or capture the wrong proteins."
    )
    questions = {
        "winner": {
            "type": "choice",
            "instructions": (
                "Which candidate UniProt query is the best REFERENCE SET of "
                "already-known/characterized proteins for the seed's family, "
                "for judging novelty of newly discovered homologs? The ideal "
                "set includes all well-characterized family members without "
                "swallowing unrelated proteins. Judge from the evidence: entry "
                "counts, sampled record headers, and seed self-inclusion."
            ),
            "criteria": criteria,
        }
    }
    for l in labels:
        questions[f"fit_{l}"] = {
            "type": "noul",
            "instructions": (
                f"Does the candidate query labelled '{l}' correctly capture the "
                f"seed protein's family — i.e. are the sampled records "
                f"predominantly bona fide characterized members of that family?"
            ),
        }
        questions[f"breadth_{l}"] = {
            "type": "score",
            "instructions": (
                f"Rate the breadth of candidate '{l}' as a novelty boundary. "
                f"1 = far too narrow (misses most known family members), "
                f"3 = appropriate, 5 = far too broad (flooded with non-family "
                f"or trivially-all-homologs entries)."
            ),
        }
    return questions


# ----------------------------------------------------------------- main --

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", required=True, help="seed protein fasta (first record used)")
    ap.add_argument("--fasta-out", required=True)
    ap.add_argument("--report-out", required=True)
    args = ap.parse_args()

    header, seq = read_seed(args.seed)
    hints = parse_seed_hints(header)

    report = {
        "seed_header": header, "hints": hints, "mode": None,
        "candidates": [], "judge": None, "winner": None, "refusal": None,
    }

    candidates = llm_propose(hints)
    mode = "llm+jev" if candidates else "gates-only"
    if not candidates:
        candidates = heuristic_candidates(hints)
    report["mode"] = mode
    if not candidates:
        report["refusal"] = "no family hints extractable from seed header and no LLM available"
        write_report(args.report_out, report)
        sys.exit("refusal: " + report["refusal"])

    # ---- evidence gathering + deterministic gates
    # Per candidate: one small sample fetch (headers for the judge +
    # result-set size from X-Total-Records) plus one cheap conjunctive
    # count query for seed self-inclusion. The full fasta is downloaded
    # only once, for the winner.
    family_tokens = set()
    if hints.get("gene"):
        family_tokens.add(hints["gene"].lower())
    if hints.get("protein_name"):
        family_tokens.update(t.lower() for t in distinctive_name_tokens(hints["protein_name"]))

    survivors = []
    for cand in candidates:
        entry = {"label": cand.get("label", "?"), "query": cand["query"],
                 "rationale": cand.get("rationale", ""), "gates": None, "n_entries": 0}
        try:
            _, sample_headers, total = uniprot_fetch(cand["query"], SAMPLE_SIZE)
            if hints.get("accession"):
                self_match = seed_self_match(cand["query"], hints["accession"])
            else:
                self_match = None
        except Exception as e:
            entry["gates"] = {"pass": False, "reasons": [f"fetch failed: {e}"]}
            report["candidates"].append(entry)
            continue
        evidence = {
            "n_entries": total,
            "self_match": self_match,
            "sample_headers": sample_headers[:SAMPLE_SIZE],
            "family_tokens": family_tokens,
        }
        entry["n_entries"] = total
        ok, reasons = gate_candidate(evidence)
        entry["gates"] = {"pass": ok, "reasons": reasons}
        entry["sample_headers"] = sample_headers[:SAMPLE_SIZE]
        entry["self_match"] = self_match
        if ok:
            survivors.append((cand, entry))
        report["candidates"].append(entry)

    if not survivors:
        report["refusal"] = "all candidates failed deterministic gates"
        write_report(args.report_out, report)
        sys.exit("refusal: " + report["refusal"])

    # ---- judge (skipped in gates-only mode)
    winner_idx = 0
    if mode == "llm+jev":
        labels = [c[1]["label"] for c in survivors]
        state = {
            "seed": hints,
            "candidates": [
                {"label": e["label"], "query": e["query"], "n_entries": e["n_entries"],
                 "sample_headers": e["sample_headers"][:8]}
                for _, e in survivors
            ],
        }
        answers = jev_ask(state, build_judge_questions(labels))
        if answers and "winner" in answers:
            report["judge"] = answers
            choice = answers["winner"].get("choice")
            if choice == "none" or choice not in labels:
                if choice == "none":
                    report["refusal"] = "judge rejected all candidates"
                    write_report(args.report_out, report)
                    sys.exit("refusal: " + report["refusal"])
                choice = labels[0]
            winner_idx = labels.index(choice)
        else:
            # judge unreachable — fall back, but say so
            report["judge"] = {"error": "no answers returned; falling back to first survivor"}
            mode = "gates-only"
            report["mode"] = mode

    winner_cand, winner_entry = survivors[winner_idx]
    report["winner"] = {"label": winner_entry["label"], "query": winner_entry["query"],
                        "n_entries": winner_entry["n_entries"],
                        "judged": report["judge"] is not None and "winner" in (report["judge"] or {})}

    try:
        winner_payload, _, _ = uniprot_fetch(winner_entry["query"], MAX_ENTRIES)
    except Exception as e:
        report["refusal"] = f"winning query fetch failed: {e}"
        write_report(args.report_out, report)
        sys.exit("refusal: " + report["refusal"])
    with open(args.fasta_out, "w") as fh:
        fh.write(winner_payload if winner_payload.endswith("\n") else winner_payload + "\n")
    write_report(args.report_out, report)
    print(f"winner: {winner_entry['label']} ({winner_entry['n_entries']} entries), mode={mode}")


def write_report(path, report):
    """Tabular decision report — one row per candidate plus a winner row."""
    with open(path, "w") as fh:
        fh.write("\t".join(["label", "query", "n_entries", "gates_pass",
                            "gate_reasons", "winner", "judged", "mode"]) + "\n")
        for c in report["candidates"]:
            fh.write("\t".join([
                c["label"], c["query"], str(c.get("n_entries", 0)),
                str((c.get("gates") or {}).get("pass", "")),
                ";".join((c.get("gates") or {}).get("reasons", [])),
                str(bool(report.get("winner") and report["winner"]["label"] == c["label"])),
                str(bool((report.get("judge") or {}).get("winner"))),
                report.get("mode") or "",
            ]) + "\n")
        if report.get("refusal"):
            fh.write(f"# REFUSAL: {report['refusal']}\n")
        if report.get("judge") and "winner" in report["judge"]:
            fh.write("# judge verdicts: " + json.dumps(report["judge"])[:2000] + "\n")


if __name__ == "__main__":
    main()
