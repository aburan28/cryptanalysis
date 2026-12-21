#!/usr/bin/env python3
"""Prior-art search for candidate cross-math leads.

Scores a query (terms) against three local corpora:
  1. heatmap leads.json (304 records: id, label, mechanism, verdict)
  2. research/prime_ecdlp_random_math_ideas_20261218/ (idea cards)
  3. mythos-run-rho live labels (hard-coded list from the batch INDEX)

Usage: python3 prior_art.py "term1 term2 ..." [--json]
Prints the top matches per corpus with verdicts. Desk tool only.
"""
import json
import re
import sys
import unicodedata
from pathlib import Path

WT = Path("/home/adamburan/work/wt-crossmath-leadmix-20261220")
HEATMAP = Path("/home/adamburan/work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json")
RANDMAT = WT / "research/prime_ecdlp_random_math_ideas_20261218"

LIVE_LABELS = [
    "xedni function-field sections", "xedni lift alpha=3", "weak-class instrument calibration",
    "lifting with growing rank CH-L4", "S3 no-wrap closedness", "F1 unsupervised U2 character",
    "shared-coefficient membership", "construction normal forms", "quasi-quadratic p-adic height EDS",
    "root number of lift", "Gowers U3 log image", "Sherali-Adams MILP", "Cartier defect zeta",
    "bilinear section presentation", "chained x-doubling base", "Coleman E^nat coordinates",
    "Lange-Winterhof interpolation", "A7 equation-budget", "phantom points Sha[2]",
    "torsor deck period", "correlated targets subquadratic linear algebra",
    "Macaulay span CDCL propagator", "Semaev special-j IC", "isogenous model cheapest IC",
    "rho on E/Aut",
]


def norm(s: str) -> str:
    s = unicodedata.normalize("NFKD", s.lower())
    return re.sub(r"[^a-z0-9]+", " ", s).strip()


def terms(query: str):
    return [t for t in norm(query).split() if len(t) >= 3]


def score(text: str, qs) -> int:
    t = norm(text)
    return sum(1 for q in qs if q in t)


def main():
    query = sys.argv[1]
    qs = terms(query)
    if not qs:
        print("no terms"); return
    out = {"query": query, "terms": qs, "heatmap": [], "randmath": [], "live": []}

    leads = json.loads(HEATMAP.read_text())["leads"]
    recs = []
    for rec in leads:
        s = score(rec.get("label", "") + " " + rec.get("mechanism", "") + " "
                 + rec.get("why_this_verdict", ""), qs)
        if s:
            recs.append((s, rec))
    recs.sort(key=lambda x: -x[0])
    out["heatmap"] = [
        {"score": s, "id": r["id"], "label": r["label"], "verdict": r["verdict"],
         "mechanism": (r.get("mechanism") or "")[:200]}
        for s, r in recs[:8]]

    rm = []
    for f in sorted(RANDMAT.glob("*/MYTHOS_REPORT.md")):
        txt = f.read_text(errors="replace")
        for m in re.finditer(r"^#{2,3} (Card .*|C-\d\..*|[A-Z]+-\d .*|Lead \d .*|M\d .*|.*)$",
                             txt, re.M):
            s = score(m.group(1), qs)
            if s:
                rm.append((s, f.parent.name, m.group(1).strip()[:150]))
    rm.sort(key=lambda x: -x[0])
    out["randmath"] = [{"score": s, "lane": lane, "heading": h} for s, lane, h in rm[:8]]

    live = [(score(l, qs), l) for l in LIVE_LABELS]
    out["live"] = [{"score": s, "label": l} for s, l in sorted(live, key=lambda x: -x[0])
                   if s >= 1][:6]

    if "--json" in sys.argv:
        print(json.dumps(out, indent=1))
    else:
        print(f"QUERY: {query}  terms: {qs}")
        for sec in ("heatmap", "randmath", "live"):
            print(f"\n== {sec}")
            for row in out[sec]:
                print(" ", row)


if __name__ == "__main__":
    main()