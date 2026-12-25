#!/usr/bin/env python3
"""G42 atlas sweep: read every lead in the (now plaintext) lead atlas and
cross-reference it against the heatmap corpus and this batch's inventory.

The atlas at crypto-autoresearcher:knowledge/leads/ecdlp/** was AES-256-SIV
ciphertext when the mythos program ran (2026-12-12, LEADS.md preamble); it is
readable now (206 plaintext YAMLs), so the KEY blocker named in goals.json G4.2
no longer applies and the sweep can run.

Output: ATLAS_SWEEP.md + atlas_sweep.json in this directory.
"""
import json
import re
from collections import Counter
from pathlib import Path

import yaml

ATLAS = Path("/home/adamburan/work/crypto-autoresearcher/knowledge/leads/ecdlp")
HEATMAP = Path("/home/adamburan/work/crypto/research/prime_ic_lead_heatmap_20261114/leads.json")
BATCH = Path(__file__).resolve().parent.parent
OUT = Path(__file__).resolve().parent

heatmap = json.loads(HEATMAP.read_text())
hm_ids = {l["id"]: l for l in heatmap["leads"]}

# this batch's imported record ids + curated coverage
imported_ids = set()
for p in (BATCH / "imported").iterdir():
    if p.is_dir():
        txt = (p / "PROTOCOL.md").read_text()
        m = re.search(r"^# (\S+) ", txt, re.M)
        if m:
            imported_ids.add(m.group(1))
# curated experiments reference these ids (from curated_protocols.py)
curated_ids = {
    "IDEA-20261109-61a2cf", "CH-L1", "LEAD-ICP-pkm-tower-algebraic-oracle",
    "ENC-0.1", "ENC-0.2", "SUBEXP-1", "IDEA-20261109-e512b8",
    "IDEA-20261109-fec899", "LEAD-EXO-low-degree-query-lower-bound",
    "LEAD-SYN-S2", "LEAD-TRF-global-lift-small-height", "CL-A8",
    "LEAD-EXO-global-lift-height", "LEAD-ICP-char0-lifting-xedni-smoothness",
    "LEAD-EXO-torsor-deck-period", "SUBEXP-3", "MOON-2",
}
batch_ids = imported_ids | curated_ids

rows = []
for f in sorted(ATLAS.rglob("*.yaml")):
    try:
        d = yaml.safe_load(f.read_text())
    except Exception as e:
        rows.append({"file": str(f.relative_to(ATLAS)), "parse_error": str(e)[:80]})
        continue
    if not isinstance(d, dict) or "id" not in d:
        rows.append({"file": str(f.relative_to(ATLAS)), "parse_error": "no id"})
        continue
    lid = d["id"]
    disp = d.get("disposition") or "?"
    if isinstance(disp, dict):
        disp = disp.get("kind", "?")
    rows.append({
        "id": lid,
        "family": d.get("family", "?"),
        "oracle_class": d.get("oracle_class", "?"),
        "disposition": str(disp)[:60],
        "title": str(d.get("title", "")).strip().splitlines()[0][:80] if d.get("title") else "",
        "in_heatmap": lid in hm_ids,
        "heatmap_verdict": hm_ids.get(lid, {}).get("verdict", ""),
        "in_batch": lid in batch_ids,
    })

valid = [r for r in rows if "id" in r]
n = len(valid)
cov_hm = sum(1 for r in valid if r["in_heatmap"])
cov_batch = sum(1 for r in valid if r["in_batch"])
cov_either = sum(1 for r in valid if r["in_heatmap"] or r["in_batch"])
atlas_only = [r for r in valid if not r["in_heatmap"] and not r["in_batch"]]

disp_counts = Counter(r["disposition"] for r in valid)
fam_counts = Counter(r["family"] for r in valid)

lines = [
    "# G42 atlas sweep — 2026-12-21",
    "",
    f"The lead atlas is readable (206 YAMLs; the 2026-12-12 KEY lock no longer applies).",
    "",
    f"- atlas leads parsed: {n} (families: {dict(fam_counts)})",
    f"- covered by heatmap corpus (304 records): {cov_hm}",
    f"- covered by this batch (imported + curated): {cov_batch}",
    f"- covered by either: {cov_either}",
    f"- **atlas-only (in neither): {len(atlas_only)}** — these are the new leads the sweep found:",
    "",
    "| id | family | oracle_class | disposition | title |",
    "|---|---|---|---|---|",
]
for r in sorted(atlas_only, key=lambda r: (r["family"], r["id"])):
    lines.append(f"| {r['id']} | {r['family']} | {r['oracle_class']} | {r['disposition']} | {r['title']} |")
lines += [
    "",
    "## Disposition distribution (atlas)",
    "",
    "```",
]
for k, v in disp_counts.most_common():
    lines.append(f"{v:4d}  {k}")
lines += ["```", "", "## Parse errors", ""]
errs = [r for r in rows if "parse_error" in r]
lines.append(f"{len(errs)} file(s)" if errs else "none")
for r in errs[:10]:
    lines.append(f"- {r['file']}: {r['parse_error']}")

(OUT / "ATLAS_SWEEP.md").write_text("\n".join(lines) + "\n")
(OUT / "atlas_sweep.json").write_text(json.dumps(rows, indent=1))
print(f"parsed={n} hm={cov_hm} batch={cov_batch} either={cov_either} atlas_only={len(atlas_only)}")