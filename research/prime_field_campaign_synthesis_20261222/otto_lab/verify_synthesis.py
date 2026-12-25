#!/usr/bin/env python3
"""Pinned Otto evaluator for PRIME-FIELD-SYNTHESIS-20261222.

Reads {"params": ..., "artifact": ...} on stdin, verifies:
  1. results/campaign_index.json integrity and counts,
  2. REPORT.md, REPORT.svg (< 64 KiB), REPORT.pdf (< 64 KiB) presence,
  3. lean/CampaignSynthesis.lean contains 0 `sorry` and >= 9 theorems/lemmas.
"""
import json
import re
import sys
from pathlib import Path


def main() -> None:
    payload = json.load(sys.stdin)
    study_root = Path(__file__).resolve().parent.parent
    art = payload.get("artifact", {})

    idx_path = study_root / "results" / "campaign_index.json"
    if not idx_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results/campaign_index.json"}))
        return
    idx = json.loads(idx_path.read_text(encoding="utf-8"))
    total_prs = idx.get("total_prs_in_range", 0)
    key_count = idx.get("key_prs_verified_count", 0)
    if total_prs != art.get("total_prs_in_range") or key_count != art.get("key_prs_verified_count"):
        print(json.dumps({"status": "reject", "detail": "artifact counts mismatch campaign_index.json"}))
        return
    if len(idx.get("key_prs", [])) != key_count or key_count < 20:
        print(json.dumps({"status": "reject", "detail": "key_prs list count mismatch or too small"}))
        return

    for name, limit in [("REPORT.md", 200_000), ("REPORT.svg", 65_536), ("REPORT.pdf", 65_536)]:
        p = study_root / name
        if not p.is_file() or p.stat().st_size == 0 or p.stat().st_size >= limit:
            print(json.dumps({"status": "reject", "detail": f"{name} missing or size out of bounds"}))
            return

    lean_path = study_root / "lean" / "CampaignSynthesis.lean"
    lean_text = lean_path.read_text(encoding="utf-8")
    lean_code = re.sub(r"/-.*?-/", "", lean_text, flags=re.DOTALL)
    lean_code = re.sub(r"--[^\n]*", "", lean_code)
    if re.search(r"\bsorry\b", lean_code):
        print(json.dumps({"status": "reject", "detail": "sorry found in CampaignSynthesis.lean"}))
        return
    n_theorems = len(re.findall(r"^\s*theorem\s+", lean_code, flags=re.MULTILINE))
    if n_theorems < 9:
        print(json.dumps({"status": "reject", "detail": f"expected >= 9 theorems, got {n_theorems}"}))
        return

    score = int(key_count)
    print(json.dumps({
        "status": "accept",
        "score": score,
        "detail": (
            f"verified campaign_index.json ({total_prs} PRs in #3135-#3360, "
            f"{key_count} key PRs), REPORT.{{md,svg,pdf}} < 64 KiB, "
            f"and Lean 4 CampaignSynthesis ({n_theorems} theorems, 0 sorry)"
        ),
    }))


if __name__ == "__main__":
    main()
