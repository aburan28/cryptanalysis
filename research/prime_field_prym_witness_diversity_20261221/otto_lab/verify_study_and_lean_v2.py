#!/usr/bin/env python3
"""Pinned Otto V0-certificate verifier (v2, comment-aware):
1. Type-checks `../lean/PrymWitnessRank.lean` directly via Lean 4.34.1 without creating `.lake/`
   and rejects if Lean emits any `declaration uses 'sorry'` warning or nonzero exit code.
2. Verifies all structural & falsifier invariants in `../results-summary.json`.
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

LAB_DIR = Path(__file__).resolve().parent
STUDY_DIR = LAB_DIR.parent
LEAN_FILE = STUDY_DIR / "lean" / "PrymWitnessRank.lean"
RESULTS_FILE = STUDY_DIR / "results-summary.json"


def find_lean() -> str | None:
    candidates = [
        os.environ.get("OTTO_LEAN_BIN"),
        str(Path.home() / ".elan/toolchains/leanprover--lean4---v4.34.1/bin/lean"),
        shutil.which("lean"),
        str(Path.home() / ".elan/bin/lean"),
    ]
    for c in candidates:
        if c and os.path.isfile(c) and os.access(c, os.X_OK):
            return c
    return None


def strip_lean_comments(src: str) -> str:
    no_block = re.sub(r"/-.*?-/", " ", src, flags=re.S)
    return re.sub(r"--[^\n]*", " ", no_block)


def main() -> int:
    payload = json.loads(sys.stdin.read())
    artifact = payload.get("artifact", {})

    if not LEAN_FILE.is_file() or not RESULTS_FILE.is_file():
        print(json.dumps({"status": "reject", "detail": "missing lean or results-summary.json"}))
        return 0

    lean_sha = hashlib.sha256(LEAN_FILE.read_bytes()).hexdigest()
    res_sha = hashlib.sha256(RESULTS_FILE.read_bytes()).hexdigest()
    if artifact.get("lean_sha256") != lean_sha:
        print(json.dumps({"status": "reject", "detail": f"lean_sha256 mismatch: {lean_sha}"}))
        return 0
    if artifact.get("results_sha256") != res_sha:
        print(json.dumps({"status": "reject", "detail": f"results_sha256 mismatch: {res_sha}"}))
        return 0

    code_only = strip_lean_comments(LEAN_FILE.read_text(encoding="utf-8"))
    if re.search(r"\b(?:sorry|sorryAx|admit|native_decide)\b", code_only):
        print(json.dumps({"status": "reject", "detail": "PrymWitnessRank.lean code contains forbidden token"}))
        return 0

    lean_bin = find_lean()
    if not lean_bin:
        return 1
    proc = subprocess.run([lean_bin, str(LEAN_FILE)], capture_output=True, text=True, timeout=180)
    combined = (proc.stdout or "") + "\n" + (proc.stderr or "")
    if proc.returncode != 0 or "declaration uses 'sorry'" in combined:
        print(json.dumps({"status": "reject", "detail": f"lean check failed: {combined[:500]}"}))
        return 0

    data = json.loads(RESULTS_FILE.read_text(encoding="utf-8"))
    checks = [
        data.get("study_id") == "PRYM-WITNESS-RELATION-DIVERSITY-20261221",
        data.get("total_naive_attempts", 0) >= 4_400_000,
        data.get("all_naive_rank_le_half_b_minus_1") is True,
        data.get("all_naive_parity_zero") is True,
        data.get("all_naive_identifiable_zero") is True,
        data.get("all_positive_controls_passed") is True,
        data.get("blind_prym_recoveries") == 48,
        data.get("blind_s3_recoveries") == 48,
        data.get("blind_rho_recoveries") == 48,
        data.get("total_blind_instances") == 48,
        data.get("total_rho_two_cycles") == 0,
        data.get("rungs_p_ge_1009_where_prym_beats_s3_or_rho") == 0,
        data.get("falsifier_fired") is False,
        len(data.get("cells", [])) == 24,
    ]
    if not all(checks):
        print(json.dumps({"status": "reject", "detail": "results-summary.json invariant check failed"}))
        return 0

    print(json.dumps({
        "status": "accept",
        "detail": f"PrymWitnessRank.lean kernel-checked (exit 0, 0 sorry) and all 24x2 study invariants verified (lean={lean_sha[:12]}, results={res_sha[:12]})"
    }))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
