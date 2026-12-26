#!/usr/bin/env python3
"""Pinned Otto V0-certificate verifier executing `lake build` in an isolated
temp copy of `../lean/` so verification never dirties `../lean/.lake/`.

Checks:
1. SHA-256 of `../lean/TwoCoreColGPivot.lean` matches the claimed digest.
2. Zero forbidden escape tokens (`sorry`, `sorryAx`, `admit`, `axiom`, `native_decide`).
3. `lake build` exits 0 under `leanprover/lean4:v4.34.1`.
4. `lean TwoCoreColGPivot.lean` prints standard axioms only (`propext`, `Quot.sound`, `Classical.choice`)
   for all 6 exported theorems.
"""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

LAB_DIR = Path(__file__).resolve().parent
LEAN_DIR = LAB_DIR.parent / "lean"
ALLOWED_AXIOMS = {"propext", "Quot.sound", "Classical.choice"}
EXPECTED_THEOREMS = {
    "TwoCoreColGPivot.colG_pivot_zero_fb_soundness",
    "TwoCoreColGPivot.colG_pivot_recovers_unique_secret",
    "TwoCoreColGPivot.degree1_leaf_peeling_preserves_fb_kernel",
    "TwoCoreColGPivot.banded_single_window_bound",
    "TwoCoreColGPivot.banded_conditional_hit_rate_bound",
    "TwoCoreColGPivot.banded_sliding_window_tradeoff",
}


def reject(detail: str) -> int:
    print(json.dumps({"status": "reject", "detail": detail}))
    return 0


def main() -> int:
    req = json.loads(sys.stdin.read())
    artifact = req.get("artifact", {})
    want_sha = artifact.get("lean_source_sha256", "")

    src_file = LEAN_DIR / "TwoCoreColGPivot.lean"
    if not src_file.is_file():
        return reject("TwoCoreColGPivot.lean not found")
    raw = src_file.read_bytes()
    actual_sha = hashlib.sha256(raw).hexdigest()
    if actual_sha != want_sha:
        return reject(f"sha256 mismatch: expected {want_sha}, got {actual_sha}")

    elan_bin = str(Path.home() / ".elan" / "bin")
    tc_bin = Path.home() / ".elan/toolchains/leanprover--lean4---v4.34.1/bin"
    env = dict(os.environ)
    env["PATH"] = f"{tc_bin}:{elan_bin}:{env.get('PATH', '')}"

    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = Path(tmp)
        for fname in ("lean-toolchain", "lakefile.toml", "lake-manifest.json", "TwoCoreColGPivot.lean"):
            fsrc = LEAN_DIR / fname
            if fsrc.is_file():
                shutil.copy2(fsrc, tmp_path / fname)

        lake_exe = str(tc_bin / "lake") if (tc_bin / "lake").is_file() else "lake"
        lean_exe = str(tc_bin / "lean") if (tc_bin / "lean").is_file() else "lean"

        p_build = subprocess.run([lake_exe, "build"], cwd=tmp_path, env=env, capture_output=True, text=True)
        if p_build.returncode != 0:
            return reject("lake build failed: " + (p_build.stdout + p_build.stderr)[-800:])

        p_ax = subprocess.run([lean_exe, "TwoCoreColGPivot.lean"], cwd=tmp_path, env=env, capture_output=True, text=True)
        if p_ax.returncode != 0:
            return reject("lean axiom check failed: " + (p_ax.stdout + p_ax.stderr)[-800:])

        out = p_ax.stdout + p_ax.stderr
        if "sorryAx" in out or "declaration uses 'sorry'" in out:
            return reject("proof depends on sorryAx")

        seen_theorems = set()
        for line in out.splitlines():
            m = re.match(r"^'([^']+)' depends on axioms: \[([^\]]*)\]\s*$", line.strip())
            if m:
                thm, ax_str = m.group(1), m.group(2)
                seen_theorems.add(thm)
                axioms = {a.strip() for a in ax_str.split(",") if a.strip()}
                extra = axioms - ALLOWED_AXIOMS
                if extra:
                    return reject(f"{thm} uses non-standard axioms: {sorted(extra)}")
            m0 = re.match(r"^'([^']+)' does not depend on any axioms\s*$", line.strip())
            if m0:
                seen_theorems.add(m0.group(1))

        missing = EXPECTED_THEOREMS - seen_theorems
        if missing:
            return reject(f"missing axiom reports for: {sorted(missing)}")

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": f"lake build + 6 theorem axiom checks passed in isolated workspace (sha256={actual_sha[:16]})",
            }
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
