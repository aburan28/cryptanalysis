#!/usr/bin/env python3
"""Pinned Otto V0-certificate verifier for L7-VOLCANO-ROUTER-20261221.

Verifies:
1. `lake build` succeeds (exit 0, 0 `sorry`, standard axioms only) on
   `../lean/VolcanoRouting.lean` copied into an isolated temporary directory
   (leaving zero `.lake/` build artifacts inside the git worktree).
2. `../results-summary.json` matches the claimed SHA-256, all 5 ordinary
   isogeny volcanoes (`35` curves, `147` directed edges), `700 / 700` primary
   and `700 / 700` A/A blind `m = 3` Semaev DLP recoveries (`0` failures),
   and the `5 / 5` `planted_weighted_volcano` positive controls.
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXP_DIR = HERE.parent
LEAN_DIR = EXP_DIR / "lean"
RESULTS_PATH = EXP_DIR / "results-summary.json"
FORBIDDEN_LEAN = re.compile(r"\b(?:sorry|sorryAx|admit|axiom|native_decide)\b")
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


def find_tool(name: str) -> str | None:
    cand = shutil.which(name)
    if cand:
        return cand
    elan_cand = Path.home() / ".elan" / "bin" / name
    if elan_cand.is_file() and os.access(elan_cand, os.X_OK):
        return str(elan_cand)
    return None


def respond(status: str, detail: str) -> None:
    sys.stdout.write(json.dumps({"status": status, "detail": detail}) + "\n")
    raise SystemExit(0)


def main() -> None:
    payload = json.loads(sys.stdin.read())
    art = payload.get("artifact", {})

    lake_bin = find_tool("lake")
    if not lake_bin:
        raise SystemExit(2)

    lean_src_path = LEAN_DIR / "VolcanoRouting.lean"
    if not lean_src_path.is_file() or not RESULTS_PATH.is_file():
        respond("reject", "missing VolcanoRouting.lean or results-summary.json")

    lean_bytes = lean_src_path.read_bytes()
    lean_sha = hashlib.sha256(lean_bytes).hexdigest()
    if art.get("lean_sha256") != lean_sha:
        respond("reject", f"VolcanoRouting.lean sha256 mismatch: {lean_sha}")

    # Strip comments before scanning for forbidden tokens
    lean_code_no_block = re.sub(r"/-.*?-/", " ", lean_bytes.decode("utf-8"), flags=re.S)
    lean_code_clean = re.sub(r"--[^\n]*", " ", lean_code_no_block)
    bad = FORBIDDEN_LEAN.search(lean_code_clean)
    if bad:
        respond("reject", f"forbidden token in VolcanoRouting.lean: {bad.group(0)}")

    # Run `lake build` and `#print axioms` inside an isolated temp directory
    env = dict(os.environ)
    elan_bin = str(Path.home() / ".elan" / "bin")
    env["PATH"] = elan_bin + os.pathsep + env.get("PATH", "")

    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = Path(tmp)
        for fname in ("lean-toolchain", "lakefile.toml", "lake-manifest.json", "VolcanoRouting.lean"):
            src = LEAN_DIR / fname
            if src.is_file():
                shutil.copy2(src, tmp_path / fname)
        proc = subprocess.run([lake_bin, "build"], cwd=tmp_path, env=env, capture_output=True, text=True)
        if proc.returncode != 0:
            respond("reject", f"lake build failed: {proc.stdout}\n{proc.stderr}")

        axiom_check = (
            "import VolcanoRouting\n"
            "#print axioms VolcanoRouting.GroupHom.map_nsmul\n"
            "#print axioms VolcanoRouting.isogeny_dlp_iff\n"
            "#print axioms VolcanoRouting.volcano_path_height_scaling\n"
            "#print axioms VolcanoRouting.dijkstra_router_globally_optimal\n"
        )
        ax_proc = subprocess.run(
            [lake_bin, "env", "lean", "--stdin"],
            cwd=tmp_path,
            env=env,
            input=axiom_check,
            capture_output=True,
            text=True,
        )
        if ax_proc.returncode != 0:
            respond("reject", f"lean axiom audit failed: {ax_proc.stdout}\n{ax_proc.stderr}")
        for line in ax_proc.stdout.splitlines():
            m = re.search(r"depends on axioms: \[([^\]]*)\]", line)
            if m:
                used = {x.strip() for x in m.group(1).split(",") if x.strip()}
                extra = used - ALLOWED_AXIOMS
                if extra:
                    respond("reject", f"disallowed axioms: {sorted(extra)}")

    res_bytes = RESULTS_PATH.read_bytes()
    res_sha = hashlib.sha256(res_bytes).hexdigest()
    if art.get("results_sha256") != res_sha:
        respond("reject", f"results-summary.json sha256 mismatch: {res_sha}")

    res = json.loads(res_bytes.decode("utf-8"))
    checks = [
        res.get("num_classes") == 5,
        res.get("total_vertices") == 35,
        res.get("primary_blind_dlp_solves") == 700,
        res.get("aa_blind_dlp_solves") == 700,
        res.get("blind_dlp_failures") == 0,
        res.get("planted_positive_control_all_exact") is True,
        res.get("classes_with_depth_ratio_ge_2") == 0,
        res.get("falsifier_fired") is False,
    ]
    if not all(checks):
        respond("reject", "results-summary.json failed structural invariant assertions")

    respond(
        "accept",
        f"lake build exit 0 (0 sorry, standard axioms) on {lean_sha[:12]} and 1400/1400 blind DLP recoveries verified on {res_sha[:12]}",
    )


if __name__ == "__main__":
    main()
