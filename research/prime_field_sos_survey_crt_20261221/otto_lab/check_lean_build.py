#!/usr/bin/env python3
"""Pinned Otto V0-certificate verifier checking `lake build` and standard axioms
on `../lean/SosSurveyCrt.lean` inside an isolated temporary directory so that
re-verification leaves zero `.lake/` build artifacts in the repository tree.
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

ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
HEADLINE_THEOREMS = [
    "SosSurveyCrt.sa_uniform_fools_inconsistent_parity",
    "SosSurveyCrt.even_incidence_odd_rhs_unsat",
    "SosSurveyCrt.non_wrapping_crt_unique",
    "SosSurveyCrt.second_curve_redundant_below_min",
    "SosSurveyCrt.multi_curve_product_hit_law",
]


def find_bin(name: str) -> str | None:
    elan_bin = Path.home() / ".elan" / "bin" / name
    if elan_bin.is_file() and os.access(elan_bin, os.X_OK):
        return str(elan_bin)
    return shutil.which(name)


def main() -> int:
    payload = json.loads(sys.stdin.read())
    artifact = payload.get("artifact", {})
    want_sha = artifact.get("lean_source_sha256", "")

    lab_dir = Path(__file__).resolve().parent
    lean_dir = lab_dir.parent / "lean"
    lean_src = lean_dir / "SosSurveyCrt.lean"
    if not lean_src.is_file():
        print(json.dumps({"status": "reject", "detail": "missing ../lean/SosSurveyCrt.lean"}))
        return 0

    src_bytes = lean_src.read_bytes()
    have_sha = hashlib.sha256(src_bytes).hexdigest()
    if have_sha != want_sha:
        print(json.dumps({
            "status": "reject",
            "detail": f"SosSurveyCrt.lean sha256 mismatch: have {have_sha}, want {want_sha}",
        }))
        return 0

    src_text = src_bytes.decode("utf-8")
    no_comments = re.sub(r"/-.*?-/", " ", src_text, flags=re.S)
    no_comments = re.sub(r"--[^\n]*", " ", no_comments)
    if re.search(r"\bsorry\b", no_comments):
        print(json.dumps({"status": "reject", "detail": "SosSurveyCrt.lean contains sorry token"}))
        return 0

    lake = find_bin("lake")
    lean = find_bin("lean")
    if not lake or not lean:
        return 2  # unavailable

    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = Path(tmp)
        for fname in ("lean-toolchain", "lakefile.toml", "lake-manifest.json", "SosSurveyCrt.lean"):
            shutil.copy2(lean_dir / fname, tmp_path / fname)

        env = dict(os.environ)
        elan_dir = str(Path.home() / ".elan" / "bin")
        env["PATH"] = f"{elan_dir}:{env.get('PATH', '')}"

        build = subprocess.run(
            [lake, "build"],
            cwd=tmp_path,
            env=env,
            capture_output=True,
            text=True,
            timeout=180,
        )
        if build.returncode != 0:
            print(json.dumps({
                "status": "reject",
                "detail": f"lake build failed: {(build.stdout + build.stderr)[-800:]}",
            }))
            return 0

        check_file = tmp_path / "AxiomCheck.lean"
        axiom_lines = "\n".join(f"#print axioms {thm}" for thm in HEADLINE_THEOREMS)
        check_file.write_text(src_text + "\n\n" + axiom_lines + "\n", encoding="utf-8")
        ax = subprocess.run(
            [lean, str(check_file)],
            cwd=tmp_path,
            env=env,
            capture_output=True,
            text=True,
            timeout=120,
        )
        out = (ax.stdout + ax.stderr).strip()
        if ax.returncode != 0 or "sorryAx" in out:
            print(json.dumps({
                "status": "reject",
                "detail": f"axiom inspection failed: {out[-800:]}",
            }))
            return 0

        for thm in HEADLINE_THEOREMS:
            m_none = re.search(rf"'{re.escape(thm)}' does not depend on any axioms", out)
            m_some = re.search(rf"'{re.escape(thm)}' depends on axioms: \[([^\]]*)\]", out)
            if not m_none and not m_some:
                print(json.dumps({
                    "status": "reject",
                    "detail": f"missing axiom report for {thm}",
                }))
                return 0
            if m_some:
                used = {a.strip() for a in m_some.group(1).split(",") if a.strip()}
                extra = used - ALLOWED_AXIOMS
                if extra:
                    print(json.dumps({
                        "status": "reject",
                        "detail": f"{thm} uses disallowed axioms: {sorted(extra)}",
                    }))
                    return 0

    print(json.dumps({
        "status": "accept",
        "detail": f"lake build exit 0 and 5 theorems verified on standard axioms (sha256={have_sha[:16]})",
    }))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
