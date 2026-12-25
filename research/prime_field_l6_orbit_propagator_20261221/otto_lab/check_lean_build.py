#!/usr/bin/env python3
"""Otto V0-certificate verifier running `lake build` and axiom checks on `../lean`
inside an ephemeral directory so `lean/.lake/` is never left in the working tree."""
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

ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
FORBIDDEN = re.compile(r"\b(?:sorry|admit|sorryAx|native_decide|axiom)\b")


def respond(status: str, detail: str) -> int:
    sys.stdout.write(json.dumps({"status": status, "detail": detail}) + "\n")
    return 0


def main() -> int:
    payload = json.loads(sys.stdin.read())
    artifact = payload.get("artifact", {})
    expected_sha = artifact.get("lean_source_sha256", "")
    expected_theorems = artifact.get("expected_theorem_count", 20)

    lab_dir = Path(__file__).resolve().parent
    lean_dir = (lab_dir.parent / "lean").resolve()
    lean_file = lean_dir / "EquivariantPropagator.lean"
    if not lean_file.is_file():
        return respond("reject", "EquivariantPropagator.lean missing")

    raw = lean_file.read_bytes()
    actual_sha = hashlib.sha256(raw).hexdigest()
    if actual_sha != expected_sha:
        return respond(
            "reject",
            f"SHA-256 mismatch: expected {expected_sha[:16]}, got {actual_sha[:16]}",
        )

    text = raw.decode("utf-8")
    # Strip comments before scanning for forbidden tokens
    stripped_lines = [
        ln.split("--")[0] for ln in re.sub(r"/-.*?-/", " ", text, flags=re.S).splitlines()
    ]
    if FORBIDDEN.search("\n".join(stripped_lines)):
        return respond("reject", "forbidden proof token detected in Lean source")

    elan_bin = str(Path.home() / ".elan" / "bin")
    env = dict(os.environ)
    env["PATH"] = f"{elan_bin}:{env.get('PATH', '')}"
    lake = shutil.which("lake", path=env["PATH"])
    if not lake:
        sys.exit(2)

    with tempfile.TemporaryDirectory(prefix="l6-otto-lake-") as tmp:
        tmp_path = Path(tmp)
        for name in (
            "lean-toolchain",
            "lakefile.toml",
            "lake-manifest.json",
            "EquivariantPropagator.lean",
        ):
            src = lean_dir / name
            if src.is_file():
                shutil.copy2(src, tmp_path / name)

        build = subprocess.run(
            [lake, "build"],
            cwd=tmp_path,
            env=env,
            capture_output=True,
            text=True,
            timeout=180,
        )
        if build.returncode != 0:
            return respond("reject", f"lake build failed: {build.stdout}\n{build.stderr}")

        ax_check = subprocess.run(
            [lake, "env", "lean", "EquivariantPropagator.lean"],
            cwd=tmp_path,
            env=env,
            capture_output=True,
            text=True,
            timeout=180,
        )
        if ax_check.returncode != 0:
            return respond("reject", f"lean axiom check failed: {ax_check.stderr}")

        combined = ax_check.stdout + "\n" + ax_check.stderr
        none_lines = re.findall(
            r"^'([^']+)' does not depend on any axioms$", combined, re.M
        )
        some_lines = re.findall(
            r"^'([^']+)' depends on axioms: \[([^\]]*)\]$", combined, re.M
        )
        total_checked = len(none_lines) + len(some_lines)
        if total_checked != expected_theorems:
            return respond(
                "reject",
                f"expected {expected_theorems} axiom reports, got {total_checked}",
            )
        for thm, ax_str in some_lines:
            used = {a.strip() for a in ax_str.split(",") if a.strip()}
            if not (used <= ALLOWED_AXIOMS):
                return respond("reject", f"disallowed axioms on {thm}: {sorted(used)}")

    return respond(
        "accept",
        f"lake build succeeded; {total_checked} theorems verified with standard axioms only",
    )


if __name__ == "__main__":
    raise SystemExit(main())
