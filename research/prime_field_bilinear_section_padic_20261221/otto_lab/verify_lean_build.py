#!/usr/bin/env python3
"""Otto V0-certificate verifier for Lean 4 `lake build` on `lean/BilinearSection.lean`.

Reads canonical JSON `{"params": ..., "artifact": ...}` on stdin, verifies:
1. `lean/BilinearSection.lean` SHA-256 matches `artifact.bilinear_section_sha256`
2. Zero forbidden escape tokens (`sorry`, `admit`, `sorryAx`, `axiom`, `native_decide`)
3. `lake build` exits 0
4. `lake env lean BilinearSection.lean` exits 0 and reports only standard axioms
   (`propext`, `Classical.choice`, `Quot.sound`) across all 37 theorems
5. Cleans `lean/.lake` before exiting so build caches never linger in the worktree.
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

LAB = Path(__file__).resolve().parent
LEAN_DIR = LAB.parent / "lean"
LEAN_FILE = LEAN_DIR / "BilinearSection.lean"
FORBIDDEN = re.compile(r"\b(?:sorry|sorryAx|admit|axiom|native_decide)\b")
ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


def reply(status: str, detail: str) -> int:
    sys.stdout.write(json.dumps({"status": status, "detail": detail}) + "\n")
    return 0


def main() -> int:
    payload = json.loads(sys.stdin.read())
    art = payload.get("artifact", {})
    want_sha = art.get("bilinear_section_sha256")
    if not isinstance(want_sha, str) or not re.fullmatch(r"[0-9a-f]{64}", want_sha):
        return reply("reject", "artifact.bilinear_section_sha256 missing or malformed")
    if not LEAN_FILE.is_file():
        return reply("reject", "lean/BilinearSection.lean not found")

    raw = LEAN_FILE.read_bytes()
    have_sha = hashlib.sha256(raw).hexdigest()
    if have_sha != want_sha:
        return reply("reject", f"BilinearSection.lean sha256 mismatch: {have_sha} != {want_sha}")

    # Strip Lean comments before scanning for forbidden tokens
    text = raw.decode("utf-8")
    no_block = re.sub(r"/-.*?-/", " ", text, flags=re.S)
    no_comments = re.sub(r"--[^\n]*", " ", no_block)
    bad = FORBIDDEN.search(no_comments)
    if bad:
        return reply("reject", f"forbidden token {bad.group(0)!r} in BilinearSection.lean")

    env = dict(os.environ)
    home = os.path.expanduser("~")
    env["PATH"] = f"{home}/.elan/bin:{home}/.local/bin:" + env.get("PATH", "")

    try:
        p_build = subprocess.run(
            ["lake", "build"],
            cwd=str(LEAN_DIR),
            env=env,
            capture_output=True,
            text=True,
            timeout=180,
        )
        if p_build.returncode != 0:
            return reply("reject", f"lake build failed: {(p_build.stderr or p_build.stdout)[:600]}")

        p_ax = subprocess.run(
            ["lake", "env", "lean", "BilinearSection.lean"],
            cwd=str(LEAN_DIR),
            env=env,
            capture_output=True,
            text=True,
            timeout=180,
        )
        if p_ax.returncode != 0:
            return reply("reject", f"lake env lean failed: {(p_ax.stderr or p_ax.stdout)[:600]}")

        out = (p_ax.stdout + "\n" + p_ax.stderr).strip()
        if "sorry" in out:
            return reply("reject", f"compiler reported sorry: {out[:400]}")

        checked = 0
        for line in out.splitlines():
            line = line.strip()
            if not line:
                continue
            m_none = re.fullmatch(r"'([^']+)' does not depend on any axioms", line)
            m_some = re.fullmatch(r"'([^']+)' depends on axioms: \[([^\]]*)\]", line)
            if m_none:
                checked += 1
            elif m_some:
                axs = {a.strip() for a in m_some.group(2).split(",") if a.strip()}
                extra = axs - ALLOWED_AXIOMS
                if extra:
                    return reply("reject", f"{m_some.group(1)} uses disallowed axioms: {sorted(extra)}")
                checked += 1
            else:
                return reply("reject", f"unexpected Lean output line: {line[:200]}")

        if checked < 37:
            return reply("reject", f"expected >= 37 #print axioms checks, saw {checked}")
        return reply("accept", f"lake build & {checked} theorem axiom checks passed (sha256={have_sha[:12]})")
    finally:
        shutil.rmtree(LEAN_DIR / ".lake", ignore_errors=True)


if __name__ == "__main__":
    raise SystemExit(main())
