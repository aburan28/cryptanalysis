#!/usr/bin/env python3
"""Pinned V0-certificate checker verifying `lake build` and `lean DiffusiveStopping.lean`
in an isolated temporary directory so `.lake/` is never left in the Git worktree.
"""
from __future__ import annotations

import hashlib
import json
import os
import pathlib
import re
import shutil
import subprocess
import sys
import tempfile

FORBIDDEN_RE = re.compile(r"\b(?:sorry|sorryAx|admit|native_decide|axiom)\b")


def strip_lean_comments(content: str) -> str:
    out: list[str] = []
    i = 0
    depth = 0
    in_str = False
    while i < len(content):
        if depth > 0:
            if content.startswith("/-", i):
                depth += 1
                i += 2
            elif content.startswith("-/", i):
                depth -= 1
                i += 2
            else:
                i += 1
        elif in_str:
            if content[i] == "\\":
                i += 2
            elif content[i] == '"':
                in_str = False
                i += 1
            else:
                i += 1
        elif content.startswith("--", i):
            nl = content.find("\n", i)
            out.append(" ")
            i = len(content) if nl < 0 else nl
        elif content.startswith("/-", i):
            out.append(" ")
            depth = 1
            i += 2
        elif content[i] == '"':
            out.append(" ")
            in_str = True
            i += 1
        else:
            out.append(content[i])
            i += 1
    return "".join(out)


def main() -> int:
    payload = json.loads(sys.stdin.read())
    artifact = payload.get("artifact", {})
    expected_sha = artifact.get("lean_source_sha256", "")

    lab_dir = pathlib.Path(__file__).resolve().parent
    lean_dir = lab_dir.parent / "lean"
    src_file = lean_dir / "DiffusiveStopping.lean"
    if not src_file.is_file():
        print(json.dumps({"status": "reject", "detail": "DiffusiveStopping.lean missing"}))
        return 0

    actual_sha = hashlib.sha256(src_file.read_bytes()).hexdigest()
    if actual_sha != expected_sha:
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": f"sha256 mismatch: expected {expected_sha}, got {actual_sha}",
                }
            )
        )
        return 0

    code_only = strip_lean_comments(src_file.read_text(encoding="utf-8"))
    bad = FORBIDDEN_RE.search(code_only)
    if bad:
        print(json.dumps({"status": "reject", "detail": f"forbidden token {bad.group(0)}"}))
        return 0

    env = dict(os.environ)
    home = os.path.expanduser("~")
    env["PATH"] = f"{home}/.elan/bin:{home}/.local/bin:{env.get('PATH', '')}"

    with tempfile.TemporaryDirectory(prefix="otto-lake-verify-") as tmp:
        tmp_path = pathlib.Path(tmp)
        for fname in ("lean-toolchain", "lakefile.toml", "lake-manifest.json", "DiffusiveStopping.lean"):
            fp = lean_dir / fname
            if fp.is_file():
                shutil.copy2(fp, tmp_path / fname)

        build = subprocess.run(
            ["lake", "build"],
            cwd=tmp_path,
            env=env,
            capture_output=True,
            text=True,
            timeout=120,
        )
        if build.returncode != 0:
            print(
                json.dumps(
                    {
                        "status": "reject",
                        "detail": f"lake build failed: {(build.stdout + build.stderr)[-600:]}",
                    }
                )
            )
            return 0

        check = subprocess.run(
            ["lean", "DiffusiveStopping.lean"],
            cwd=tmp_path,
            env=env,
            capture_output=True,
            text=True,
            timeout=120,
        )
        out = (check.stdout + check.stderr).strip()
        if check.returncode != 0 or "sorryAx" in out:
            print(json.dumps({"status": "reject", "detail": f"lean check failed: {out[-600:]}"}))
            return 0

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": f"lake build + lean DiffusiveStopping.lean verified (sha256={actual_sha[:12]}, 0 sorry, standard axioms only)",
            }
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
