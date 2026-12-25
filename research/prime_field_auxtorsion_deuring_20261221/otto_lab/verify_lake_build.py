#!/usr/bin/env python3
"""Pinned Otto V0-certificate verifier running `lake build` on ../lean in an
isolated TemporaryDirectory so zero `.lake/` build residue touches the repo."""
from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile

ALLOWED_AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
THEOREMS = [
    "AuxTorsionDeuring.quotient_gcd_root_iff",
    "AuxTorsionDeuring.executable_quotient_gcd_root_iff",
    "AuxTorsionDeuring.deuring_ringHom_collapse",
    "AuxTorsionDeuring.deuring_int_poly_mod_collapse",
    "AuxTorsionDeuring.frobenius_char_poly_mod_order",
    "AuxTorsionDeuring.deuring_quadratic_eigenvalue_norm_mod",
    "AuxTorsionDeuring.prime_order_mod2_nonsplit",
    "AuxTorsionDeuring.prime_order_mod3_nonsplit",
]


def find_tool(name: str) -> str | None:
    candidates = [
        shutil.which(name),
        os.path.expanduser(f"~/.elan/bin/{name}"),
    ]
    for c in candidates:
        if c and os.path.isfile(c) and os.access(c, os.X_OK):
            return c
    return None


def respond(status: str, detail: str) -> None:
    sys.stdout.write(json.dumps({"status": status, "detail": detail}))
    sys.exit(0)


def main() -> None:
    payload = json.loads(sys.stdin.read())
    artifact = payload.get("artifact", {})
    lab_dir = os.path.dirname(os.path.abspath(__file__))
    lean_src_dir = os.path.normpath(os.path.join(lab_dir, "..", "lean"))

    lean_file = os.path.join(lean_src_dir, "AuxTorsionDeuring.lean")
    if not os.path.isfile(lean_file):
        respond("reject", "missing ../lean/AuxTorsionDeuring.lean")

    with open(lean_file, "rb") as fh:
        lean_bytes = fh.read()
    actual_sha = hashlib.sha256(lean_bytes).hexdigest()
    if artifact.get("lean_source_sha256") != actual_sha:
        respond("reject", f"lean_source_sha256 mismatch: got {actual_sha}")

    text = lean_bytes.decode("utf-8")
    code_only = re.sub(r"/-.*?-/", "", text, flags=re.S)
    code_only = re.sub(r"--[^\n]*", "", code_only)
    if re.search(r"\b(?:sorry|sorryAx|admit|axiom|native_decide)\b", code_only):
        respond("reject", "forbidden sorry/admit/axiom/native_decide token in Lean code")

    lake_bin = find_tool("lake")
    if not lake_bin:
        sys.exit(2)

    env = dict(os.environ)
    elan_bin = os.path.expanduser("~/.elan/bin")
    env["PATH"] = f"{elan_bin}:{env.get('PATH', '')}"

    with tempfile.TemporaryDirectory() as tmp:
        pkg_dir = os.path.join(tmp, "lean")
        os.makedirs(pkg_dir, exist_ok=True)
        for fname in (
            "lean-toolchain",
            "lakefile.toml",
            "lake-manifest.json",
            "AuxTorsionDeuring.lean",
        ):
            src = os.path.join(lean_src_dir, fname)
            if os.path.isfile(src):
                shutil.copy2(src, os.path.join(pkg_dir, fname))

        build = subprocess.run(
            [lake_bin, "build"],
            cwd=pkg_dir,
            env=env,
            capture_output=True,
            text=True,
            timeout=300,
        )
        if build.returncode != 0:
            respond("reject", f"lake build failed: {build.stdout}\n{build.stderr}")

        axiom_script = (
            "import AuxTorsionDeuring\n"
            + "\n".join(f"#print axioms {thm}" for thm in THEOREMS)
            + "\n"
        )
        chk = subprocess.run(
            [lake_bin, "env", "lean", "--stdin"],
            cwd=pkg_dir,
            env=env,
            input=axiom_script,
            capture_output=True,
            text=True,
            timeout=120,
        )
        if chk.returncode != 0:
            respond("reject", f"axiom check failed: {chk.stdout}\n{chk.stderr}")

        for line in chk.stdout.strip().splitlines():
            m = re.search(r"depends on axioms: \[([^\]]*)\]", line)
            if m:
                used = {a.strip() for a in m.group(1).split(",") if a.strip()}
                extra = used - ALLOWED_AXIOMS
                if extra:
                    respond("reject", f"disallowed axioms: {sorted(extra)}")
            elif "does not depend on any axioms" not in line:
                respond("reject", f"unexpected axiom output: {line}")

    respond(
        "accept",
        f"lake build exit 0 and 8/8 theorems verified on standard axioms (sha256={actual_sha[:16]})",
    )


if __name__ == "__main__":
    main()
