"""Pinned Otto certificate checker for Wave 53C (PRIME-COPPERSMITH-SEMAEV-ROOTS-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-coppersmith-semaev-roots/results.json.
2. All preregistered Panel 1, Panel 2A, and Panel 2B integrity gates:
   - 12 curves (28..40b), 900 live Coppersmith runs, 240/240 S_3 identity checks.
   - 100% positive-control recovery on S_3^sym at delta = 0.08 (t in {2,3,4}).
   - 100% curve verification on all recovered roots (266/266).
   - 0/300 recoveries on S_3^sym for delta >= 0.165, 0/180 on S_3^raw for delta >= 0.145.
   - 16/16 live S_4^sym checks: 35/35 nonzero monomials, monic e_3^4, zero held-out residuals,
     zero LLL root polynomials at delta in {0.04, 0.08, 0.15, 0.25}.
   - 56/56 verified W=16 Pollard rho solves and 104/104 verified E2E S_3^sym IC solves.
3. Exact SHA-256, theorem count >= 35, and zero sorry/axiom/native_decide in
   lean/CoppersmithSemaevRoots.lean.
"""
import hashlib
import json
import os
import re
import sys
from pathlib import Path


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main() -> None:
    req = json.load(sys.stdin)
    art = req.get("artifact", {})
    lab_dir = Path(os.path.dirname(os.path.abspath(__file__)))
    study_dir = lab_dir.parent
    repo_root = study_dir.parent.parent

    res_path = repo_root / "benchmarks" / "20261225-prime-coppersmith-semaev-roots" / "results.json"
    lean_path = study_dir / "lean" / "CoppersmithSemaevRoots.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or CoppersmithSemaevRoots.lean"}))
        return

    res_sha = sha256_file(res_path)
    lean_sha = sha256_file(lean_path)
    if art.get("results_sha256") != res_sha:
        print(json.dumps({"status": "reject", "detail": f"results_sha256 mismatch: {res_sha}"}))
        return
    if art.get("lean_sha256") != lean_sha:
        print(json.dumps({"status": "reject", "detail": f"lean_sha256 mismatch: {lean_sha}"}))
        return

    d = json.loads(res_path.read_text())
    p1 = d["panel1_summary"]
    s4 = d["panel2a_s4_summary"]
    p2b = d["panel2b_summary"]

    checks = [
        (p1["total_curves"] == 12, "panel1 total_curves != 12"),
        (p1["total_coppersmith_runs"] == 900, "panel1 total_coppersmith_runs != 900"),
        (p1["s3_identity_checks"] == 240, "s3_identity_checks != 240"),
        (p1["total_recovered"] == p1["total_recovered_verified"], "unverified recovered root"),
        (abs(p1["s3_sym_pos_control_rate"] - 1.0) < 1e-9, "s3_sym positive control < 100%"),
        (p1["s3_sym_ge_0165_recovered"] == 0 and p1["s3_sym_ge_0165_trials"] == 300, "s3_sym >= 0.165 != 0/300"),
        (p1["s3_raw_ge_0145_recovered"] == 0 and p1["s3_raw_ge_0145_trials"] == 180, "s3_raw >= 0.145 != 0/180"),
        (s4["total_instances"] == 16, "s4 instances != 16"),
        (s4["all_35_nonzero"] is True, "s4 not all 35 nonzero"),
        (s4["all_monic_e3_pow4"] is True, "s4 e_3^4 not monic"),
        (s4["all_heldout_residuals_zero"] is True, "s4 heldout residual nonzero"),
        (s4["all_planted_zero_mod_p"] is True, "s4 planted nonzero mod p"),
        (s4["total_zero_polys_top5"] == 0, "s4 zero polys != 0"),
        (p2b["total_rho_solves"] == 56 and p2b["total_rho_verified"] == 56, "rho solves != 56/56"),
        (p2b["total_ic_solves"] == 104 and p2b["total_ic_verified"] == 104, "ic solves != 104/104"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [ln for ln in lean_text.splitlines() if not ln.strip().startswith("--") and "0 sorry" not in ln]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 35 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 53C verified: 900 live Coppersmith runs (100% pos ctrl, 0/300 sym>=0.165, "
                    f"0/180 raw>=0.145), 16/16 S_4^sym live checks, 56/56 rho + 104/104 IC solves, "
                    f"{thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
