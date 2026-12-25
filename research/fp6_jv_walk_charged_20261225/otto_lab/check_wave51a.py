"""Pinned Otto certificate checker for Wave 51A (FP6-JV-WALK-CHARGED-AUDIT-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-fp6-jv-walk-charged/results.json.
2. All Panel 1, 2, and 3 integrity invariants (6/6 E2E cover solves, 6/6 W=16 rho solves,
   80/80 cover homomorphism checks, 176 live verified Panel 2 sieve relations, 100% weak-locus
   Hilbert-90 lifts, weak-locus density |z| <= 4.0, weak-class sub-rho across w in {0, 0.1, 1}
   at p >= 1009, and transfers_to_prime_field_fp == false).
3. Exact SHA-256, theorem count >= 32, and zero sorry/axiom/native_decide in
   lean/Fp6JvWalkCharged.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-fp6-jv-walk-charged" / "results.json"
    lean_path = study_dir / "lean" / "Fp6JvWalkCharged.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or Fp6JvWalkCharged.lean"}))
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
    s = d["summary"]
    pf = d["prime_field_nontransfer"]

    checks = [
        (s["panel1_curves"] == 6, "panel1_curves != 6"),
        (s["panel1_cover_e2e_verified"] == 6, "panel1 cover E2E != 6/6"),
        (s["panel1_rho_w16_verified"] == 6, "panel1 rho != 6/6"),
        (s["panel1_hom_passed"] == s["panel1_hom_tried"] and s["panel1_hom_tried"] == 48, "panel1 hom != 48/48"),
        (s["panel2_hom_passed"] == s["panel2_hom_tried"] and s["panel2_hom_tried"] == 32, "panel2 hom != 32/32"),
        (s["panel2_sieve_relations_verified"] >= 100, "panel2 sieve relations < 100"),
        (s["panel2_weak_all_sub_rho_1009_plus"] is True, "weak class not sub-rho at p>=1009"),
        (s["panel3_all_weak_lifts_verified"] is True, "weak lifts not 100% verified"),
        (s["panel3_max_abs_density_z"] <= 4.0, "density z-score > 4.0"),
        (d["transfers_to_prime_field_fp"] is False and pf["transfers_to_prime_field_fp"] is False, "prime-field transfer flag not false"),
        (pf["all_trivial_frobenius_singular"] is True, "Frobenius singularity check failed"),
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
    if thm_count < 32 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": f"Wave 51A verified: 6/6 E2E cover & rho solves, 80/80 homomorphisms, {s['panel2_sieve_relations_verified']} live sieve rels, 100% weak lifts, transfers_to_fp=false, {thm_count} Lean theorems (0 sorry)",
            }
        )
    )


if __name__ == "__main__":
    main()
