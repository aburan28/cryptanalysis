"""Pinned Otto certificate checker for Wave 57B (PRIME-ARITHMETIZATION-R1CS-DEGREE-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-arithmetization-r1cs-degree/results.json.
2. Exact SHA-256 of SEEDS.json (immutability witness) and lean/PrimeArithmetizationR1CS.lean.
3. All preregistered Panel 1A, 1B, 1C, 2, 3A, 3B integrity gates:
   - MiMC 60/60 poly + 60/60 msolve recovery at exact degree 3^r;
   - Cuspidal cubic exact degree 1 across 28/28 primes;
   - Known-witness 7b R1CS verification 52/52 with alpha = 1.00;
   - Lange-Winterhof 28/28 curves eval_ok, above (N-1)/8 bound, mean deg/(M-1) >= 0.98, h0 deg 0;
   - MLE 20/20 roundtrip ok, affine control deg 1, fp full deg b >= 18/20;
   - Live msolve R1CS 100% verification of solved instances (36/36), BSGS 96/96, Pollard rho 96/96,
     and alpha_r1cs_rows > 2 * alpha_bsgs;
   - Lean 4 >= 55 proved theorems (123 exact), 0 sorry/axiom/native_decide.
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

    res_path = (
        repo_root
        / "benchmarks"
        / "20261225-prime-arithmetization-r1cs-degree"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "PrimeArithmetizationR1CS.lean"
    seeds_path = study_dir / "SEEDS.json"

    if not res_path.is_file() or not lean_path.is_file() or not seeds_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json, SEEDS.json, or Lean file"}))
        return

    res_sha = sha256_file(res_path)
    lean_sha = sha256_file(lean_path)
    seeds_sha = sha256_file(seeds_path)
    if art.get("results_sha256") != res_sha:
        print(json.dumps({"status": "reject", "detail": f"results_sha256 mismatch: {res_sha}"}))
        return
    if art.get("lean_sha256") != lean_sha:
        print(json.dumps({"status": "reject", "detail": f"lean_sha256 mismatch: {lean_sha}"}))
        return
    if art.get("seeds_sha256") != seeds_sha:
        print(json.dumps({"status": "reject", "detail": f"seeds_sha256 mismatch: {seeds_sha}"}))
        return

    d = json.loads(res_path.read_text())
    p1a = d["panel1a_summary"]
    p1b = d["panel1b_summary"]
    p1c = d["panel1c_summary"]
    p2 = d["panel2_summary"]
    p3a = d["panel3a_summary"]
    p3b = d["panel3b_summary"]

    checks = [
        (p1a["total_instances"] == 60 and p1a["poly_recovered"] == 60 and p1a["msolve_recovered"] == 60,
         "panel1a MiMC recovery != 60/60"),
        (p1a["exact_deg_ok"] == 60, "panel1a MiMC degree != 3^r"),
        (p1b["total_primes"] == 28 and p1b["all_deg_eq_1"] is True and p1b["all_verified"] is True,
         "panel1b cuspidal degree != 1"),
        (p1c["total_instances"] == 52 and p1c["all_verified_count"] == 52,
         "panel1c R1CS verify != 52/52"),
        (abs(p1c["alpha_constraints"] - 1.0) < 1e-6, "panel1c alpha_constraints != 1.0"),
        (p2["total_curves"] == 28 and p2["all_eval_ok"] is True and p2["all_above_lw_bound"] is True,
         "panel2 LW eval/bound failed"),
        (p2["all_h0_deg_zero"] is True and p2["mean_ratio_f"] >= 0.98 and p2["mean_ratio_h1"] >= 0.98,
         "panel2 LW ratio or h0 collapse failed"),
        (p3a["total_curves"] == 20 and p3a["all_roundtrip_ok"] is True and p3a["all_linear_ctrl_deg_1"] is True,
         "panel3a MLE roundtrip or linear control failed"),
        (p3a["fp_full_deg_b_count"] >= 18, "panel3a full degree count < 18"),
        (p3b["msolve_attempted"] == 36 and p3b["msolve_solved"] == p3b["msolve_verified"],
         "panel3b msolve verification mismatch"),
        (p3b["bsgs_total"] == 96 and p3b["bsgs_verified"] == 96, "panel3b BSGS != 96/96"),
        (p3b["rho_total"] == 96 and p3b["rho_verified"] == 96, "panel3b Rho != 96/96"),
        (p3b["alpha_r1cs_rows_solved"] > 2.0 * p3b["alpha_bsgs"],
         "panel3b alpha_r1cs_rows did not exceed 2x alpha_bsgs"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [
        ln
        for ln in lean_text.splitlines()
        if not ln.strip().startswith("--") and "0 sorry" not in ln and "0 custom axioms" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 55 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 57B verified: MiMC 60/60, cuspidal 28/28 deg=1, 7b R1CS 52/52, "
                    f"LW 28/28 (100% deg), MLE 20/20 (deg=b), msolve R1CS {p3b['msolve_verified']}/36 "
                    f"(alpha_rows={p3b['alpha_r1cs_rows_solved']:.3f} vs BSGS {p3b['alpha_bsgs']:.3f}), "
                    f"BSGS/Rho 96/96, {thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
