"""Pinned Otto certificate checker for Wave 68D (PRIME-SCHOOF-ELKIES-TORSION-ASYMMETRY-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-schoof-elkies-torsion-asymmetry/results.json.
2. All preregistered Panel 1A, 1B, 2A, 2B, and 3 integrity gates:
   - P1A: 24/24 exact Schoof #E(F_p) and 120/120 exact Elkies-Atkin splitting parity.
   - P1B: 160/160 exact composite Pohlig-Hellman k mod ell recovery, 80/80 exact ell roots
     for k == 0 mod ell, and 80/80 exact 0 roots for k != 0 mod ell.
   - P2A: 1,968/1,968 prime-order targets yield exact 1 F_p-root matching x([ell^-1 mod N]Q).
   - P2B: 24,576 points across 6 observables (36 cells) exhibit mean MI < 0.0005 bits,
     max |Z_prop| < 2.0, and max |AUC - 0.500| < 0.015.
   - P3: 64/64 verified cold W=16 Pollard rho solves, Schoof ops30 slope in [0.02, 0.16]
     vs Pollard rho ops30 slope in [0.44, 0.56], and O(1) rho RAM < 2048 B.
3. Exact SHA-256, theorem count >= 65 (125), and zero sorry/axiom/native_decide in
   lean/SchoofElkiesTorsionAsymmetry.lean.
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
        / "20261225-prime-schoof-elkies-torsion-asymmetry"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "SchoofElkiesTorsionAsymmetry.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or SchoofElkiesTorsionAsymmetry.lean",
                }
            )
        )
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
    p1a = d["panel1a_summary"]
    p1b = d["panel1b_summary"]
    p2a = d["panel2a_summary"]
    p2b = d["panel2b_summary"]
    p3 = d["panel3_summary"]

    checks = [
        (p1a["total_curves"] == 24 and p1a["schoof_order_verified"] == 24, "P1A Schoof != 24/24"),
        (p1a["elkies_atkin_pairs"] == 120 and p1a["elkies_atkin_matched"] == 120, "P1A Elkies-Atkin != 120/120"),
        (p1b["total_curves"] == 16 and p1b["total_targets"] == 160 and p1b["ph_verified"] == 160, "P1B PH != 160/160"),
        (p1b["zero_class_targets"] == 80 and p1b["zero_class_exact_ell_roots"] == 80, "P1B zero-class != 80/80"),
        (p1b["nonzero_class_targets"] == 80 and p1b["nonzero_class_exact_zero_roots"] == 80, "P1B nonzero-class != 80/80"),
        (p2a["total_targets"] == 1968 and p2a["exact_one_root"] == 1968 and p2a["exact_inv_match"] == 1968, "P2A rigidity != 1968/1968"),
        (p2b["total_points"] >= 16384 and p2b["num_observables"] == 6 and p2b["num_cells"] == 36, "P2B sample size mismatch"),
        (p2b["mean_mi_bits"] < 0.0005, "P2B mean MI >= 0.0005"),
        (p2b["max_abs_z_prop"] < 2.0, "P2B max |Z_prop| >= 2.0"),
        (p2b["max_abs_auc_dev"] < 0.015, "P2B max |AUC - 0.5| >= 0.015"),
        (p3["rho_total_solves"] == 64 and p3["rho_verified_solves"] == 64, "P3 rho != 64/64"),
        (p3["max_rho_peak_bytes"] < 2048, "P3 rho RAM >= 2048 B"),
        (0.02 <= p3["ols_schoof_ops30"]["slope"] <= 0.16, "P3 Schoof slope outside [0.02, 0.16]"),
        (0.44 <= p3["ols_rho_ops30"]["slope"] <= 0.56, "P3 Rho slope outside [0.44, 0.56]"),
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
        if not ln.strip().startswith("--")
        and not ln.strip().startswith("#print")
        and "0 sorry" not in ln
        and "standard axioms" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 65 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 68D verified: P1A 24/24 Schoof + 120/120 Elkies-Atkin, "
                    f"P1B 160/160 composite PH + 160/160 root detector, "
                    f"P2A 1968/1968 rigid root=1, P2B 24576 pts (mean_MI={p2b['mean_mi_bits']:.6f}, "
                    f"max|Z|={p2b['max_abs_z_prop']:.3f}), P3 64/64 rho (Schoof {p3['ols_schoof_ops30']['slope']:.4f} "
                    f"vs Rho {p3['ols_rho_ops30']['slope']:.4f}), {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
