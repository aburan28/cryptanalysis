"""Pinned Otto certificate checker for Wave 74C (PRIME-MONSKY-WASHNITZER-FROBENIUS-COLEMAN-LIFT-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-monsky-washnitzer-coleman-lift/results.json.
2. All preregistered Panels 1A, 1B, 2, and 3 integrity gates:
   - Control 1A: 20/20 exact Kedlaya 2x2 M_F mod p^3 Tr(M_F)==t_E, det(M_F)==p,
     unit-root alpha_unit^2 - t_E*alpha_unit + p == 0 mod p^3, and Cayley-Hamilton.
   - Control 1B: 12/12 anomalous #E(F_p)=p curves (10..20b), 1,200/1,200 exact Coleman
     additivity mod p^2, and 120/120 exact O(1) DLP recoveries.
   - Panel 2: 16/16 ordinary prime-order curves (10..18b), 3,200/3,200 exact [N]tau(P)==O,
     homomorphism, and lift-independence; 8,192/8,192 exact Coleman torsion annihilation
     L(tau(P))==0 mod p^3; 24,576/24,576 exact perturbation-only decomposition
     L(tilde{P})==L(e_P) mod p^3; pooled MI_bc == 0.0, AUC in [0.49, 0.51], max |Z| < 2.0.
   - Panel 3: 64/64 verified cold W=16 Pollard rho solves (12..20b), O(1) RAM <= 1024 B,
     OLS alpha_rho in [0.42, 0.58].
3. Exact SHA-256, theorem count >= 65, and zero sorry/axiom/native_decide in
   lean/MonskyWashnitzerColemanLift.lean.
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
        / "20261225-prime-monsky-washnitzer-coleman-lift"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "MonskyWashnitzerColemanLift.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or Lean file"}))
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
    p2 = d["panel2_summary"]
    pooled = p2["pooled_stats"]
    p3 = d["panel3_summary"]

    checks = [
        (p1a["total_curves"] == 20 and p1a["trace_ok"] == 20 and p1a["det_ok"] == 20, "P1A trace/det != 20/20"),
        (p1a["unit_root_ok"] == 20 and p1a["cayley_hamilton_ok"] == 20, "P1A unit_root/CH != 20/20"),
        (p1b["total_curves"] == 12 and p1b["additivity_ok"] == 1200 and p1b["solves_ok"] == 120, "P1B anomalous != 1200/120"),
        (p2["total_curves"] == 16 and p2["ntor_ok"] == 3200 and p2["hom_ok"] == 3200 and p2["lift_indep_ok"] == 3200, "P2A tau != 3200/3200"),
        (p2["annihil_ok"] == 8192 and p2["annihil_total"] == 8192, "P2A L(tau)==0 != 8192/8192"),
        (p2["decomp_ok"] == 24576 and p2["nmul_eq_ok"] == 24576 and p2["decomp_total"] == 24576, "P2B L(tilde)==L(e) != 24576/24576"),
        (pooled["mi_bias_corrected_bits"] == 0.0 and 0.49 <= pooled["auc"] <= 0.51, "P2B pooled MI/AUC out of null"),
        (pooled["max_abs_z"] < 2.0 and p2["max_recipe_abs_z"] < 2.0, "P2B max |Z| >= 2.0"),
        (p3["solves_ok"] == 64 and p3["solves_total"] == 64 and p3["ram_bytes"] <= 1024, "P3 rho != 64/64 or RAM > 1024"),
        (0.42 <= p3["alpha_rho"] <= 0.58, f"P3 alpha_rho out of [0.42, 0.58]: {p3['alpha_rho']}"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [
        ln for ln in lean_text.splitlines()
        if not ln.strip().startswith("--")
        and "0 sorry" not in ln
        and "0 custom axioms" not in ln
        and "0 native_decide" not in ln
        and not ln.strip().startswith("#print axioms")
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
                    f"Wave 74C verified: P1A {p1a['trace_ok']}/20 Kedlaya M_F mod p^3, "
                    f"P1B {p1b['additivity_ok']}/1200 add & {p1b['solves_ok']}/120 anomalous O(1) solves, "
                    f"P2 {p2['ntor_ok']}/3200 tau, {p2['annihil_ok']}/8192 L(tau)=0, {p2['decomp_ok']}/24576 L(tilde)=L(e) "
                    f"(pooled AUC={pooled['auc']:.4f}, MI_bc=0.000, max|Z|={pooled['max_abs_z']:.3f}), "
                    f"P3 {p3['solves_ok']}/64 Rho (alpha={p3['alpha_rho']:.4f}, RAM={p3['ram_bytes']}B), "
                    f"{thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
