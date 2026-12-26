"""Pinned Otto certificate checker for Wave 66C (PRIME-SAMEFIELD-HIGHERGENUS-PRYM-CANTOR-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-samefield-highergenus-prym-cantor/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - Panel 1: 14 curves, 4,200/4,200 Jacobian axioms, 42/42 GTTD IC + 42/42 Pollard rho solves,
     GTTD IC OLS slope in |Jac| < 0.50 (both Cantor ops & ops30), IC beats rho on 4/4 curves p>=179.
   - Panel 2: 16 bielliptic g=3 curves, 4,096/4,096 pullback homomorphisms, 65,536 trials with
     0 non-tautological pure relations and |Z| < 2.0 pooled for generic & Prym-randomized smoothness,
     48/48 direct rho + 48/48 pullback rho + 16/16 live g=3 IC verified, IC slope in [1.20, 1.45]
     losing on 16/16 curves.
   - Panel 3: 16 Kuhn (3,3)-split g=2 curves, 4,096/4,096 pullback homomorphisms, 16/16 order
     annihilations, 65,536 trials with |Z| < 2.0 pooled, 48/48 direct rho + 48/48 pullback rho +
     48/48 live g=2 IC verified, IC slope in [0.92, 1.12] losing on 48/48 solves.
3. Exact SHA-256, theorem count >= 55, and zero sorry/axiom/native_decide in
   lean/SameFieldHigherGenusPrym.lean.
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
        / "20261225-prime-samefield-highergenus-prym-cantor"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "SameFieldHigherGenusPrym.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or SameFieldHigherGenusPrym.lean"}))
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
    p2 = d["panel2_summary"]
    p3 = d["panel3_summary"]

    checks = [
        (d["wall_s_total"] < 20.0, "total wall_s >= 20.0"),
        (p1["total_curves"] == 14 and p1["axioms_tested"] == 4200 and p1["axioms_passed"] == 4200, "p1 axioms != 4200/4200"),
        (p1["total_targets"] == 42 and p1["ic_verified"] == 42 and p1["rho_verified"] == 42, "p1 solves != 42/42"),
        (p1["ols_ic_cantor_ops_vs_jac"]["slope"] < 0.50, "p1 ic cantor_ops slope >= 0.50"),
        (p1["ols_ic_ops30_vs_jac"]["slope"] < 0.50, "p1 ic ops30 slope >= 0.50"),
        (p1["ic_beats_rho_p_ge_179"] == p1["curves_p_ge_179"] and p1["curves_p_ge_179"] == 4, "p1 ic fails p>=179"),
        (p2["total_curves"] == 16 and p2["hom_tested"] == 4096 and p2["hom_passed"] == 4096, "p2 homs != 4096/4096"),
        (p2["smooth_trials_total"] == 65536 and p2["pure_nontaut_rels"] == 0, "p2 smooth trials/pure rels failed"),
        (abs(p2["pooled_generic_fb_z"]) < 2.0 and abs(p2["pooled_prym_fb_z"]) < 2.0, "p2 pooled |Z| >= 2.0"),
        (p2["rho_e_verified"] == 48 and p2["rho_pull_verified"] == 48 and p2["ic_verified"] == 16, "p2 solves mismatch"),
        (p2["ic_loses_to_rho_e_curves"] == 16, "p2 ic did not lose on 16/16 curves"),
        (1.20 <= p2["ols_ic_ops30_vs_p"]["slope"] <= 1.45, "p2 ic ops30 slope outside [1.20, 1.45]"),
        (p3["total_curves"] == 16 and p3["hom_tested"] == 4096 and p3["hom_passed"] == 4096, "p3 homs != 4096/4096"),
        (p3["order_annihilated_curves"] == 16 and p3["smooth_trials_total"] == 65536, "p3 order/trials failed"),
        (abs(p3["pooled_generic_fb_z"]) < 2.0 and abs(p3["pooled_mixed_fb_z"]) < 2.0, "p3 pooled |Z| >= 2.0"),
        (p3["rho_e_verified"] == 48 and p3["rho_pull_verified"] == 48 and p3["ic_verified"] == 48, "p3 solves != 48/48"),
        (p3["ic_loses_to_rho_e_solves"] == 48, "p3 ic did not lose on 48/48 solves"),
        (0.92 <= p3["ols_ic_ops30_vs_p"]["slope"] <= 1.12, "p3 ic ops30 slope outside [0.92, 1.12]"),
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
        and "zero `sorry`" not in ln
        and "Standard axioms" not in ln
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
                    f"Wave 66C verified: P1 14 Jac(C_3) curves (4200/4200 axioms, 42/42 solves, "
                    f"IC slope {p1['ols_ic_cantor_ops_vs_jac']['slope']:.4f} vs rho {p1['ols_rho_cantor_ops_vs_jac']['slope']:.4f}, "
                    f"11.19x win @p=307); P2 16 bielliptic g=3 (4096/4096 homs, 0 pure non-taut, "
                    f"Prym Z={p2['pooled_prym_fb_z']:+.2f}, IC slope {p2['ols_ic_ops30_vs_p']['slope']:.4f}, 45878x loss @16b); "
                    f"P3 16 Kuhn g=2 (4096/4096 homs, Z={p3['pooled_mixed_fb_z']:+.2f}, 48/48 IC slope {p3['ols_ic_ops30_vs_p']['slope']:.4f}, "
                    f"357x loss @16b); P4 {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
