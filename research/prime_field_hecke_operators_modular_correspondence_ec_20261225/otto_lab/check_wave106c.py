"""Pinned Otto certificate checker for Wave 106C
(PRIME-HECKE-OPERATORS-MODULAR-CORRESPONDENCE-T_ELL-EC-WALL-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-hecke-operators-modular-correspondence-ec/results.json.
2. All preregistered Panel 1, Panel 2, Panel 3A, Panel 3B, and Panel 4 integrity gates:
   - Panel 1A: 12 Cremona curves, 100% Hecke eigenform (2100/2100), commutativity (6660/6660),
     and Ramanujan-Petersson bound (282/282).
   - Panel 1B: 12 supersingular primes (37..107), 12/12 exact Eichler-Deuring mass, row-sums,
     detailed balance, and B(2)B(3)=B(3)B(2) commutativity.
   - Panel 2A: 24 ordinary curves (ell in {2,3,5}), 2400/2400 homomorphism & dual, 24/24 order.
   - Panel 2B: 12 prime-order j=0 curves, 1200/1200 CM checks, 96/96 solves per mode (raw/neg/6-orbit),
     constant-factor speedup ~sqrt(6) raw / ~sqrt(3) neg, OLS in [0.44, 0.56].
   - Panel 3A: 28 cold curves (12..18b), 28000/28000 hom/dual/T_ell^rat scalar, 28/28 order,
     0/28 leaking curves (max |Z| < 3.5), 0/28 sub-rho solves.
   - Panel 3B: 28 cold curves 3-hop chains, 28000/28000 hom, 84/84 hop order, |Welch Z| < 3.0,
     0/28 enriched/leaking curves.
   - Panel 4: 112/112 W=16 negation rho solves on E0 and E1, 112/112 exact k match,
     working_bytes < 1024, |Welch Z| < 2.5, OLS in [0.44, 0.56], 0/28 cold Hecke solves.
3. Exact SHA-256, theorem count >= 165, and zero sorry/axiom/native_decide in
   lean/HeckeOperatorsModularCorrespondenceEcWall.lean.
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
        / "20261225-prime-hecke-operators-modular-correspondence-ec"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "HeckeOperatorsModularCorrespondenceEcWall.lean"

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
    p1a = d["panel1_positive_control_a"]["panel1a_modular_forms"]
    p1b = d["panel1_positive_control_a"]["panel1b_brandt_matrices"]
    p2a = d["panel2_positive_control_b"]["panel2a_velu_ordinary"]
    p2b = d["panel2_positive_control_b"]["panel2b_cm_orbit_rho"]
    p3a = d["panel3a_cold_hecke_wall"]
    p3b = d["panel3b_multihop_chain"]
    p4 = d["panel4_e2e_rho_head_to_head"]

    checks = [
        (p1a["num_curves"] == 12 and p1a["eigen_passed"] == p1a["eigen_total"] == 2100, "panel1a eigen fail"),
        (p1a["comm_passed"] == p1a["comm_total"] == 6660, "panel1a comm fail"),
        (p1a["ramanujan_passed"] == p1a["ramanujan_total"] == 282, "panel1a Ramanujan fail"),
        (p1b["num_primes"] == 12 and p1b["mass_exact_count"] == 12 and p1b["row_sums_exact_count"] == 12, "panel1b mass/row fail"),
        (p1b["detailed_balance_exact_count"] == 12 and p1b["commutativity_exact_count"] == 12, "panel1b DB/comm fail"),
        (p2a["num_curves"] == 24 and p2a["hom_passed"] == 2400 and p2a["dual_passed"] == 2400 and p2a["order_preserved"] == 24, "panel2a Velu fail"),
        (p2b["num_curves"] == 12 and p2b["psi_passed"] == 1200, "panel2b CM psi fail"),
        (p2b["raw_solved"] == 96 and p2b["neg_solved"] == 96 and p2b["six_solved"] == 96, "panel2b solves != 96/96"),
        (2.05 <= p2b["geom_speedup_vs_raw"] <= 2.95 and 1.45 <= p2b["geom_speedup_vs_neg"] <= 2.05, "panel2b speedup out of band"),
        (0.44 <= p2b["ols_raw"]["slope"] <= 0.56 and 0.44 <= p2b["ols_neg"]["slope"] <= 0.56 and 0.44 <= p2b["ols_six"]["slope"] <= 0.56, "panel2b OLS out of band"),
        (p3a["num_curves"] == 28 and p3a["hom_passed"] == 28000 and p3a["dual_passed"] == 28000 and p3a["hecke_scalar_passed"] == 28000, "panel3a exact identity fail"),
        (p3a["order_preserved"] == 28 and p3a["prime_order_lost"] == 0, "panel3a order fail"),
        (p3a["max_abs_z"] < 3.5 and p3a["leaking_curves"] == 0 and p3a["sub_rho_hecke_solves"] == 0, "panel3a wall breach"),
        (p3b["hom_passed"] == 28000 and p3b["hops_order_preserved"] == 84, "panel3b hop fail"),
        (abs(p3b["welch_z_smooth"]) < 3.0 and abs(p3b["welch_z_auc"]) < 3.0 and p3b["enriched_curves"] == 0 and p3b["leaking_curves"] == 0, "panel3b smoothness/AUC breach"),
        (p4["e0_verified"] == 112 and p4["e1_verified"] == 112 and p4["exact_k_match"] == 112, "panel4 solves != 112/112"),
        (p4["working_bytes"] < 1024 and abs(p4["welch_z_steps"]) < 2.5 and p4["cold_hecke_solves"] == 0, "panel4 RAM/Welch/cold fail"),
        (0.44 <= p4["ols_e0"]["slope"] <= 0.56 and 0.44 <= p4["ols_e1"]["slope"] <= 0.56, "panel4 OLS out of band"),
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
        and "zero sorry" not in ln
        and "zero custom axioms" not in ln
        and "zero native_decide" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 165 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 106C verified: P1A 2100/2100 eigen + 6660/6660 comm + 282/282 Ramanujan, "
                    f"P1B 12/12 Brandt mass/rows/DB/comm, P2A 2400/2400 Velu/dual + 24/24 order, "
                    f"P2B 1200/1200 CM + 96/96x3 solves ({p2b['geom_speedup_vs_raw']:.3f}x raw / {p2b['geom_speedup_vs_neg']:.3f}x neg), "
                    f"P3A 28000/28000 exact + 0/28 leak (max|Z| {p3a['max_abs_z']:.3f}), "
                    f"P3B 84/84 hops + Welch Z {p3b['welch_z_smooth']:+.3f}, "
                    f"P4 112/112 E0 vs E1 ({p4['working_bytes']} B, Welch Z {p4['welch_z_steps']:+.3f}), "
                    f"{thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
