"""Pinned Otto certificate checker for Wave 91C (PRIME-VERIFIABLE-DELAY-VDF-ITERATED-SQUARING-VS-EC-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-vdf-iterated-squaring-asymmetry/results.json.
2. All preregistered Panel 1..4 integrity gates:
   - Panel 1: 20/20 RSA moduli pass Wesolowski, 14-round Pietrzak, trapdoor y/pi, and Miller
     factoring, with mean squaring speedup > 400x and mean Miller trials <= 4.0.
   - Panel 2A: 24/24 prime-order curves pass fast-forward collapse (> 500x EC-op speedup),
     Wesolowski forgery matching honest prover, and Pietrzak forgery.
   - Panel 2B: 64/64 short-doubling targets recover with action-step OLS slope in [0.20, 0.30]
     and EC-op OLS slope < 0.40; 3/3 Mersenne controls recover.
   - Panel 3: 28 cold curves (28,000 targets) confirm ord_N(2) OLS slope in [0.80, 1.20],
     0/28 tiny orbits, 112,000/112,000 exact bijection inversions, AUC in [0.485, 0.515],
     MI_bc < 0.005 bits, 28,000/28,000 Wesolowski & Pietrzak k-cancellations, 0 nontrivial rels.
   - Panel 4: 112/112 bare rho and 112/112 VDF-augmented rho solves verified, RAM < 2048 B,
     step ratio in [0.85, 1.15], charged-op ratio >= 1.00, 0/28 Wesolowski quotient probe solves.
3. Exact SHA-256, theorem count >= 120, and zero sorry/axiom/native_decide in
   lean/VerifiableDelayVdfAsymmetryEcWall.lean.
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
        / "20261225-prime-vdf-iterated-squaring-asymmetry"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "VerifiableDelayVdfAsymmetryEcWall.lean"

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
    p1 = d["panel1_summary"]
    p2a = d["panel2a_summary"]
    p2b = d["panel2b_summary"]
    p3 = d["panel3_summary"]
    p4 = d["panel4_summary"]

    h_auc_ok = all(0.485 <= h["mean_auc_lsb"] <= 0.515 for h in p3["horizons"])
    h_mi_ok = all(h["mean_mi_bc_lsb"] < 0.005 for h in p3["horizons"])
    mers_ok = len(d["panel2b_mersenne_controls"]) == 3 and all(
        m["recovered"] for m in d["panel2b_mersenne_controls"]
    )

    checks = [
        (p1["total_moduli"] == 20 and p1["wesolowski_verified"] == 20 and p1["pietrzak_verified"] == 20, "P1 VDF verify != 20/20"),
        (p1["trapdoor_y_verified"] == 20 and p1["trapdoor_pi_verified"] == 20, "P1 trapdoor != 20/20"),
        (p1["miller_factored"] == 20 and p1["mean_miller_trials"] <= 4.0, "P1 Miller != 20/20"),
        (p1["mean_sq_speedup"] > 400.0, "P1 sq speedup <= 400x"),
        (p2a["total_curves"] == 24 and p2a["fast_forward_verified"] == 24, "P2A fast-forward != 24/24"),
        (p2a["wesolowski_forge_verified"] == 24 and p2a["wesolowski_exact_honest_match"] == 24 and p2a["pietrzak_forge_verified"] == 24, "P2A forgery != 24/24"),
        (p2a["mean_eval_op_speedup"] > 500.0, "P2A eval speedup <= 500x"),
        (p2b["total_targets"] == 64 and p2b["verified_targets"] == 64, "P2B short-doubling != 64/64"),
        (0.20 <= p2b["action_steps_ols"]["slope"] <= 0.30 and p2b["ec_ops_ols"]["slope"] < 0.40, "P2B OLS out of band"),
        (mers_ok, "P2B Mersenne controls failed"),
        (p3["total_curves"] == 28 and p3["total_targets"] == 28000, "P3 corpus != 28/28000"),
        (0.80 <= p3["ord2_ols"]["slope"] <= 1.20 and p3["tiny_orbits_lt_sqrt_n"] == 0, "P3 ord2 wall failed"),
        (p3["bijection_checks"] == 112000 and p3["bijection_verified"] == 112000, "P3 bijection != 112000/112000"),
        (h_auc_ok and h_mi_ok, "P3 AUC/MI out of null band"),
        (p3["weso_cancel_verified"] == 28000 and p3["pietz_cancel_verified"] == 28000 and p3["nontrivial_relations"] == 0, "P3 k-cancellation failed"),
        (p4["bare_rho_verified"] == 112 and p4["vdf_rho_verified"] == 112, "P4 rho solves != 112/112"),
        (p4["max_peak_ram_bytes"] < 2048, "P4 RAM >= 2048 B"),
        (0.85 <= p4["pooled_step_ratio_vdf_over_bare"] <= 1.15, "P4 step ratio out of [0.85, 1.15]"),
        (p4["pooled_ops_ratio_vdf_over_bare"] >= 1.0, "P4 charged ops ratio < 1.0"),
        (p4["wesolowski_probe_curves_solved"] == 0 and p4["wesolowski_probe_targets_solved"] == 0, "P4 quotient probe != 0"),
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
        if not ln.strip().startswith("--") and "0 sorry" not in ln and "standard axioms" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 120 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 91C verified: 20/20 RSA VDF & Miller ({p1['mean_sq_speedup']:.1f}x sq), "
                    f"24/24 EC collapse ({p2a['mean_eval_op_speedup']:.1f}x), "
                    f"64/64 short-doubling O(N^1/4) (slope {p2b['action_steps_ols']['slope']:.4f}), "
                    f"112000/112000 bijection & 28000/28000 k-cancel, "
                    f"112/112 bare vs VDF-rho ({p4['pooled_ops_ratio_vdf_over_bare']:.3f}x ops, 0/28 probe), "
                    f"{thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
