"""Pinned Otto certificate checker for Wave 59A (PRIME-JETSPACE-KODAIRA-SPENCER-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-jetspace-kodaira-spencer/results.json.
2. All preregistered Panel 1A, 1B, 2A, 2B, and 3 integrity gates:
   - Panel 1A: 24 curves, 10,800/10,800 RCB axioms, 216/216 O(1) E_1(R_k) DLP,
     216/216 [p]u=O, exact 3/6/10 fmul/mul (51/102/170 per RCB add vs 17 on F_p).
   - Panel 1B: 16 anomalous curves (64 instances), 64/64 Smart Z/p^2 Z solved,
     0/64 trivial & 0/64 isotrivial nonzero, 64/64 non-trivial KS solved,
     64/64 lift-independent & KS-linear.
   - Panel 2A: 32 ordinary curves, 17,280/17,280 lift-independent, method-matched,
     exact hom & N-torsion, 8,192/8,192 exact [N](s+u)=[N]u, coset |Z| < 2.0.
   - Panel 2B: 32,768 x_1 evals (|Z| < 2.0 Pearson & MI), m=2 & m=3 yield parity
     (|Z| < 2.0), 64/64/64 end-to-end verified solves (Direct-IC, Jet-IC, W=16 rho),
     |slope_jet - slope_direct| < 0.05, Jet-IC fmul overhead >= 2.95x, rho slope < 0.58.
   - Panel 3: 18/18 live msolve 0.11.0 exact parity, |B|=8 peak-cell blowup > 50x
     Lagrange & > 200x Product.
3. Exact SHA-256, theorem count >= 55, and zero sorry/axiom/native_decide in
   lean/JetspaceKodairaSpencerObstruction.lean.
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
        / "20261225-prime-jetspace-kodaira-spencer"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "JetspaceKodairaSpencerObstruction.lean"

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
    p2a = d["panel2a_summary"]
    p2b = d["panel2b_summary"]
    p3 = d["panel3_summary"]

    checks = [
        (p1a["total_curves"] == 24 and p1a["axiom_tuples_total"] == 10800 and p1a["axiom_tuples_passed"] == 10800, "panel1a axiom mismatch"),
        (p1a["dlp_instances_total"] == 216 and p1a["dlp_instances_recovered"] == 216 and p1a["p_annihilation_passed"] == 216, "panel1a DLP/annihilation mismatch"),
        (p1a["k2_ring_mul_fmuls"] == 3 and p1a["k3_ring_mul_fmuls"] == 6 and p1a["k4_ring_mul_fmuls"] == 10, "panel1a ring fmul mismatch"),
        (p1b["total_curves"] == 16 and p1b["total_instances"] == 64, "panel1b count mismatch"),
        (p1b["mixed_zp2_solved"] == 64 and p1b["equal_trivial_nonzero"] == 0 and p1b["equal_isotrivial_nonzero"] == 0, "panel1b Smart/trivial/isotrivial mismatch"),
        (p1b["equal_ks_solved"] == 64 and p1b["equal_ks_lift_indep"] == 64 and p1b["equal_ks_linear"] == 64, "panel1b non-trivial KS mismatch"),
        (p2a["total_curves"] == 32 and p2a["total_points"] == 17280, "panel2a count mismatch"),
        (p2a["lift_indep_passed"] == 17280 and p2a["method_match_passed"] == 17280 and p2a["hom_passed"] == 17280 and p2a["torsion_passed"] == 17280, "panel2a splitting mismatch"),
        (p2a["coset_exact_passed"] == 8192 and abs(p2a["coset_pooled_mi_z"]) < 2.0, "panel2a coset decoupling/MI mismatch"),
        (p2b["x1_stat_total_evals"] == 32768 and abs(p2b["x1_pooled_pearson_z"]) < 2.0 and abs(p2b["x1_pooled_mi_z"]) < 2.0, "panel2b x1 stat Z >= 2.0"),
        (abs(p2b["m2_z_jet_vs_x0"]) < 2.0 and abs(p2b["m3_z_jet_vs_x0"]) < 2.0, "panel2b yield parity Z >= 2.0"),
        (p2b["e2e_direct_ic_verified"] == 64 and p2b["e2e_jet_ic_verified"] == 64 and p2b["e2e_rho_w16_verified"] == 64, "panel2b e2e solve count mismatch"),
        (abs(p2b["ols_slope_jet_ic"] - p2b["ols_slope_direct_ic"]) < 0.05 and p2b["ols_slope_rho_w16"] < 0.58 and p2b["e2e_mean_jet_over_direct_fmul"] >= 2.95, "panel2b e2e slope/overhead mismatch"),
        (p3["total_instances"] == 18 and p3["parity_exact_passed"] == 18, "panel3 msolve parity mismatch"),
        (p3["fb8_mean_peak_blowup_lagrange"] > 50.0 and p3["fb8_mean_peak_blowup_product"] > 200.0, "panel3 msolve blowup below threshold"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    no_blocks = re.sub(r"/-[\s\S]*?-/", "", lean_text)
    code_lines = [ln for ln in no_blocks.splitlines() if not ln.strip().startswith("--")]
    code_body = "\n".join(code_lines)
    thm_count = len(re.findall(r"(?m)^theorem\s+", code_body))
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
                    f"Wave 59A verified: P1A 10800/10800 axioms & 216/216 E1 DLP; "
                    f"P1B Smart 64/64, triv/iso 0/64, KS 64/64; "
                    f"P2A 17280/17280 SZ split (cosetZ={p2a['coset_pooled_mi_z']:+.2f}); "
                    f"P2B x1Z={p2b['x1_pooled_pearson_z']:+.2f}/{p2b['x1_pooled_mi_z']:+.2f}, "
                    f"64/64/64 E2E ({p2b['e2e_mean_jet_over_direct_fmul']:.2f}x fmul, rho slope={p2b['ols_slope_rho_w16']:.3f}); "
                    f"P3 18/18 msolve ({p3['fb8_mean_peak_blowup_lagrange']:.1f}x/{p3['fb8_mean_peak_blowup_product']:.1f}x at |B|=8); "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
