#!/usr/bin/env python3
"""Otto V0-evaluator verifier for Wave 83B (PRIME-SCHNORR-SUMCHECK-INTERACTIVE-PROOF-ASYMMETRY-20261225)."""
import hashlib
import json
import pathlib
import sys

req = json.loads(sys.stdin.read())
claim = req["artifact"]
lab_dir = pathlib.Path(__file__).parent

m_path = lab_dir / claim["measurements_file"]
m_bytes = m_path.read_bytes()
assert hashlib.sha256(m_bytes).hexdigest() == claim["measurements_sha256"], "measurements sha256 mismatch"
data = json.loads(m_bytes.decode("utf-8"))

assert data["study_id"] == "PRIME-SCHNORR-SUMCHECK-INTERACTIVE-PROOF-ASYMMETRY-20261225"
assert data["experiment_id"] == "EXP-PSSI-001"
assert data["falsifier_triggered"] is False
assert data["elapsed_s"] < 20.0
assert data["core_curves_count"] == 28
assert data["showcase_curves_count"] == 5

# Panel 1 exact checks
p1 = data["panel1"]
assert p1["honest_passed"] == 1000 and p1["honest_total"] == 1000
assert p1["rewind_recovered"] == 1000 and p1["rewind_total"] == 1000
assert p1["nonce_reuse_recovered"] == 1000 and p1["nonce_reuse_total"] == 1000
assert p1["showcase_hnp_verified"] == 20 and p1["showcase_hnp_total"] == 20
assert p1["showcase_rho_verified"] == 20 and p1["showcase_rho_total"] == 20
assert p1["hit_swap_cap_count"] == 0
assert p1["showcase_hnp_ols_fmul"]["slope"] < 0.20
assert p1["showcase_max_speedup_fmul"] >= 10.0

# Panel 2 exact checks
p2 = data["panel2"]
assert p2["ipa_total_instances"] == 48 and p2["ipa_total_accepted"] == 48
assert p2["ipa_rewind_total"] == 24 and p2["ipa_rewind_recovered"] == 24
assert p2["sumcheck_honest_total"] == 200 and p2["sumcheck_honest_accepted"] == 200
assert p2["sumcheck_cheating_total"] == 200 and p2["sumcheck_cheating_accepted"] == 0
v10_rows = [r for r in p2["sumcheck_rows"] if r["num_vars"] == 10]
assert len(v10_rows) == 1 and v10_rows[0]["asymmetry_ratio"] >= 100.0

# Panel 3 exact checks
p3 = data["panel3"]
assert p3["real_total"] == 14000 and p3["real_valid"] == 14000
assert p3["sim_total"] == 14000 and p3["sim_valid"] == 14000
assert p3["hvzk_auc_worst_dev"] <= 0.01
assert 0.49 <= p3["hvzk_auc_combined"] <= 0.51
assert p3["hvzk_mi_bc_s_ck"] < 0.01
assert p3["leaky_valid"] == 14000
assert p3["leaky_mi_bc_s_ck"] >= 1.5
assert p3["leaky_auc_residual"] >= 0.99
assert p3["leaky_auc_keyfree_hnp"] >= 0.99
assert p3["folding_total"] == 2800 and p3["folding_exact_verified"] == 2800
assert 0.4 <= p3["folding_chi2_df_kfold"] <= 2.0
assert 0.4 <= p3["folding_chi2_df_qfold_x"] <= 2.0

# Panel 4 exact checks
p4 = data["panel4"]
assert p4["solves_per_arm"] == 112
assert p4["hnp_verified_total"] == 112
assert p4["rho_verified_total"] == 112
assert p4["schnorr_verified_total"] == 112
assert p4["bp_verified_total"] == 112
assert p4["hnp_ols_fmul"]["slope"] < 0.20
assert 0.42 <= p4["rho_ols_fmul"]["slope"] <= 0.58
assert 0.42 <= p4["schnorr_ols_fmul"]["slope"] <= 0.58
assert 0.42 <= p4["bp_ols_fmul"]["slope"] <= 0.58
assert p4["rho_wins_vs_schnorr_fmul"] == 28
assert p4["rho_wins_vs_bp_fmul"] == 28
assert p4["rho_wins_all_cold_ip_fmul"] == 28
assert p4["rho_wins_all_cold_ip_wall"] == 28
assert p4["min_schnorr_overhead_fmul"] > 1.0
assert p4["min_bp_overhead_fmul"] > 1.0

# Panel 5 Lean 4 exact checks
l_path = lab_dir / claim["lean_file"]
l_bytes = l_path.read_bytes()
assert hashlib.sha256(l_bytes).hexdigest() == claim["lean_sha256"], "lean sha256 mismatch"
l_text = l_bytes.decode("utf-8")
assert "sorry" not in l_text
assert "native_decide" not in l_text
assert "\naxiom " not in l_text
theorem_count = sum(1 for line in l_text.splitlines() if line.startswith("theorem "))
assert theorem_count == claim["lean_theorems"] and theorem_count >= 105

total_verified = (
    p1["honest_passed"]
    + p1["rewind_recovered"]
    + p1["nonce_reuse_recovered"]
    + p1["showcase_hnp_verified"]
    + p1["showcase_rho_verified"]
    + p2["ipa_total_accepted"]
    + p2["ipa_rewind_recovered"]
    + p2["sumcheck_honest_accepted"]
    + p3["real_valid"]
    + p3["sim_valid"]
    + p3["folding_exact_verified"]
    + p4["hnp_verified_total"]
    + p4["rho_verified_total"]
    + p4["schnorr_verified_total"]
    + p4["bp_verified_total"]
)

print(
    json.dumps(
        {
            "status": "accept",
            "score": int(total_verified),
            "detail": (
                f"elapsed={data['elapsed_s']:.3f}s, "
                f"p1=3000/3000+20/20_show(max={p1['showcase_max_speedup_fmul']:.2f}x), "
                f"p2=48/48_ipa+24/24_rew+200/200_sc(cheat=0/200,v10={v10_rows[0]['asymmetry_ratio']:.1f}x), "
                f"p3=28000/28000_hvzk(auc={p3['hvzk_auc_combined']:.4f},mi={p3['hvzk_mi_bc_s_ck']:.5f}b,leaky_mi={p3['leaky_mi_bc_s_ck']:.3f}b),fold=2800/2800, "
                f"p4=448/448_e2e(hnp_ols={p4['hnp_ols_fmul']['slope']:.4f},rho_ols={p4['rho_ols_fmul']['slope']:.4f},sch_ols={p4['schnorr_ols_fmul']['slope']:.4f},bp_ols={p4['bp_ols_fmul']['slope']:.4f},wins=28/28), "
                f"lean={theorem_count}_theorems_0_sorry"
            ),
        }
    )
)
