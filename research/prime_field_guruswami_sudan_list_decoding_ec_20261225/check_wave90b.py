#!/usr/bin/env python3
"""Pinned Otto V0-certificate checker for Wave 90B (EXP-PGRS-001)."""
import json
import pathlib
import re
import sys


def main() -> None:
    payload = json.loads(sys.stdin.read() or "{}")
    artifact = payload.get("artifact", {})
    results_path = pathlib.Path(artifact.get("results_path", "data/results.json"))
    lean_path = pathlib.Path(artifact.get("lean_path", "lean/GuruswamiSudanJohnsonEcWall.lean"))

    d = json.loads(results_path.read_text(encoding="utf-8"))
    p1 = d["panel_1"]
    p2 = d["panel_2"]
    p3 = d["panel_3"]
    p4 = d["panel_4"]
    lean_src = lean_path.read_text(encoding="utf-8")

    theorem_count = len(re.findall(r"(?m)^theorem\s+", lean_src))
    lean_no_block = re.sub(r"/-[\s\S]*?-/", "", lean_src)
    lean_no_comments = re.sub(r"--[^\n]*", "", lean_no_block)
    sorry_hits = len(re.findall(r"\bsorry\b", lean_no_comments))

    checks = [
        ("replay_bit_identical", d.get("replay_bit_identical") is True),
        ("p1_total_48", p1["total_instances"] == 48),
        ("p1_unique_all_48", p1["unique_bw_hits"] == 48 and p1["unique_sudan_hits"] == 48 and p1["unique_gs2_hits"] == 48),
        ("p1_sudan_48_bw_0", p1["sudan_regime_m1_hits"] == 48 and p1["sudan_regime_m2_hits"] == 48 and p1["sudan_regime_bw_hits"] == 0),
        ("p1_gs2_48_bw_0", p1["gs2_regime_m2_hits"] == 48 and p1["gs2_regime_bw_hits"] == 0),
        ("p1_gs2_list_le_4", 1 <= p1["gs2_max_list_len"] <= 4),
        ("p1_gs2_ols_lt_0_15", p1["gs2_ols_vs_p"]["slope"] < 0.15),
        ("p2_add_24_bw_0", p2["total_primes"] == 24 and p2["add_dlp_gs_hits"] == 24 and p2["add_dlp_bw_hits"] == 0),
        ("p2_quad_24_bw_0", p2["quad_gs_hits"] == 24 and p2["quad_bw_hits"] == 0),
        ("p2_ols_lt_0_12", p2["add_ols_vs_p"]["slope"] < 0.12 and p2["quad_ols_vs_p"]["slope"] < 0.12),
        ("p3_exhaustive_16_j0", p3["exhaustive_total"] == 16 and p3["exhaustive_deg_ge_m_minus_2"] == 16 and p3["exhaustive_zero_johnson"] == 16),
        ("p3_cold_gs_0_of_280", p3["cold_curves_total"] == 28 and p3["total_gs_runs"] == 280 and p3["total_sudan_nontrivial_hits"] == 0 and p3["total_gs2_nontrivial_hits"] == 0),
        ("p3_auc_in_band", 0.493 <= p3["pooled_auc_msb"] <= 0.507),
        ("p3_mi_bc_le_2e4", p3["pooled_mi_bc_bits"] <= 0.0002),
        ("p3_ag_w2_beyond_johnson", p3["ag_w2_rank_drop_exact"] == 28 and p3["ag_w2_over_full_rank"] == 28 and p3["ag_w2_in_johnson_count"] == 0),
        ("p3_ag_w3_beyond_johnson", p3["ag_w3_rank_drop_exact"] == 28 and p3["ag_w3_over_full_rank"] == 28 and p3["ag_w3_in_johnson_count"] == 0),
        ("p4_rho_112_verified", p4["cold_ec_pollard_rho_w16_neg"]["verified"] == 112 and p4["cold_ec_pollard_rho_w16_neg"]["censored"] == 0),
        ("p4_rho_ols_sqrt", 0.44 <= p4["cold_ec_pollard_rho_w16_neg"]["ols_vs_n"]["slope"] <= 0.56),
        ("p4_cold_gs_0_of_28", p4["cold_ec_gs_list_decode_probe"]["verified"] == 0),
        ("lean_theorems_ge_105", theorem_count >= 105),
        ("lean_zero_sorry", sorry_hits == 0),
    ]
    failed = [name for name, ok in checks if not ok]
    if failed:
        print(json.dumps({"status": "reject", "detail": f"failed checks: {', '.join(failed)}"}))
    else:
        print(json.dumps({
            "status": "accept",
            "detail": (
                f"all {len(checks)} Wave 90B checks passed: "
                f"P1=48/48 GS2 vs 0/48 BW (OLS={p1['gs2_ols_vs_p']['slope']:.4f}), "
                f"P2=24/24 add+quad (OLS={p2['add_ols_vs_p']['slope']:.4f}), "
                f"P3=16/16 J0 + 0/280 cold GS (AUC={p3['pooled_auc_msb']:.4f}, MI={p3['pooled_mi_bc_bits']:.6f}) + 0/28 AG in Johnson, "
                f"P4=112/112 W=16 rho (OLS={p4['cold_ec_pollard_rho_w16_neg']['ols_vs_n']['slope']:.4f}), "
                f"lean={theorem_count} theorems, 0 sorry"
            ),
        }))


if __name__ == "__main__":
    main()
