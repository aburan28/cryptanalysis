#!/usr/bin/env python3
"""Pinned Otto verifier for Wave 99D (EXP-PVAL-001)."""
import hashlib
import json
import pathlib
import re
import sys

req = json.loads(sys.stdin.read())
claim = req["artifact"]
lab_dir = pathlib.Path(__file__).resolve().parent
study_dir = lab_dir.parent
repo_root = study_dir.parent.parent

res_path = repo_root / "benchmarks" / "20261226-prime-valiant-circuit-det-perm-ec" / "results.json"
res_bytes = res_path.read_bytes()
assert hashlib.sha256(res_bytes).hexdigest() == claim["results_sha256"], "results.json sha256 mismatch"
data = json.loads(res_bytes.decode())

assert data["experiment"] == "PRIME-VALIANT-ALGEBRAIC-CIRCUIT-DET-PERM-FORWARD-INVERSE-EC-20261225"
assert data["experiment_id"] == "EXP-PVAL-001"
assert data["wave"] == "99D"
assert data["falsifier_triggered"] is False
assert data["verdict"] == "CLOSED_OBSTRUCTED_VALIANT_CIRCUIT_WALL"
assert data["elapsed_s"] < 3.0

# Panel 1: VP vs VNP Det vs Perm
p1 = data["panel1"]
assert p1["total_f2_matches"] == p1["total_f2_trials"] == 70
assert p1["all_jn_ok"] is True
assert p1["all_diag_ok"] is True
assert p1["all_direct_match"] is True
assert 2.8 <= p1["det_poly_ols_log_n"]["slope"] <= 3.1
assert 1.0 <= p1["perm_exp_ols_tail_n"]["slope"] <= 1.25
assert p1["ratio_n14_gray_fmul"] > 200.0
assert p1["ratio_n14_direct_ops"] > 1000.0
assert p1["ratio_n18_gray_fmul"] > 2000.0

# Panel 2: O(log N) forward SLP & O(1) Mobius / linear controls
p2 = data["panel2"]
assert p2["curves_count"] == 24
assert p2["total_slp_matches"] == p2["total_slp_trials"] == 2400
assert p2["total_mobius_recovered"] == p2["total_mobius_trials"] == 2400
assert p2["total_mobius_jacobian_exact"] == 2400
assert p2["total_additive_recovered"] == p2["total_additive_trials"] == 2400
assert 0.06 <= p2["daa_ols"]["slope"] <= 0.12
assert 0.06 <= p2["mont_ols"]["slope"] <= 0.12
assert abs(p2["mobius_inv_ols"]["slope"]) < 1e-6
assert abs(p2["additive_inv_ols"]["slope"]) < 1e-6

# Panel 3A: Division polynomial degree explosion & full-rank inverse Hankel wall
p3a = data["panel3a"]
assert p3a["curves_count"] == 16
assert p3a["total_div_poly_pairs"] == 256
assert p3a["total_div_poly_deg_exact"] == 256
assert p3a["total_div_poly_gcd_one"] == 256
assert p3a["total_div_poly_eval_exact"] == 256
assert p3a["curves_full_interp_deg_ge_m_minus_2"] == 16
assert p3a["curves_low_rank_hankel"] == 0
assert p3a["curves_full_rank_hankel_inv"] == 16
assert p3a["curves_full_rank_hankel_seq"] == 16
assert p3a["max_ctrl_hankel_rank"] == 2
assert p3a["interp_deg_ols"]["r2"] > 0.999

# Panel 3B: Cold Jacobian, SLP, & Determinant-Trace probe wall
p3b = data["panel3b"]
assert p3b["curves_count"] == 28
assert p3b["total_cold_targets"] == 28000
assert p3b["total_quad_ctrl_curves_perfect"] == 28
assert p3b["total_panel4_probe_solves"] == 0
assert 0.49 <= p3b["overall_mean_auc"] <= 0.51
assert p3b["overall_mean_mi_bc"] < 0.005
assert p3b["max_abs_stouffer_z"] < 2.0

# Panel 4: E2E Head-to-Head
p4 = data["panel4"]
assert p4["curves_count"] == 28
assert p4["total_rho_verified"] == p4["total_targets"] == 112
assert p4["total_mobius_ec_solves"] == 0
assert p4["rho_peak_ram_bytes"] < 2048
assert 0.44 <= p4["rho_ops30_ols"]["slope"] <= 0.56

# Panel 5: Core Lean 4 formalization
lean_path = study_dir / "lean" / "ValiantCircuitDetPermEcWall.lean"
lean_bytes = lean_path.read_bytes()
assert hashlib.sha256(lean_bytes).hexdigest() == claim["lean_sha256"], "Lean sha256 mismatch"
lean_text = lean_bytes.decode()
theorems = re.findall(r"^theorem\s+[A-Za-z0-9_']+", lean_text, flags=re.M)
assert len(theorems) == claim["lean_theorem_count"] == 219
assert not re.search(r"(?m)^\s*(?:sorry|admit|axiom\s)|\bnative_decide\b", lean_text), "forbidden Lean token"

print(json.dumps({
    "status": "accept",
    "score": 1000,
    "detail": (
        f"Wave 99D verified: P1 F2=70/70 n14_gray={p1['ratio_n14_gray_fmul']:.1f}x n18_gray={p1['ratio_n18_gray_fmul']:.1f}x; "
        f"P2 SLP=2400/2400 (DAA {p2['daa_ols']['slope']:.4f}, Mont {p2['mont_ols']['slope']:.4f}) Mobius=2400/2400; "
        f"P3A div=256/256 full_interp=16/16 full_hankel=16/16; "
        f"P3B solves=0/112 AUC={p3b['overall_mean_auc']:.4f} MI={p3b['overall_mean_mi_bc']:.5f} max|StoufferZ|={p3b['max_abs_stouffer_z']:.2f}; "
        f"P4 rho=112/112 OLS={p4['rho_ops30_ols']['slope']:.4f} (720 B); "
        f"Lean4 theorems=219 sorry=0; elapsed={data['elapsed_s']:.3f}s"
    ),
}))
