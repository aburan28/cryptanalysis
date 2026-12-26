#!/usr/bin/env python3
"""Pinned Otto verifier for Wave 91A (PRIME-MULTIPARTY-THRESHOLD-SHAMIR-LAGRANGE-DKG-VS-COLD-EC-20261225)."""
import hashlib
import json
import pathlib
import re
import sys

req = json.loads(sys.stdin.read())
claim = req["artifact"]
lab_dir = pathlib.Path(__file__).parent

m_path = lab_dir / claim["measurements_file"]
m_bytes = m_path.read_bytes()
assert hashlib.sha256(m_bytes).hexdigest() == claim["measurements_sha256"], "measurements sha256 mismatch"
data = json.loads(m_bytes.decode("utf-8"))

assert data["study_id"] == "PRIME-MULTIPARTY-THRESHOLD-SHAMIR-LAGRANGE-DKG-VS-COLD-EC-20261225"
assert data["expspec_id"] == "EXP-PTHS-001"
assert data["wave"] == "91A"
assert data["falsifier_triggered"] is False
assert data["elapsed_s"] < 20.0

# Panel 1: Exact t-Share Shamir + Feldman & Pedersen VSS Positive Control A (24 curves 12b..22b)
p1 = data["panel1"]
assert p1["curves_count"] == 24
assert p1["vss_trials"] == 384
assert p1["feldman_honest_shares_passed"] == p1["feldman_honest_shares_checked"] == 2304
assert p1["feldman_corrupt_shares_rejected"] == p1["feldman_corrupt_shares_checked"] == 384
assert p1["lagrange_reconstructed"] == 384
assert p1["pedersen_honest_shares_passed"] == p1["pedersen_honest_shares_checked"] == 2304
assert p1["pedersen_trapdoor_forgeries"] == 384
assert p1["pedersen_binding_extractions"] == 384
assert p1["rho_verified"] == p1["rho_trials"] == 96
assert abs(p1["lagrange_ols_slope"]) <= 0.02
assert p1["speedup_22b"] > 100.0

# Panel 2: Active Fault Degree-Drop & Biased Top-Coefficient Collapse Positive Control B
p2 = data["panel2"]
assert p2["curves_count"] == 24
assert p2["degdrop_verified"] == p2["degdrop_trials"] == 96
assert p2["biased_verified"] == p2["biased_trials"] == 96
assert abs(p2["degdrop_ols_slope"]) <= 0.02
assert 0.20 <= p2["kangaroo_ols_slope"] <= 0.30
assert p2["kangaroo_ols_slope"] < p2["rho_ols_slope"] - 0.15

# Panel 3: Core Cold (t-1)-Share + Feldman Simulator Identity & Zero-Leakage Wall (28,000 transcripts)
p3 = data["panel3"]
assert p3["curves_count"] == 28
assert p3["transcripts_total"] == 28000
assert p3["simulator_exact_matches"] == 28000
assert p3["coeff_identity_exact_matches"] == 28000
assert abs(p3["auc_tminus1_share_sum_lsb"] - 0.5) < 0.02
assert abs(p3["auc_tminus1_feldman_x_lsb"] - 0.5) < 0.02
assert abs(p3["auc_tminus1_sim_offset_lsb"] - 0.5) < 0.02
assert abs(p3["auc_tminus1_feldman_x_msb"] - 0.5) < 0.02
assert p3["auc_t_share_control_lsb"] == 1.0
assert p3["mi_bc_share_sum_lsb"] < 0.01
assert p3["mi_bc_feldman_x_lsb"] < 0.01
assert p3["mi_bc_feldman_x_msb"] < 0.01
assert p3["mi_bc_t_share_control_lsb"] > 0.99
assert p3["pedersen_zk_exact"] == p3["pedersen_zk_total"] == 2800
assert p3["additive_dkg_exact"] == p3["additive_dkg_total"] == 2800
assert abs(p3["additive_dkg_auc_lsb"] - 0.5) < 0.03
assert p3["additive_dkg_mi_bc_lsb"] < 0.01

# Panel 4: End-to-End Live 5-Arm Benchmarks (28 curves 12b..18b)
p4 = data["panel4"]
assert p4["curves_count"] == 28
assert p4["targets_per_arm"] == 112
assert p4["lagrange_verified"] == 112
assert p4["kangaroo_verified"] == 112
assert p4["rho_bare_verified"] == 112
assert p4["rho_feldman_verified"] == 112
assert p4["extrapolation_probes"] == 28
assert p4["extrapolation_solves"] == 0
assert abs(p4["lagrange_ols_slope"]) <= 0.02
assert p4["kangaroo_ols_slope"] < 0.36
assert 0.44 <= p4["rho_bare_ols_slope"] <= 0.56
assert 0.44 <= p4["rho_feldman_ols_slope"] <= 0.56
assert 0.85 <= p4["feldman_over_bare_ratio"] <= 1.15
assert abs(p4["welch_z_feldman_vs_bare"]) < 2.5

# Panel 5: Zero-Dep Core Lean 4 Formalization (>= 120 public constructive theorems, 0 sorry)
l_path = lab_dir / claim["lean_file"]
l_bytes = l_path.read_bytes()
assert hashlib.sha256(l_bytes).hexdigest() == claim["lean_sha256"], "lean sha256 mismatch"
l_text = l_bytes.decode("utf-8")
theorems = re.findall(r"^theorem\s+[A-Za-z0-9_']+", l_text, flags=re.M)
assert len(theorems) == claim["lean_theorems"] >= 120
# Strip block/line comments before checking for sorry/admit/axiom
code_only = re.sub(r"/-.*?-/", "", l_text, flags=re.S)
code_only = re.sub(r"--[^\n]*", "", code_only)
assert not re.search(r"\b(sorry|admit)\b|^axiom\s", code_only, flags=re.M), "forbidden sorry/admit/axiom"

print(json.dumps({
    "status": "accept",
    "score": 28000,
    "detail": (
        f"Wave 91A verified: P1 Feldman=2304/2304 Lag=384/384 (22b={p1['speedup_22b']:.1f}x) Ped=384/384; "
        f"P2 DegDrop=96/96 Kang=96/96 (OLS={p2['kangaroo_ols_slope']:.4f} vs Rho={p2['rho_ols_slope']:.4f}); "
        f"P3 Sim=28000/28000 AUC_fx={p3['auc_tminus1_feldman_x_lsb']:.4f} MI_bc={p3['mi_bc_feldman_x_lsb']:.6f} vs Ctrl=1.0000; "
        f"P4 Bare=112/112 vs FeldRho=112/112 (ratio={p4['feldman_over_bare_ratio']:.4f}x Z={p4['welch_z_feldman_vs_bare']:+.2f}) Extrap=0/28; "
        f"Lean4 theorems={len(theorems)} sorry=0; elapsed={data['elapsed_s']:.3f}s"
    ),
}))
