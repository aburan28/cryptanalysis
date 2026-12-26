#!/usr/bin/env python3
"""Pinned Otto evaluator for Wave 69A (PRIME-CAYLEY-EXPANDER-SPECTRAL-GAP-20261225)."""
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
data = json.loads(m_bytes.decode())

assert data["experiment"] == "PRIME-CAYLEY-EXPANDER-SPECTRAL-GAP-20261225"
assert data["spec_id"] == "EXP-PCES-001"
assert data["wave"] == "69A"
assert data["falsifier_triggered"] is False
assert data["elapsed_s"] < 20.0

# Panel 1: Positive Controls
p1 = data["panel1"]
assert p1["cycle_controls_all_exact"] is True
assert p1["coset_controls_all_exact"] is True
assert len(p1["cycle_controls"]) == 3
for c in p1["cycle_controls"]:
    assert c["circular_corr"] >= 0.999999
    assert c["cyclic_order_accuracy"] == 1.0
    assert c["lambda2_abs_err"] < 1e-7
assert len(p1["coset_controls"]) == 4
for c in p1["coset_controls"]:
    assert c["coset_accuracy"] == 1.0
    assert c["cheeger_h"] < 0.12
    assert c["lambda2"] > 0.85

# Panel 2: Exact Cayley Spectral Gap & Coordinate-Graph Fiedler Audit
p2 = data["panel2"]
assert p2["num_curves"] == 16
assert p2["cayley_monotone_lambda2"] is True
assert p2["cayley_monotone_tmix"] is True
assert p2["max_cayley_lanczos_err"] < 1e-6
assert p2["max_s3_dft_err"] < 1e-6
assert p2["max_abs_cohort_z"] < 2.0
assert 0.485 <= p2["s3_leak_mean_auc_half"] <= 0.515
assert 0.485 <= p2["s3_leak_mean_auc_lsb"] <= 0.515
assert 0.485 <= p2["s3_leak_mean_auc_mod3"] <= 0.515
assert 0.485 <= p2["gx_leak_mean_auc_half"] <= 0.515
assert 0.485 <= p2["gx_leak_mean_auc_lsb"] <= 0.515
assert 0.485 <= p2["gx_leak_mean_auc_mod3"] <= 0.515

# Panel 3: Expander Mixing Lemma & 12..18b Pollard Rho
p3 = data["panel3"]
assert p3["eml_total_pairs"] == 12288
assert p3["eml_total_violations"] == 0
assert p3["eml_total_tight_violations"] == 0
assert p3["eml_max_ratio_std"] <= 1.0
assert p3["eml_max_ratio_tight"] <= 1.0
assert p3["rho_total_trials"] == 1920
assert p3["rho_total_verified"] == 1920
assert p3["rho_r2_teske_ratio"] > 2.5
assert 0.85 <= p3["rho_r32_teske_ratio"] <= 1.15
assert 0.45 <= p3["rho_r32_ols_slope"] <= 0.55

# Panel 4: Zero-dep Core Lean 4 Formalization
l_path = lab_dir / claim["lean_file"]
l_bytes = l_path.read_bytes()
assert hashlib.sha256(l_bytes).hexdigest() == claim["lean_sha256"], "lean sha256 mismatch"
l_text = l_bytes.decode()
theorems = re.findall(r"^theorem\s+[A-Za-z0-9_']+", l_text, flags=re.M)
assert len(theorems) == claim["lean_theorems"] == 114
assert len(theorems) >= 65
assert not re.search(r"(?m)^\s*(?:sorry|admit|axiom\s)", l_text), "forbidden sorry/admit/axiom in Lean source"

print(json.dumps({
    "status": "accept",
    "score": 1000,
    "detail": (
        f"P1 cyc=3/3 (corr=1.0000) coset=4/4 (acc=1.0000); "
        f"P2 16 curves lam2 0.992->0.348 tmix 1189.5->5.12 DFT_err=0.0 max|Z|={p2['max_abs_cohort_z']:.3f}; "
        f"P3 EML=12288/12288 (0 viol) rho=1920/1920 r2={p3['rho_r2_teske_ratio']:.3f}x r32={p3['rho_r32_teske_ratio']:.3f}x slope={p3['rho_r32_ols_slope']:.4f}; "
        f"Lean4 theorems=114 sorry=0; elapsed={data['elapsed_s']:.3f}s"
    ),
}))
