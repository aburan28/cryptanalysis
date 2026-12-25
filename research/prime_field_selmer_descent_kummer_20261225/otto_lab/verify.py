#!/usr/bin/env python3
"""Otto V0-evaluator verifier for PRIME-SELMER-DESCENT-KUMMER-LIFT-20261225."""
import hashlib
import json
import re
import sys
from pathlib import Path

lab_dir = Path(__file__).resolve().parent
claim_path = Path(sys.argv[1]) if len(sys.argv) > 1 else lab_dir / "claim.json"
claim = json.loads(claim_path.read_text(encoding="utf-8"))

m_path = lab_dir / claim["measurements_file"]
m_bytes = m_path.read_bytes()
assert hashlib.sha256(m_bytes).hexdigest() == claim["measurements_sha256"], "measurements sha256 mismatch"
data = json.loads(m_bytes.decode("utf-8"))

assert data["study_id"] == "PRIME-SELMER-DESCENT-KUMMER-LIFT-20261225"
assert data["elapsed_s"] < 45.0, f"elapsed_s {data['elapsed_s']} >= 45s"
assert data["falsifier_triggered"] is False

# Panel 1A: 10/10 E(Q) positive controls with ~4x and ~9x height compression
assert data["panel1_eq_total"] == 10
assert data["panel1_eq_passed"] == 10
assert data["panel1_eq_pos_ctrl_pass_rate"] == 1.0
assert 3.90 <= data["panel1_eq_mean_ratio_2x"] <= 4.10
assert 8.75 <= data["panel1_eq_mean_ratio_3x"] <= 9.25

# Panel 1B: 32 prime-order curves, 64,000/64,000 exact C_d/C_3 parity, invariant lift height
assert data["panel1_fp_curves_total"] == 32
assert data["panel1_cd_parity_ok"] == 32000
assert data["panel1_c3_parity_ok"] == 32000
assert data["panel1_cover_parity_rate"] == 1.0
assert 0.99 <= data["panel1_fp_lll2_height_ratio_m2"] <= 1.01

# Panel 2: 48 curves (24 prime-order + 12 cofactor-2 + 12 cofactor-3)
assert data["panel2_curves_total"] == 48
assert data["panel2_cofactor2_recovery_rate"] == 1.0
assert abs(data["panel2_cofactor2_mi_bits"] - 1.0) < 1e-5
assert data["panel2_cofactor2_legendre_prod_rate"] == 1.0
assert data["panel2_cofactor3_recovery_rate"] == 1.0
assert abs(data["panel2_cofactor3_mi_bits"] - 1.584963) < 1e-4
assert data["panel2_prime_subgroup_min_trivial_rate"] == 1.0
assert data["panel2_prime_subgroup_max_mi_bits"] == 0.0

# Panel 3: 8 curves (12..18b), 100% cold E2E verification, 0/8 |Z|>=3, super-rho scaling
assert data["panel3_curves_total"] == 8
assert data["panel3_rho_solved"] == 240
assert data["panel3_cd_solved"] == 80
assert data["panel3_c3_solved"] == 80
assert data["panel3_cd_z_ge3_count"] == 0
assert data["panel3_c3_z_ge3_count"] == 0
assert data["panel3_cd_ols_exponent"] > data["panel3_rho_ols_exponent"] + 0.10
assert data["panel3_c3_ols_exponent"] > data["panel3_rho_ols_exponent"] + 0.10

# Panel 4: Lean 4 formalization integrity
lean_path = lab_dir / claim["lean_file"]
lean_bytes = lean_path.read_bytes()
assert hashlib.sha256(lean_bytes).hexdigest() == claim["lean_sha256"], "lean sha256 mismatch"
lean_text = lean_bytes.decode("utf-8")
assert not re.search(r"\b(sorry|axiom)\b", lean_text), "sorry or custom axiom found in Lean source"
thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
assert thm_count == claim["lean_theorems"] and thm_count >= 35, f"theorem count {thm_count}"

score = 10 + 64000 + 48 + 400 + thm_count
print(json.dumps({
    "status": "accept",
    "score": score,
    "detail": (
        f"P1A=10/10 E(Q) ({data['panel1_eq_mean_ratio_2x']:.3f}x/{data['panel1_eq_mean_ratio_3x']:.3f}x), "
        f"P1B=64000/64000 parity & LLL2={data['panel1_fp_lll2_height_ratio_m2']:.4f}, "
        f"P2=48 curves (cof2 MI=1.000, cof3 MI=1.585, E[N] MI=0.000), "
        f"P3=400/400 E2E (alpha rho={data['panel3_rho_ols_exponent']:.4f}, Cd={data['panel3_cd_ols_exponent']:.4f}, C3={data['panel3_c3_ols_exponent']:.4f}), "
        f"Lean={thm_count} theorems 0 sorry, elapsed={data['elapsed_s']:.3f}s"
    ),
}))
