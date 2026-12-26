#!/usr/bin/env python3
"""Pinned Otto evaluator for BIN-C2PNB-GAUDRY-N4-20261225."""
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
data = json.loads(m_bytes.decode())

assert data["experiment"] == "BIN-C2PNB-GAUDRY-N4-20261225"
assert data["atlas_leads"] == ["LEAD-ICB-composite-degree-c2pnb"]
assert data["falsifier_triggered"] is False
assert data["elapsed_s"] < 45.0

# Arm A checks
assert data["arm_a_c2pnb_verified_count"] == 5
assert data["arm_a_toy_subfield_g_hits"] == 0
assert data["arm_a_toy_subfield_cofactor_hits"] > 0
assert data["arm_a_toy_subfield_control_pass"] is True

# Arm B checks
assert data["arm_b_s5_total_terms"] == 100
assert data["arm_b_s5_e123_all_even"] is True
assert data["arm_b_unreduced_d_solv"] == 26
assert data["arm_b_unreduced_quotient_dim"] == 4096
assert data["arm_b_frob_d_solv"] == 14
assert data["arm_b_frob_quotient_dim"] == 512
assert data["arm_b_msolve_agreement"] is True
assert data["arm_b_dlp_recovery_rate"] == 1.0
assert data["arm_b_ctrial_frob_sparse_304_log2"] <= 27.0
assert data["arm_b_ctrial_frob_dense_304_log2"] <= 27.0
assert data["arm_b_ctrial_unreduced_dense_304_log2"] > 27.0

# Arm C checks
assert data["arm_c_null_pass"] is True
assert data["arm_c_all_zero_subfields"] is True
assert data["arm_c_all_zero_quartic_towers"] is True
assert data["arm_c_holdn_primitive_separation_ok"] is True
assert data["transfers_to_prime_field_fp"] is False

# Arm D checks
assert data["arm_d_t0_repro_pass"] is True
assert data["arm_d_t0_max_diff_bits"] <= 0.05
assert data["arm_d_m1_mesh_a_304_margin"] > 0.0
assert data["arm_d_m1_mesh_a_368_margin"] > 0.0
assert data["arm_d_m2_txm_p0_max_margin"] < 0.0
assert data["arm_d_m2_mm1_a_max_margin"] < 0.0

# Lean 4 checks
l_path = lab_dir / claim["lean_file"]
l_bytes = l_path.read_bytes()
assert hashlib.sha256(l_bytes).hexdigest() == claim["lean_sha256"], "lean sha256 mismatch"
l_text = l_bytes.decode()
# Check no `sorry` tactic in proof lines (ignoring `--` and `/- ... -/` comments)
in_block = False
for line in l_text.splitlines():
    s = line.strip()
    if s.startswith("/-"):
        in_block = True
    if in_block:
        if "-/" in s:
            in_block = False
        continue
    code = s.split("--", 1)[0]
    assert "sorry" not in code.split(), f"sorry found in proof code: {line}"
theorem_count = sum(1 for line in l_text.splitlines() if line.startswith("theorem "))
assert theorem_count >= 28 and theorem_count == claim["lean_theorems"]

score = theorem_count + data["arm_a_c2pnb_verified_count"] + len(data["arm_b_dlp_solves"])
detail = (
    f"ArmA=5/5, msolve_agree=true (D=4096->512), "
    f"c_trial_304(frob_sparse)={data['arm_b_ctrial_frob_sparse_304_log2']:.2f}b<=27b, "
    f"c_trial_304(unred_dense)={data['arm_b_ctrial_unreduced_dense_304_log2']:.2f}b>27b, "
    f"M1_304={data['arm_d_m1_mesh_a_304_margin']:+.2f}b, M2_p0_max={data['arm_d_m2_txm_p0_max_margin']:+.2f}b, "
    f"DLP=6/6, fp_transfer=false, lean_theorems={theorem_count}, lean_sorry=0"
)
print(json.dumps({"status": "accept", "score": score, "detail": detail}))
