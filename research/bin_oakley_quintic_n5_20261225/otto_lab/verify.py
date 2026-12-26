#!/usr/bin/env python3
"""Pinned Otto evaluator for BIN-OAKLEY-QUINTIC-N5-20261225."""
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

assert data["experiment"] == "BIN-OAKLEY-QUINTIC-N5-20261225"
assert data["elapsed_s"] < 45.0

# Panel 1 checks
assert data["panel1_oakley_verified_count"] == 2
assert data["transfers_to_prime_field_fp"] is False
for row in data["panel1_oakley_rows"]:
    assert row["all_verified"] is True
    assert row["ghs_magic_number"] == 5
    assert row["ghs_genus"] == 16

# Panel 2 checks
assert data["panel2_stage0_f17_quadruples"] == 83521
assert data["panel2_stage0_f17_planted_ok"] is True
assert data["panel2_stage0_f17_disagreements"] == 0
assert data["panel2_char2_n5_identity_mismatches"] == 0
assert data["panel2_s6_e_terms"] == 703
assert data["panel2_s6_e_max_deg_x1"] == 16
assert data["panel2_s6_e1_to_e5_all_even"] is True
assert data["panel2_s6_red_distinct_mons"] == 1281
assert data["panel2_msolve_algebraic_agreement"] is True
assert data["panel2_d5_unreduced"] == 1048576
assert data["panel2_d5_frob_reduced"] == 65536

# Panel 3 checks
assert data["panel3_sat_planted_solved"] > 0
assert data["panel3_sat_witness_accuracy"] == 1.0
assert data["panel3_sat_false_sat_count"] == 0
assert data["panel3_cadical_n3_bridge_slope_k"] > 2.0
assert data["panel3_kissat_n3_bridge_slope_k"] > 2.0

# Panel 4 checks
assert data["panel4_best_direct_vs_ghs_m0_margin"] < 0.0
assert data["panel4_best_direct_vs_ghs_m1_margin"] < 0.0
assert data["panel4_best_direct_vs_ghs_m2_margin"] < 0.0
assert data["panel4_closure_verdict"] == "closed_dominated_by_ghs_genus16"

# Lean 4 checks
l_path = lab_dir / claim["lean_file"]
l_bytes = l_path.read_bytes()
assert hashlib.sha256(l_bytes).hexdigest() == claim["lean_sha256"], "lean sha256 mismatch"
l_text = l_bytes.decode()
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
assert theorem_count >= 32 and theorem_count == claim["lean_theorems"]

score = theorem_count + data["panel1_oakley_verified_count"] + data["panel3_sat_planted_verified"]
detail = (
    f"Panel1=2/2 (GHS g=16), Stage0=0/83521, S6_frob=16x (D=2^20->2^16, msolve_agree=5/5), "
    f"K5_frob_sparse=2^{data['panel2_k5_frob_sparse_rho_log2']:.2f}b, "
    f"SAT={data['panel3_sat_planted_verified']}/{data['panel3_sat_planted_solved']} (0 false-SAT, n3_k={data['panel3_cadical_n3_bridge_slope_k']:.2f}/{data['panel3_kissat_n3_bridge_slope_k']:.2f}), "
    f"vsGHS M0={data['panel4_best_direct_vs_ghs_m0_margin']:+.2f}b/M1={data['panel4_best_direct_vs_ghs_m1_margin']:+.2f}b/M2={data['panel4_best_direct_vs_ghs_m2_margin']:+.2f}b, "
    f"verdict={data['panel4_closure_verdict']}, fp_transfer=false, lean_theorems={theorem_count}, lean_sorry=0"
)
print(json.dumps({"status": "accept", "score": score, "detail": detail}))
