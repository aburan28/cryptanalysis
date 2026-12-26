#!/usr/bin/env python3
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

assert data["experiment"] == "PRIME-GALOIS-DREG-PRESENTATION-INV-20261225"
assert data["atlas_lead"] == "LEAD-ICE-curve-presentation-invariance"
assert data["falsifier_triggered"] is False
assert data["falsifier_panel1_triggered"] is False
assert data["falsifier_panel2_triggered"] is False
assert data["elapsed_s"] < 45.0

# Panel 1: Binary EXP-DREG-b2e82f Galois Control + Certified Velu ell in {3, 5} F4 Transport
assert data["panel1_total_runs"] == 240
assert data["panel1_degenerate_unit_count"] == 0
assert data["panel1_sat_planted"] + data["panel1_unsat_clean"] == 240
assert data["panel1_rust_runs"] == 140
assert data["panel1_rust_msolve_parity"] == 140
assert data["panel1_galois_pairs_total"] == 48
assert data["panel1_galois_dsolv_gaps"] == 0
assert data["panel1_galois_dsolv_gap_rate"] == 0.0
assert data["panel1a_galois_rank_pairs"] == 24
assert data["panel1a_galois_rank_gaps"] == 0
assert data["panel1a_gl_rank_pairs"] == 24
assert data["panel1a_gl_rank_gaps"] == 0
assert data["panel1_planted_witness_ok"] == data["panel1_planted_witness_total"] == 72
assert data["panel1_velu_unsat_pairs"] == 24
assert data["panel1_velu_strict_dsolv_wins"] == 0
assert data["panel1a_unmatched_sat_disagrees"] == data["panel1a_unmatched_sat_total"] == 12
assert len(data["binary_velu_certificates"]) == 6
assert all(c["certified"] and c["non_conjugate"] for c in data["binary_velu_certificates"])
assert len(data["panel1_cell_summaries"]) == 12

# Panel 2: Prime-Field Special-j & Certified Velu ell in {3, 5} F4 Solving-Degree Invariance
assert data["panel2_total_runs"] == 180
assert data["panel2_solution_set_parity_ok"] == 180
assert data["panel2_solution_set_parity_rate"] == 1.0
assert data["panel2_s3_counts_exact_9_10_13"] is True
assert data["panel2_special_j_dsolv_wins"] == 0
assert data["panel2_b8_systematic_cell_drop"] is False
assert len(data["prime_velu_certificates"]) == 6
assert all(c["certified"] for c in data["prime_velu_certificates"])
assert len(data["panel2_cell_summaries"]) == 9
for row in data["panel2_cell_summaries"]:
    expected_d = 8.0 + float(row["fb_size"])
    assert all(abs(d - expected_d) < 1e-9 for d in row["mean_dsolv"])

# Panel 3: Zero-dep Core Lean 4 Formalization
l_path = lab_dir / claim["lean_file"]
l_bytes = l_path.read_bytes()
assert hashlib.sha256(l_bytes).hexdigest() == claim["lean_sha256"], "lean sha256 mismatch"
l_text = l_bytes.decode()
assert "sorry" not in l_text
theorem_count = sum(1 for line in l_text.splitlines() if line.startswith("theorem "))
assert theorem_count == claim["lean_theorems"] == 51, f"expected 51 theorems, found {theorem_count}"

print(
    json.dumps(
        {
            "status": "accept",
            "score": int(data["panel1_total_runs"] + data["panel2_total_runs"]),
            "detail": (
                f"P1 runs={data['panel1_total_runs']} degen=0 galois_gap=0/48 rank_gap=0/24 gl_rank_gap=0/24 "
                f"rust_parity=140/140 planted=72/72 velu_wins=0/24 unmatched_sat_disagree=12/12, "
                f"P2 runs={data['panel2_total_runs']} parity=180/180 s3=(9,10,13) d_solv=8+|B| p2_wins=0, "
                f"lean_theorems={theorem_count} sorry=0, elapsed={data['elapsed_s']:.3f}s"
            ),
        }
    )
)
