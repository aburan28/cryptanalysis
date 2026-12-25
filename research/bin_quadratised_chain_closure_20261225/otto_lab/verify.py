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

assert data["experiment"] == "BIN-QUADRATISED-CHAIN-CLOSURE-20261225"
assert data["atlas_lead"] == "LEAD-ICE-quadratised-chain-representation"
assert data["falsifier_triggered"] is False
assert data["falsifier_arm3_triggered"] is False
assert data["falsifier_arm4_triggered"] is False
assert data["elapsed_s"] < 40.0

# Panel 1: exhaustive twist-exclusion & line-norm census (n in {7, 9, 11}, 12 curves)
assert data["panel1_curves"] == 12
assert data["panel1_total_triples"] == 8928204
assert data["panel1_mixed_triples"] == 0
assert data["panel1_trace_mismatches"] == 0
assert data["panel1_lift_checked"] == data["panel1_lift_ok"] > 40000
assert data["panel1_line_norm_checked"] == data["panel1_line_norm_ok"] == 12000
assert len(data["panel1_rows"]) == 12
assert all(r["mixed_triples"] == 0 and r["trace_mismatches"] == 0 for r in data["panel1_rows"])

# Panel 2: exact size & support census (32 cells, 128 systems)
assert data["panel2_cells"] == 32
assert data["panel2_systems"] == 128
assert data["panel2_identical_support_cells"] == 32
assert data["panel2_all_planted_ok"] is True
assert data["panel2_min_mu_over_w_terms_ratio"] > 1.25
assert data["panel2_max_mu_over_w_terms_ratio"] < 1.60
assert len(data["panel2_rows"]) == 32
assert all(r["mono_arm2"] == r["mono_arm3"] and r["all_planted_hold"] for r in data["panel2_rows"])

# Panel 3: zero-dep Rust MutantXL-F4 closure benchmark (6 cells, 48 draws, 192 solves)
assert data["panel3_cells"] == 6
assert data["panel3_draws"] == 48
assert data["panel3_runs"] == 192
assert data["panel3_unsat_draws"] == 36
assert data["panel3_censored"] == 0
assert data["panel3_false_refutations"] == 0
assert data["panel3_planted_ok"] == data["panel3_planted_total"] == 48
assert data["panel3_rust_msolve_matches"] == 192
assert data["panel3_arm3_strict_dclose_wins"] == 0
assert data["panel3_arm3_dclose_ties"] == 36
assert data["panel3_arm4_strict_dclose_wins"] == 0
assert data["panel3_arm4_dclose_ties"] == 36
assert len(data["panel3_cell_summaries"]) == 6

# Panel 4: msolve 0.11.0 Boolean F4 cross-check & scaling ladder (11 cells, 70 draws, 280 runs)
assert data["panel4_cells"] == 11
assert data["panel4_draws"] == 70
assert data["panel4_runs"] == 280
assert data["panel4_unsat_draws"] == 51
assert data["panel4_sat_draws_total"] == 19
assert data["panel4_sat_draws_agreed"] == 19
assert data["panel4_witness_agreement_rate"] == 1.0
assert data["panel4_msolve_false_refutations"] == 0
assert data["panel4_arm3_strict_f4deg_wins"] == 0
assert data["panel4_min_cells_arm3_over_arm2"] > 1.35
assert data["panel4_min_cells_arm2_over_arm1"] > 2.30
assert len(data["panel4_cell_summaries"]) == 11
assert all(s["cells_ratio_arm3_over_arm2"] > 1.35 for s in data["panel4_cell_summaries"])
assert all(s["cells_ratio_arm2_over_arm1"] > 2.30 for s in data["panel4_cell_summaries"])

# Panel 5: Lean 4 formalization checks
l_path = lab_dir / claim["lean_file"]
l_bytes = l_path.read_bytes()
assert hashlib.sha256(l_bytes).hexdigest() == claim["lean_sha256"], "lean sha256 mismatch"
l_text = l_bytes.decode()
assert "sorry" not in l_text
theorem_count = sum(1 for line in l_text.splitlines() if line.startswith("theorem "))
assert theorem_count == claim["lean_theorems"] == 50, f"expected 50 theorems, found {theorem_count}"

print(
    json.dumps(
        {
            "status": "accept",
            "score": int(data["panel3_runs"] + data["panel4_runs"]),
            "detail": (
                f"P1 triples={data['panel1_total_triples']} mixed=0 mismatch=0 lift={data['panel1_lift_ok']}/{data['panel1_lift_checked']}, "
                f"P2 identical_support=32/32 terms_ratio=[{data['panel2_min_mu_over_w_terms_ratio']:.3f}x,{data['panel2_max_mu_over_w_terms_ratio']:.3f}x], "
                f"P3 Rust/msolve=192/192 uncensored arm3_dclose_wins=0/36 arm4_dclose_wins=0/36, "
                f"P4 msolve=280 runs witness=19/19 arm3_f4_wins=0/51 arm3/arm2_cells=[{data['panel4_min_cells_arm3_over_arm2']:.2f}x,{data['panel4_max_cells_arm3_over_arm2']:.2f}x] "
                f"arm2/arm1_cells=[{data['panel4_min_cells_arm2_over_arm1']:.2f}x,{data['panel4_max_cells_arm2_over_arm1']:.2f}x], "
                f"lean_theorems={theorem_count}, lean_sorry=0, elapsed={data['elapsed_s']:.3f}s"
            ),
        }
    )
)
