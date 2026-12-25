#!/usr/bin/env python3
"""Otto V0-evaluator verifier for PRIME-THETA-RIEMANN-F4-20261225."""
import hashlib
import json
import sys
from pathlib import Path

lab_dir = Path(__file__).resolve().parent
claim_path = Path(sys.argv[1]) if len(sys.argv) > 1 else lab_dir / "claim.json"
claim = json.loads(claim_path.read_text(encoding="utf-8"))

m_path = lab_dir / claim["measurements_file"]
m_bytes = m_path.read_bytes()
assert hashlib.sha256(m_bytes).hexdigest() == claim["measurements_sha256"], "measurements sha256 mismatch"
data = json.loads(m_bytes.decode("utf-8"))

assert data["study_id"] == "PRIME-THETA-RIEMANN-F4-20261225"
assert data["elapsed_s"] < 45.0, f"elapsed_s {data['elapsed_s']} >= 45s"
assert data["falsifier_triggered"] is False

# Panel 1: 18 curves x 1000 pairs = 18,000 exact isomorphism & Riemann identity checks
assert data["panel1_curves_total"] == 18
assert data["panel1_pairs_total"] == 18000
assert data["panel1_pairs_passed"] == 18000
assert data["panel1_isomorphism_pass_rate"] == 1.0

# Panel 2: 140 msolve 0.11.0 F4 runs with 100% exhaustive solution-set parity
assert data["panel2_total_runs"] == 140
assert data["panel2_solution_parity_ok"] == 140
assert data["panel2_solution_parity_rate"] == 1.0
assert data["panel2_planted_ctrl_runs"] == 20
assert data["panel2_planted_ctrl_recovered"] == 20
assert data["panel2_planted_ctrl_df4_drops"] == 20
assert data["panel2_hessian_b8_wins"] == 0
assert data["panel2_theta_b8_wins"] == 0
assert data["panel2_hessian_b8_cell_ratio_vs_s4"] > 100.0
assert data["panel2_theta_b8_cell_ratio_vs_s4"] > 100.0

# Panel 3: 12..18b native ratio yield null & 8/8 cold E2E DLP recovery
assert data["panel3_e2e_total"] == 8
assert data["panel3_e2e_recovered"] == 8
assert data["panel3_e2e_cold_recovery_rate"] == 1.0
assert data["panel3_native_z_exceeds3_count"] == 0

# Panel 4: Zero-dep Core Lean 4 Formalization
l_path = lab_dir / claim["lean_file"]
l_bytes = l_path.read_bytes()
assert hashlib.sha256(l_bytes).hexdigest() == claim["lean_sha256"], "lean sha256 mismatch"
l_text = l_bytes.decode("utf-8")
assert "sorry" not in l_text
theorem_count = sum(1 for line in l_text.splitlines() if line.startswith("theorem "))
assert theorem_count == claim["lean_theorems"] == 54, f"expected 54 theorems, got {theorem_count}"

print(
    json.dumps(
        {
            "status": "accept",
            "score": int(data["panel1_pairs_passed"] + data["panel2_total_runs"] + data["panel3_e2e_recovered"] + theorem_count),
            "detail": (
                f"P1={data['panel1_pairs_passed']}/{data['panel1_pairs_total']} exact iso+Riemann, "
                f"P2={data['panel2_solution_parity_ok']}/{data['panel2_total_runs']} msolve parity "
                f"(planted={data['panel2_planted_ctrl_recovered']}/20, hess_b8={data['panel2_hessian_b8_cell_ratio_vs_s4']:.1f}x, "
                f"theta_b8={data['panel2_theta_b8_cell_ratio_vs_s4']:.1f}x, wins=0/8), "
                f"P3={data['panel3_e2e_recovered']}/8 cold E2E (|Z|>=3: 0/8), "
                f"Lean={theorem_count} theorems 0 sorry, elapsed={data['elapsed_s']:.3f}s"
            ),
        }
    )
)
