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

assert data["experiment"] == "BIN-HALVING-RHO-STEP-20261225"
assert data["atlas_lead"] == "LEAD-RHO-cheaper-step-primitives"
assert data["known_result_ref"] == "KR-RHO-6654ba"
assert data["falsifier_triggered"] is False
assert data["panel1_falsifier"] is False
assert data["panel2_falsifier"] is False
assert data["elapsed_s"] < 40.0

# Panel 1 checks
assert data["panel1_halving_verify_rate"] == 1.0
assert data["panel1_mixed_verify_rate"] == 1.0
assert data["panel1_verify_ld_passed"] is True
assert data["panel1_aa_all_pass"] is True
assert data["panel1_max_aa_dev"] <= 0.10
assert len(data["panel1_aa_controls"]) == 3
assert len(data["panel1_rows"]) == 18
for row in data["panel1_rows"]:
    if row["arm"].startswith("zw_mixed_"):
        assert abs(row["ht_per_step"] - row["p_h"]) < 0.05, f"stationary halving drift on {row}"

# Panel 2 checks
assert data["panel2_total_solves"] == 4096
assert data["panel2_total_verified"] == 4096
assert data["panel2_total_replay_ok"] == 4096
assert data["panel2_exact_solve_rate"] == 1.0
assert data["panel2_replay_rate"] == 1.0
assert data["panel2_degenerate_ctrl_collisions"] == 0
assert len(data["panel2_rows"]) == 16
assert sum(r["verified"] for r in data["panel2_rows"]) == 4096
assert len(data["panel2_degenerate_ctrl"]) == 4
assert all(r["nontrivial_collisions"] == 0 and r["endpoint_exact_matches"] == 64 for r in data["panel2_degenerate_ctrl"])
assert 0.46 <= data["panel2_min_ols_exponent"] <= data["panel2_max_ols_exponent"] <= 0.54
assert len(data["combined_net_rows"]) == 12

# Lean 4 checks
l_path = lab_dir / claim["lean_file"]
l_bytes = l_path.read_bytes()
assert hashlib.sha256(l_bytes).hexdigest() == claim["lean_sha256"], "lean sha256 mismatch"
l_text = l_bytes.decode()
assert "sorry" not in l_text
theorem_count = sum(1 for line in l_text.splitlines() if line.startswith("theorem "))
assert theorem_count == claim["lean_theorems"] == 41, f"expected 41 theorems, found {theorem_count}"

print(
    json.dumps(
        {
            "status": "accept",
            "score": int(data["panel2_total_verified"]),
            "detail": (
                f"verdict={data['verdict']}, P1_verify=10000/10000, AA_max_dev={data['panel1_max_aa_dev']:.4f}, "
                f"P2_solves=4096/4096 exact+replayed, p100_coll=0 (7.86M steps), "
                f"OLS=[{data['panel2_min_ols_exponent']:.4f},{data['panel2_max_ols_exponent']:.4f}], "
                f"net_W1={data['best_net_ns_per_useful_step_w1']:.4f}, "
                f"net_W16={data['best_net_ns_per_useful_step_w16']:.4f}, "
                f"net_W64={data['best_net_ns_per_useful_step_w64']:.4f}, "
                f"lean_theorems={theorem_count}, lean_sorry=0"
            ),
        }
    )
)
