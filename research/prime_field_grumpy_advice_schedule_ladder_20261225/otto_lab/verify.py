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

assert data["experiment"] == "GRUMPY-ADVICE-SCHEDULE-LADDER-20261225"
assert data["atlas_leads"] == [
    "LEAD-RHO-grumpy-store-all-schedules",
    "LEAD-RHO-advice-table-variants",
]
assert data["experiment_refs"] == ["EXP-GRUMPY-eb8675", "EV-ECDLP-f6b3f5"]
assert data["falsifier_triggered"] is False
assert data["panel1_falsifier"] is False
assert data["panel2_falsifier"] is False
assert data["elapsed_s"] < 40.0

# Panel 1 checks
assert data["panel1_m1_max_discrepancy"] == 0
assert len(data["panel1_m1_exhaustive"]) == 16
assert all(r["abs_discrepancy"] == 0 and r["all_verified"] for r in data["panel1_m1_exhaustive"])
assert data["panel1_null_b"]["composite_l"] == 2062
assert data["panel1_null_b"]["instruments_disagree"] is True
assert data["panel1_null_b"]["ambiguous_targets"] > 0
assert data["panel1_pos_bsgs_all_pass"] is True
assert data["panel1_pos_classical_all_pass"] is True
assert data["panel1_bl_pin_all_pass"] is True
assert data["panel1_min_ols_exponent"] >= 0.48
assert data["panel1_max_ols_exponent"] <= 0.52
assert data["panel1_total_mc_targets"] == 98304
assert data["panel1_total_mc_verified"] == 98304
assert abs(data["panel1_pooled_mc_z"]) < 2.0
assert len(data["panel1_rows"]) == 48
assert all(r["full_coverage"] and r["mc_verified"] == 2048 for r in data["panel1_rows"])
assert data["panel1_best_neg_c_20b"] < 1.0607

# Panel 2 checks
assert len(data["panel2_curves"]) == 6
assert len(data["panel2_rows"]) == 15
assert data["panel2_total_solves"] == 7680
assert data["panel2_total_verified"] == 7680
assert data["panel2_exact_recovery_rate"] == 1.0
assert data["panel2_max_working_pool_ratio"] <= 2.0 + 1e-9
assert data["panel2_min_tmd_product"] >= 1.0
assert data["panel2_min_tmd_product_peak"] >= 1.0
assert data["panel2_min_null_vs_standard_ops30"] >= 3.0
assert sum(r["verified"] for r in data["panel2_rows"]) == 7680

# Lean 4 checks
l_path = lab_dir / claim["lean_file"]
l_bytes = l_path.read_bytes()
assert hashlib.sha256(l_bytes).hexdigest() == claim["lean_sha256"], "lean sha256 mismatch"
l_text = l_bytes.decode()
assert "sorry" not in l_text
theorem_count = sum(1 for line in l_text.splitlines() if line.startswith("theorem "))
assert theorem_count == claim["lean_theorems"] == 36, f"expected 36 theorems, found {theorem_count}"

print(
    json.dumps(
        {
            "status": "accept",
            "score": int(data["panel2_total_verified"]),
            "detail": (
                f"panel1_m1_disc=0 (16/16), null_b_ambig={data['panel1_null_b']['ambiguous_targets']}/2062, "
                f"best_plain_20b={data['panel1_best_plain_c_20b']:.4f}, best_neg_20b={data['panel1_best_neg_c_20b']:.4f}, "
                f"ols=[{data['panel1_min_ols_exponent']:.4f},{data['panel1_max_ols_exponent']:.4f}], "
                f"mc=98304/98304 (pooled_z={data['panel1_pooled_mc_z']:.2f}), "
                f"panel2=7680/7680 exact (min_tmd_active={data['panel2_min_tmd_product']:.2f}, "
                f"min_tmd_peak={data['panel2_min_tmd_product_peak']:.2f}, "
                f"null/std>={data['panel2_min_null_vs_standard_ops30']:.2f}x), "
                f"lean_theorems={theorem_count}, lean_sorry=0"
            ),
        }
    )
)
