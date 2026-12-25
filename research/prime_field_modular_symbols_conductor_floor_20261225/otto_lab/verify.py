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
data = json.loads(m_bytes.decode("utf-8"))

assert data["experiment"] == "PRIME-MODULAR-SYMBOLS-CONDUCTOR-FLOOR-20261225"
assert data["expspec_id"] == "EXP-PMSCF-001"
assert data["falsifier_triggered"] is False
assert data["panel1_falsifier"] is False
assert data["panel2_falsifier"] is False
assert data["panel3_falsifier"] is False
assert data["elapsed_s"] < 45.0

# Panel 1: Live Manin Symbols & Eichler-Shimura positive control
assert data["panel1_levels_total"] == 9
assert data["panel1_levels_genus_matched"] == 9
assert data["panel1_p1_psi_matched"] == 9
assert data["panel1_hecke_checks_total"] == 98
assert data["panel1_hecke_checks_passed"] == 98
assert data["panel1_eichler_shimura_match_rate"] == 1.0
assert all(
    r["dim_s2_plus"] == r["expected_genus"]
    and r["p1_size"] == r["expected_psi"]
    and r["hecke_invariance_ok"] is True
    and r["checks_passed"] == r["checks_total"]
    for r in data["panel1_levels"]
)

# Panel 2: Global lift naive-height & conductor floor (8..17b)
assert data["panel2_total_unique_j_q"] > 100_000
assert data["panel2_primes_total"] == 30
assert data["panel2_targets_total"] == 480
assert data["panel2_targets_hit_total"] == 480
assert 1.12 <= data["panel2_h50_log_slope"] <= 1.28
assert data["panel2_h50_log_r2"] >= 0.99
assert data["panel2_psi_over_sqrtp_log_slope"] > 0.50
assert data["panel2_17b_psi_over_sqrtp"] > 100.0 * data["panel2_8b_psi_over_sqrtp"]

# Panel 3: Free small-conductor rank-1 & rank-2 Mordell-Weil oracle control
assert data["panel3_total_prime_order_reductions"] == 35
assert data["panel3_homomorphism_checks_total"] == 1050
assert data["panel3_homomorphism_checks_passed"] == 1050
assert data["panel3_max_m15_y_den_digits_overall"] > 100
assert data["panel3_max_y_den_digits_overall"] > 300
assert data["panel3_planted_total"] == 120
assert data["panel3_planted_bounded_d_recovered"] == 120
assert data["panel3_planted_lll_recovered"] == 120
assert data["panel3_planted_recovery_rate"] == 1.0
assert data["panel3_cold_targets_total"] == 120
assert data["panel3_cold_shifts_total"] == 7680
assert data["panel3_cold_hits_b_ge_16"] == 0
assert data["panel3_cold_z_score"] < 3.0
assert data["panel3_rho_total_solves"] == 120
assert data["panel3_rho_total_verified"] == 120
assert data["panel3_rho_max_aa_drift"] == 0
assert data["panel3_lift_over_rho_20b"] > 10.0

# Panel 4: Zero-dependency core Lean 4 formalization
l_path = lab_dir / claim["lean_file"]
l_bytes = l_path.read_bytes()
assert hashlib.sha256(l_bytes).hexdigest() == claim["lean_sha256"], "lean sha256 mismatch"
l_text = l_bytes.decode("utf-8")
assert "sorry" not in l_text
theorem_count = sum(1 for line in l_text.splitlines() if line.startswith("theorem "))
assert theorem_count == claim["lean_theorems"] >= 55, f"expected >= 55 theorems, got {theorem_count}"

print(
    json.dumps(
        {
            "status": "accept",
            "score": int(
                data["panel1_hecke_checks_passed"]
                + data["panel2_targets_hit_total"]
                + data["panel3_homomorphism_checks_passed"]
                + data["panel3_rho_total_verified"]
                + theorem_count
            ),
            "detail": (
                f"P1=9/9 genera 98/98 Eichler-Shimura; "
                f"P2={data['panel2_total_unique_j_q']} unique_j H50_slope={data['panel2_h50_log_slope']:.4f} "
                f"(R2={data['panel2_h50_log_r2']:.4f}) psi/sqrtp_17b={data['panel2_17b_psi_over_sqrtp']:.1f}x; "
                f"P3=1050/1050 homo m15_y_dig={data['panel3_max_m15_y_den_digits_overall']} "
                f"planted=120/120 cold=0/7680 (z={data['panel3_cold_z_score']:.2f}) "
                f"rho=120/120 (0 drift, S20={data['panel3_rho_20b_s']:.3f}) lift/rho_20b={data['panel3_lift_over_rho_20b']:.2f}x; "
                f"Lean4={theorem_count} theorems (0 sorry)"
            ),
        }
    )
)
