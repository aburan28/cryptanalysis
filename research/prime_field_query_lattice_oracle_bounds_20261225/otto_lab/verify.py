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

assert data["experiment"] == "QUERY-LATTICE-ORACLE-BOUNDS-20261225"
assert data["sa_ref"] == "SA-13c"
assert data["falsifier_triggered"] is False
assert data["elapsed_s"] < 40.0

# Panel 1A checks
assert data["panel1a_exhaustive_curves"] == 48
assert data["panel1a_x_only_non_sign_collisions"] == 0
assert data["panel1a_y_unique_ok"] == 48
assert data["panel1a_xsum_unique_ok"] == 48
assert data["panel1a_rho_solves"] == 60
assert data["panel1a_rho_verified"] == 60
assert 0.42 <= data["panel1a_rho_group_ops_slope"] <= 0.60

# Panel 1B checks
assert data["panel1b_total_planted"] == 384
assert data["panel1b_total_planted_hits"] == 384
assert data["panel1b_total_collision_solves"] == 384
assert data["panel1b_total_collision_verified"] == 384
assert data["panel1b_min_dl_work_ratio_vs_d1"] >= 1.0
assert data["panel1b_max_direct_excess"] <= 0.01
assert data["panel1b_dl_work_d_exponent_at_20b"] > 0.35
assert data["panel1b_query_count_d_exponent_at_20b"] < -0.35

# Panel 2 checks
assert data["panel2_coppersmith_instances"] == 160
assert data["panel2_coppersmith_recovered"] == 160
assert data["panel2_coppersmith_recovery_rate"] == 1.0
assert data["panel2_blind_reductions"] == 1920
assert data["panel2_short_vec_excess"] == 0
assert data["panel2_rho_instances"] == 160
assert data["panel2_rho_verified"] == 160
assert data["panel2_m2_sa13c_slope"] >= 0.85
assert data["panel2_m3_charged_slope"] >= 0.57
assert data["panel2_m4_charged_slope"] >= 0.57
assert 0.45 <= data["panel2_rho_slope"] <= 0.58
assert data["panel2_min_lattice_slope_minus_rho"] > 0.0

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
            "score": int(data["total_verified_audit_events"]),
            "detail": (
                f"P1A=48/48 ex (0 coll), 60/60 rho (slope={data['panel1a_rho_group_ops_slope']:.4f}); "
                f"P1B=384/384 planted + 384/384 col (min_ratio={data['panel1b_min_dl_work_ratio_vs_d1']:.3f}x, "
                f"D_exp={data['panel1b_dl_work_d_exponent_at_20b']:.3f}); "
                f"P2=160/160 Coppersmith, 1920 blind (excess=0), m2={data['panel2_m2_sa13c_slope']:.4f}, "
                f"m3={data['panel2_m3_charged_slope']:.4f}, m4={data['panel2_m4_charged_slope']:.4f} "
                f"vs rho={data['panel2_rho_slope']:.4f}; lean_theorems={theorem_count}, lean_sorry=0"
            ),
        }
    )
)
