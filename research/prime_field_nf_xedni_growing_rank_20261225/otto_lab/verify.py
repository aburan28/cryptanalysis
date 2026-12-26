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

assert data["experiment"] == "NF-XEDNI-GROWING-RANK-20261225"
assert data["atlas_leads"] == [
    "LEAD-TRF-global-lift-small-height",
    "LEAD-ICP-char0-lifting-xedni-smoothness",
]
assert data["falsifier_triggered"] is False
assert data["panel1_falsifier"] is False
assert data["panel2_falsifier"] is False
assert data["panel3_falsifier"] is False
assert data["elapsed_s"] < 40.0

# Panel 1 checks (Prop 3 number-field relative-vs-absolute height normalization)
assert data["panel1_total_lifts"] == 3200
assert data["panel1_planted_trials"] == 80
assert data["panel1_planted_detected"] == 80
assert data["panel1_planted_detection_rate"] == 1.0
assert data["panel1_blind_trials_total"] == 1280
assert data["panel1_blind_global_ek_hits_total"] == 0
assert data["panel1_max_blind_z"] < 3.0
assert data["panel1_min_rel_slope_over_f"] >= 0.85
assert len(data["panel1_strata"]) == 8
assert all(
    abs(s["measured_abs_slope"] - s["theory_abs_slope"]) <= 0.12
    and abs(s["measured_rel_slope"] - s["theory_rel_slope"]) <= 0.15
    and s["blind_global_ek_hits"] == 0
    for s in data["panel1_strata"]
)

# Panel 2 checks (Prop 4 & Round 7-8 r=6..12 & reused-mask audit)
assert data["panel2_total_honest_trials"] == 768
assert data["panel2_planted_trials"] == 30
assert data["panel2_planted_detected"] == 30
assert data["panel2_planted_detection_rate"] == 1.0
assert data["panel2_blind_r10_r12_cubic_fits"] == 0
assert data["panel2_blind_r10_r12_total"] == 256
assert data["panel2_r9_mean_rho_t3"] < 4.94
assert data["panel2_rho_total_solves"] == 256
assert data["panel2_rho_total_verified"] == 256
assert data["panel2_rho_aa_max_drift"] == 0
assert data["panel2_min_xedni_vs_rho_ops30"] > 1.0
assert data["panel2_max_nontriv_z_b_ge_10"] < 3.0
assert len(data["panel2_cells"]) == 48
assert all(c["xedni_over_rho_ops30"] > 1.0 and c["global_eq_hits"] == 0 for c in data["panel2_cells"])

# Panel 3 checks (256-bit Silverman-Suzuki margin & overdetermination)
assert data["panel3_target_bits"] == 256
assert data["panel3_mazur_t"] == 16
assert data["panel3_s_star_256"] == 32
assert data["panel3_s32_weierstrass_overdet"] == 27
assert data["panel3_s32_cubic_overdet"] == 23
assert abs(data["panel3_r2_margin_bits"] - 114.8) < 0.2
assert abs(data["panel3_r6_margin_bits"] - 18.1) < 0.2
assert abs(data["panel3_r7_margin_bits"] - (-27.8)) < 0.2
assert abs(data["panel3_r9_margin_bits"] - (-149.5)) < 0.2
assert data["panel3_min_petsche_gap_r_ge_7"] > 1e13
assert len(data["panel3_rows"]) == 31
r32 = data["panel3_rows"][32 - 2]
assert r32["ss_u128_floor_b"] == 6 and r32["ss_u128_ceil_b"] == 7

# Lean 4 checks
l_path = lab_dir / claim["lean_file"]
l_bytes = l_path.read_bytes()
assert hashlib.sha256(l_bytes).hexdigest() == claim["lean_sha256"], "lean sha256 mismatch"
l_text = l_bytes.decode()
assert "sorry" not in l_text
theorem_count = sum(1 for line in l_text.splitlines() if line.startswith("theorem "))
assert theorem_count == claim["lean_theorems"] == 40, f"expected 40 theorems, found {theorem_count}"

print(
    json.dumps(
        {
            "status": "accept",
            "score": int(data["panel1_total_lifts"] + data["panel2_total_honest_trials"]),
            "detail": (
                f"panel1=3200 lifts (rel/f in [{data['panel1_min_rel_slope_over_f']:.4f},{data['panel1_max_rel_slope_over_f']:.4f}], "
                f"planted 80/80, blind_glob=0/1280, max_z={data['panel1_max_blind_z']:.2f}), "
                f"panel2=768 trials (planted 30/30, blind_r10_12_fits=0/256, r9_rho={data['panel2_r9_mean_rho_raw']:.2f}->t3={data['panel2_r9_mean_rho_t3']:.2f}, "
                f"rho=256/256 drift=0, xedni/rho>={data['panel2_min_xedni_vs_rho_ops30']:.2f}x), "
                f"panel3=256b r=2..32 (s32 W_od=27 C_od=23 R_min={data['panel3_s32_r_min']:.2f} gap>={data['panel3_min_petsche_gap_r_ge_7']:.2e}), "
                f"lean_theorems={theorem_count}, lean_sorry=0"
            ),
        }
    )
)
