#!/usr/bin/env python3
import hashlib
import json
import math
import pathlib
import sys

req = json.loads(sys.stdin.read())
claim = req["artifact"]
lab_dir = pathlib.Path(__file__).parent

m_path = lab_dir / claim["measurements_file"]
m_bytes = m_path.read_bytes()
assert hashlib.sha256(m_bytes).hexdigest() == claim["measurements_sha256"], "measurements sha256 mismatch"
data = json.loads(m_bytes.decode())

assert data["experiment"] == "ML-LEARNABILITY-BEAM-AUDIT-20261225"
assert data["atlas_lead"] == "LEAD-EXO-ml-learned-models"
assert data["experiment_ref"] == "EXP-ECDLP-9f7772"
assert data["idea_ref"] == "IDEA-20260806-94676a"
assert data["falsifier_triggered"] is False
assert data["panel1_falsifier"] is False
assert data["panel2_falsifier"] is False
assert data["panel3_falsifier"] is False
assert data["elapsed_s"] < 40.0

# Panel 1 checks
assert data["panel1_prime_curves"] == 24
assert data["panel1_cofactor2_curves"] == 24
assert data["panel1_min_pos_control_acc"] >= 0.98
assert data["panel1_min_pos_control_z"] > 30.0
assert data["panel1_max_genuine_abs_z"] < 3.0
assert data["panel1_max_abs_z_diff"] < 2.0
assert len(data["panel1_cofactor2_summary"]) == 3
assert all(r["acc"] >= 0.98 and r["z"] > 30.0 for r in data["panel1_cofactor2_summary"])
comps = data["panel1_comparisons"]
assert len(comps) == 9
assert all(abs(r["genuine_z"]) < 3.0 and abs(r["z_diff"]) < 2.0 and r["pos_planted_acc"] >= 0.98 for r in comps)
# Verify pooled TOST equivalence within +/-1.5%
g_mean = sum(r["genuine_acc"] for r in comps) / len(comps)
n_mean = sum(r["null_acc"] for r in comps) / len(comps)
n_tot = len(comps) * 24 * 1024
diff = g_mean - n_mean
se = math.sqrt(g_mean * (1.0 - g_mean) / n_tot + n_mean * (1.0 - n_mean) / n_tot)
assert abs(diff) + 1.6448536 * se < 0.015

# Panel 2 checks
assert data["panel2_curves"] == 48
assert data["panel2_targets"] == 768
assert data["panel2_core_targets"] == 192
assert data["panel2_extension_targets"] == 576
assert data["panel2_total_solves"] == 3840
assert data["panel2_total_verified"] == 3840
assert data["panel2_exact_recovery_rate"] == 1.0
assert data["panel2_rho_aa_max_drift"] == 0
assert data["panel2_beam_hit_z"] < 3.0
assert data["panel2_min_beam_vs_rho_cold_ops30"] > 1.0
assert data["panel2_min_beam_vs_rho_amort_ops30"] > 1.0
assert data["panel2_min_beam_vs_bsgs_amort_ops30"] > 1.0
assert data["panel2_min_beam_vs_bl_online_ops30"] > 1.0
assert data["panel2_min_beam_vs_bl_amort_ops30"] > 1.0
p2_rows = data["panel2_rows"]
assert len(p2_rows) == 20
assert sum(r["verified"] for r in p2_rows) == 3840

# Panel 3 checks
assert data["panel3_curves"] == 12
assert data["panel3_pos_additive_min_r2"] > 0.99
assert data["panel3_pos_torus_min_r2"] > 0.99
assert data["panel3_max_genuine_heldout_r2_add"] <= 0.0
assert data["panel3_max_genuine_heldout_r2_corr"] < 0.05
assert data["panel3_genuine_unpenalized_std"] < 0.05
assert len(data["panel3_rows"]) == 12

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
                f"panel1_pos>={data['panel1_min_pos_control_acc']:.4f} (z>={data['panel1_min_pos_control_z']:.1f}), "
                f"gen_max|z|={data['panel1_max_genuine_abs_z']:.2f}, max|z_diff|={data['panel1_max_abs_z_diff']:.2f}, "
                f"panel2=3840/3840 exact (rho_aa_drift=0, beam_hits={data['panel2_total_beam_hits']}/768, "
                f"beam/rho_amort>={data['panel2_min_beam_vs_rho_amort_ops30']:.2f}x, "
                f"beam/bl_amort>={data['panel2_min_beam_vs_bl_amort_ops30']:.2f}x), "
                f"panel3_pos_r2>={data['panel3_pos_additive_min_r2']:.4f} vs gen_r2_corr<={data['panel3_max_genuine_heldout_r2_corr']:.4f}, "
                f"lean_theorems={theorem_count}, lean_sorry=0"
            ),
        }
    )
)
