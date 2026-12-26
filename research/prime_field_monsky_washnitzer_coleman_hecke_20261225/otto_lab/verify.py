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

assert data["experiment"] == "MONSKY-WASHNITZER-COLEMAN-HECKE-20261225"
assert data["atlas_leads"] == [
    "LEAD-ICP-char0-lifting-xedni-smoothness",
    "LEAD-EXO-ideas-corpus-algebraic-transforms",
]
assert data["falsifier_triggered"] is False
assert data["panel1_falsifier"] is False
assert data["panel2_falsifier"] is False
assert data["panel3_falsifier"] is False
assert data["elapsed_s"] < 40.0

# Panel 1 checks (Kedlaya Monsky-Washnitzer H^1_MW Frobenius matrix mod p^2, p^3)
assert data["panel1_total_curves"] == 56
assert data["panel1_ordinary_curves"] == 48
assert data["panel1_anomalous_curves"] == 8
assert data["panel1_exact_tr_p2_matches"] == 56
assert data["panel1_exact_tr_p3_matches"] == 56
assert data["panel1_exact_det_p2_matches"] == 56
assert data["panel1_exact_det_p3_matches"] == 56
assert data["panel1_exact_ch_p3_matches"] == 56
assert data["panel1_exact_alpha_matches"] == 56
assert data["panel1_exact_eigenvector_matches"] == 56
assert data["panel1_ordinary_vp_zero_count"] == 48
assert data["panel1_anomalous_vp_one_count"] == 8
assert data["panel1_exact_match_rate"] == 1.0
assert len(data["panel1_rows"]) == 56

# Panel 2 checks (Coleman p-adic integration mod p^3: ordinary vs E(Q) & anomalous controls)
assert data["panel2_ordinary_curves"] == 50
assert data["panel2_ordinary_canonical_evals"] == 1600
assert data["panel2_ordinary_canonical_nonzero_count"] == 0
assert data["panel2_ordinary_canonical_nonzero_curves"] == 0
assert data["panel2_noncanonical_evals_total"] == 3200
assert data["panel2_noncanonical_noise_identity_matches"] == 3200
assert data["panel2_rand_mi_bits"] < 0.01
assert data["panel2_rand_abs_z"] < 3.0
assert data["panel2_det_mi_bits"] < 0.01
assert data["panel2_det_abs_z"] < 3.0
assert data["panel2_eq_control_instances"] == 48
assert data["panel2_eq_control_nonzero_gen"] == 48
assert data["panel2_eq_control_multiples"] == 768
assert data["panel2_eq_control_additivity_matches"] == 768
assert data["panel2_eq_control_recoveries"] == 768
assert data["panel2_eq_control_recovery_rate"] == 1.0
assert data["panel2_anomalous_curves"] == 24
assert data["panel2_anomalous_targets"] == 384
assert data["panel2_anomalous_recoveries"] == 384
assert data["panel2_anomalous_lift_invariance_matches"] == 384
assert data["panel2_anomalous_recovery_rate"] == 1.0

# Panel 3 checks (X_0(ell) Phi_2, Phi_3, Velu duals, Hecke T_ell linearity & E2E benchmark)
assert data["panel3_curves_total"] == 48
assert data["panel3_isogenies_total"] == 624
assert data["panel3_phi2_zero_matches"] == 144
assert data["panel3_phi3_zero_matches"] == 192
assert data["panel3_dual_matches_total"] == 624
assert data["panel3_hecke_checks_total"] == 1152
assert data["panel3_hecke_matches_total"] == 1152
assert data["panel3_hecke_linearity_match_rate"] == 1.0
assert data["panel3_bench_total_solves"] == 640
assert data["panel3_bench_verified_solves"] == 640
assert data["panel3_bench_aa_max_drift"] == 0
assert data["panel3_min_transfer_vs_rho_ops30"] > 1.0
assert data["panel3_min_hecke_walk_vs_rho_ops30"] > 1.0

# Lean 4 checks
l_path = lab_dir / claim["lean_file"]
l_bytes = l_path.read_bytes()
assert hashlib.sha256(l_bytes).hexdigest() == claim["lean_sha256"], "lean sha256 mismatch"
l_text = l_bytes.decode()
assert "sorry" not in l_text
theorem_count = sum(1 for line in l_text.splitlines() if line.startswith("theorem "))
assert theorem_count == claim["lean_theorems"] == 32, f"expected 32 theorems, found {theorem_count}"

print(
    json.dumps(
        {
            "status": "accept",
            "score": int(
                data["panel1_total_curves"]
                + data["panel2_ordinary_canonical_evals"]
                + data["panel2_noncanonical_evals_total"]
                + data["panel3_isogenies_total"]
                + data["panel3_bench_total_solves"]
            ),
            "detail": (
                f"panel1=56/56 exact (ord_vp0=48/48, anom_vp1=8/8), "
                f"panel2=ord_canon_nz=0/1600 noncanon_id=3200/3200 rand_MI={data['panel2_rand_mi_bits']:.6f} det_MI={data['panel2_det_mi_bits']:.6f} EQ=768/768 Anom=384/384, "
                f"panel3=Phi2=144/144 Phi3=192/192 Dual=624/624 Hecke=1152/1152 E2E=640/640 drift=0 walk=[{data['panel3_min_hecke_walk_vs_rho_ops30']:.2f}x,{data['panel3_max_hecke_walk_vs_rho_ops30']:.2f}x], "
                f"lean_theorems={theorem_count}, lean_sorry=0"
            ),
        }
    )
)
