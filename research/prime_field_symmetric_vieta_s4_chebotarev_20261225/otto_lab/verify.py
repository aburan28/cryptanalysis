#!/usr/bin/env python3
"""Otto V0-evaluator verifier for PRIME-SYMMETRIC-VIETA-S4-CHEBOTAREV-BOX-WRAP-20261225."""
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

assert data["study_id"] == "PRIME-SYMMETRIC-VIETA-S4-CHEBOTAREV-BOX-WRAP-20261225"
assert data["elapsed_s"] < 20.0, f"elapsed_s {data['elapsed_s']} >= 20s"
assert data["falsifier_triggered"] is False

# Panel 1: Exact S_4^{sym} identity, S_4 permutation invariance, EC vanishing, Archimedean box, Chebotarev
assert data["panel1_curves_total"] == 32
assert data["panel1_s4_identity_total"] == 24000
assert data["panel1_s4_identity_passed"] == 24000
assert data["panel1_s4_perm_total"] == 24000
assert data["panel1_s4_perm_passed"] == 24000
assert data["panel1_ec_vanish_passed"] == data["panel1_ec_vanish_total"]
assert data["panel1_ec_vanish_total"] >= 23900
assert data["panel1_archimedean_box_total"] == 24000
assert data["panel1_archimedean_box_passed"] == 24000
assert data["panel1_archimedean_box_wraps"] == 0
assert data["panel1_cheb_total"] == 120000
assert data["panel1_cheb_max_abs_z"] < 2.0

# Panel 2A: Vieta Box Wrap-Around Collapse (32 curves x 7 alphas)
wrap = {round(row["alpha"], 2): row for row in data["panel2a_wrap_sweep"]}
assert wrap[0.20]["wrap_e3_rate"] == 0.0
assert wrap[0.25]["wrap_e3_rate"] == 0.0
assert wrap[0.30]["wrap_e3_rate"] == 0.0
assert wrap[0.36]["wrap_e3_rate"] > 0.25
assert wrap[0.40]["wrap_e3_rate"] > 0.65
assert wrap[0.45]["wrap_e3_rate"] > 0.85

# Panel 2B: Direct S_4^{sym}(e1, e2, e3, x_Q) = 0 Vieta-space solves
unif = data["panel2b_uniform"]
sbox = data["panel2b_smallbox"]
assert unif["queries"] == 64000 and sbox["queries"] == 64000
assert abs(unif["e3_chi2_z"]) < 2.0
assert abs(sbox["e3_chi2_z"]) < 2.0
assert abs(unif["split_111_z"]) < 2.0
assert abs(sbox["split_111_z"]) < 2.0
assert abs(unif["hit_25pct_z"]) < 2.0
assert sbox["hit_25pct"] == 0 and sbox["hit_25pct_z"] < -10.0
assert unif["lift_on_curve"] == unif["split_111"] and unif["lift_on_twist"] == 0
assert sbox["lift_on_curve"] == sbox["split_111"] and sbox["lift_on_twist"] == 0

# Panel 3: 24 cold 12..18b E2E solves + free-oracle AM-GM ceiling
assert data["panel3_curves_total"] == 24
assert data["panel3_all_verified"] == 24
assert data["panel3_vieta_fmul_wins"] == 0
assert data["panel3_min_free_oracle_vs_std_rho"] > 6.75
assert data["panel3_geomean_vieta_vs_rho_fmul"] > 20.0
assert data["panel3_s3_m2_fmul_ols_slope"] > 0.58

# Panel 4: Zero-dep Core Lean 4 Formalization
l_path = lab_dir / claim["lean_file"]
l_bytes = l_path.read_bytes()
assert hashlib.sha256(l_bytes).hexdigest() == claim["lean_sha256"], "lean sha256 mismatch"
l_text = l_bytes.decode("utf-8")
assert "sorry" not in l_text
theorem_count = sum(1 for line in l_text.splitlines() if line.startswith("theorem "))
assert theorem_count == claim["lean_theorems"] and theorem_count >= 80, (
    f"expected >= 80 theorems matching claim, got {theorem_count}"
)

score = int(
    data["panel1_s4_identity_passed"]
    + data["panel1_s4_perm_passed"]
    + data["panel1_archimedean_box_passed"]
    + data["panel3_all_verified"]
    + theorem_count
)

print(
    json.dumps(
        {
            "status": "accept",
            "score": score,
            "detail": (
                f"P1=24000/24000 S4_sym==Res_u, 24000/24000 S4-perm, 24000/24000 ArchBox (0 wraps), "
                f"120k Cheb max|Z|={data['panel1_cheb_max_abs_z']:.3f}; "
                f"P2A wrap 0.000(0.30)->{wrap[0.45]['wrap_e3_rate']:.4f}(0.45); "
                f"P2B unif/sbox e3Z={unif['e3_chi2_z']:.3f}/{sbox['e3_chi2_z']:.3f}, "
                f"splitZ={unif['split_111_z']:.3f}/{sbox['split_111_z']:.3f}, "
                f"hit25Z={unif['hit_25pct_z']:.3f}/{sbox['hit_25pct_z']:.3f} (100% liftE); "
                f"P3=24/24 verified, 0/24 IC wins (gm={data['panel3_geomean_vieta_vs_rho_fmul']:.1f}x, "
                f"18b={data['panel3_mean_18b_vieta_vs_rho_fmul']:.1f}x, free_oracle>={data['panel3_min_free_oracle_vs_std_rho']:.2f}x); "
                f"Lean={theorem_count} theorems 0 sorry; elapsed={data['elapsed_s']:.3f}s"
            ),
        }
    )
)
