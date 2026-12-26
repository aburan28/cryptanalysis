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

assert data["experiment"] == "CHEON-AUXIN-FRONTIER-20261225"
assert set(data["atlas_leads"]) == {
    "LEAD-RHO-cheon-toy-reproduction",
    "LEAD-RHO-cheon-deployed-applicability",
}
assert data["falsifier_triggered"] is False
assert data["elapsed_s"] < 35.0

# Panel 1 exact checks
assert data["panel1_total_solves"] == 660
assert data["panel1_total_verified"] == 660
assert data["panel1_exact_recovery_rate"] == 1.0
assert data["panel1_min_safe_null_vs_rho_ops30"] >= 1.0
assert 0.5 <= data["panel1_d65536_step_ratio_min"] <= data["panel1_d65536_step_ratio_max"] <= 4.0

hc = data["h_auxin_a86953_contract"]
assert hc["routes_agree"] is True
assert hc["stage2_steps"] == 512 and hc["stage2_power"] == 9
assert hc["pow_excess"] == 1377017 and hc["pow_short"] == 7011591
assert hc["g84_num"] == 9984 and hc["g84_den"] == 4375
assert hc["g7_num"] == 119808 and hc["g7_den"] == 4375

p1_rows = data["panel1_rows"]
assert sum(r["verified"] for r in p1_rows) == 660
assert sum(r["n_targets"] for r in p1_rows) == 660
for r in p1_rows:
    assert r["verified"] == r["n_targets"]
    if r["family"] == "safe_prime_null" and r["arm"] != "cyclefree_pollard_rho":
        assert r["ops30_ratio_vs_rho"] >= 1.0

# Panel 2 exact checks
assert data["panel2_deployed_curves_count"] == 8
assert data["panel2_all_factorizations_verified"] is True
assert data["panel2_all_controls_passed"] is True
assert data["panel2_max_cold_gain_bits"] < 1e-6

p2_curves = data["panel2_curves"]
assert len(p2_curves) == 8
for c in p2_curves:
    assert c["r_prime_mr40"] is True
    assert c["r_distinct_from_field_p"] is True
    assert c["rm1_verify"]["product_ok"] is True
    assert c["rm1_verify"]["all_factors_prime_mr40"] is True
    assert c["rp1_verify"]["product_ok"] is True
    assert c["rp1_verify"]["all_factors_prime_mr40"] is True
    cold_rows = [fr for fr in c["frontier_rows"] if fr["dmax_log2"] == 0]
    assert len(cold_rows) == 1 and cold_rows[0]["frontier_gain_bits"] < 1e-6

# Lean 4 checks
l_path = lab_dir / claim["lean_file"]
l_bytes = l_path.read_bytes()
assert hashlib.sha256(l_bytes).hexdigest() == claim["lean_sha256"], "lean sha256 mismatch"
l_text = l_bytes.decode()
assert "sorry" not in l_text
theorem_count = sum(1 for line in l_text.splitlines() if line.startswith("theorem "))
assert theorem_count == claim["lean_theorems"] == 39, f"expected 39 theorems, found {theorem_count}"

print(
    json.dumps(
        {
            "status": "accept",
            "score": int(data["panel1_total_verified"]),
            "detail": (
                f"panel1=660/660 exact (elapsed={data['elapsed_s']:.3f}s, "
                f"d65536_ratio=[{data['panel1_d65536_step_ratio_min']:.2f}x,{data['panel1_d65536_step_ratio_max']:.2f}x], "
                f"min_safe_null/rho={data['panel1_min_safe_null_vs_rho_ops30']:.2f}x), "
                f"panel2=8/8 curves verified (16/16 branches, cold_gain=0.0000b, 5/5 controls pass), "
                f"lean_theorems={theorem_count}, lean_sorry=0"
            ),
        }
    )
)
