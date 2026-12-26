#!/usr/bin/env python3
"""Pinned Otto evaluator for Wave 73D (BIN-PRIME-KOBLITZ-SETUP-PHASE-VS-RHO-20261225)."""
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

assert data["experiment"] == "BIN-PRIME-KOBLITZ-SETUP-PHASE-VS-RHO-20261225"
assert data["spec_id"] == "EXP-BPKS-001"
assert data["lead_id"] == "LEAD-ICB-koblitz-setup-phase-cost"
assert data["falsifier_triggered"] is False
assert data["transfers_to_prime_field_fp"] is False
assert data["elapsed_s"] < 20.0

# Panel 1 checks
assert data["panel1_frobenius_exact_pct"] == 100.0
assert data["panel1_frobenius_pass"] == 384 and data["panel1_frobenius_total"] == 384
assert data["panel1_all_2n_compression_exact"] is True
assert data["panel1_verified_solves"] == 96 and data["panel1_total_solves"] == 96
assert data["panel1_min_total_ops_speedup"] > 50.0
assert data["panel1_min_harvest_speedup"] > 20.0
assert data["panel1_min_wall_speedup"] > 10.0

# Panel 2 checks
assert data["panel2_koblitz_verified_solves"] == 48 and data["panel2_koblitz_total_solves"] == 48
assert data["panel2_alpha_harvest"] > 0.50
assert data["panel2_alpha_setup"] > 0.50
assert data["panel2_alpha_setup_n17_23"] > 0.55
assert data["panel2_alpha_descent"] < 0.50
assert data["panel2_min_cold_over_rho"] > 2.5
assert data["panel2_min_retune_cold_over_rho"] > 2.0
assert data["panel2_ecc2k130_min_log2_l_star"] > 18.0

# Panel 3 checks
assert data["panel3_fp_frobenius_trivial_pct"] == 100.0
assert data["panel3_fp_all_compression_2x"] is True
assert data["panel3_alpha_setup_fp"] > 0.60
assert data["panel3_min_cold_over_rho"] > 4.0
assert data["panel3_fp_verified_solves"] == 64 and data["panel3_fp_total_solves"] == 64

# Lean 4 checks
l_path = lab_dir / claim["lean_file"]
l_bytes = l_path.read_bytes()
assert hashlib.sha256(l_bytes).hexdigest() == claim["lean_sha256"], "lean sha256 mismatch"
l_text = l_bytes.decode()
in_block = False
for line in l_text.splitlines():
    s = line.strip()
    if s.startswith("/-"):
        in_block = True
    if in_block:
        if "-/" in s:
            in_block = False
        continue
    code = s.split("--", 1)[0]
    assert "sorry" not in code.split(), f"sorry found in proof code: {line}"
    assert not code.startswith("axiom "), f"custom axiom found: {line}"

theorem_count = sum(1 for line in l_text.splitlines() if line.startswith("theorem "))
assert theorem_count >= 65 and theorem_count == claim["lean_theorems"]

score = theorem_count + data["panel1_verified_solves"] + data["panel2_koblitz_verified_solves"] + data["panel3_fp_verified_solves"]
detail = (
    f"P1=96/96 (frob=384/384, min_ops_gain={data['panel1_min_total_ops_speedup']:.2f}x), "
    f"P2=48/48 (alpha_setup={data['panel2_alpha_setup']:.4f}, n17_23={data['panel2_alpha_setup_n17_23']:.4f}, "
    f"min_cold/rho={data['panel2_min_cold_over_rho']:.3f}x, min_retune={data['panel2_min_retune_cold_over_rho']:.3f}x, "
    f"ECC2K130_L*={data['panel2_ecc2k130_min_log2_l_star']:.2f}b), "
    f"P3=64/64 (fp_frob_triv=100%, alpha_fp={data['panel3_alpha_setup_fp']:.4f}, min_fp/rho={data['panel3_min_cold_over_rho']:.3f}x), "
    f"lean_theorems={theorem_count}, lean_sorry=0"
)
print(json.dumps({"status": "accept", "score": score, "detail": detail}))
