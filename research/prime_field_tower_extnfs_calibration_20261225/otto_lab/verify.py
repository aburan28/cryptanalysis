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

assert data["experiment"] == "TOWER-EXTNFS-CALIBRATION-20261225"
assert data["atlas_leads"] == ["LEAD-TRF-pairing-target-field-recost"]
assert data["falsifier_triggered"] is False
assert data["elapsed_s"] < 35.0

# Panel 1A exact checks (H-PAIR-62e9cc / EXP-PAIR-513c28)
assert data["h_pair_62e9cc_pass"] is True
sc = data["h_pair_62e9cc_split_census"]
assert sc["measured_tuple"] == [0, 0, 2, 0, 2]
assert sc["enumerators_agree"] is True
assert sc["tuple_exact_match"] is True

assert data["panel1_tower_iso_pass_rate"] == 1.0
assert data["panel1_coprime_towers_passed"] == 12
assert data["panel1_prime_power_nulls_passed"] == 6

f121 = data["f121_certification"]
assert f121["passed"] is True
assert f121["modulus_irreducible"] is True
assert f121["bsgs_ic_agree"] is True
assert f121["subfield_identity_s_eq_12t"] is True
assert f121["s_bsgs"] == f121["s_ic"] == 12 * f121["t_bsgs"]
assert f121["power_rtl_ok"] is True and f121["power_ltr_ok"] is True
assert f121["subgroup_r5_verified"] == 5
assert f121["full_group_verified"] == 119

# Panel 1B checks
assert data["panel1_toy_tnfs_cells"] == 60
assert data["panel1_toy_tnfs_shared_verified"] == 60
assert data["panel1_toy_tnfs_norm_div_passed"] == 240

# Panel 2 checks
assert data["panel2_retrodiction_all_within_band"] is True
assert data["panel2_max_retrodiction_abs_residual_bits"] <= 5.0
assert data["panel2_pairing_curves_verified"] is True
assert data["panel2_non_pairing_controls_pass"] is True
assert data["panel2_memory_monotone_ok"] is True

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
            "score": int(f121["full_group_verified"]),
            "detail": (
                f"H-PAIR-62e9cc=(0,0,2,0,2), towers=12/12, F121=119/119 (s={f121['s_ic']}=12*{f121['t_bsgs']}), "
                f"toy_tnfs=60/60 (240/240 norm checks), retrodiction=6/6 (max_err={data['panel2_max_retrodiction_abs_residual_bits']:.2f}b), "
                f"BLS12-381_M1={data['panel2_bls12_381_mesh_bits']:.2f}b, lean_theorems={theorem_count}, lean_sorry=0"
            ),
        }
    )
)
