#!/usr/bin/env python3
import hashlib
import json
import pathlib
import sys

req = json.loads(sys.stdin.read())
claim = req["artifact"]
lab_dir = pathlib.Path(__file__).parent

# 1. Verify measurements.json integrity and Panel 1 + Panel 2 gates
m_path = lab_dir / claim["measurements_file"]
m_bytes = m_path.read_bytes()
assert hashlib.sha256(m_bytes).hexdigest() == claim["measurements_sha256"], "measurements sha256 mismatch"
data = json.loads(m_bytes.decode())

assert data["study_id"] == "EXP-BIN-KOBLITZ-VOLCANO-FLOOR-001"
assert data["lead_id"] == "LEAD-STR-koblitz-volcano-descendants"
assert data["transfers_to_prime_field_fp"] is False
assert data["verdict"] == "CLOSED_OBSTRUCTED_VOLCANO_FLOOR"
assert data["falsifier_triggered"] is False
assert data["total_wall_seconds"] < 45.0

# Panel 1 checks
assert data["panel1_all_aa_pass"] is True
assert data["panel1_max_aa_abs_dev"] <= 0.015
assert data["panel1_exact_solve_rate"] == 1.0
assert data["panel1_total_solves_verified"] == data["panel1_total_solves_requested"] == claim["panel1_total_solves"]
assert data["panel1_all_tost_29_37_51_pass"] is True
assert data["panel1_max_level_neg_rho_dev"] <= 0.03
assert len(data["panel1_curves"]) == 4
for c in data["panel1_curves"]:
    assert c["aa"]["pass_ratio_1p5pct"] is True
    assert c["aa"]["pass_ci99_0p15bit"] is True
    assert all(t["pass_tost_3pct"] for t in c["tost_3pct"]), f"TOST failed on m={c['m']}"
    assert c["crater_tau_rho"]["speedup_vs_neg"] > 4.0

# Panel 2 persisted maps check
maps_path = lab_dir / claim["maps_file"]
maps_bytes = maps_path.read_bytes()
assert hashlib.sha256(maps_bytes).hexdigest() == claim["maps_sha256"], "maps sha256 mismatch"
maps = json.loads(maps_bytes.decode())

assert maps["transfers_to_prime_field_fp"] is False
assert len(maps["bigint_conductors"]) == 8
assert len(maps["floor_velu_maps"]) == 7
assert data["panel2_map_verify_rate"] == 1.0
assert data["panel2_map_checks_passed"] == data["panel2_map_checks_total"] == claim["panel2_map_checks"] == 7616
for rec in maps["floor_velu_maps"]:
    v = rec["verification"]
    assert v["all_passed"] is True
    assert v["order_passed"] == v["order_total"] == 256
    assert v["hom_passed"] == v["hom_total"] == 256
    assert v["dual_fwd_passed"] == v["dual_rev_passed"] == v["dual_total"] == 256
    assert v["planted_recovery_passed"] == v["planted_recovery_total"] == 64

assert data["panel2_k163_floor_vs_crater_tau_cost_ratio"] > 10.0
assert data["panel2_k283_floor_vs_crater_tau_cost_ratio"] > 10.0

# Panel 3 Lean 4 checks
l_path = lab_dir / claim["lean_file"]
l_bytes = l_path.read_bytes()
assert hashlib.sha256(l_bytes).hexdigest() == claim["lean_sha256"], "lean sha256 mismatch"
l_text = l_bytes.decode()
assert "sorry" not in l_text, "sorry found in Lean file"
theorem_count = sum(1 for line in l_text.splitlines() if line.startswith("theorem "))
assert theorem_count == claim["lean_theorems"] == 65, f"expected 65 theorems, found {theorem_count}"

print(
    json.dumps(
        {
            "status": "accept",
            "score": int(data["panel2_map_checks_passed"]),
            "detail": (
                f"verdict={data['verdict']}, AA_max_dev={data['panel1_max_aa_abs_dev']:.4f} (4/4 pass), "
                f"TOST=10/10 pass (max_dev={data['panel1_max_level_neg_rho_dev']:.4f}), "
                f"m51_tau={data['panel1_m51_tau_speedup']:.2f}x, "
                f"maps_verified=7616/7616 (7 pairs incl K-163 ell=45641 & K-283 ell=1697), "
                f"K163_cost={data['panel2_k163_floor_vs_crater_tau_cost_ratio']:.2f}x, "
                f"K283_cost={data['panel2_k283_floor_vs_crater_tau_cost_ratio']:.2f}x, "
                f"lean_theorems={theorem_count}, transfers_to_fp=false"
            ),
        }
    )
)
