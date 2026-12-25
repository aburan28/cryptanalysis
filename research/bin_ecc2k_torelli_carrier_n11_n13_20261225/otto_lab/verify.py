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

assert data["experiment"] == "BIN-ECC2K-TORELLI-CARRIER-N11-N13-20261225"
assert data["atlas_lead"] == "LEAD-ICB-ecc2k130-jacobian-carrier"
assert data["calibration_passed"] is True
assert data["falsifier_triggered"] is False
assert data["elapsed_s"] < 40.0

# Panel 1 calibration checks
ex = {r["g"]: r for r in data["panel1_exhaustive_hyper"]}
assert ex[4]["smooth_models"] == 49152 and ex[4]["hits_a5_e0"] == 0 and ex[4]["hits_a5_e1"] == 0
assert ex[5]["smooth_models"] == 393216 and ex[5]["hits_a5_e0"] == 0 and ex[5]["hits_a5_e1"] == 0
assert ex[6]["smooth_models"] == 3145728 and ex[6]["hits_a5_e0"] == 0 and ex[6]["hits_a5_e1"] == 0
assert ex[6]["hits_a7_e0"] == 0 and ex[6]["hits_a7_e1"] == 0
assert ex[7]["smooth_models"] == 25165824
assert ex[7]["hits_a7_e0"] == 1536 and ex[7]["hits_a7_e1"] == 1536
assert ex[7]["hits_w7_e0"] == 1536 and ex[7]["hits_w7_e1"] == 1536
assert all(r["invalid_lpolys"] == 0 for r in ex.values())

assert data["panel1_hyp7_exhaustive_e0_carriers"] == 1536
assert data["panel1_hyp7_exhaustive_e1_carriers"] == 1536
assert data["panel1_hyp7_random_samples"] == 262144
assert data["panel1_hyp7_random_e0_hits"] >= 5
assert data["panel1_hyp7_random_e1_hits"] >= 5
assert data["panel1_hyp7_random_ee_hits"] == data["panel1_hyp7_random_e0_hits"] + data["panel1_hyp7_random_e1_hits"]
assert data["panel1_early_exit_false_negatives"] == 0
assert data["panel1_early_exit_audit_curves"] == 282144

# Panel 2 faithful hyperelliptic census checks
exact_rows = data["panel2_exact_genus_rows"]
excess_rows = data["panel2_excess_genus_rows"]
assert len(exact_rows) == 4
assert len(excess_rows) == 8
assert sum(r["samples"] for r in exact_rows) == 8000000
assert sum(r["samples"] for r in excess_rows) == 400000
assert data["panel2_faithful_total_curves"] == 8400000
assert data["panel2_faithful_total_carriers"] == 0
assert data["panel2_invalid_lpolys"] == 0
assert all(r["hits"] == 0 and r["survived_by_k"][1] == 0 for r in exact_rows)
assert all(r["hits"] == 0 and r["invalid_lpolys"] == 0 for r in excess_rows)

# Panel 3 non-hyperelliptic trigonal / C_{3,m} census checks
trig_rows = data["panel3_trigonal_rows"]
assert len(trig_rows) == 3
assert sum(r["samples"] for r in trig_rows) == 150000
assert data["panel3_trigonal_total_curves"] == 150000
assert data["panel3_trigonal_total_carriers"] == 0
assert data["panel3_invalid_lpolys"] == 0
assert all(r["invalid_lpolys"] == 0 for r in trig_rows)

# Lean 4 checks
l_path = lab_dir / claim["lean_file"]
l_bytes = l_path.read_bytes()
assert hashlib.sha256(l_bytes).hexdigest() == claim["lean_sha256"], "lean sha256 mismatch"
l_text = l_bytes.decode()
assert "sorry" not in l_text
theorem_count = sum(1 for line in l_text.splitlines() if line.startswith("theorem "))
assert theorem_count == claim["lean_theorems"] == 45, f"expected 45 theorems, found {theorem_count}"

total_faithful = data["panel2_faithful_total_curves"] + data["panel3_trigonal_total_curves"]
print(
    json.dumps(
        {
            "status": "accept",
            "score": int(total_faithful),
            "detail": (
                f"hyp7_ex=1536/1536, hyp7_rand={data['panel1_hyp7_random_e0_hits']}/{data['panel1_hyp7_random_e1_hits']}, "
                f"ee_fn=0/{data['panel1_early_exit_audit_curves']}, "
                f"panel2_hyper=0/{data['panel2_faithful_total_curves']} (0 invalid), "
                f"panel3_trigonal=0/{data['panel3_trigonal_total_curves']} (0 invalid), "
                f"lean_theorems={theorem_count}, lean_sorry=0"
            ),
        }
    )
)
