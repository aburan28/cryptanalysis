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

assert data["experiment"] == "LHW-MODULAR-FILTER-PRICE-20261223"
assert data["atlas_lead"] == "LEAD-RHO-lhw-modular-filter-price"
assert data["hypothesis_ref"] == "H-LHW-371a91"
assert data["experiment_ref"] == "EXP-LHW-9adf78"
assert data["falsifier_triggered"] is False
assert data["elapsed_s"] < 40.0

# Panel 1 exact checks
assert data["panel1_total_cells"] == 140
assert data["panel1_all_dp_exhaustive_match"] is True
assert data["panel1_all_fold_bounds_hold"] is True
assert data["panel1_all_planted_m5_pass"] is True
assert data["panel1_decay_monotone"] is True
assert data["panel1_min_r_worst"] >= 0.50
assert data["panel1_min_conservation_ratio"] == 1.0
assert data["panel1_max_nonfold_dm_over_sqrt"] < 1.0

p1_rows = data["panel1_rows"]
assert len(p1_rows) == 140
for r in p1_rows:
    assert r["dp_exhaustive_exact_match"] is True
    assert r["first_moment_exact_match"] is True
    assert r["disjoint_covered_pairs"] == r["disjoint_total_pairs"]
    assert r["conservation_ratio"] == 1.0
    assert r["r_worst"] >= 0.50
    if r["fold_lower_bound"] is not None:
        assert r["g_m"] >= r["fold_lower_bound"]
    if r["mersenne_upper_bound"] is not None:
        assert r["g_m"] <= r["mersenne_upper_bound"]

planted = data["panel1_planted_controls"]
assert len(planted) == 7
assert all(c["passes_m5"] and c["g_255"] == 3 and c["r_worst"] <= 0.25 for c in planted)

decay = data["panel1_decay_ladder"]
assert len(decay) == 10
for off in (0, 5):
    seq = [decay[off + i]["d_255"] for i in range(5)]
    assert all(seq[i] > seq[i + 1] for i in range(4)), f"decay not monotone: {seq}"

# Panel 2 exact E2E checks
assert data["panel2_total_solves"] == 4480
assert data["panel2_total_verified"] == 4480
assert data["panel2_exact_recovery_rate"] == 1.0
assert data["panel2_max_visible_vs_mitm_ops30_ratio"] < 1.0
assert data["panel2_min_group_vs_mitm_ops30_ratio"] >= 1.0

p2_rows = data["panel2_rows"]
assert sum(r["verified"] for r in p2_rows) == 4480
assert sum(r["n_targets"] for r in p2_rows) == 4480
for r in p2_rows:
    assert r["verified"] == r["n_targets"] == 64
    if r["arm"] == "planted_visible_mod_M_rep":
        assert r["ops30_ratio_vs_mitm"] < 1.0
    elif r["arm"] in ("group_mod_M_rep_guess", "group_mod_M_rep_guess_canon"):
        assert r["ops30_ratio_vs_mitm"] > 1.0
        assert r["ops30_ratio_vs_visible"] > 1.0

# Lean 4 checks
l_path = lab_dir / claim["lean_file"]
l_bytes = l_path.read_bytes()
assert hashlib.sha256(l_bytes).hexdigest() == claim["lean_sha256"], "lean sha256 mismatch"
l_text = l_bytes.decode()
assert "sorry" not in l_text
theorem_count = sum(1 for line in l_text.splitlines() if line.startswith("theorem "))
assert theorem_count == claim["lean_theorems"] == 53, f"expected 53 theorems, found {theorem_count}"

print(
    json.dumps(
        {
            "status": "accept",
            "score": int(data["panel2_total_verified"]),
            "detail": (
                f"panel1=140/140 exact (min_R_worst={data['panel1_min_r_worst']:.4f}, "
                f"conservation=1.000000, M5+decay pass), "
                f"panel2=4480/4480 exact (visible/mitm<={data['panel2_max_visible_vs_mitm_ops30_ratio']:.3f}x, "
                f"group/mitm=[{data['panel2_min_group_vs_mitm_ops30_ratio']:.2f}x,{data['panel2_max_group_vs_mitm_ops30_ratio']:.2f}x]), "
                f"lean_theorems={theorem_count}, lean_sorry=0"
            ),
        }
    )
)
