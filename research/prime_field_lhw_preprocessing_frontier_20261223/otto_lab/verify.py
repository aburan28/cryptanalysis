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

assert data["experiment"] == "LHW-PREPROCESSING-FRONTIER-20261223"
assert data["atlas_lead"] == "LEAD-RHO-lhw-preprocessing-frontier"
assert data["all_exact_verified"] is True
assert data["falsifier_triggered"] is False
assert data["total_cells"] == 192
assert data["total_solves"] == 6144
assert data["total_verified"] == 6144
assert data["min_st_over_u"] >= 0.50
assert data["elapsed_s"] < 90.0

rows = data["rows"]
assert len(rows) == 192
assert sum(r["verified"] for r in rows) == sum(r["n"] for r in rows) == 6144

by_key = {(r["m"], r["w"], r["s_budget"], r["arm"], r["stream"]): r for r in rows}
for m in [32, 40]:
    for w in [4, 5, 6]:
        for s in [64, 256, 1024, 4096]:
            for stream in ["A", "A_prime"]:
                r1 = by_key[(m, w, s, "coppersmith_split_advice", stream)]
                r2 = by_key[(m, w, s, "weight_restricted_bl_dp", stream)]
                r3 = by_key[(m, w, s, "randomized_perm_split_advice", stream)]
                r4 = by_key[(m, w, s, "online_coppersmith_babystep_no_precomp", stream)]
                for r in (r1, r2, r3, r4):
                    assert r["s_stored"] <= s
                    assert r["st_over_u"] >= 0.50
                assert r3["p_offline_group_ops"] <= r1["p_offline_group_ops"] <= r2["p_offline_group_ops"]
                assert r4["p_offline_group_ops"] == 0

max_pooled_st_drift = 0.0
for arm in [
    "coppersmith_split_advice",
    "weight_restricted_bl_dp",
    "randomized_perm_split_advice",
    "online_coppersmith_babystep_no_precomp",
]:
    mean_a = sum(r["st_over_u"] for r in rows if r["arm"] == arm and r["stream"] == "A") / 24.0
    mean_aa = sum(r["st_over_u"] for r in rows if r["arm"] == arm and r["stream"] == "A_prime") / 24.0
    rel = abs(mean_a - mean_aa) / mean_a
    max_pooled_st_drift = max(max_pooled_st_drift, rel)
    assert rel < 0.25, f"Stream A/A' pooled ST/|U| drift too large on {arm}: {rel}"

l_path = lab_dir / claim["lean_file"]
l_bytes = l_path.read_bytes()
assert hashlib.sha256(l_bytes).hexdigest() == claim["lean_sha256"], "lean sha256 mismatch"
l_text = l_bytes.decode()
assert "sorry" not in l_text
theorem_count = sum(1 for line in l_text.splitlines() if line.startswith("theorem "))
assert theorem_count == 26, f"expected 26 theorems, found {theorem_count}"

print(
    json.dumps(
        {
            "status": "accept",
            "score": int(data["total_verified"]),
            "detail": (
                f"6144/6144 exact, min_st_over_u={data['min_st_over_u']:.6f}, "
                f"max_pooled_st_drift={max_pooled_st_drift:.4f}, "
                f"m40_s4096_perm_vs_fixed_gain=[{data['min_m40_w56_s4096_perm_vs_fixed_ops30_gain']:.3f}x,"
                f"{data['max_m40_w56_s4096_perm_vs_fixed_ops30_gain']:.3f}x], "
                f"lean_theorems={theorem_count}, lean_sorry=0"
            ),
        }
    )
)
