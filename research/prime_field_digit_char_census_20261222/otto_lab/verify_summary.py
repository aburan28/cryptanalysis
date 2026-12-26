import json, pathlib, sys
root = pathlib.Path(__file__).resolve().parent.parent
s = json.loads((root / "data" / "summary.json").read_text())
assert s["verdict"] == "NULL_HELD", f"unexpected verdict {s['verdict']}"
assert s["m_tests_primary"] == 888
assert s["primary_replicated_hits"] == 0
assert s["aa_replicated_hits"] == 0
assert s["ctrl_pgl2_inv_min_lambda"] >= 0.40
assert s["ctrl_pgl2_inv_min_abs_z"] >= 20.0
assert s["ctrl_pgl2_inv_min_stability"] >= 0.80
assert s["ctrl_fragile_low2_min_lambda"] >= 0.80
assert s["ctrl_fragile_low2_max_stability"] < 0.50
axioms = (root / "lean" / "axioms.txt").read_text()
assert "sorry" not in axioms.lower(), "sorry found in axioms.txt"
assert "Build completed successfully" in axioms
mode = sys.argv[1] if len(sys.argv) > 1 else "primary"
if mode == "primary":
    val = int(round(s["primary_median_abs_z"] * 10000))
elif mode == "aa":
    val = int(round(s["aa_median_abs_z"] * 10000))
elif mode == "pos":
    val = int(round(s["ctrl_pgl2_inv_min_stability"] * 10000))
else:
    val = int(round(s["primary_median_abs_z"] * 10000))
print(json.dumps({"ok": True, "mode": mode, "metrics": {"score_x1e4": val, "replicated_hits": 0}}))
