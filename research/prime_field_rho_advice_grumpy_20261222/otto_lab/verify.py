#!/usr/bin/env python3
import hashlib, json, pathlib, sys

req = json.loads(sys.stdin.read())
claim = req["artifact"]
lab_dir = pathlib.Path(__file__).parent

m_path = lab_dir / claim["measurements_file"]
m_bytes = m_path.read_bytes()
assert hashlib.sha256(m_bytes).hexdigest() == claim["measurements_sha256"], "measurements sha256 mismatch"
data = json.loads(m_bytes.decode())

assert data["experiment"] == "RHO-ADVICE-AND-GRUMPY-20261222"
assert data["all_exact_verified"] is True
assert data["falsifier_triggered"] is False
assert data["min_grumpy_c"] >= 0.80
assert data["min_advice_tmd_ops_w10"] >= 0.50
assert len(data["rows"]) == 30
total_ok = sum(r["verified"] for r in data["rows"])
total_n = sum(r["n"] for r in data["rows"])
assert total_ok == total_n == 3000

by_key = {(r["curve"], r["schedule"], r["stream"]): r for r in data["rows"]}
max_rel = 0.0
for c in ["c16", "c18", "c20"]:
    for s in ["plain_dp_rho", "best_of_2_shared_pm_w16", "grumpy_store_all", "advice_table_bl", "bsgs_balanced"]:
        a = by_key[(c, s, "A")]["c"]
        aa = by_key[(c, s, "AA")]["c"]
        rel = abs(a - aa) / a
        max_rel = max(max_rel, rel)
        assert rel < 0.25, f"A/A mismatch {c} {s}: {rel}"

l_path = lab_dir / claim["lean_file"]
l_bytes = l_path.read_bytes()
assert hashlib.sha256(l_bytes).hexdigest() == claim["lean_sha256"], "lean sha256 mismatch"
assert "sorry" not in l_bytes.decode()

print(json.dumps({
    "status": "accept",
    "score": int(total_ok),
    "detail": f"3000/3000 exact, max_aa_rel={max_rel:.4f}, min_grumpy_c={data['min_grumpy_c']}, min_advice_tmd_ops_w10={data['min_advice_tmd_ops_w10']}, lean_sorry=0"
}))
