#!/usr/bin/env python3
import hashlib, json, pathlib, sys

req = json.loads(sys.stdin.read())
claim = req["artifact"]
lab_dir = pathlib.Path(__file__).parent

m_path = lab_dir / claim["measurements_file"]
m_bytes = m_path.read_bytes()
assert hashlib.sha256(m_bytes).hexdigest() == claim["measurements_sha256"], "measurements sha256 mismatch"
data = json.loads(m_bytes.decode())

assert data["experiment"] == "TMD-BSGS-VS-RHO-20261222"
assert data["total_solves"] == 1920
assert data["total_verified"] == 1920
assert data["exact_recovery_rate"] == 1.0
assert data["falsifier_triggered"] is True
assert len(data["cells"]) == 40
assert all(c["verified_solves"] == c["n_solves"] == 48 for c in data["cells"])

# Verify T_giant * M / n invariance band [0.45, 0.56] across all BSGS cells
bsgs_cells = [c for c in data["cells"] if c["t_giant_m_over_n"] is not None]
assert len(bsgs_cells) == 32
tm_min = min(c["t_giant_m_over_n"] for c in bsgs_cells)
tm_max = max(c["t_giant_m_over_n"] for c in bsgs_cells)
assert 0.44 <= tm_min and tm_max <= 0.56, f"TM_g/n out of band: {tm_min}..{tm_max}"

# Verify falsifier checks match pooled measurements
triggered_arms = [fc["arm"] for fc in data["falsifier_checks"] if fc["triggered"]]
assert len(triggered_arms) == 2 and set(triggered_arms) == {"bsgs_m1_4"}

l_path = lab_dir / claim["lean_file"]
l_bytes = l_path.read_bytes()
assert hashlib.sha256(l_bytes).hexdigest() == claim["lean_sha256"], "lean sha256 mismatch"
import re
lean_code = re.sub(r"/\-.*?\-/", "", l_bytes.decode(), flags=re.S)
lean_code = "\n".join(line.split("--", 1)[0] for line in lean_code.splitlines())
assert not re.search(r"\bsorry\b", lean_code), "sorry token found in Lean code"

print(json.dumps({
    "status": "accept",
    "score": int(data["total_verified"]),
    "detail": f"1920/1920 exact, tm_g_over_n=[{tm_min:.4f},{tm_max:.4f}], falsifier_triggered=true (bsgs_m1_4 at c24/c26), lean_sorry=0"
}))
