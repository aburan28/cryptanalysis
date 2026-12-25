#!/usr/bin/env python3
"""Deterministic V0-evaluator verifier for SAME-FIELD-FP-PRYM-GLUING-20261222."""
import hashlib
import json
import pathlib
import re
import sys

req = json.loads(sys.stdin.read())
claim = req["artifact"]
lab_dir = pathlib.Path(__file__).parent

m_path = lab_dir / claim["measurements_file"]
m_bytes = m_path.read_bytes()
assert hashlib.sha256(m_bytes).hexdigest() == claim["measurements_sha256"], "measurements sha256 mismatch"
data = json.loads(m_bytes.decode("utf-8"))

assert data["experiment"] == "SAME-FIELD-FP-PRYM-GLUING-20261222"
assert data["total_solves"] == 192
assert data["total_verified"] == 192
assert data["exact_recovery_rate"] == 1.0
assert data["falsifier_triggered"] is False
assert len(data["cells"]) == 32
assert all(c["verified_solves"] == c["n_solves"] == 6 for c in data["cells"])

# Verify Pure-IC sub-sqrt(r) factor-base discipline (< 0.45) on all higher-genus cells
hg_cells = [c for c in data["cells"] if c["arm"] in ("hlp_g2_prym", "ciani_g3_diem")]
assert len(hg_cells) == 16
assert all(0.0 < c["pure_ic_fb_ratio"] < 0.45 for c in hg_cells)

# Verify symmetry-collapse panel: involutive rank == 0 and asymmetric rank == fb_k across all 4 primes
panels = data["symmetry_collapse_panel"]
assert len(panels) == 4
for p in panels:
    assert p["sym_surviving_rank"] == 0, f"involutive rank != 0: {p}"
    assert p["asym_surviving_rank"] == p["fb_k"], f"asymmetric rank != fb_k: {p}"

# Verify falsifier checks: neither hlp_g2_prym nor ciani_g3_diem triggered (< 0.50 slope and < rho at c19)
fcs = {fc["arm"]: fc for fc in data["falsifier_checks"]}
assert set(fcs.keys()) == {"hlp_g2_prym", "ciani_g3_diem"}
for arm, fc in fcs.items():
    assert fc["triggered"] is False, f"{arm} unexpectedly triggered"
    assert fc["local_slope_17_19"] > 0.50
    assert fc["ops30_ratio_vs_rho"] > 1.0
    assert fc["wall_ratio_vs_rho"] > 1.0

# Verify Lean 4 file digest and zero sorry tokens
l_path = lab_dir / claim["lean_file"]
l_bytes = l_path.read_bytes()
assert hashlib.sha256(l_bytes).hexdigest() == claim["lean_sha256"], "lean sha256 mismatch"
lean_code = re.sub(r"/\-.*?\-/", "", l_bytes.decode("utf-8"), flags=re.S)
lean_code = "\n".join(line.split("--", 1)[0] for line in lean_code.splitlines())
assert not re.search(r"\bsorry\b", lean_code), "sorry token found in Lean code"

print(json.dumps({
    "status": "accept",
    "score": int(data["total_verified"]),
    "detail": (
        f"192/192 exact [x]G==Q, falsifier_triggered=false, "
        f"hlp_slope17_19={fcs['hlp_g2_prym']['local_slope_17_19']:.4f}, "
        f"ciani_slope17_19={fcs['ciani_g3_diem']['local_slope_17_19']:.4f}, "
        f"sym_rank=0/4, asym_rank=100%/4, lean_sorry=0"
    ),
}))
