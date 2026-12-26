#!/usr/bin/env python3
"""Deterministic V0-evaluator verifier for JOINT-PAIR-MUMFORD-PROJECTION-20261222."""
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

assert data["experiment"] == "JOINT-PAIR-MUMFORD-PROJECTION-20261222"
assert data["atlas_lead"] == "LEAD-EXO-split-jacobian-projection"
assert data["total_ec_solves"] == 128
assert data["total_ec_verified"] == 128
assert data["ec_exact_recovery_rate"] == 1.0
assert data["total_planted_g2_solves"] == 24
assert data["total_planted_g2_verified"] == 24
assert data["planted_g2_exact_recovery_rate"] == 1.0
assert data["total_blind_solves"] == 152
assert data["total_blind_verified"] == 152
assert data["falsifier_triggered"] is False
assert data["f1_noniso_leakage_triggered"] is False
assert data["f2_glued_subrho_triggered"] is False
assert data["total_wall_s"] < 90.0

assert len(data["cells"]) == 32
assert all(c["verified_solves"] == c["n_solves"] == 4 for c in data["cells"])
assert len(data["planted_g2_control_cells"]) == 6
assert all(c["verified_solves"] == c["n_solves"] == 4 for c in data["planted_g2_control_cells"])

# Verify Pure-IC sub-sqrt(r) factor-base discipline (< 0.45) on all glued genus-2 cells
hg_cells = [c for c in data["cells"] if c["arm"] in ("self_glued_g2", "twist_glued_g2")]
assert len(hg_cells) == 16
assert all(0.0 < c["pure_ic_fb_ratio"] < 0.45 for c in hg_cells)

# Verify Non-Isogenous Joint-Pair Mumford Scrambling (0 homomorphic matches, 0 surviving EC rels, |z| <= 3.0)
ns = data["noniso_summary"]
assert ns["total_hom_probes"] == 4096
assert ns["total_hom_matches"] == 0
assert ns["total_surviving_ec_relations"] == 0
assert ns["max_noniso_corr_sigma"] <= 3.0

# Verify both glued arms lose to cyclefree_pollard_rho across 18..20 bits in cold ops30 and wall ns
for cv in ("c18", "c19", "c20"):
    for arm in ("self_glued_g2", "twist_glued_g2"):
        row = next(r for r in data["pooled"] if r["curve"] == cv and r["arm"] == arm)
        assert row["ops30_ratio_vs_rho"] > 100.0
        assert row["wall_ratio_vs_rho"] > 100.0

# Verify Lean 4 file digest and zero sorry tokens
l_path = lab_dir / claim["lean_file"]
l_bytes = l_path.read_bytes()
assert hashlib.sha256(l_bytes).hexdigest() == claim["lean_sha256"], "lean sha256 mismatch"
lean_code = re.sub(r"/\-.*?\-/", "", l_bytes.decode("utf-8"), flags=re.S)
lean_code = "\n".join(line.split("--", 1)[0] for line in lean_code.splitlines())
assert not re.search(r"\bsorry\b", lean_code), "sorry token found in Lean code"

slopes = {s["arm"]: s for s in data["scaling_slopes"]}
c20_self = next(r for r in data["pooled"] if r["curve"] == "c20" and r["arm"] == "self_glued_g2")
c20_twist = next(r for r in data["pooled"] if r["curve"] == "c20" and r["arm"] == "twist_glued_g2")

print(json.dumps({
    "status": "accept",
    "score": int(data["total_blind_verified"]),
    "detail": (
        f"152/152 exact blind solves (128 EC + 24 planted g2), falsifier_triggered=false, "
        f"hom_matches=0/4096, max_z={ns['max_noniso_corr_sigma']:.4f}sigma, "
        f"c20_self_vs_rho={c20_self['ops30_ratio_vs_rho']:.2f}x (OLS={slopes['self_glued_g2']['ols_slope_16_20']:.4f}), "
        f"c20_twist_vs_rho={c20_twist['ops30_ratio_vs_rho']:.2f}x (OLS={slopes['twist_glued_g2']['ols_slope_16_20']:.4f}), "
        f"lean_sorry=0"
    ),
}))
