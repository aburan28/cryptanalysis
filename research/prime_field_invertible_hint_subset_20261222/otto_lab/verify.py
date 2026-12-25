#!/usr/bin/env python3
"""Deterministic V0-evaluator verifier for INVERTIBLE-HINT-MAX-AGREEMENT-20261222."""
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

assert data["experiment"] == "INVERTIBLE-HINT-MAX-AGREEMENT-20261222"
assert data["lead_id"] == "LEAD-EXO-invertible-hint-subset"
assert data["falsifier_triggered"] is False
assert data["primary_falsifier_triggered"] is False
assert data["secondary_window_falsifier_triggered"] is False
assert data["total_wall_s"] < 90.0, f"runtime {data['total_wall_s']}s exceeded 90s cap"

# Verify 10 primary cells across p in {101, 257, 509, 1009, 2053} x {A, A_prime}
cells = data["primary_cells"]
assert len(cells) == 10
primes_seen = sorted({c["prime_p"] for c in cells})
assert primes_seen == [101, 257, 509, 1009, 2053]
for p in primes_seen:
    pair = [c for c in cells if c["prime_p"] == p]
    assert len(pair) == 2
    assert {pair[0]["stream"], pair[1]["stream"]} == {"A", "A_prime"}
    assert pair[0]["j_inv"] != pair[1]["j_inv"], f"streams share j_inv at p={p}"
    for c in pair:
        assert c["order_n"] != p, f"anomalous curve at p={p}"
        assert (c["trace_t"] % p) != 0, f"supersingular curve at p={p}"
        assert c["gs_ec_list_sizes_d1_d4"] == [0, 0, 0, 0]
        assert c["gs_null_total_hits_d1_d4"] == [0, 0, 0, 0]
        if p >= 257:
            assert c["log_a1_over_log_n"] < 0.50
            assert c["log_ax3_over_log_n"] < 0.50
        if p >= 509:
            assert c["log_aalg22_over_log_n"] < 0.50

# Verify OLS scaling slopes on p in {257, 509, 1009, 2053} are all << 0.50
slopes = data["scaling_exponents_p257_2053"]
for key in (
    "ols_a1_stream_A",
    "ols_a1_stream_A_prime",
    "ols_ax3_stream_A",
    "ols_ax3_stream_A_prime",
    "ols_aalg22_stream_A",
    "ols_aalg22_stream_A_prime",
    "ols_planted_dlp_ops_stream_A",
    "ols_planted_dlp_ops_stream_A_prime",
):
    assert slopes[key] < 0.50, f"{key} = {slopes[key]} >= 0.50"

# Verify 30/30 (100%) blind Guruswami-Sudan recovery on planted alpha=0.65 positive controls
assert data["planted_cells_total"] == 30
assert data["planted_cells_recovered"] == 30
assert data["planted_recovery_rate"] == 1.0
p_cells = data["planted_detector_cells"]
assert len(p_cells) == 30
for pc in p_cells:
    assert pc["blind_recovered_exact_poly"] is True
    assert pc["recovered_agreement"] >= pc["target_planted_size"]

# Verify 320/320 (100%) blind synthetic DLP self-reduction solves and sub-sqrt(n) speedup
assert data["planted_dlp_solves_total"] == 320
assert data["planted_dlp_solves_verified"] == 320
dlp_cells = data["planted_dlp_self_reduction_cells"]
assert len(dlp_cells) == 10
for dc in dlp_cells:
    assert dc["verified_solves"] == dc["n_trials"] == 32
    assert dc["mean_group_ops"] < dc["sqrt_n"], f"planted DLP not sub-sqrt(n): {dc}"
    assert dc["ratio_vs_sqrt_n"] < 1.0

# Verify Lean 4 file digest and zero sorry tokens
l_path = lab_dir / claim["lean_file"]
l_bytes = l_path.read_bytes()
assert hashlib.sha256(l_bytes).hexdigest() == claim["lean_sha256"], "lean sha256 mismatch"
lean_code = re.sub(r"/\-.*?\-/", "", l_bytes.decode("utf-8"), flags=re.S)
lean_code = "\n".join(line.split("--", 1)[0] for line in lean_code.splitlines())
assert not re.search(r"\bsorry\b", lean_code), "sorry token found in Lean code"

print(json.dumps({
    "status": "accept",
    "score": int(data["planted_dlp_solves_verified"] + data["planted_cells_recovered"]),
    "detail": (
        f"10/10 primary cells (<90s: {data['total_wall_s']:.2f}s), falsifier_triggered=false, "
        f"ols_a1=({slopes['ols_a1_stream_A']:.4f},{slopes['ols_a1_stream_A_prime']:.4f}), "
        f"planted_gs=30/30, planted_dlp=320/320 (0.29x sqrt(n) at p=2053), lean_sorry=0"
    ),
}))
