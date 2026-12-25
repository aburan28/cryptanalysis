#!/usr/bin/env python3
"""Deterministic V0-evaluator verifier for CHK-TAGTRACE-W1024-SWEEP-20261222."""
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

assert data["experiment"] == "CHK-TAGTRACE-W1024-SWEEP-20261222"
assert data["schema_id"] == "EXP-CHK-TAGTRACE-W1024-001"
assert data["lead_id"] == "LEAD-RHO-cheaper-step-primitives"
assert data["verdict"] == "closed-obstructed-cost-model"
assert data["falsifier_triggered"] is False
assert data["total_wall_s"] < 90.0, f"runtime {data['total_wall_s']}s exceeded 90s cap"

hl = data["headline"]
assert hl["max_aa_drift"] <= 0.03, f"A/A drift {hl['max_aa_drift']} > 0.03"
assert hl["min_raw_256_ns_visited_ratio"] >= 1.00, f"raw 256 ratio {hl['min_raw_256_ns_visited_ratio']} < 1.00"
assert hl["min_net_256_ns_useful_ratio"] >= 0.95, f"net 256 ratio {hl['min_net_256_ns_useful_ratio']} < 0.95"
assert hl["min_cold_22_24b_wall_ns_ratio"] >= 0.95, f"cold 22-24b wall ratio {hl['min_cold_22_24b_wall_ns_ratio']} < 0.95"

# Verify Panel 1: 50 cells across {A, A_prime} x {8, 32, 128, 512, 1024} x 5 arms
p1 = data["panel1_256bit_cells"]
assert len(p1) == 50
widths_seen = sorted({c["w"] for c in p1})
assert widths_seen == [8, 32, 128, 512, 1024]
for c in p1:
    assert c["tag_hits"] == 0
    assert c["skip_rate"] == 0.0
    assert c["ec_adds"] == c["useful_steps"] == 458752

# Verify Panel 2a: 256-bit F_p^* CHK control (> 70% skip rate at b=12, 100% trajectory & DP parity)
fp256 = data["panel2_fp_star_256bit_control"]
assert len(fp256) == 8
assert hl["fp_star_256bit_b12_skip_rate"] > 0.70
assert hl["fp_star_256bit_b12_ns_ratio"] < 0.75
for r in fp256:
    assert r["trajectory_exact"] is True
    assert r["dp_sequence_exact"] is True
    assert r["steps_verified"] == 262144
    if r["prefix_b"] >= 10:
        assert r["empirical_skip_rate"] > 0.70

# Verify Panel 2b: 192/192 safe-prime F_p^* blind DLP solves verified & > 70% skip rate
fp_dlp = data["panel2_fp_star_safe_prime_dlp"]
assert len(fp_dlp) == 6
assert hl["fp_star_dlp_solves_total"] == 192
assert hl["fp_star_dlp_solves_verified"] == 192
assert hl["fp_star_dlp_mean_skip_rate"] > 0.70
assert hl["fp_star_dlp_mean_muls_ratio"] < 0.75
for r in fp_dlp:
    assert r["verified_plain"] == r["n_targets"] == 32
    assert r["verified_chk"] == r["n_targets"] == 32
    assert r["empirical_skip_rate"] > 0.70

# Verify Panel 2c: 0.0000% skip rate across all 24 omniscient E(F_p) oracle cells + 4096 256-bit witnesses
assert hl["ec_256bit_b12_skip_rate"] == 0.0
assert hl["ec_256bit_b12_xy_witness_disagreements"] == 4096
assert hl["ec_omniscient_b12_max_skip_rate"] == 0.0
oracle = data["panel2_ec_omniscient_oracle"]
assert len(oracle) == 24
for r in oracle:
    assert r["unambiguous_buckets_x"] == 0
    assert r["unambiguous_buckets_xy"] == 0
    assert r["skip_rate_points_x"] == 0.0
    assert r["skip_rate_points_xy"] == 0.0

# Verify Panel 3: 6 prime-order non-isomorphic curves & 7,680/7,680 DP-replayed blind ECDLP solves
curves = data["panel3_curves"]
assert len(curves) == 6
for bits in (20, 22, 24):
    pair = [c for c in curves if c["bits"] == bits]
    assert len(pair) == 2
    assert {pair[0]["stream"], pair[1]["stream"]} == {"A", "A_prime"}
    assert pair[0]["j_inv"] != pair[1]["j_inv"]
    for c in pair:
        assert c["order_n"] != c["p"]
        assert (abs(c["trace_t"]) % c["p"]) != 0
        assert (1 << (bits - 1)) <= c["order_n"] < (1 << bits)

assert hl["ecdlp_solves_total"] == 7680
assert hl["ecdlp_solves_verified"] == 7680
assert hl["ecdlp_dp_replay_verified"] == 7680
p3 = data["panel3_ecdlp_cells"]
assert len(p3) == 120
for c in p3:
    assert c["verified_solves"] == c["n_targets"] == 64
    assert c["dp_replay_verified_solves"] == c["n_targets"] == 64
    if c["arm"] == "macro_r2_table_walk":
        assert abs(c["collisions_per_nominal_step_ratio"] - 0.5) < 1e-6
    elif c["arm"] == "macro_r3_table_walk":
        assert abs(c["collisions_per_nominal_step_ratio"] - (1.0 / 3.0)) < 1e-5

# Verify Lean 4 file digest, theorem count, and zero sorry tokens
l_path = lab_dir / claim["lean_file"]
l_bytes = l_path.read_bytes()
assert hashlib.sha256(l_bytes).hexdigest() == claim["lean_sha256"], "lean sha256 mismatch"
lean_code = re.sub(r"/\-.*?\-/", "", l_bytes.decode("utf-8"), flags=re.S)
lean_code = "\n".join(line.split("--", 1)[0] for line in lean_code.splitlines())
assert not re.search(r"\bsorry\b", lean_code), "sorry token found in Lean code"
thm_count = len(re.findall(r"(?m)^\s*theorem\s+", lean_code))
assert thm_count == claim["lean_theorems"] == 28, f"expected 28 theorems, found {thm_count}"

print(json.dumps({
    "status": "accept",
    "score": int(hl["ecdlp_solves_verified"] + hl["fp_star_dlp_solves_verified"]),
    "detail": (
        f"wall={data['total_wall_s']:.2f}s (<90s), falsifier=false, "
        f"min_raw256={hl['min_raw_256_ns_visited_ratio']:.4f}x (>=1.00x), "
        f"min_net256={hl['min_net_256_ns_useful_ratio']:.4f}x (>=0.95x), "
        f"fp256_b12_skip={hl['fp_star_256bit_b12_skip_rate']*100:.2f}% vs ec_skip=0.0000%, "
        f"fp_dlp=192/192, ecdlp_dp_replay=7680/7680, lean_theorems=28, lean_sorry=0"
    ),
}))
