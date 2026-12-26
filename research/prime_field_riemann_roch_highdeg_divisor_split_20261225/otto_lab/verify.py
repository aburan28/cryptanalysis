#!/usr/bin/env python3
"""Otto V0 evaluator for EXP-PRRH-001 (Wave 69B)."""
import hashlib
import json
import pathlib
import re
import sys


def sha256(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> int:
    raw_in = sys.stdin.read().strip()
    if not raw_in:
        print(json.dumps({"status": "reject", "score": 0, "detail": "empty stdin"}))
        return 1
    req = json.loads(raw_in)
    claim = req.get("artifact", req)
    lab_dir = pathlib.Path(__file__).resolve().parent

    meas_path = lab_dir / claim["measurements_file"]
    lean_path = lab_dir / claim["lean_file"]
    if not meas_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "score": 0, "detail": "missing pinned artifact"}))
        return 1

    if sha256(meas_path) != claim["measurements_sha256"]:
        print(json.dumps({"status": "reject", "score": 0, "detail": "measurements sha256 mismatch"}))
        return 1
    if sha256(lean_path) != claim["lean_sha256"]:
        print(json.dumps({"status": "reject", "score": 0, "detail": "lean sha256 mismatch"}))
        return 1

    data = json.loads(meas_path.read_text())
    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    sorry_count = len(re.findall(r"\bsorry\b", lean_text))

    p1 = data["panel1_controls"]
    p2 = data["panel2_splitting"]
    p3 = data["panel3_e2e_ecdlp"]

    r1_ops = [row["mean_ops30_per_solve"] for row in p2["r1_sweep"]]
    r1_ops_strict_mono = all(r1_ops[i] < r1_ops[i + 1] for i in range(len(r1_ops) - 1))

    checks = [
        (data["verdict"] == "CLOSED_OBSTRUCTED", "verdict != CLOSED_OBSTRUCTED"),
        (data["falsifier_triggered"] is False, "falsifier_triggered != false"),
        (data["total_wall_ms"] < 20000, "total_wall_ms >= 20000"),
        (p1["abel_jacobi_rate"] == 1.0 and p1["total_divisors_checked"] >= 7000, "panel1 AJ check failed"),
        (p1["osculating_ok"] == p1["osculating_checked"] and p1["osculating_checked"] == 3600, "panel1 osculating failed"),
        (p1["elliptic_subgroup_rate"] == 1.0 and p1["elliptic_subgroup_min_enrichment"] >= 16.0 and p1["elliptic_subgroup_min_z"] > 50.0, "panel1 elliptic subgroup ctrl failed"),
        (p1["conic_subgroup_rate"] == 1.0 and p1["conic_subgroup_min_enrichment"] >= 16.0 and p1["conic_subgroup_min_z"] > 50.0, "panel1 conic subgroup ctrl failed"),
        (r1_ops_strict_mono, "panel2 r1 ops30 not strictly monotone in d"),
        (p2["r_multi_max_abs_z"] < 3.0 and len(p2["r_multi_sweep"]) == 30, "panel2 r_multi Z bound failed"),
        (p2["top_pole_drop_control"]["deg_dropped_count"] == p2["top_pole_drop_control"]["trials"], "panel2 top-pole drop failed"),
        (p2["rank_audit"]["telescopic_ok"] == p2["rank_audit"]["telescopic_checked"] and p2["rank_audit"]["total_extra_rank"] == 0, "panel2 rank audit failed"),
        (p3["total_verified"] == p3["total_solves"] == 168, "panel3 e2e verification failed"),
        (p3["monotone_r1_all_rungs_ops"] is True and p3["monotone_r1_all_rungs_wall"] is True, "panel3 monotone d ordering failed"),
        (p3["r15_d3_over_rho_ops30"] > 100.0 and p3["r15_d6r2_over_d3_ops30"] > 10.0, "panel3 15b ratios failed"),
        (p3["ols"]["rr_d3_r1"]["slope"] >= 0.62 and p3["ols"]["rr_d6_r2"]["slope"] >= 1.05, "panel3 OLS slopes failed"),
        (thm_count == claim["lean_theorems"] and thm_count >= 65, "lean theorem count mismatch"),
        (sorry_count == 0, "lean contains sorry"),
    ]
    failed = [msg for ok, msg in checks if not ok]
    if failed:
        print(json.dumps({"status": "reject", "score": 0, "detail": "; ".join(failed)}))
        return 1

    detail = (
        f"p1: AJ={p1['total_abel_jacobi_ok']}/{p1['total_divisors_checked']} (100%), "
        f"sub_ctrl={p1['elliptic_subgroup_total_hits']}/{p1['elliptic_subgroup_total_trials']} (>={p1['elliptic_subgroup_min_enrichment']:.0f}x), "
        f"conic_ctrl={p1['conic_subgroup_total_hits']}/{p1['conic_subgroup_total_trials']} (>={p1['conic_subgroup_min_enrichment']:.0f}x); "
        f"p2: r1_ops=157..1701 (mono), r_multi_30_cells max|Z|={p2['r_multi_max_abs_z']:.3f}, "
        f"tele={p2['rank_audit']['telescopic_ok']}/{p2['rank_audit']['telescopic_checked']}, extra_rank=0; "
        f"p3: 168/168 verified, 15b d3={p3['r15_d3_over_rho_ops30']:.1f}x / d8={p3['r15_d8_over_rho_ops30']:.1f}x / d6r2={p3['r15_d6r2_over_rho_ops30']:.1f}x rho; "
        f"wall={data['total_wall_ms']}ms, lean={thm_count} thms (0 sorry)"
    )
    print(json.dumps({"status": "accept", "score": 1000, "detail": detail}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
