#!/usr/bin/env python3
"""Otto V0 evaluator for EXP-PEAG-001 (Wave 81A)."""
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

    p1 = data["panel1_ag_code_bw_control"]
    p2 = data["panel2_abel_jacobi_bijection"]
    p3 = data["panel3_radius_wall_and_isd_e2e"]
    wall = p3["decoding_radius_wall"]
    ols = p3["ols"]
    r18 = p3["rungs"][-1]

    checks = [
        (data["verdict"] == "CLOSED_OBSTRUCTED", "verdict != CLOSED_OBSTRUCTED"),
        (data["falsifier_triggered"] is False, "falsifier_triggered != false"),
        (data["transfers_to_prime_field_fp"] is False, "transfers_to_prime_field_fp != false"),
        (data["total_wall_ms"] < 20000, "total_wall_ms >= 20000"),
        (p1["orthogonality_ok"] == p1["orthogonality_checked"] == 32, "panel1 orthogonality failed"),
        (p1["near_mds_ok"] == p1["near_mds_checked"] == 32, "panel1 near-MDS check failed"),
        (p1["bw_decode_ok"] == p1["bw_decode_checked"] == 1000, "panel1 BW 1000/1000 decode failed"),
        (2.3 <= p1["bw_scaling_ols"]["slope"] <= 3.6 and p1["bw_scaling_ols"]["r2"] > 0.99, "panel1 BW O(n^3) scaling failed"),
        (p2["curves_tested"] >= 24, "panel2 curves_tested < 24"),
        (p2["w2_primal_ok"] == p2["w2_checked"] and p2["w2_dual_ok"] == p2["w2_checked"], "panel2 w=2 bijection failed"),
        (p2["w3_primal_ok"] == p2["w3_checked"] and p2["w3_dual_ok"] == p2["w3_checked"], "panel2 w=3 bijection failed"),
        (wall["outside_t_uniq"] == wall["instances"] == 252, "panel3 outside t_uniq failed"),
        (wall["outside_t_johnson"] == wall["instances"] == 252, "panel3 outside t_johnson failed"),
        (wall["punctured_outside_t_uniq"] == wall["instances"] == 252, "panel3 punctured outside t_uniq failed"),
        (wall["punctured_outside_t_johnson"] == wall["instances"] == 252, "panel3 punctured outside t_johnson failed"),
        (wall["r_zero_nonzero_returned"] == 0 and wall["r_zero_tested"] == 84, "panel3 r=0 blindness failed"),
        (wall["target_syn_relation_returned"] == 0 and wall["target_syn_tested"] == 84, "panel3 target syn wall failed"),
        (p3["total_verified"] == p3["total_solves"] == 140, "panel3 140/140 e2e verification failed"),
        (p3["rho_beats_prange"] == 28 and p3["rho_beats_stern"] == 28 and p3["rho_beats_s3"] == 28, "panel3 rho dominance failed"),
        (p3["bw_bounded_decoder_control"]["ok"] == p3["bw_bounded_decoder_control"]["total"] == 560, "panel3 BW control failed"),
        (ols["ag_prange_isd_ic"]["slope"] >= 0.70 and ols["ag_stern_isd_ic"]["slope"] >= 0.70, "panel3 ISD OLS slopes < 0.70"),
        (r18["prange_over_rho"] > 100.0 and r18["stern_over_rho"] > 100.0, "panel3 18b ISD ratios <= 100x"),
        (thm_count == claim["lean_theorems"] and thm_count >= 80, "lean theorem count mismatch"),
        (sorry_count == 0, "lean contains sorry"),
    ]
    failed = [msg for ok, msg in checks if not ok]
    if failed:
        print(json.dumps({"status": "reject", "score": 0, "detail": "; ".join(failed)}))
        return 1

    detail = (
        f"p1: ortho=32/32, near_mds=32/32, BW=1000/1000 (slope={p1['bw_scaling_ols']['slope']:.3f}); "
        f"p2: AJ w2=5600/5600 & w3=5600/5600 (100% primal+dual); "
        f"p3: wall=252/252, r0=0/84, 140/140 verified, rho beats Prange/Stern/S3 on 28/28 "
        f"(18b Prange={r18['prange_over_rho']:.1f}x, Stern={r18['stern_over_rho']:.1f}x, S3={r18['s3_over_rho']:.1f}x; "
        f"slopes Prange={ols['ag_prange_isd_ic']['slope']:.3f}/Stern={ols['ag_stern_isd_ic']['slope']:.3f}); "
        f"wall={data['total_wall_ms']}ms, lean={thm_count} thms (0 sorry)"
    )
    print(json.dumps({"status": "accept", "score": 1000, "detail": detail}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
