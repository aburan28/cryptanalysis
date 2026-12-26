#!/usr/bin/env python3
"""Otto V0 evaluator for EXP-RHO-NATIVE-CANON-SIGMA-001."""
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

    p1 = data["panel1"]
    p2 = data["panel2"]
    p3 = data["panel3"]

    checks = [
        (data["p1_design_c_vs_floor_ratio"] > 2.0, "design_c vs floor <= 2.0"),
        (data["p1_bailey_sigma_vs_floor_ratio"] < 1.35, "bailey_sigma vs floor >= 1.35"),
        (data["p1_rot_inv_vs_floor_ratio"] < 1.35, "rot_inv vs floor >= 1.35"),
        (data["p1_class_signed_vs_floor_ratio"] < 1.35, "class_signed vs floor >= 1.35"),
        (data["p1_v3_table_vs_floor_ratio"] < 1.40, "v3_table vs floor >= 1.40"),
        (p1["aa_drift_pct"] <= 1.5, "panel1 AA drift > 1.5%"),
        (p1["basis_iso_passed"] == p1["basis_iso_checked"] == 512, "basis iso failed"),
        (p1["canon_invariance_passed"] == p1["canon_invariance_checked"] == 128, "canon inv failed"),
        (p1["equivariance_passed"] == p1["equivariance_checked"] == 1024, "equivariance failed"),
        (p1["ref_add_passed"] == p1["ref_add_checked"] == 64, "ref add failed"),
        (all(k["on_curve_verified"] == k["total_lanes"] == 64 for k in p1["kernels"]), "on_curve failed"),
        (p2["total_solves_verified"] == p2["total_solves"] == 1536, "panel2 solves != 1536/1536"),
        (data["p2_koblitz_e2e_exact_rate"] == 1.0, "panel2 exact rate != 1.0"),
        (p3["total_bit_mismatches"] == 0, "panel3 bit mismatches != 0"),
        (p3["total_solves_verified_branching"] == 256, "panel3 branching solves != 256"),
        (p3["total_solves_verified_branchfree"] == 256, "panel3 branchfree solves != 256"),
        (p3["max_aa_drift_pct"] <= 1.5, "panel3 max AA drift > 1.5%"),
        (p3["geom_mean_speedup"] > 1.3, "panel3 branch-free speedup <= 1.3x"),
        (0.45 <= p3["ols_log2_slope"] <= 0.56, "panel3 OLS slope outside [0.45, 0.56]"),
        (data["falsifier_triggered"] is False, "falsifier triggered"),
        (data["total_wall_ms"] < 45000, "wall_ms >= 45000"),
        (thm_count == claim["lean_theorems"] and thm_count >= 35, "lean theorem count mismatch"),
        (sorry_count == 0, "lean contains sorry"),
    ]
    failed = [msg for ok, msg in checks if not ok]
    if failed:
        print(json.dumps({"status": "reject", "score": 0, "detail": "; ".join(failed)}))
        return 1

    detail = (
        f"p1: design_c={data['p1_design_c_vs_floor_ratio']:.3f}x floor (>2x), "
        f"bailey={data['p1_bailey_sigma_vs_floor_ratio']:.3f}x, "
        f"rot_inv={data['p1_rot_inv_vs_floor_ratio']:.3f}x, "
        f"v3={data['p1_v3_table_vs_floor_ratio']:.3f}x, AA={p1['aa_drift_pct']:.2f}%; "
        f"p2: 1536/1536 Koblitz E2E solves (#1 {p2['projected_ecc2k130_ranking'][0]['kernel']}); "
        f"p3: Fp64 branch-free={p3['geom_mean_speedup']:.3f}x, 0 mismatches, 256/256 solves, OLS={p3['ols_log2_slope']:.4f}; "
        f"wall={data['total_wall_ms']}ms, lean={thm_count} thms (0 sorry)"
    )
    print(json.dumps({"status": "accept", "score": 2500, "detail": detail}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
