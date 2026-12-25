#!/usr/bin/env python3
"""Otto V0-certificate verifier for GLV6-BESTOFK-256BIT-COST-20261222."""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def by_wa(pooled, w, arm):
    for row in pooled:
        if row["w"] == w and row["arm"] == arm:
            return row
    raise KeyError((w, arm))


def main() -> None:
    if len(sys.argv) > 1 and Path(sys.argv[1]).is_file():
        claim = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
    else:
        claim = json.loads((HERE / "claim.json").read_text(encoding="utf-8"))

    meas = json.loads((HERE / "measurements.json").read_text(encoding="utf-8"))
    p = meas["pooled"]

    lean_raw = (HERE / "Glv6BestOfk256Bit.lean").read_text(encoding="utf-8")
    import re
    lean_code = re.sub(r"/-.*?-/", "", lean_raw, flags=re.S)
    lean_code = re.sub(r"--.*", "", lean_code)
    checks = {
        "experiment_id_match": claim.get("experiment_id") == meas["experiment_id"],
        "verdict_match": claim.get("verdict") == meas["verdict"],
        "falsifier_match": claim.get("falsifier_pass") == meas["falsifier_pass"],
        "w16_fused_match": round(by_wa(p, 16, "glv6_bestof2_fused_1mul")["expected_cost_ratio"] * 1_000_000) == claim.get("w16_fused_expected_cost_ppm"),
        "w64_fused_match": round(by_wa(p, 64, "glv6_bestof2_fused_1mul")["expected_cost_ratio"] * 1_000_000) == claim.get("w64_fused_expected_cost_ppm"),
        "w256_fused_match": round(by_wa(p, 256, "glv6_bestof2_fused_1mul")["expected_cost_ratio"] * 1_000_000) == claim.get("w256_fused_expected_cost_ppm"),
        "w1024_fused_match": round(by_wa(p, 1024, "glv6_bestof2_fused_1mul")["expected_cost_ratio"] * 1_000_000) == claim.get("w1024_fused_expected_cost_ppm"),
        "w16_k3_match": round(by_wa(p, 16, "glv6_bestofk_fused_1mul_k3")["expected_cost_ratio"] * 1_000_000) == claim.get("w16_k3_expected_cost_ppm"),
        "w64_k3_match": round(by_wa(p, 64, "glv6_bestofk_fused_1mul_k3")["expected_cost_ratio"] * 1_000_000) == claim.get("w64_k3_expected_cost_ppm"),
        "w256_k3_match": round(by_wa(p, 256, "glv6_bestofk_fused_1mul_k3")["expected_cost_ratio"] * 1_000_000) == claim.get("w256_k3_expected_cost_ppm"),
        "w1024_k3_match": round(by_wa(p, 1024, "glv6_bestofk_fused_1mul_k3")["expected_cost_ratio"] * 1_000_000) == claim.get("w1024_k3_expected_cost_ppm"),
        "inv_mul_eq_match": round(meas["field_ops"]["inv_mul_eq"] * 10) == claim.get("inv_mul_eq_x10"),
        "lean_no_sorry": "sorry" not in lean_code,
        "all_target_ci_hi_gt_1": (
            by_wa(p, 256, "glv6_bestof2_fused_1mul")["expected_cost_ci_hi"] >= 1.0
            and by_wa(p, 1024, "glv6_bestof2_fused_1mul")["expected_cost_ci_hi"] >= 1.0
            and by_wa(p, 256, "glv6_bestofk_fused_1mul_k3")["expected_cost_ci_hi"] >= 1.0
            and by_wa(p, 1024, "glv6_bestofk_fused_1mul_k3")["expected_cost_ci_hi"] >= 1.0
        ),
    }
    ok = all(checks.values())
    print(json.dumps({"status": "accept" if ok else "reject", "checks": checks}))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
