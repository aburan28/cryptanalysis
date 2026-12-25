#!/usr/bin/env python3
"""Otto V0-certificate verifier for GLV-BESTOF2-FUSED-1MUL-20261222."""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def main() -> None:
    if len(sys.argv) > 1 and Path(sys.argv[1]).is_file():
        claim = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
    else:
        claim = json.loads((HERE / "claim.json").read_text(encoding="utf-8"))

    meas = json.loads((HERE / "measurements.json").read_text(encoding="utf-8"))
    p = meas["pooled_24_26"]

    checks = {
        "total_solves_6400": claim.get("total_solves") == 6400 and meas["total_solves"] == 6400,
        "total_verified_6400": claim.get("total_verified") == 6400 and meas["total_verified"] == 6400,
        "verdict_match": claim.get("verdict") == meas["verdict"],
        "full_steps_ratio_match": round(p["full_vs_glv6_steps"]["ratio"] * 1_000_000) == claim.get("full_vs_glv6_steps_ppm"),
        "full_wall_ratio_match": round(p["full_vs_glv6_wall"]["ratio"] * 1_000_000) == claim.get("full_vs_glv6_wall_ppm"),
        "fused_1mul_steps_ratio_match": round(p["fused_1mul_vs_glv6_steps"]["ratio"] * 1_000_000) == claim.get("fused_1mul_vs_glv6_steps_ppm"),
        "fused_1mul_wall_ratio_match": round(p["fused_1mul_vs_glv6_wall"]["ratio"] * 1_000_000) == claim.get("fused_1mul_vs_glv6_wall_ppm"),
        "fused_1mul_vs_full_ops30_match": round(p["fused_1mul_vs_full_ops30"]["ratio"] * 1_000_000) == claim.get("fused_1mul_vs_full_ops30_ppm"),
        "k3_steps_ratio_match": round(p["k3_vs_glv6_steps"]["ratio"] * 1_000_000) == claim.get("k3_vs_glv6_steps_ppm"),
        "k3_wall_ratio_match": round(p["k3_vs_glv6_wall"]["ratio"] * 1_000_000) == claim.get("k3_vs_glv6_wall_ppm"),
        "restarts_lt_1": claim.get("max_mean_restarts_ppm", 999_999_999) < 1_000_000,
        "lean_no_sorry": "sorry" not in (HERE / "GlvBestOf2Fused1Mul.lean").read_text(encoding="utf-8"),
    }
    ok = all(checks.values())
    print(json.dumps({
        "status": "accept" if ok else "reject",
        "checks": checks,
    }))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
