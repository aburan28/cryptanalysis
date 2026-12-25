#!/usr/bin/env python3
"""Otto V0-certificate verifier for GLV-BESTOF2-STACK-20261222."""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent

def main() -> None:
    if len(sys.argv) > 1 and Path(sys.argv[1]).is_file():
        claim = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
    else:
        claim = json.loads((HERE / "claim.json").read_text(encoding="utf-8"))

    meas = json.loads((HERE / "measurements.json").read_text(encoding="utf-8"))
    p = meas["pooled_20_22"]

    checks = {
        "total_solves_8000": claim.get("total_solves") == 8000 and meas["total_solves"] == 8000,
        "total_verified_8000": claim.get("total_verified") == 8000 and meas["total_verified"] == 8000,
        "verdict_match": claim.get("verdict") == meas["verdict"],
        "steps_ratio_lt_095": round(p["glv6_bestof2_vs_glv6_steps"]["ratio"] * 1_000_000) == claim.get("glv6_bestof2_vs_glv6_steps_ppm") and claim["glv6_bestof2_vs_glv6_steps_ppm"] < 950_000,
        "steps_ci_hi_lt_098": round(p["glv6_bestof2_vs_glv6_steps"]["ci_hi"] * 1_000_000) == claim.get("glv6_bestof2_vs_glv6_steps_ci_hi_ppm") and claim["glv6_bestof2_vs_glv6_steps_ci_hi_ppm"] < 980_000,
        "wall_ratio_match": round(p["glv6_bestof2_vs_glv6_wall"]["ratio"] * 1_000_000) == claim.get("glv6_bestof2_vs_glv6_wall_ppm"),
        "stack_ratio_steps_in_band": 900_000 <= claim.get("stack_ratio_steps_ppm", 0) <= 1_100_000,
        "restarts_lt_1": claim.get("max_mean_restarts_glv6_bestof2_ppm", 999_999_999) < 1_000_000,
        "lean_no_sorry": "sorry" not in (HERE / "GlvBestOf2Stack.lean").read_text(encoding="utf-8"),
    }
    ok = all(checks.values())
    print(json.dumps({
        "status": "accept" if ok else "reject",
        "checks": checks,
    }))
    sys.exit(0 if ok else 1)

if __name__ == "__main__":
    main()
