#!/usr/bin/env python3
"""Otto V0-certificate verifier for GLV-BESTOF2-LOWCOST-20261222."""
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
    p = meas["pooled_22_24"]

    checks = {
        "total_solves_4800": claim.get("total_solves") == 4800 and meas["total_solves"] == 4800,
        "total_verified_4800": claim.get("total_verified") == 4800 and meas["total_verified"] == 4800,
        "verdict_match": claim.get("verdict") == meas["verdict"],
        "full_steps_ratio_match": round(p["full_vs_glv6_steps"]["ratio"] * 1_000_000) == claim.get("full_vs_glv6_steps_ppm"),
        "full_wall_ratio_match": round(p["full_vs_glv6_wall"]["ratio"] * 1_000_000) == claim.get("full_vs_glv6_wall_ppm"),
        "cheap_x_wall_ratio_match": round(p["cheap_x_vs_glv6_wall"]["ratio"] * 1_000_000) == claim.get("cheap_x_vs_glv6_wall_ppm"),
        "shared_batch_wall_ratio_match": round(p["shared_batch_vs_glv6_wall"]["ratio"] * 1_000_000) == claim.get("shared_batch_vs_glv6_wall_ppm"),
        "shared_batch_ops30_ratio_match": round(p["shared_batch_vs_glv6_ops30"]["ratio"] * 1_000_000) == claim.get("shared_batch_vs_glv6_ops30_ppm"),
        "restarts_lt_1": claim.get("max_mean_restarts_ppm", 999_999_999) < 1_000_000,
        "lean_no_sorry": "sorry" not in (HERE / "GlvBestOf2Lowcost.lean").read_text(encoding="utf-8"),
    }
    ok = all(checks.values())
    print(json.dumps({
        "status": "accept" if ok else "reject",
        "checks": checks,
    }))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
