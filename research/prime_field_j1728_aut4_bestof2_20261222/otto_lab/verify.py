#!/usr/bin/env python3
"""Otto V0-certificate verifier for J1728-AUT4-BESTOF2-20261222."""
import json
import re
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
        "aut4_vs_plain_steps_match": round(p["aut4_vs_plain_steps"]["ratio"] * 1_000_000) == claim.get("aut4_vs_plain_steps_ppm"),
        "aut4_vs_plain_wall_match": round(p["aut4_vs_plain_wall"]["ratio"] * 1_000_000) == claim.get("aut4_vs_plain_wall_ppm"),
        "bestof2_vs_aut4_steps_match": round(p["bestof2_vs_aut4_steps"]["ratio"] * 1_000_000) == claim.get("bestof2_vs_aut4_steps_ppm"),
        "bestof2_vs_aut4_ops30_match": round(p["bestof2_vs_aut4_ops30"]["ratio"] * 1_000_000) == claim.get("bestof2_vs_aut4_ops30_ppm"),
        "bestof2_vs_aut4_wall_match": round(p["bestof2_vs_aut4_wall"]["ratio"] * 1_000_000) == claim.get("bestof2_vs_aut4_wall_ppm"),
        "bestof3_vs_aut4_steps_match": round(p["bestof3_vs_aut4_steps"]["ratio"] * 1_000_000) == claim.get("bestof3_vs_aut4_steps_ppm"),
        "bestof3_vs_aut4_ops30_match": round(p["bestof3_vs_aut4_ops30"]["ratio"] * 1_000_000) == claim.get("bestof3_vs_aut4_ops30_ppm"),
        "bestof3_vs_aut4_wall_match": round(p["bestof3_vs_aut4_wall"]["ratio"] * 1_000_000) == claim.get("bestof3_vs_aut4_wall_ppm"),
        "restarts_lt_1": claim.get("max_mean_restarts_ppm", 999_999_999) < 1_000_000,
        "lean_no_sorry": "sorry" not in re.sub(r"/-.*?-/", "", (HERE / "J1728Aut4.lean").read_text(encoding="utf-8"), flags=re.S),
    }
    ok = all(checks.values())
    print(json.dumps({"status": "accept" if ok else "reject", "checks": checks}))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
