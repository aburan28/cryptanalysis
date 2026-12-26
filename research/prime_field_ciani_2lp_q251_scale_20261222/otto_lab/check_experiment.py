#!/usr/bin/env python3
"""Otto certificate verifier for CIANI-2LP-Q251-SCALE-20261222."""
import json
import subprocess
import sys
from pathlib import Path


def main() -> int:
    msg = json.load(sys.stdin)
    art = msg.get("artifact", {})
    lab = Path(__file__).resolve().parent
    exp = lab.parent

    res_path = exp / art.get("results_file", "results/measurements.json")
    data = json.loads(res_path.read_text())
    ctrl = data["controls"]
    ok_ctrl = (
        ctrl.get("planted_control_ok") is True
        and ctrl.get("aa_determinism_ok") is True
        and ctrl.get("all_blind_recovery_ok") is True
        and ctrl.get("all_pure_ic_ok") is True
    )
    ok_primary = data.get("primary_verdict") == art.get("expected_primary_verdict", "FALSIFIED")
    ok_secondary = data.get("secondary_verdict") == art.get("expected_secondary_verdict", "FALSIFIED")
    ok_primes = len(data["primes"]) == 7 and data["primes_completed"] == [67, 83, 103, 127, 151, 199, 251]
    ok_pure_ic = all(p["max_pure_ic_ratio"] < 0.45 for p in data["primes"])
    ok_ordinary = all(p["is_ordinary"] and p["j_not_0_1728"] for p in data["primes"])
    ok_rho20 = all(
        p["cyclefree_pollard_rho"]["n_targets"] >= 20 and p["cyclefree_pollard_rho"]["all_verified"]
        for p in data["primes"]
    )
    ok_amort = all(
        p["amortized"][m]["all_online_verified"]
        for p in data["primes"]
        for m in ("ciani_full_only", "ciani_1lp_2core", "ciani_2lp_gain_2core")
    )

    lean_dir = exp / "lean"
    lean_src = (lean_dir / "CianiAmortized.lean").read_text()
    ok_no_sorry = "sorry" not in lean_src
    lean_res = subprocess.run(
        ["lake", "build"],
        cwd=str(lean_dir),
        capture_output=True,
        text=True,
    )
    ok_lean_build = lean_res.returncode == 0

    all_ok = (
        ok_ctrl
        and ok_primary
        and ok_secondary
        and ok_primes
        and ok_pure_ic
        and ok_ordinary
        and ok_rho20
        and ok_amort
        and ok_no_sorry
        and ok_lean_build
    )
    status = "accept" if all_ok else "reject"
    detail = (
        f"controls={ok_ctrl}, primary={data.get('primary_verdict')}, "
        f"secondary={data.get('secondary_verdict')}, primes_7={ok_primes}, "
        f"pure_ic={ok_pure_ic}, ordinary={ok_ordinary}, rho20={ok_rho20}, "
        f"amort={ok_amort}, lean_no_sorry={ok_no_sorry}, lean_build={ok_lean_build}"
    )
    print(json.dumps({"status": status, "detail": detail}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
