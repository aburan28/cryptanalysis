#!/usr/bin/env python3
"""Otto certificate verifier for HNP-NONCE-LEAK-CONTROL-20261222."""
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
    cells = data["hnp_cells"]
    rhos = data["rho_baselines"]

    ok_verdict = data.get("verdict") == "PASS" and data.get("falsifier_fired") is False
    ok_null = all(c["recovered"] == 0 for c in cells if c["leak_bits"] == 0)
    ok_pos = all(
        c["recovery_rate"] >= 0.90 for c in cells if c["leak_bits"] in (6, 8)
    )
    ok_exact = all(
        c["recovered"] == c["exact_verified"] and c["recovered"] == c["canonical_row"]
        for c in cells
    )
    ok_no_overflow = all(c["overflows"] == 0 for c in cells)
    ok_rho = all(r["recovered"] == r["trials"] and r["exact_verified"] == r["trials"] for r in rhos)
    ok_budget = float(data.get("total_wall_s", 999.0)) < 60.0
    ok_streams = {c["stream"] for c in cells} == {"A", "A_prime"}
    ok_curves = {c["curve"] for c in cells} == {"toy32", "toy48"}

    lean_dir = exp / "lean"
    lean_src = (lean_dir / "HnpLattice.lean").read_text()
    ok_no_sorry = "sorry" not in lean_src
    lean_res = subprocess.run(
        ["lake", "build"],
        cwd=str(lean_dir),
        capture_output=True,
        text=True,
    )
    ok_lean_build = lean_res.returncode == 0

    all_ok = (
        ok_verdict
        and ok_null
        and ok_pos
        and ok_exact
        and ok_no_overflow
        and ok_rho
        and ok_budget
        and ok_streams
        and ok_curves
        and ok_no_sorry
        and ok_lean_build
    )
    status = "accept" if all_ok else "reject"
    detail = (
        f"verdict={data.get('verdict')}, null_zero={ok_null}, pos_ge90={ok_pos}, "
        f"exact_canon={ok_exact}, no_overflow={ok_no_overflow}, rho_ok={ok_rho}, "
        f"budget_ok={ok_budget}, streams={ok_streams}, curves={ok_curves}, "
        f"lean_no_sorry={ok_no_sorry}, lean_build={ok_lean_build}"
    )
    print(json.dumps({"status": status, "detail": detail}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
