#!/usr/bin/env python3
"""Otto V0-certificate verifier for NON-WEIERSTRASS-SUMMATION-MODELS-20261222."""
import json
import os
import subprocess
import sys
from pathlib import Path


def main() -> int:
    msg = json.load(sys.stdin)
    art = msg.get("artifact", {})
    lab = Path(__file__).resolve().parent
    exp = lab.parent

    res_path = exp / art.get("results_file", "results/measurements.json")
    data = json.loads(res_path.read_text(encoding="utf-8"))
    ctrl = data["controls"]

    ok_ctrl = (
        ctrl.get("aa_determinism_ok") is True
        and ctrl.get("birational_all_ok") is True
        and ctrl.get("census_valid_triples_all_vanish") is True
        and ctrl.get("univariate_hg_zero_false_roots") is True
        and ctrl.get("all_pure_ic_below_045_sqrt_r") is True
        and ctrl.get("all_blind_solves_verified") is True
        and ctrl.get("verified_blind_solves") == 320
    )
    ok_verdict = (
        data.get("verdict") == art.get("expected_verdict", "REFUTED")
        and data.get("falsifier_triggered") is False
    )

    census = {r["model_id"]: r for r in data["panel1_summation_census"]}
    ok_census = (
        len(census) == 7
        and census["weierstrass_x"]["sa19_budget_w"] == 9
        and census["montgomery_x"]["sa19_budget_w"] == 9
        and census["twisted_edwards_y"]["sa19_budget_w"] == 8
        and census["twisted_edwards_y"]["monomial_count"] == 9
        and census["jacobi_quartic_u"]["sa19_budget_w"] == 18
        and census["jacobi_quartic_v"]["sa19_budget_w"] == 110
        and census["hesse_cubic_u"]["sa19_budget_w"] == 126
        and all(min(r["multidegree"]) >= 2 for r in census.values())
    )

    p3a = data["panel3a_form_lattice_sa19"]
    ok_sa19_reach = (
        p3a["edwards_beta_star_50pct"] > p3a["weierstrass_beta_star_50pct"]
        and p3a["edwards_beta_star_50pct"] > p3a["montgomery_beta_star_50pct"]
        and p3a["edwards_beta_star_50pct"] < 0.50
    )

    lean_dir = exp / "lean"
    lean_src = (lean_dir / "NonWeierstrassSummation.lean").read_text(encoding="utf-8")
    ok_no_sorry = "sorry" not in lean_src
    env = os.environ.copy()
    home = str(Path.home())
    env["PATH"] = f"{home}/.elan/bin:{home}/.local/bin:" + env.get("PATH", "")
    lean_res = subprocess.run(
        ["lake", "build"],
        cwd=str(lean_dir),
        env=env,
        capture_output=True,
        text=True,
    )
    ok_lean_build = lean_res.returncode == 0

    all_ok = (
        ok_ctrl
        and ok_verdict
        and ok_census
        and ok_sa19_reach
        and ok_no_sorry
        and ok_lean_build
    )
    status = "accept" if all_ok else "reject"
    detail = (
        f"controls={ok_ctrl}, verdict={data.get('verdict')}, census_7={ok_census}, "
        f"sa19_ed_gt_w={ok_sa19_reach}, lean_no_sorry={ok_no_sorry}, lean_build={ok_lean_build}"
    )
    print(json.dumps({"status": status, "detail": detail}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
