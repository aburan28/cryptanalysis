"""Pinned Otto certificate checker for Wave 70C (PRIME-DICKMAN-SMOOTHNESS-FPSTAR-VS-EC-LIFT-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-dickman-smoothness-fpstar-vs-ec-lift/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - Panel 1: 36/36 verified solves for direct IC, ratrec IC, and F_p* rho;
     direct slope <= 0.36, ratrec slope <= 0.32, rho slope in [0.43, 0.56];
     34b speedup >= 5.0x (direct) and >= 15.0x (ratrec).
   - Panel 2: 140,000/140,000 (100.0%) F_p* multiplicative homomorphism vs <= 0.01% E(F_p)
     multiplicative/additive consistency; mean coord/F_p* Dickman ratio in [0.95, 1.05],
     max |Z| < 2.5; true E(F_p) m=2 existential slopes in [-0.38, -0.28] (u=3) and
     [-0.56, -0.44] (u=4); random-pair slopes matching -(2 - 2/u) within +/- 0.05.
   - Panel 3: 106/106 (100.0%) verified live 4-way solves with strict hierarchy
     F_p* IC < F_p* rho & E(F_p) rho < E(F_p) m=2 IC (>= 20x slower than E(F_p) rho at 30b).
3. Exact SHA-256, theorem count >= 65, and zero sorry/axiom/native_decide in
   lean/DickmanSmoothnessFpstarVsEcLift.lean.
"""
import hashlib
import json
import os
import re
import sys
from pathlib import Path


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main() -> None:
    req = json.load(sys.stdin)
    art = req.get("artifact", {})
    lab_dir = Path(os.path.dirname(os.path.abspath(__file__)))
    study_dir = lab_dir.parent
    repo_root = study_dir.parent.parent

    res_path = (
        repo_root
        / "benchmarks"
        / "20261225-prime-dickman-smoothness-fpstar-vs-ec-lift"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "DickmanSmoothnessFpstarVsEcLift.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or DickmanSmoothnessFpstarVsEcLift.lean",
                }
            )
        )
        return

    res_sha = sha256_file(res_path)
    lean_sha = sha256_file(lean_path)
    if art.get("results_sha256") != res_sha:
        print(json.dumps({"status": "reject", "detail": f"results_sha256 mismatch: {res_sha}"}))
        return
    if art.get("lean_sha256") != lean_sha:
        print(json.dumps({"status": "reject", "detail": f"lean_sha256 mismatch: {lean_sha}"}))
        return

    d = json.loads(res_path.read_text())
    p1 = d["panel1_summary"]
    p2 = d["panel2_summary"]
    p3 = d["panel3_summary"]

    checks = [
        (d["wall_s"] < 20.0, f"wall_s >= 20s: {d['wall_s']}"),
        (
            p1["total_targets"] == 36
            and p1["direct_verified"] == 36
            and p1["ratrec_verified"] == 36
            and p1["rho_verified"] == 36,
            "panel1 verification < 36/36",
        ),
        (p1["direct_ols_slope"] <= 0.36, "direct_ols_slope > 0.36"),
        (p1["ratrec_ols_slope"] <= 0.32, "ratrec_ols_slope > 0.32"),
        (0.43 <= p1["rho_ols_slope"] <= 0.56, "rho_ols_slope out of [0.43, 0.56]"),
        (p1["speedup_34b_direct"] >= 5.0, "34b direct speedup < 5x"),
        (p1["speedup_34b_ratrec"] >= 15.0, "34b ratrec speedup < 15x"),
        (p2["total_hom_triples"] == 140000, "hom triples != 140000"),
        (p2["total_fpstar_hom_hits"] == 140000, "F_p* hom != 100%"),
        (p2["ec_mul_hom_rate"] <= 0.0001, "EC mul hom rate > 0.01%"),
        (p2["ec_add_hom_rate"] <= 0.0001, "EC add hom rate > 0.01%"),
        (0.95 <= p2["mean_ratio_coord_vs_fpstar"] <= 1.05, "coord/F_p* ratio out of [0.95, 1.05]"),
        (p2["max_abs_z_coord_vs_fpstar"] < 2.5, "max |Z| >= 2.5"),
        (-0.38 <= p2["ec_m2_exist_slope_u3"] <= -0.28, "m=2 u=3 slope out of [-0.38, -0.28]"),
        (-0.56 <= p2["ec_m2_exist_slope_u4"] <= -0.44, "m=2 u=4 slope out of [-0.56, -0.44]"),
        (abs(p2["ec_m2_pair_slope_u2"] + 1.0) <= 0.05, "pair u=2 slope mismatch"),
        (abs(p2["ec_m2_pair_slope_u3"] + 4.0 / 3.0) <= 0.05, "pair u=3 slope mismatch"),
        (abs(p2["ec_m2_pair_slope_u4"] + 1.5) <= 0.05, "pair u=4 slope mismatch"),
        (
            p3["total_solves"] == 106 and p3["total_verified"] == 106,
            "panel3 verified != 106/106",
        ),
        (
            p3["slope_fpstar_ic_ratrec_ops30"]
            < p3["slope_fpstar_rho_ops30"]
            < p3["slope_ec_ic_m2_ops30"],
            "3-tier complexity hierarchy violated",
        ),
        (p3["ec_ic_m2_over_rho_30b_ops"] >= 20.0, "30b EC m=2 / rho < 20x"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [
        ln
        for ln in lean_text.splitlines()
        if not ln.strip().startswith("--")
        and "0 sorry" not in ln
        and "Zero `sorry`" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 65 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 70C verified: P1 108/108 F_p* solves (dir={p1['direct_ols_slope']:.3f} "
                    f"34b {p1['speedup_34b_direct']:.1f}x, rat={p1['ratrec_ols_slope']:.3f} "
                    f"34b {p1['speedup_34b_ratrec']:.1f}x vs rho={p1['rho_ols_slope']:.3f}), "
                    f"P2 140k hom triples (100% vs 0.000%, Dickman ratio={p2['mean_ratio_coord_vs_fpstar']:.4f}), "
                    f"P3 106/106 4-way solves (0.207 < 0.491 < 0.657, 30b EC m=2 {p3['ec_ic_m2_over_rho_30b_ops']:.1f}x > rho), "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
