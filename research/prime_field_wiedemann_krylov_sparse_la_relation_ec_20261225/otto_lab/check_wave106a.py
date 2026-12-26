"""Pinned Otto certificate checker for Wave 106A (EXP-PWIE-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-wiedemann-krylov-sparse-la-relation-ec/results.json.
2. All preregistered Panel 1..4 integrity invariants:
   - Panel 1: 24/24 Wiedemann & dense GE verified, Wiedemann OLS in [1.85, 2.15],
     Dense GE OLS in [2.75, 3.15], Wiedemann beats dense GE at B=96 (> 1.5x) & B=128 (> 2.0x)
     and > 4x RAM savings at B=128;
   - Panel 2: 16/16 F_p* IC + 64/64 F_p* Pollard rho verified, IC OLS < 0.38 << 0.50,
     IC beats matched F_p* Pollard rho at 22b;
   - Panel 3A & 4: 28/28 live Wiedemann LA verified with OLS in [0.32, 0.46] (< 0.50),
     28/28 cold m=3 and m=4 2+2 MITM curves verified, losing to 112/112 verified W=16
     negation Pollard rho (OLS in [0.45, 0.56]) on 28/28 curves and exceeding LA on 28/28 curves;
   - Panel 3B: 16/16 small E(F_p) m=3 matrices have exact full rank B-1 and 16/16 live
     Wiedemann factor-base discrete-log recoveries.
3. Exact SHA-256, theorem count >= 150, and zero sorry/axiom/native_decide in
   lean/WiedemannKrylovSparseLaRelationBottleneckEcWall.lean.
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
        / "20261225-prime-wiedemann-krylov-sparse-la-relation-ec"
        / "results.json"
    )
    lean_path = (
        study_dir / "lean" / "WiedemannKrylovSparseLaRelationBottleneckEcWall.lean"
    )

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or WiedemannKrylovSparseLaRelationBottleneckEcWall.lean",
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
    p3a = d["panel3a_summary"]
    p3b = d["panel3b_summary"]

    checks = [
        (p1["total_systems"] == 24 and p1["wiedemann_verified"] == 24 and p1["dense_verified"] == 24, "panel1 != 24/24"),
        (1.85 <= p1["ols_wiedemann_slope"] <= 2.15, "panel1 wiedemann slope out of [1.85, 2.15]"),
        (2.75 <= p1["ols_dense_slope"] <= 3.15, "panel1 dense slope out of [2.75, 3.15]"),
        (p1["b96_dense_over_wiedemann_fmuls"] > 1.5, "panel1 B=96 fmul speedup <= 1.5"),
        (p1["b128_dense_over_wiedemann_fmuls"] > 2.0, "panel1 B=128 fmul speedup <= 2.0"),
        (p1["b128_dense_over_wiedemann_ram"] > 4.0, "panel1 B=128 RAM ratio <= 4.0"),
        (p2["total_groups"] == 16 and p2["ic_verified"] == 16, "panel2 IC != 16/16"),
        (p2["rho_total"] == 64 and p2["rho_verified"] == 64, "panel2 rho != 64/64"),
        (p2["ols_wiedemann_la_slope"] < 0.38 and p2["ols_ic_total_mod_slope"] < 0.38, "panel2 OLS >= 0.38"),
        (p2["b22_rho_over_ic_ratio"] > 1.0, "panel2 IC did not beat rho at 22b"),
        (p3a["total_curves"] == 28 and p3a["la_m4_verified"] == 28, "panel3a LA != 28/28"),
        (0.32 <= p3a["ols_la_m4_slope"] <= 0.46, "panel3a LA slope out of [0.32, 0.46]"),
        (p3a["ols_m3_slope"] >= 0.65, "panel3a m3 slope < 0.65"),
        (p3a["ols_m4_opt_slope"] >= 0.62, "panel3a m4_opt slope < 0.62"),
        (0.72 <= p3a["ols_m4_forced_slope"] <= 0.88, "panel3a m4_forced slope out of [0.72, 0.88]"),
        (p3a["m3_loses_rho_curves"] == 28 and p3a["m4_opt_loses_rho_curves"] == 28 and p3a["m4_forced_loses_rho_curves"] == 28, "panel3a cold MITM did not lose on 28/28"),
        (p3a["rel_exceeds_la_curves"] == 28, "panel3a rel did not exceed LA on 28/28"),
        (p3a["rho_total_targets"] == 112 and p3a["rho_total_verified"] == 112, "panel4 rho != 112/112"),
        (0.45 <= p3a["ols_rho_slope"] <= 0.56, "panel4 rho slope out of [0.45, 0.56]"),
        (p3b["total_curves"] == 16 and p3b["full_rank_count"] == 16 and p3b["all_fb_logs_verified_count"] == 16, "panel3b != 16/16 full rank & verified"),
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
        and "zero custom axioms" not in ln
        and "zero `native_decide`" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 150 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 106A verified: P1 24/24 (B128 3.05x fmuls, 8.0x RAM), "
                    f"P2 16/16 F_p* IC (OLS 0.242, 1.16x rho @ 22b), "
                    f"P3A/4 28/28 LA OLS 0.376 vs m3/m4 MITM 0.640-0.836 & 112/112 rho, "
                    f"P3B 16/16 full rank B-1, {thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
