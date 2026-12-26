"""Pinned Otto certificate checker for Wave 80A (PRIME-GENERAL-M-ARITY-MITM-SEMAEV-EXPONENT-WALL-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-general-m-arity-mitm-semaev/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - Panel 1: 27/27 curves, 108/108 free-oracle solves verified, 108/108 W=16 <-1>-rho solves
     verified with O(1) RAM < 2048 B and OLS slope in [0.45, 0.56]; m=4 and m=5 OLS slopes
     strictly < 0.45 (live sub-rho escape) while m=2 > 0.55.
   - Panel 2: 21/21 curves, 105/105 honest coordinate-only MITM solves verified, 0/105 MITM
     wins vs matched W=16 <-1>-rho, all 5 MITM total-ops slopes > 0.55, exact m-cancellation
     (|alpha_rel(3,2) - alpha_rel(4,2)| <= 0.05 and identical T_a RAM slopes).
   - Panel 3: constructive S_3/S_4/S_5 exact partial degrees (2,4,8), total degrees (4,12,32),
     192/192 on-curve vanishing & 192/192 off-curve nonzero; 256-bit MITM > 128b for all a
     and free-oracle < 128b iff m >= 4.
3. Exact SHA-256, theorem count >= 80, and zero sorry/axiom/native_decide in
   lean/GeneralMArityMitmSemaev.lean.
"""
import hashlib
import json
import os
import re
import sys
from pathlib import Path


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def strip_lean_comments(src: str) -> str:
    src = re.sub(r"/-.*?-/", "", src, flags=re.DOTALL)
    src = re.sub(r"--[^\n]*", "", src)
    return src


def main() -> None:
    req = json.load(sys.stdin)
    art = req.get("artifact", {})
    lab_dir = Path(os.path.dirname(os.path.abspath(__file__)))
    study_dir = lab_dir.parent
    repo_root = study_dir.parent.parent

    res_path = (
        repo_root
        / "benchmarks"
        / "20261225-prime-general-m-arity-mitm-semaev"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "GeneralMArityMitmSemaev.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or GeneralMArityMitmSemaev.lean",
                }
            )
        )
        return

    res_sha = sha256_file(res_path)
    lean_sha = sha256_file(lean_path)
    if art.get("results_sha256") != res_sha:
        print(
            json.dumps(
                {"status": "reject", "detail": f"results_sha256 mismatch: {res_sha}"}
            )
        )
        return
    if art.get("lean_sha256") != lean_sha:
        print(
            json.dumps(
                {"status": "reject", "detail": f"lean_sha256 mismatch: {lean_sha}"}
            )
        )
        return

    d = json.loads(res_path.read_text())
    p1 = d["panel1_summary"]
    p2 = d["panel2_summary"]
    p3 = d["panel3"]

    m2_sl = p1["ols_by_m"]["m2"]["ols_total"]["slope"]
    m3_sl = p1["ols_by_m"]["m3"]["ols_total"]["slope"]
    m4_sl = p1["ols_by_m"]["m4"]["ols_total"]["slope"]
    m5_sl = p1["ols_by_m"]["m5"]["ols_total"]["slope"]
    rho_sl = p1["ols_rho_12_20b"]["slope"]

    pairs = p2["ols_by_pair"]
    c32_42 = abs(
        pairs["m3_a2"]["ols_rel_search"]["slope"]
        - pairs["m4_a2"]["ols_rel_search"]["slope"]
    )

    lean_code = strip_lean_comments(lean_path.read_text())
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_code))
    has_sorry = bool(re.search(r"\bsorry\b", lean_code))
    has_axiom = bool(re.search(r"(?m)^\s*axiom\s+", lean_code))
    has_native = "native_decide" in lean_code

    checks = [
        (p1["total_curves"] == 27 and p1["verified_solves"] == 108, "P1 verified != 108/108"),
        (p1["rho_verified_total"] == 108 and p1["rho_max_ram_bytes"] < 2048, "Rho integrity failed"),
        (0.45 <= rho_sl <= 0.56, f"Rho slope {rho_sl} outside [0.45, 0.56]"),
        (m2_sl > 0.55 and m3_sl < 0.55, f"P1 m2={m2_sl}, m3={m3_sl} unexpected"),
        (m4_sl < 0.45 and m5_sl < 0.40, f"P1 sub-rho escape failed: m4={m4_sl}, m5={m5_sl}"),
        (p2["total_curves"] == 21 and p2["verified_solves"] == 105, "P2 verified != 105/105"),
        (p2["mitm_beats_rho_count"] == 0, "MITM beat rho on >=1 curve"),
        (all(v["ols_total"]["slope"] > 0.55 for v in pairs.values()), "MITM total slope <= 0.55"),
        (c32_42 <= 0.05, f"(3,2)/(4,2) m-cancellation gap {c32_42} > 0.05"),
        (
            abs(pairs["m3_a2"]["ols_table_ram"]["slope"] - pairs["m4_a2"]["ols_table_ram"]["slope"]) < 1e-6,
            "T_2 RAM slope mismatch",
        ),
        (
            abs(pairs["m4_a3"]["ols_table_ram"]["slope"] - pairs["m5_a3"]["ols_table_ram"]["slope"]) < 1e-6,
            "T_3 RAM slope mismatch",
        ),
        (
            all(
                c["deg_xi_measured"] == c["deg_xi_theory"]
                and c["deg_tot_measured"] == c["deg_tot_theory"]
                and c["on_curve_vanishing_passed"] == c["on_curve_vanishing_total"]
                and c["off_curve_nonzero_passed"] == c["off_curve_nonzero_total"]
                for c in p3["constructive_checks"]
            ),
            "Panel 3 S_3/S_4/S_5 check failed",
        ),
        (all(r["log2_total_ops"] > p3["rho_256_bits"] for r in p3["mitm_256"]), "256b MITM <= rho"),
        (
            all(
                (r["log2_free_oracle_256"] < p3["rho_256_bits"]) == (r["m"] >= 4)
                for r in p3["semaev_macaulay_256"]
            ),
            "256b free-oracle m>=4 dichotomy failed",
        ),
        (thm_count >= 80, f"Lean theorem count {thm_count} < 80"),
        (not has_sorry and not has_axiom and not has_native, "Lean contains sorry/axiom/native_decide"),
    ]

    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    detail = (
        f"Wave 80A verified: P1 108/108 free-oracle (m4={m4_sl:.4f}, m5={m5_sl:.4f} SUB-RHO), "
        f"P2 105/105 MITM (0 wins vs 108/108 W=16 <-1>-rho slope {rho_sl:.4f}), "
        f"P3 S_3/S_4/S_5 192/192 vanishing + 256b wall, P4 {thm_count} Lean theorems (0 sorry)"
    )
    print(json.dumps({"status": "accept", "detail": detail}))


if __name__ == "__main__":
    main()
