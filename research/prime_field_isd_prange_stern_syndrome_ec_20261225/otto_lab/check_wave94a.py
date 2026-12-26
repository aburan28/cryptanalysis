"""Pinned Otto certificate checker for Wave 94A (PRIME-ISD-PRANGE-STERN-SYNDROME-EC-WALL-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-isd-prange-stern-syndrome-ec/results.json.
2. All preregistered Panels 1-4 integrity gates:
   - Panel 1: 48/48 exact F_2 Prange & Stern ISD recoveries across 24 [n, n/2] codes;
     Stern beats exhaustive C(42, 6) by > 500x and beats Prange at n=42, w=6.
   - Panel 2: 96/96 exact w=4 E(F_p) Stern split-MITM & matched W=16 Pollard rho solves
     across 24 curves (14b..26b); Stern OLS < 0.20 and beats rho by >= 25x at 26b.
   - Panel 3: 28 cold prime-order curves (12b..18b), > 99.9% x-additivity failure across
     28,000 pairs, 0/28 curves (0/2,800 info sets) solved by F_p coordinate Gauss;
     28,000 cold keys with wt/m in [0.48, 0.52], max |Z| < 2.5 for wt<=4,
     |AUC - 0.5| < 0.02, MI_bc < 0.005 bits, oracle table OLS >= 0.42, full ops OLS >= 0.48,
     and exact secp256k1 C(128,64) = 23951146041928082866135587776380551750.
   - Panel 4: 112/112 W=16 Pollard rho (0 restarts), 28/28 weight-oracle Stern
     (ops OLS >= 0.45, ram OLS >= 0.42), and 0/28 coordinate-Prange solves.
3. Exact SHA-256, theorem count >= 120, and zero sorry/axiom/native_decide in
   lean/IsdPrangeSternSyndromeEcWall.lean.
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
        / "20261225-prime-isd-prange-stern-syndrome-ec"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "IsdPrangeSternSyndromeEcWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or IsdPrangeSternSyndromeEcWall.lean",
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
    p1_cells = {(c["n"], c["w"]): c for c in d["panel1_cells"]}
    p2 = d["panel2_summary"]
    p3 = d["panel3_summary"]
    p4 = d["panel4_summary"]

    c42_6 = p1_cells[(42, 6)]
    checks = [
        (p1["total_codes"] == 24 and p1["total_instances"] == 48, "P1 counts mismatch"),
        (p1["total_prange_verified"] == 48 and p1["total_stern_verified"] == 48, "P1 not 48/48"),
        (c42_6["speedup_stern_vs_exhaustive"] > 500.0, "P1 Stern speedup <= 500x at (42,6)"),
        (c42_6["speedup_stern_vs_prange_ops"] > 1.0, "P1 Stern did not beat Prange at (42,6)"),
        (p2["total_curves"] == 24 and p2["total_targets"] == 96, "P2 counts mismatch"),
        (p2["total_stern_verified"] == 96 and p2["total_rho_verified"] == 96, "P2 not 96/96"),
        (p2["stern_ols"]["slope"] < 0.20, "P2 Stern w=4 OLS >= 0.20"),
        (p2["speedup_at_26b_ops"] >= 25.0, "P2 26b speedup < 25x"),
        (p3["total_curves"] == 28 and p3["total_nonlin_pairs"] == 28000, "P3 counts mismatch"),
        (p3["nonlin_x_fail_rate"] > 0.999, "P3 x-additivity fail <= 99.9%"),
        (p3["total_infoset_probes"] == 2800 and p3["coord_prange_curves_solved"] == 0, "P3 Gauss != 0/28"),
        (p3["total_cold_keys"] == 28000, "P3 cold keys != 28000"),
        (0.48 <= p3["overall_mean_wt_ratio"] <= 0.52, "P3 wt/m outside [0.48, 0.52]"),
        (p3["max_abs_z_low_wt_le4"] < 2.5, "P3 low-wt |Z| >= 2.5"),
        (abs(p3["auc_x_vs_high_wt"] - 0.5) < 0.02, "P3 |AUC - 0.5| >= 0.02"),
        (p3["mi_bc_bits"] < 0.005, "P3 MI_bc >= 0.005 bits"),
        (p3["oracle_table_ols"]["slope"] >= 0.42, "P3 oracle table OLS < 0.42"),
        (p3["oracle_full_ops_est_ols"]["slope"] >= 0.48, "P3 oracle full ops OLS < 0.48"),
        (
            p3["secp256k1"]["c_128_64_dec"] == "23951146041928082866135587776380551750",
            "P3 secp256k1 C(128,64) mismatch",
        ),
        (p3["secp256k1"]["log2_total_stern_ops_w128"] > 128.0, "P3 secp256k1 total ops <= 2^128"),
        (p4["rho_total_targets"] == 112 and p4["rho_total_verified"] == 112, "P4 rho not 112/112"),
        (p4["rho_total_restarts"] == 0, "P4 rho restarts != 0"),
        (
            p4["stern_oracle_total_targets"] == 28 and p4["stern_oracle_total_verified"] == 28,
            "P4 weight-oracle Stern not 28/28",
        ),
        (p4["stern_oracle_ops_ols"]["slope"] >= 0.45, "P4 weight-oracle Stern ops OLS < 0.45"),
        (p4["stern_oracle_ram_ols"]["slope"] >= 0.42, "P4 weight-oracle Stern RAM OLS < 0.42"),
        (p4["coord_prange_total_solved"] == 0, "P4 coord Prange != 0/28"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    # Strip block comments /- ... -/ and line comments --
    stripped = re.sub(r"/-.*?-/", "", lean_text, flags=re.S)
    code_lines = [ln for ln in stripped.splitlines() if not ln.strip().startswith("--")]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 120 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 94A verified: P1 48/48 F2 ISD ({c42_6['speedup_stern_vs_exhaustive']:.1f}x at n=42,w=6), "
                    f"P2 96/96 w=4 EC Stern (OLS={p2['stern_ols']['slope']:.4f}, 26b={p2['speedup_at_26b_ops']:.1f}x), "
                    f"P3 0/28 Gauss, wt/m={p3['overall_mean_wt_ratio']:.4f}, AUC={p3['auc_x_vs_high_wt']:.4f}, "
                    f"MI_bc={p3['mi_bc_bits']:.5f}b, P4 112/112 rho & 28/28 w-oracle Stern, "
                    f"{thm_count} constructive Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
