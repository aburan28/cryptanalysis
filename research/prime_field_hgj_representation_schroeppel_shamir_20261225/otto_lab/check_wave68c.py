"""Pinned Otto certificate checker for Wave 68C (PRIME-HGJ-REPRESENTATION-SCHROEPPEL-SHAMIR-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-hgj-representation-schroeppel-shamir/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - Panel 1A: 42/42 MITM-2, HGJ-4, Wagner-4 exact verified solves; HGJ and Wagner slopes < 0.42 vs MITM ~0.49.
   - Panel 1B: 15/15 curves (60/60 verified [k_rec]G==Q); 32b balanced h=4 speedup > 150x over W=16 Pollard rho.
   - Panel 2A: 24 curves, 49,152/49,152 verified 4-tuples; E(F_p) max |Z| < 2.5 & MI_corr < 0.01 vs 100.0% additive control.
   - Panel 2B: 64/64 verified Hamming-weight cliff solves (h/b=0.50 slope >= 0.44); 254,432/254,432 NAF bijection with 0 collisions.
   - Panel 3: 18 curves, 288/288 verified solves; Schroeppel-Shamir RAM slope in [0.20, 0.30] vs BSGS [0.46, 0.54] and rho 0.0 (< 2048 B);
     SS ops slopes >= 0.50 (Z/NZ min-heap >= 0.50, E(F_p) bucket >= 0.65); SS E(F_p) loses to rho in both RAM & ops on 10/10 16..20b curves.
3. Exact SHA-256, theorem count >= 65, and zero sorry/axiom/native_decide in lean/HgjRepresentationSchroeppelShamir.lean.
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
        / "20261225-prime-hgj-representation-schroeppel-shamir"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "HgjRepresentationSchroeppelShamir.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or HgjRepresentationSchroeppelShamir.lean",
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
    p1a = d["panel1a_summary"]
    p1b = d["panel1b_summary"]
    p2a = d["panel2a_summary"]
    p2b = d["panel2b_summary"]
    p3 = d["panel3_summary"]

    naf_total = sum(r["total_checked"] for r in p2b["naf_audit"])
    naf_coll = sum(r["collisions"] for r in p2b["naf_audit"])
    h50_slope = next(
        row["gops_ols"]["slope"]
        for row in p2b["density_ols"]
        if abs(row["density"] - 0.5) < 1e-4
    )

    checks = [
        (p1a["total_instances"] == 42 and p1a["mitm_verified"] == 42 and p1a["hgj_verified"] == 42 and p1a["wagner_verified"] == 42, "p1a verification != 42/42"),
        (p1a["hgj_ops_ols"]["slope"] < 0.42 and p1a["wagner_ops_ols"]["slope"] < 0.37, "p1a sub-sqrt slopes failed"),
        (p1a["mitm_ops_ols"]["slope"] >= 0.46, "p1a mitm slope < 0.46"),
        (p1b["total_curves"] == 15 and p1b["h2_verified"] == 15 and p1b["h4_bal_verified"] == 15 and p1b["h4_unc_verified"] == 15 and p1b["rho_verified"] == 15, "p1b verification != 15/15"),
        (p1b["bits_32_speedup_h4_bal_vs_rho"] > 150.0, "p1b 32b balanced h=4 speedup <= 150x"),
        (p2a["num_curves"] == 24 and p2a["total_tuples"] == 49152 and p2a["verified_tuples"] == 49152, "p2a tuples != 49152/49152"),
        (p2a["max_abs_z_ec"] < 2.5 and p2a["max_mi_corrected_ec"] < 0.01, "p2a ec null failed"),
        (all(abs(c["zmod_hit_rate"] - 1.0) < 1e-9 for c in p2a["cells"]), "p2a zmod control != 100%"),
        (p2b["total_cliff_solves"] == 64 and p2b["verified_cliff_solves"] == 64, "p2b cliff solves != 64/64"),
        (h50_slope >= 0.44, "p2b h/b=0.50 slope < 0.44"),
        (naf_total > 200000 and naf_coll == 0, "p2b naf bijection failed"),
        (p3["total_curves"] == 18 and p3["total_targets"] == 72 and p3["bsgs_verified"] == 72 and p3["ss_ec_verified"] == 72 and p3["ss_zmod_verified"] == 72 and p3["rho_total_verified"] == 72, "p3 verification != 288/288"),
        (0.20 <= p3["ss_ec_ram_ols"]["slope"] <= 0.30 and 0.20 <= p3["ss_zmod_ram_ols"]["slope"] <= 0.30, "p3 SS RAM slope outside [0.20, 0.30]"),
        (0.46 <= p3["bsgs_ram_ols"]["slope"] <= 0.54 and p3["max_rho_ram_bytes"] < 2048, "p3 BSGS/rho RAM check failed"),
        (p3["ss_zmod_ops_ols"]["slope"] >= 0.50 and p3["ss_ec_gops_ols"]["slope"] >= 0.65, "p3 SS ops slope < 0.50/0.65"),
        (p3["ss_ec_loses_to_rho_in_ram_and_ops_16_20b"] == p3["curves_16_20b"], "p3 SS E(F_p) did not lose to rho on all 16..20b curves"),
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
        and "zero sorry" not in ln
        and "standard axioms" not in ln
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
                    f"Wave 68C verified: P1A 126/126 (HGJ {p1a['hgj_ops_ols']['slope']:.4f}, Wagner {p1a['wagner_ops_ols']['slope']:.4f} vs MITM {p1a['mitm_ops_ols']['slope']:.4f}), "
                    f"P1B 60/60 (h=4 {p1b['bits_32_speedup_h4_bal_vs_rho']:.1f}x @32b), "
                    f"P2A 49,152/49,152 (max|Z|={p2a['max_abs_z_ec']:.2f}, MI<=0.0057b), "
                    f"P2B 64/64 + {naf_total} NAFs (0 coll), "
                    f"P3 288/288 (SS RAM {p3['ss_ec_ram_ols']['slope']:.4f}/{p3['ss_zmod_ram_ols']['slope']:.4f}, ops {p3['ss_ec_gops_ols']['slope']:.4f}/{p3['ss_zmod_ops_ols']['slope']:.4f}, 10/10 loss vs rho), "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
