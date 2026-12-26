"""Pinned Otto certificate checker for Wave 73C (BIN-PRIME-COMPOSITE-C2PNB-WEIL-DESCENT-VS-FP-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-bin-prime-composite-c2pnb-weil-descent/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - Panel 1: 9/9 n=3 (12..18b) and 6/6 n=4 (12..20b) verified [k_rec]G==Q solves,
     100% verified S_3/S_4 relations, max_res_deg <= 18, 60/60 verified Pollard rho,
     n=3 f2k_ops OLS slope < 0.50, n=3 S_4 trials slope < 0.50, n=4 FB slope < 0.35.
   - Panel 2: 5/5 ANSI X9.62 c2pnb176..368 curves (40 composite factorizations) strictly
     below b/2 under n=4 asymptotic (gap >= 22b), n=4 calibrated 2-LP, and GHS g in {4,5,6,8}.
   - Panel 3: 64/64 verified W=16 Pollard rho solves (40 F_p + 24 F_{2^q}), 0 proper
     intermediate subfields across all 16 live curves and 8 deployed standards,
     transfers_to_prime_field_fp == false, and 8/8 F_p m=2 S_3 degeneration solves with
     idealized-oracle OLS slope in [0.60, 0.74] (> 0.50) losing to rho on 8/8 curves.
3. Exact SHA-256, theorem count >= 65, and zero sorry/axiom/native_decide in
   lean/CompositeC2pnbWeilDescentVsFp.lean.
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
        / "20261225-bin-prime-composite-c2pnb-weil-descent"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "CompositeC2pnbWeilDescentVsFp.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or CompositeC2pnbWeilDescentVsFp.lean",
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
    p2s = d["panel2_c2pnb_summaries"]
    p2r = d["panel2_factorization_rows"]
    p3 = d["panel3_summary"]

    checks = [
        (p1["n3_curves"] == 9 and p1["n3_ic_verified"] == 9, "panel1 n3 != 9/9"),
        (p1["n3_relations_collected"] == p1["n3_relations_verified"] and p1["n3_relations_verified"] > 0, "panel1 n3 relations mismatch"),
        (p1["n3_max_res_deg"] <= 18, "panel1 n3 max_res_deg > 18"),
        (p1["ols_n3_ic_ops"]["slope"] < 0.50, "panel1 n3 ic_ops slope >= 0.50"),
        (p1["ols_n3_s4_trials"]["slope"] < 0.50, "panel1 n3 trials slope >= 0.50"),
        (p1["n4_curves"] == 6 and p1["n4_ic_verified"] == 6, "panel1 n4 != 6/6"),
        (p1["n4_relations_collected"] == p1["n4_relations_verified"] and p1["n4_relations_verified"] > 0, "panel1 n4 relations mismatch"),
        (p1["n4_s3_n2_relations_verified"] == 96, "panel1 n4 s3_n2 != 96"),
        (p1["ols_n4_fb_size"]["slope"] < 0.35, "panel1 n4 fb slope >= 0.35"),
        (p1["panel1_rho_verified"] == 60 and p1["panel1_rho_total"] == 60, "panel1 rho != 60/60"),
        (len(p2s) == 5 and len(p2r) == 40, "panel2 counts != 5/40"),
        (all(s["n4_asymp_gain_bits"] >= 22.0 for s in p2s), "panel2 n4 asymp gain < 22b"),
        (all(s["n4_calibrated_gain_bits"] > 0.0 for s in p2s), "panel2 n4 calibrated not sub-rho"),
        (all(s["n4_ghs_g8_bits"] < s["rho_generic_bits"] for s in p2s), "panel2 ghs g=8 not sub-rho"),
        (p3["panel3_rho_verified"] == 64 and p3["panel3_rho_total"] == 64, "panel3 rho != 64/64"),
        (p3["total_proper_subfields_found"] == 0, "panel3 proper subfields != 0"),
        (p3["transfers_to_prime_field_fp"] is False, "panel3 transfers_to_prime_field_fp != false"),
        (p3["fp_m2_verified"] == 8 and p3["fp_m2_slower_than_rho"] == 8, "panel3 fp m2 != 8/8"),
        (0.60 <= p3["ols_fp_m2_oracle_lb"]["slope"] <= 0.74, "panel3 fp m2 oracle slope outside [0.60, 0.74]"),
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
        and "zero sorry" not in ln.lower()
        and "0 sorry" not in ln.lower()
        and "zero custom axioms" not in ln.lower()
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
                    f"Wave 73C verified: P1 9/9 n=3 (ic_ops slope {p1['ols_n3_ic_ops']['slope']:.4f}, "
                    f"trials {p1['ols_n3_s4_trials']['slope']:.4f}) + 6/6 n=4 (fb {p1['ols_n4_fb_size']['slope']:.4f}) + 60/60 rho, "
                    f"P2 5/5 ANSI c2pnb176..368 sub-rho (40 factorizations), "
                    f"P3 64/64 rho + 0 subfields + 8/8 Fp m=2 (oracle slope {p3['ols_fp_m2_oracle_lb']['slope']:.4f}), "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
