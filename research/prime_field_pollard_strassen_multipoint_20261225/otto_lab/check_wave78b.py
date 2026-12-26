#!/usr/bin/env python3
"""Otto certificate verifier for Wave 78B (`PRIME-POLLARD-STRASSEN-MULTIPOINT-ZERODIVISOR-20261225`).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-pollard-strassen-multipoint/results.json.
2. All preregistered Panel 1A, 1B, 2A, and 2B integrity gates:
   - 14/14 (100%) FME vs Horner exact parity across M in {16..1024}, >= 5x eval speedup at M=1024.
   - 32/32 (100%) balanced semiprimes (16..48b) exact factor recovery; uniform 28..48b
     Pollard-Strassen OLS ops slope < 0.35 vs trial division in [0.47, 0.53], and ops speedup > 2.0x at 48b.
   - 64,000/64,000 (100.0%) binary {1, p} gcd rigidity on cold E(F_p) (0 partial leaks) vs
     64,000/64,000 (100.0%) nontrivial factor extraction in Z/pqZ.
   - 32 cold prime-order E(F_p) curves (12..18b): 128/128 matched + 128/128 W=16 rho verified
     [k_rec]G == Q; multipoint_subproduct_bsgs strictly slower than hash_bsgs & rho_neg_w16 on
     32/32 curves with OLS fmul slope >= 0.55 while beating horner_poly_bsgs at 18b.
3. Exact SHA-256, theorem count >= 80, and zero sorry/axiom/native_decide in
   lean/PollardStrassenMultipoint.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-pollard-strassen-multipoint" / "results.json"
    lean_path = study_dir / "lean" / "PollardStrassenMultipoint.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or PollardStrassenMultipoint.lean"}))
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
    ols = p2b["ols_fmul"]
    m18 = p2b["bits_18_means"]

    checks = [
        (p1a["total_parity_checks"] == 14 and p1a["exact_parity_checks"] == 14, "p1a parity != 14/14"),
        (p1a["speedup_fmul_m1024"] >= 5.0, "p1a M=1024 eval speedup < 5.0x"),
        (p1b["total_semiprimes"] == 32 and p1b["verified_factors"] == 32, "p1b factors != 32/32"),
        (p1b["uniform_28_48b_ps_ops_ols"]["slope"] < 0.35, "p1b uniform PS slope >= 0.35"),
        (0.47 <= p1b["uniform_28_48b_td_ops_ols"]["slope"] <= 0.53, "p1b TD slope outside [0.47, 0.53]"),
        (p1b["max_ops_speedup_td_over_ps"] > 2.0, "p1b max ops speedup <= 2.0x"),
        (p2a["fp_total_batches"] == 64000 and p2a["fp_gcd_nontrivial_leaks"] == 0, "p2a F_p leak != 0"),
        (p2a["composite_total_batches"] == 64000 and p2a["composite_nonzero_mod_m_exact_p"] == 64000, "p2a Z/pqZ extraction != 64000/64000"),
        (p2b["total_curves"] == 32, "p2b curves != 32"),
        (p2b["total_matched_solves"] == 128 and p2b["total_matched_verified"] == 128, "p2b matched != 128/128"),
        (p2b["total_rho_solves"] == 128 and p2b["total_rho_verified"] == 128, "p2b rho != 128/128"),
        (p2b["fme_slower_than_hash_and_rho_curves"] == 32, "p2b FME not slower on 32/32 curves"),
        (ols["multipoint_subproduct_bsgs"]["slope"] >= 0.55, "p2b FME slope < 0.55"),
        (ols["horner_poly_bsgs"]["slope"] >= 0.90, "p2b Horner slope < 0.90"),
        (m18["fme_over_hash_fmul"] >= 15.0, "p2b 18b FME/Hash fmul < 15x"),
        (m18["horner_over_fme_fmul"] > 1.2, "p2b 18b FME does not beat Horner"),
        (p2b["max_rho_ram_bytes"] <= 2048, "p2b rho RAM > 2048 B"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [
        ln for ln in lean_text.splitlines()
        if not ln.strip().startswith("--")
        and "zero `sorry`" not in ln
        and "zero custom `axiom`" not in ln
        and "zero `native_decide`" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 80 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 78B verified: 14/14 FME parity ({p1a['speedup_fmul_m1024']:.2f}x @ M=1024), "
                    f"32/32 semiprimes (PS 28..48b slope {p1b['uniform_28_48b_ps_ops_ols']['slope']:.4f} vs TD {p1b['uniform_28_48b_td_ops_ols']['slope']:.4f}, "
                    f"max {p1b['max_ops_speedup_td_over_ps']:.2f}x), 64000/64000 F_p binary rigidity (0 leaks) vs 64000/64000 Z/pqZ extraction, "
                    f"32 curves (256/256 verified ECDLP solves, FME loses 32/32), {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
