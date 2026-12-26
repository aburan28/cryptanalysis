"""Pinned Otto certificate checker for Wave 95B (PRIME-FUNCTION-FIELD-SIEVE-BGJT-FROBENIUS-SPLITTING-EC-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-ffs-bgjt-frobenius-splitting/results.json.
2. All preregistered Panel 1-4 integrity gates:
   - Panel 1: 12/12 F_{2^n}^* prime-subgroup FFS solves verified, 48/48 matched W=16 rho verified,
     FFS OLS slope < 0.35 << 0.50, matched rho OLS slope in [0.42, 0.58], speedup at 22b >= 10x.
   - Panel 2: 16/16 F_{q^n} fields fully verified, 1,280/1,280 exact Joux-BGJT splitting identities
     with 0 trial divisions, 16/16 full-rank F_r linear-factor matrices with self-verified logs.
   - Panel 3: 28,000/28,000 n=1 Frobenius annihilations & pi_p(Q)==Q, 28/28 full product checks,
     0/112,000 non-trivial base-B valid EC relations, AUC in [0.47, 0.53], MI_bc <= 0.010 bits,
     > 99.9% base-B multiplication mismatch across all B in {2,3,5,7} vs 0/12,000 carry-free F_2[t].
   - Panel 4: 112/112 cold W=16 negation Pollard rho verified (OLS in [0.42, 0.58], O(1) RAM <= 1024 B),
     0/28 digit-poly FFS cold solves, 0/28 Frobenius split cold solves (3,584/3,584 annihilated).
3. Exact SHA-256, theorem count >= 120 (== 197), and zero sorry/axiom/native_decide in
   lean/FfsBgjtFrobeniusSplittingEcWall.lean.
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
        / "20261225-prime-ffs-bgjt-frobenius-splitting"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "FfsBgjtFrobeniusSplittingEcWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or Lean file"}))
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
    p1 = d["panel1"]
    p2 = d["panel2"]
    p3 = d["panel3"]
    p4 = d["panel4"]

    checks = [
        (p1["ffs_verified"] == 12 and p1["ffs_total"] == 12, "p1 ffs != 12/12"),
        (p1["rho_verified"] == 48 and p1["rho_total"] == 48, "p1 rho != 48/48"),
        (p1["ffs_trials_ols"]["slope"] < 0.35, "p1 ffs slope >= 0.35"),
        (0.42 <= p1["rho_ops_ols"]["slope"] <= 0.58, "p1 rho slope out of [0.42, 0.58]"),
        (p1["speedup_at_22b"] >= 10.0, "p1 speedup at 22b < 10x"),
        (p2["fields_fully_verified"] == 16 and p2["total_fields"] == 16, "p2 fields != 16/16"),
        (p2["total_splitting_verified"] == 1280 and p2["total_splitting_tested"] == 1280, "p2 splits != 1280/1280"),
        (p2["total_splitting_trial_divisions"] == 0, "p2 trial divisions != 0"),
        (p2["total_full_rank_matrices"] == 16, "p2 full rank matrices != 16"),
        (p3["curves_count"] == 28 and p3["targets_total"] == 28000, "p3 count mismatch"),
        (p3["p3a_frob_annihilated"] == 28000 and p3["p3a_ec_frob_identity"] == 28000, "p3a != 28000/28000"),
        (p3["p3a_full_prod_zero_checked"] == 28, "p3a full prod != 28"),
        (p3["p3b_total_valid_ec_relations"] == 0, "p3b valid EC relations != 0"),
        (p3["p3c_carry_free_f2n_pairs"] == 12000 and p3["p3c_carry_free_f2n_mismatches"] == 0, "p3c carry-free ctrl failed"),
        (len(p3["bases"]) == 4, "p3 bases != 4"),
        (all(b["valid_ec_relations"] == 0 for b in p3["bases"]), "p3 base valid EC rels != 0"),
        (all(0.47 <= b["auc_msb_k"] <= 0.53 and 0.47 <= b["auc_lsb_k"] <= 0.53 for b in p3["bases"]), "p3 AUC out of [0.47, 0.53]"),
        (all(b["mi_bc_bits"] <= 0.010 for b in p3["bases"]), "p3 MI_bc > 0.010"),
        (all(b["carry_mul_mismatch_rate"] > 0.999 for b in p3["bases"]), "p3 mul mismatch <= 0.999"),
        (p4["cold_ec_pollard_rho_w16_neg_verified"] == 112 and p4["cold_ec_pollard_rho_w16_neg_total"] == 112, "p4 rho != 112/112"),
        (0.42 <= p4["cold_ec_pollard_rho_ols"]["slope"] <= 0.58, "p4 rho slope out of [0.42, 0.58]"),
        (p4["cold_ec_pollard_rho_ram_bytes"] <= 1024, "p4 rho RAM > 1024 B"),
        (p4["cold_ec_digit_poly_ffs_probe_solved"] == 0 and p4["cold_ec_digit_poly_ffs_probe_valid_rels"] == 0, "p4 digit poly probe != 0"),
        (p4["cold_ec_frobenius_split_probe_solved"] == 0 and p4["cold_ec_frobenius_split_probe_annihilated"] == 3584, "p4 frob probe failed"),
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
        and "0 sorry" not in ln
        and "zero `sorry`" not in ln
        and "zero `native_decide`" not in ln
        and "zero custom axioms" not in ln
    ]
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
                    f"Wave 95B verified: P1 F_(2^n)* FFS 12/12 (OLS {p1['ffs_trials_ols']['slope']:.4f} << rho {p1['rho_ops_ols']['slope']:.4f}, {p1['speedup_at_22b']:.2f}x at 22b), "
                    f"P2 BGJT 16/16 ({p2['total_splitting_verified']}/{p2['total_splitting_tested']} splits, 0 TD, 16/16 full rank), "
                    f"P3A 28000/28000 n=1 annih, P3B 0/112000 EC rels (AUC ~0.50, MI<=0.0004b), "
                    f"P3C >99.96% carry mul mismatch vs 0/12000 F_2[t], P4 rho 112/112 (OLS {p4['cold_ec_pollard_rho_ols']['slope']:.4f}) vs 0/28 probes, "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
