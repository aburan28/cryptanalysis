"""Pinned Otto certificate checker for Wave 101B
(PRIME-GALOIS-COHOMOLOGY-HILBERT90-KUMMER-DESCENT-EC-WALL-20261225, EXP-PKUM-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-galois-cohomology-hilbert90-kummer-ec/results.json.
2. All preregistered Panel 1, 2, 3A, 3B, and 4 gates:
   - Panel 1A: 24 primes, 24,000/24,000 exact O(1) Hilbert-90 factorizations over F_{p^2}^*.
   - Panel 1B: 24 curves, 2,400/2,400 exact Kummer 2-descent k mod 2 (MI_bc ~ 1.000 b, AUC = 1.000, call OLS = 0.0).
   - Panel 1C: 24 curves, 2,400/2,400 exact Kummer 3-descent k mod 3 (MI_bc ~ 1.585 b, fmul OLS <= 0.15).
   - Panel 2: 16 curves, 1,600/1,600 exact combined 2+3 Kummer CRT k mod 6 (MI_bc ~ 2.585 b, fmul OLS <= 0.15).
   - Panel 3A: 28 cold curves, 140/140 gcd(N, m) = 1 (m in {2,3,4,5,7}), 28/28 irreducible cubic &
     root-free psi_3, 28,000/28,000 (140,000/140,000 checks) universal m-divisibility.
   - Panel 3B: 28/28 splitting L = F_{p^3}, 28/28 non-trivial delta_2^L on E(F_{p^3}) (both +1 and -1),
     28/28 E(F_{p^3}) hom checks, AND 28,000/28,000 cold E(F_p) targets identically +1 (0 -1s, H=0, MI_bc=0).
   - Panel 4: 112/112 verified W=16 negation Pollard rho solves, OLS in [0.42, 0.58], O(1) RAM.
3. Exact SHA-256, theorem count >= 150, and zero sorry/axiom/native_decide in
   lean/GaloisCohomologyHilbert90KummerEcWall.lean.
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
        / "20261225-prime-galois-cohomology-hilbert90-kummer-ec"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "GaloisCohomologyHilbert90KummerEcWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or GaloisCohomologyHilbert90KummerEcWall.lean",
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
    p3a = d["panel3a_summary"]
    p3b = d["panel3b_summary"]
    p4 = d["panel4_summary"]

    checks = [
        (p1["h90_primes"] == 24 and p1["h90_pass"] == 24000 and p1["h90_total"] == 24000, "panel1a h90 != 24000/24000"),
        (p1["k2_curves"] == 24 and p1["k2_exact"] == 2400 and p1["k2_total"] == 2400, "panel1b k2 != 2400/2400"),
        (0.99 <= p1["k2_mi_bc_bits"] <= 1.005 and p1["k2_auc"] == 1.0, "panel1b k2 MI/AUC mismatch"),
        (abs(p1["k2_call_ols_slope"]) <= 1e-9, "panel1b k2 call OLS != 0"),
        (p1["k3_curves"] == 24 and p1["k3_exact"] == 2400 and p1["k3_total"] == 2400, "panel1c k3 != 2400/2400"),
        (1.56 <= p1["k3_mi_bc_bits"] <= 1.60 and p1["k3_fmul_ols_slope"] <= 0.15, "panel1c k3 MI/OLS out of range"),
        (p2["crt6_curves"] == 16 and p2["crt6_exact"] == 1600 and p2["crt6_total"] == 1600, "panel2 crt6 != 1600/1600"),
        (2.55 <= p2["crt6_mi_bc_bits"] <= 2.60 and p2["crt6_fmul_ols_slope"] <= 0.15, "panel2 crt6 MI/OLS out of range"),
        (p3a["cold_curves"] == 28 and p3a["gcd_ok"] == 140 and p3a["gcd_total"] == 140, "panel3a gcd != 140/140"),
        (p3a["irred_cubic_ok"] == 28 and p3a["psi3_rootfree_ok"] == 28, "panel3a irred/psi3 != 28/28"),
        (p3a["targets_univ_div_ok"] == 28000 and p3a["div_checks_ok"] == 140000, "panel3a div != 28k/140k"),
        (p3b["splitting_ok"] == 28 and p3b["nontrivial_fp3_curves"] == 28 and p3b["fp3_hom_ok"] == 28, "panel3b Fp3 ctrl != 28/28"),
        (0.35 <= p3b["fp3_rand_neg_frac"] <= 0.65, "panel3b Fp3 neg frac out of [0.35,0.65]"),
        (p3b["cold_plus1_total"] == 28000 and p3b["cold_minus1_total"] == 0, "panel3b cold not identically +1"),
        (p3b["cold_norm_ok_total"] == 28000 and p3b["cold_entropy_bits"] == 0.0 and p3b["cold_mi_bc_bits"] == 0.0 and p3b["curves_leaked"] == 0, "panel3b cold leakage/norm error"),
        (p4["rho_solved"] == 112 and p4["rho_total"] == 112, "panel4 rho != 112/112"),
        (0.42 <= p4["rho_ops_ols_slope"] <= 0.58 and p4["rho_ram_bytes"] < 1024, "panel4 rho OLS/RAM out of range"),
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
        if not ln.strip().startswith("--") and "0 sorry" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(
            json.dumps(
                {"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}
            )
        )
        return
    if thm_count < 150 or art.get("lean_theorem_count") != thm_count:
        print(
            json.dumps(
                {"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}
            )
        )
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 101B verified: P1 H90 24k/24k, K2 2.4k/2.4k (MI=1.000b, AUC=1.0), "
                    f"K3 2.4k/2.4k (MI=1.585b), P2 CRT6 1.6k/1.6k (MI=2.585b), "
                    f"P3A 140/140 gcd & 140k/140k div, P3B Fp3 28/28 non-triv vs 28k/28k cold +1 (0.000000b MI), "
                    f"P4 112/112 W=16 rho (OLS={p4['rho_ops_ols_slope']:.4f}, {p4['rho_ram_bytes']} B), "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
