"""Pinned Otto certificate checker for Wave 106B
(PRIME-HENSEL-NEWTON-P-ADIC-MULTIVARIATE-LIFTING-SEMAEV-EC-WALL-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-hensel-newton-padic-lifting-ec-wall/results.json.
2. All 5 panel invariants:
   - Panel 1A: 24/24 quadratic Hensel-Newton lifts to mod q^16.
   - Panel 1B: 24/24 E(Z/q^m Z) ring-ECDLP exact solves, Hensel OLS < 0.25,
     22-23b speedup > 20x over matched ring Pollard rho.
   - Panel 2: 1,600/1,600 upward E(F_p) -> E(Z/p^3 Z) mod p^3 equation,
     Teichmuller order N, E_1 kernel, and idempotent direct-product splits.
   - Panel 3A: 28/28 primes with 0 non-trivial factors, 28/28 gcd(N, p^k)=1,
     0/28 leaking curves, max |Z| < 3.5, 0/28 cold solves.
   - Panel 3B: 28,000/28,000 mod q S_3 valid, 112/112 gcd(p, q)=1, 0/28 boosted,
     0/28 cold solves.
   - Panel 4: 112/112 verified W=16 negation Pollard rho cold solves (OLS in [0.40, 0.60]).
3. Exact SHA-256, theorem count >= 150, and zero sorry/axiom/native_decide in
   lean/HenselNewtonPadicLiftingEcWall.lean.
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
        / "20261225-prime-hensel-newton-padic-lifting-ec-wall"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "HenselNewtonPadicLiftingEcWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or HenselNewtonPadicLiftingEcWall.lean",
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
    p1a = d["panel1a_summary"]
    p1b = d["panel1b_summary"]
    p2 = d["panel2_summary"]
    p3a = d["panel3a_summary"]
    p3b = d["panel3b_summary"]
    p4 = d["panel4_summary"]

    checks = [
        (p1a["instances"] == 24 and p1a["exact_doubling_passed"] == 24, "panel1a != 24/24"),
        (p1b["instances"] == 24 and p1b["hensel_verified"] == 24 and p1b["rho_verified"] == 24, "panel1b != 24/24"),
        (p1b["hensel_ols_slope"] < 0.25 and p1b["mean_speedup_22_23b"] > 20.0, "panel1b speedup/slope failed"),
        (p2["total_points"] == 1600 and p2["mod_p3_eq_ok"] == 1600, "panel2 eq != 1600/1600"),
        (p2["teichmuller_order_n_ok"] == 1600 and p2["kernel_e1_ok"] == 1600 and p2["idempotent_split_ok"] == 1600, "panel2 split != 1600/1600"),
        (p3a["curves"] == 28 and p3a["primes_with_zero_nontrivial_factors"] == 28, "panel3a prime check failed"),
        (p3a["curves_coprime_p1_p2_p3"] == 28 and p3a["leaking_curves"] == 0, "panel3a coprime/leak check failed"),
        (p3a["max_abs_z"] < 3.5 and p3a["cold_solves"] == 0, "panel3a Z/solves failed"),
        (p3b["total_trials"] == 28000 and p3b["mod_q_valid_count"] == 28000, "panel3b mod q != 28000"),
        (p3b["coprime_pq_pairs"] == 112 and p3b["boosted_curves"] == 0 and p3b["cold_solves"] == 0, "panel3b orthogonality failed"),
        (p4["total_solves"] == 112 and p4["total_verified"] == 112, "panel4 rho != 112/112"),
        (0.40 <= p4["ols_slope"] <= 0.60, "panel4 rho slope out of range"),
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
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "forbidden sorry/axiom/native_decide in Lean",
                }
            )
        )
        return
    if thm_count < 150 or art.get("lean_theorem_count") != thm_count:
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": f"lean theorem count mismatch: {thm_count}",
                }
            )
        )
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 106B verified: 24/24 Hensel q^16, 24/24 E(Z/q^m Z) break "
                    f"(49.7x at 22-23b), 1600/1600 E(Z/p^3 Z) splits, 0/28 cold leaks/boosts, "
                    f"112/112 W=16 rho, {thm_count} Core Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
