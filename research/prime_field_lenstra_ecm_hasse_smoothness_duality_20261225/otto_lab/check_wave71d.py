#!/usr/bin/env python3
"""Otto V0-certificate verifier for Wave 71D
(PRIME-LENSTRA-ECM-HASSE-SMOOTHNESS-DUALITY-20261225 / EXP-PLEH-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-lenstra-ecm-hasse-smoothness-duality/results.json
   and lean/LenstraEcmHasseSmoothnessDuality.lean.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - 44/44 balanced 24..44b semiprimes exact factor recovery for both ECM and Brent rho,
     ECM OLS log_2(ops) slope in [0.22, 0.38] << 0.50, Brent rho slope > ECM slope,
     and ECM beats Brent rho in total ops across 36..44b (> 1.0x) and at 44b (> 1.3x).
   - Pollard p-1 recovers 6/6 p-1-smooth controls and stalls (0/6) on safe-prime controls,
     while ECM recovers 6/6 safe-prime controls.
   - Panel 2: 16 primes (14..24b), 16,000 Hasse-census curves with |flatness slope| < 0.015,
     100% explicit Kohel-Velu ell-isogeny order invariance (0 smooth escapes),
     100% coprime same-field pairs, 100% [B!]G != O checks, 0 non-trivial homomorphisms.
   - Panel 3: 64/64 verified smooth-curve Pohlig-Hellman solves (slope < 0.28) and
     64/64 verified prime-order W=16 Pollard rho solves (slope in [0.44, 0.56], O(1) RAM < 2048 B),
     with >= 20x PH speedup over Pollard rho at 24b.
3. Exact theorem count >= 65 and zero sorry / custom axiom / native_decide in Lean 4.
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
        / "20261225-prime-lenstra-ecm-hasse-smoothness-duality"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "LenstraEcmHasseSmoothnessDuality.lean"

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
    p1 = d["panel1_summary"]
    p2 = d["panel2_summary"]
    p3 = d["panel3_summary"]

    checks = [
        (p1["total_balanced_semiprimes"] == 44 and p1["verified_ecm"] == 44 and p1["verified_rho"] == 44, "panel1 balanced factor recovery != 44/44"),
        (0.22 <= p1["ecm_ops_ols"]["slope"] <= 0.38, "panel1 ECM OLS slope outside [0.22, 0.38]"),
        (p1["rho_ops_ols"]["slope"] > p1["ecm_ops_ols"]["slope"] + 0.10, "panel1 Rho slope not > ECM + 0.10"),
        (p1["speedup_36_44b_rho_over_ecm"] > 1.0, "panel1 36..44b speedup <= 1.0"),
        (p1["speedup_44b_rho_over_ecm"] > 1.3, "panel1 44b speedup <= 1.3"),
        (p1["pm1_smooth_recovered"] == 6 and p1["pm1_safe_recovered"] == 0, "panel1 p-1 controls mismatch"),
        (p1["ecm_safe_recovered"] == 6, "panel1 ECM safe-prime recovery != 6/6"),
        (p2["total_primes"] == 16 and p2["total_census_curves"] == 16000, "panel2 census count mismatch"),
        (abs(p2["u2_flatness_ols"]["slope"]) < 0.015 and abs(p2["u3_flatness_ols"]["slope"]) < 0.015 and abs(p2["u4_flatness_ols"]["slope"]) < 0.015, "panel2 smoothness not flat"),
        (p2["total_velu_isogenies"] >= 32 and p2["total_velu_order_invariant"] == p2["total_velu_isogenies"] and p2["total_velu_smooth_escapes"] == 0, "panel2 Velu Tate rigidity check failed"),
        (p2["total_non_transfer_pairs"] == 512 and p2["total_coprime_pairs"] == 512 and p2["total_nonzero_hom"] == 0, "panel2 coprime non-transferability check failed"),
        (p2["total_factorial_nonvanish_checks"] == 48 and p2["total_factorial_nonvanish_ok"] == 48, "panel2 factorial non-vanishing failed"),
        (p3["total_ph_solves"] == 64 and p3["verified_ph_solves"] == 64, "panel3 PH solves != 64/64"),
        (p3["total_rho_solves"] == 64 and p3["verified_rho_solves"] == 64, "panel3 Rho solves != 64/64"),
        (p3["ph_ec_ops_ols"]["slope"] < 0.28, "panel3 PH slope >= 0.28"),
        (0.44 <= p3["rho_ec_ops_ols"]["slope"] <= 0.56, "panel3 Rho slope outside [0.44, 0.56]"),
        (p3["max_rho_peak_bytes"] < 2048, "panel3 Rho peak bytes >= 2048"),
        (p3["speedup_24b_rho_over_ph"] >= 20.0, "panel3 24b PH speedup < 20x"),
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
        and "0 sorry" not in ln
        and "Zero `sorry`" not in ln
        and "standard axioms" not in ln
        and not ln.strip().startswith("#print axioms")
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
                    f"Wave 71D verified: P1 44/44 balanced semiprimes (ECM slope {p1['ecm_ops_ols']['slope']:.4f} vs Rho {p1['rho_ops_ols']['slope']:.4f}, "
                    f"44b {p1['speedup_44b_rho_over_ecm']:.2f}x, p-1 6/6 smooth & 0/6 safe vs ECM 6/6 safe), "
                    f"P2 16,000 curves & {p2['total_velu_order_invariant']}/{p2['total_velu_isogenies']} Velu invar & 512/512 coprime, "
                    f"P3 64/64 PH ({p3['ph_ec_ops_ols']['slope']:.4f}) vs 64/64 Rho ({p3['rho_ec_ops_ols']['slope']:.4f}, {p3['speedup_24b_rho_over_ph']:.1f}x at 24b), "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
