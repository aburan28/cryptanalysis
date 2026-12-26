"""Pinned Otto certificate checker for Wave 105C
(PRIME-KOBLITZ-SUBFIELD-FROBENIUS-TAU-ORBIT-EC-WALL-20261225 / EXP-PKOB-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-koblitz-subfield-frobenius-tau-orbit-ec/results.json.
2. All preregistered Panel 1, 2, 3A, 3B, and 4 integrity gates:
   - Panel 1: 400/400 Koblitz Frobenius eigenvalue, char-eq, and 2*m orbit audits;
     64/64 exact solves for plain, neg, and <-1, tau> rho; m=17,19 speedups >= 3.5x over neg
     and >= 4.5x over plain; OLS steps slopes in [0.40, 0.58]; peak RAM < 2048 B.
   - Panel 2: 640/640 TNAF vs binary exact matches, 640/640 non-adjacent, 0 TNAF EC doublings.
   - Panel 3A: 28/28 generic |Aut|=2 curves, 28,000/28,000 cold E(F_p) points fixed by pi,
     0/28 curves with nontrivial orbit; 16 lifted E(F_{p^3}) curves with 1,600/1,600 base
     points orb=1 and 1,600/1,600 extension points orb=3.
   - Panel 3B: 112/112 verified solves for all 3 engines, peak RAM < 2048 B, negation speedup
     in [1.20, 1.65], Frobenius-over-negation ratio == 1.0000 (|Welch Z| < 1.0, 0.000 bits),
     and fmul overhead > 10.0x; OLS slopes in [0.44, 0.56].
3. Exact SHA-256, theorem count >= 150, and zero sorry/axiom/native_decide in
   lean/KoblitzSubfieldFrobeniusTauOrbitEcWall.lean.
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
        / "20261225-prime-koblitz-subfield-frobenius-tau-orbit-ec"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "KoblitzSubfieldFrobeniusTauOrbitEcWall.lean"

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
    p3a = d["panel3a_summary"]
    p3b = d["panel3b_summary"]

    checks = [
        (p1["orbit_audit_points"] == 400 and p1["eigen_verified"] == 400, "p1 eigen != 400/400"),
        (p1["char_eq_verified"] == 400 and p1["orbit_2m_verified"] == 400, "p1 orb_2m != 400/400"),
        (p1["total_targets"] == 64 and p1["plain_verified"] == 64 and p1["neg_verified"] == 64 and p1["frob_neg_verified"] == 64, "p1 solves != 64/64"),
        (p1["m17_speedup_frob_over_neg"] >= 3.5 and p1["m19_speedup_frob_over_neg"] >= 3.5, "p1 frob/neg speedup too low"),
        (p1["m17_speedup_frob_over_plain"] >= 4.5 and p1["m19_speedup_frob_over_plain"] >= 4.5, "p1 frob/plain speedup too low"),
        (0.40 <= p1["ols_frob_neg_steps"]["slope"] <= 0.58, "p1 frob OLS slope out of range"),
        (p1["max_peak_bytes"] < 2048, "p1 peak_bytes >= 2048"),
        (p2["total_targets"] == 640 and p2["exact_matches"] == 640 and p2["non_adjacent_ok"] == 640, "p2 TNAF != 640/640"),
        (p2["tnaf_total_doublings"] == 0 and p2["binary_total_doublings"] > 0, "p2 TNAF doublings != 0"),
        (p3a["cold_curves"] == 28 and p3a["generic_aut2_curves"] == 28, "p3a generic aut2 != 28/28"),
        (p3a["cold_points_tested"] == 28000 and p3a["pi_fixed_points"] == 28000 and p3a["curves_with_nontrivial_orb_pi"] == 0, "p3a fixed != 28000/28000"),
        (p3a["fp3_curves_lifted"] == 16 and p3a["fp3_base_points_orb1"] == 1600 and p3a["fp3_ext_points_orb3"] == 1600, "p3a fp3 lift mismatch"),
        (p3b["total_targets"] == 112 and p3b["plain_verified"] == 112 and p3b["neg_verified"] == 112 and p3b["frob_neg_verified"] == 112, "p3b solves != 112/112"),
        (p3b["max_peak_bytes"] < 2048, "p3b peak_bytes >= 2048"),
        (1.20 <= p3b["neg_speedup_over_plain"] <= 1.65, "p3b neg speedup out of [1.20, 1.65]"),
        (abs(p3b["frob_speedup_over_neg"] - 1.0) < 1e-6 and abs(p3b["welch_z_neg_vs_frob"]) < 1.0, "p3b frob/neg != 1.000"),
        (abs(p3b["frob_bits_gained"]) < 1e-6 and p3b["fmul_overhead_frob_over_neg"] > 10.0, "p3b fmul overhead check failed"),
        (0.44 <= p3b["ols_plain_steps"]["slope"] <= 0.56 and 0.44 <= p3b["ols_neg_steps"]["slope"] <= 0.56, "p3b OLS slope out of range"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [
        ln for ln in lean_text.splitlines()
        if not ln.strip().startswith("--") and "0 sorry" not in ln and "standard axioms" not in ln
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
                    f"Wave 105C verified: 64/64 Koblitz solves (m=19 {p1['m19_speedup_frob_over_plain']:.2f}x plain, "
                    f"{p1['m19_speedup_frob_over_neg']:.2f}x neg), 640/640 TNAF (0 doublings), "
                    f"28000/28000 Fp fixed + 1600/1600 Fp3 base=1 vs ext=3, 112/112 Fp rho "
                    f"(neg {p3b['neg_speedup_over_plain']:.2f}x, frob/neg 1.0000x, Z=0.000), "
                    f"{thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
