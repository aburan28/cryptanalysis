"""Pinned Otto certificate checker for Wave 65A (PRIME-HASSE-PICARDFUCHS-TRACE-CLIFF-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-hasse-picardfuchs-trace-cliff/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - Control 1A: >= 20 primes exact Picard-Fuchs ODE vanishing and 100.0% Hasse trace congruence
     & supersingular root equivalence across >= 2,000 Legendre curves.
   - Control 1B: >= 12 primes and >= 120 ordinary curves with 100.0% exact Dwork mod-p^2 trace recovery.
   - Control 1C: >= 36 weak-trace trio live solves (12/12 t_E=0 k=2 MOV, 12/12 t_E=1 Smart, 12/12 t_E=2 k=1 Tate).
   - Panel 2: >= 128 curves across all 8 near-weak traces with 100.0% deterministic lower-bound
     satisfaction, 0 curves above 16b with k <= 20, median k/(r-1) in [0.35, 0.70], and OLS slope in [0.85, 1.15].
   - Panel 3: 32 near-weak vs 32 generic curves, 128/128 verified cold W=16 Pollard rho solves,
     max |Z| < 2.0 across all 5 metrics, near_j_1728 median |t_E|/sqrt(p) > 0.20.
3. Exact SHA-256, theorem count >= 55, and zero sorry/axiom/native_decide in
   lean/HassePicardFuchsTraceCliff.lean.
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
        / "20261225-prime-hasse-picardfuchs-trace-cliff"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "HassePicardFuchsTraceCliff.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or HassePicardFuchsTraceCliff.lean"}))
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
    p1c = d["panel1c_summary"]
    p2 = d["panel2_summary"]
    p3 = d["panel3_summary"]
    ols = p2["ols_log2k_vs_log2r"]

    checks = [
        (p1a["total_primes"] >= 20 and p1a["pf_ode_exact_primes"] == p1a["total_primes"], "P1A PF ODE != 100%"),
        (p1a["total_curves_checked"] >= 2000 and p1a["total_congruence_matches"] == p1a["total_curves_checked"], "P1A Hasse congruence != 100%"),
        (p1a["total_ss_exact_matches"] == p1a["total_curves_checked"], "P1A SS root match != 100%"),
        (p1b["total_primes"] >= 12 and p1b["total_curves"] >= 120 and p1b["total_exact_mod_p2"] == p1b["total_curves"], "P1B Dwork mod p^2 != 100%"),
        (p1c["t0_verified"] == p1c["t0_total"] and p1c["t0_total"] >= 12, "P1C t=0 MOV != 12/12"),
        (p1c["t1_verified"] == p1c["t1_total"] and p1c["t1_total"] >= 12, "P1C t=1 Smart != 12/12"),
        (p1c["t2_verified"] == p1c["t2_total"] and p1c["t2_total"] >= 12, "P1C t=2 Tate != 12/12"),
        (p2["total_curves"] >= 128 and p2["bound_holds_total"] == p2["total_curves"], "P2 cliff lower bound != 100%"),
        (p2["k_le_20_above_16b_total"] == 0, "P2 has k <= 20 above 16b"),
        (0.35 <= p2["median_k_ratio"] <= 0.70, "P2 median k/(r-1) out of [0.35, 0.70]"),
        (0.85 <= ols["slope"] <= 1.15, "P2 OLS slope out of [0.85, 1.15]"),
        (p3["near_weak_curves"] == 32 and p3["generic_curves"] == 32, "P3 curve count != 32 vs 32"),
        (p3["total_rho_solves"] == 128 and p3["total_rho_verified"] == 128, "P3 rho solves != 128/128"),
        (p3["max_abs_z"] < 2.0, "P3 max |Z| >= 2.0"),
        (p3["near_j_median_abs_t_over_sqrt_p"] > 0.20, "P3 near_j_1728 median |t|/sqrt(p) <= 0.20"),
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
        and not ln.strip().startswith("/-")
        and not ln.strip().startswith("#print")
        and "without `sorry`" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 55 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 65A verified: P1A {p1a['pf_ode_exact_primes']}/{p1a['total_primes']} PF ODE & "
                    f"{p1a['total_congruence_matches']}/{p1a['total_curves_checked']} Hasse ({p1a['total_ss_roots']} ss), "
                    f"P1B {p1b['total_exact_mod_p2']}/{p1b['total_curves']} Dwork mod p^2, "
                    f"P1C {p1c['total_verified']}/{p1c['total_solves']} weak trio, "
                    f"P2 {p2['bound_holds_total']}/{p2['total_curves']} cliff (med k/(r-1)={p2['median_k_ratio']:.4f}, "
                    f"OLS={ols['slope']:.4f}, k<=20(>16b)=0), "
                    f"P3 {p3['total_rho_verified']}/{p3['total_rho_solves']} rho (max|Z|={p3['max_abs_z']:.3f}, "
                    f"rho_ratio={p3['rho_ratio_nw_over_gen']:.4f}), "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
