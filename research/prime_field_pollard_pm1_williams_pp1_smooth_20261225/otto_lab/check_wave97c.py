"""Pinned Otto certificate checker for Wave 97C
(PRIME-POLLARD-PM1-WILLIAMS-PP1-DUAL-SMOOTHNESS-EC-WALL-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-pollard-pm1-williams-pp1-smooth/results.json.
2. All preregistered Panel 1-4 integrity gates:
   - Panel 1A: 16/16 Pollard p-1 RSA factorings, 1,600/1,600 F_p^* PH solves, OLS < 0.20.
   - Panel 1B: 16/16 Williams p+1 RSA factorings, 1,600/1,600 T_2 PH + trace parity, OLS < 0.20.
   - Panel 2: 16/16 smooth-#E E(F_p) curves, 800/800 EC PH solves, OLS < 0.20.
   - Panel 3A: 48/48 prime-order curves satisfy Hasse dual coprimality, 0/48 k in {1, 2}.
   - Panel 3B: 16,000/16,000 F_p^* + 16,000/16,000 T_2 exact coordinate dlogs verified,
     0/32 leaking curves, 0/32 cold-probe hits, max|AUC-0.5| < 0.07, mean residue MI < 0.005 bits.
   - Panel 3C: 192/192 W=16 negation Pollard rho verified solves, peak RAM < 2048 B,
     pooled OLS in [0.44, 0.62], and max|Welch Z| < 2.0 across all 3 pairwise cohort comparisons.
3. Exact SHA-256, public theorem count >= 120, and zero sorry/axiom/native_decide in
   lean/PollardPm1WilliamsPp1SmoothnessWall.lean.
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
        / "20261225-prime-pollard-pm1-williams-pp1-smooth"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "PollardPm1WilliamsPp1SmoothnessWall.lean"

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
        (p1["pm1_primes"] == 16 and p1["pm1_rsa_factored"] == 16, "panel1a rsa != 16/16"),
        (p1["fpstar_ph_targets"] == 1600 and p1["fpstar_ph_verified"] == 1600, "panel1a ph != 1600/1600"),
        (p1["fpstar_ph_ops_ols"]["slope"] < 0.20, "panel1a fpstar ph slope >= 0.20"),
        (p1["pp1_primes"] == 16 and p1["pp1_rsa_factored"] == 16, "panel1b rsa != 16/16"),
        (p1["t2_ph_targets"] == 1600 and p1["t2_ph_verified"] == 1600, "panel1b ph != 1600/1600"),
        (p1["t2_trace_parity_verified"] == 1600, "panel1b trace parity != 1600/1600"),
        (p1["t2_ph_ops_ols"]["slope"] < 0.20, "panel1b t2 ph slope >= 0.20"),
        (p2["smooth_ec_curves"] == 16 and p2["smooth_ec_curves_verified"] == 16, "panel2 curves != 16/16"),
        (p2["smooth_ec_targets"] == 800 and p2["smooth_ec_verified"] == 800, "panel2 targets != 800/800"),
        (p2["smooth_ec_ph_ops_ols"]["slope"] < 0.20, "panel2 smooth ec slope >= 0.20"),
        (p3["total_prime_curves"] == 48 and p3["hasse_dual_coprime_verified"] == 48, "panel3a hasse != 48/48"),
        (p3["embedding_deg_1_or_2_count"] == 0, "panel3a emb deg 1 or 2 != 0"),
        (p3["total_targets"] == 48000, "panel3 total targets != 48000"),
        (p3["smooth_pm1_oracle_dlogs_verified"] == 16000, "panel3b pm1 dlogs != 16000"),
        (p3["smooth_pp1_oracle_dlogs_verified"] == 16000, "panel3b pp1 dlogs != 16000"),
        (p3["smooth_curves_leaking"] == 0, "panel3b leaking curves != 0"),
        (p3["smooth_cold_probe_hits"] == 0, "panel3b cold probe hits != 0"),
        (p3["smooth_max_abs_auc_dev"] < 0.07, "panel3b max|AUC-0.5| >= 0.07"),
        (p3["smooth_mean_residue_mi_bc_bits"] < 0.005, "panel3b mean residue MI >= 0.005"),
        (p3["rho_total_solves"] == 192 and p3["rho_total_verified"] == 192, "panel3c rho != 192/192"),
        (p3["rho_max_peak_bytes"] < 2048, "panel3c rho peak bytes >= 2048"),
        (0.44 <= p3["rho_ols_pooled"]["slope"] <= 0.62, "panel3c pooled rho slope out of [0.44, 0.62]"),
        (p3["max_abs_welch_z"] < 2.0 and p3["welch_z_invariance_pass"] is True, "panel3c welch Z >= 2.0"),
        (d["wall_s"] < 20.0, "wall_s >= 20.0"),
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
        and "0 sorry" not in ln
        and "standard axioms" not in ln
        and "axioms [" not in ln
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
                    f"Wave 97C verified: 32/32 RSA factors (p-1 + p+1), 3200/3200 F_p*/T_2 PH, "
                    f"16/16 smooth-EC PH (800/800), 48/48 prime curves Hasse dual-coprime, "
                    f"32000/32000 exact coord dlogs (0/32 leaks, 0/32 cold hits), "
                    f"192/192 rho (pooled OLS {p3['rho_ols_pooled']['slope']:.4f}, max|Z|={p3['max_abs_welch_z']:.4f}), "
                    f"{thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
