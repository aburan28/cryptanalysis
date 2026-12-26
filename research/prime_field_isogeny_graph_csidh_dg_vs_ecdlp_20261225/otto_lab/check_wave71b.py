"""Pinned Otto certificate checker for Wave 71B
(PRIME-ISOGENY-GRAPH-CSIDH-DELFS-GALBRAITH-VS-ECDLP-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-isogeny-graph-csidh-dg-vs-ecdlp/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 empirical integrity gates:
   - Panel 1 (18 primes 10..15b): 18/18 exact Eichler-Deuring counts, 18/18 Lanczos
     Ramanujan |lambda_2| <= 2 sqrt(2), 288/288 verified Delfs-Galbraith F_p-spine MITM
     paths (slope in [0.18, 0.34]) vs 288/288 full G_2(F_{p^2}) Phi_2-MITM paths
     (slope in [0.42, 0.58]).
   - Panel 2 (14 exact CSIDH primes 12..18b): 448/448 Abelian commutativity pairs,
     224/224 verified CSIDH MITM vectorizations (slope in [0.19, 0.32], flat
     steps/sqrt(h)), matched ordinary |E(F_p)| slope in [0.97, 1.03], and 224/224
     point + 14/14 target scalar collapse with 0 total rank gain mod N.
   - Panel 3 (16 matched primes 10..20b): 128/128 CSIDH/DG MITM (slope in [0.19, 0.32]),
     128/128 full G_2 MITM (slope in [0.43, 0.57]), 128/128 ordinary W=16 Pollard rho
     (slope in [0.43, 0.57], RAM < 2048 B), pairwise separation ratios in [0.17, 0.33],
     and |slope| < 0.08 on all three sqrt(|StateSpace|)-normalized curves.
3. Exact SHA-256, theorem count >= 65, and zero sorry/axiom/native_decide in
   lean/IsogenyGraphCsidhDgVsEcdlp.lean.
"""
import hashlib
import json
import math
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
        / "20261225-prime-isogeny-graph-csidh-dg-vs-ecdlp"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "IsogenyGraphCsidhDgVsEcdlp.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or IsogenyGraphCsidhDgVsEcdlp.lean",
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
    p3 = d["panel3_summary"]
    ram_bound = 2.0 * math.sqrt(2.0)

    checks = [
        (p1["total_primes"] == 18 and p1["eichler_deuring_exact"] == 18, "P1 Eichler-Deuring != 18/18"),
        (p1["p_mod12_eq7"] > 0 and p1["p_mod12_eq11"] > 0, "P1 missing mod 12 == 7 or 11 coverage"),
        (p1["ramanujan_ok"] == 18 and p1["max_lambda2_abs"] <= ram_bound + 1e-6, "P1 Ramanujan bound failed"),
        (p1["max_symmetry_err"] < 1e-12, "P1 Brandt symmetry err >= 1e-12"),
        (p1["dg_total_pairs"] == 288 and p1["dg_verified_pairs"] == 288, "P1 DG pairs != 288/288"),
        (p1["g2_total_pairs"] == 288 and p1["g2_verified_pairs"] == 288, "P1 G2 pairs != 288/288"),
        (0.18 <= p1["ols_dg_nodes"]["slope"] <= 0.34, "P1 DG slope outside [0.18, 0.34]"),
        (0.42 <= p1["ols_g2_nodes"]["slope"] <= 0.58, "P1 G2 slope outside [0.42, 0.58]"),
        (p2["total_primes"] == 14 and p2["comm_exact_pairs"] == 448, "P2 commutativity != 448/448"),
        (p2["csidh_total_targets"] == 224 and p2["csidh_verified_targets"] == 224, "P2 CSIDH solves != 224/224"),
        (0.19 <= p2["ols_csidh_steps"]["slope"] <= 0.32, "P2 CSIDH slope outside [0.19, 0.32]"),
        (abs(p2["ols_csidh_norm_sqrth"]["slope"]) < 0.08, "P2 norm CSIDH slope not flat"),
        (0.97 <= p2["ols_ordinary_n"]["slope"] <= 1.03, "P2 ordinary |E| slope outside [0.97, 1.03]"),
        (p2["ordinary_points_collapsed"] == 224 and p2["ordinary_targets_collapsed"] == 14, "P2 cycle collapse < 100%"),
        (p2["ordinary_total_rank_gain"] == 0, "P2 rank gain != 0"),
        (p3["total_primes"] == 16 and p3["solves_per_solver"] == 128, "P3 count != 16 primes / 128 solves"),
        (p3["csidh_verified"] == 128 and p3["g2_verified"] == 128 and p3["rho_verified"] == 128, "P3 verification < 384/384"),
        (p3["max_rho_peak_bytes"] < 2048, "P3 Pollard rho RAM >= 2048 B"),
        (0.19 <= p3["ols_csidh_steps"]["slope"] <= 0.32, "P3 CSIDH slope outside [0.19, 0.32]"),
        (0.43 <= p3["ols_g2_nodes"]["slope"] <= 0.57, "P3 G2 slope outside [0.43, 0.57]"),
        (0.43 <= p3["ols_rho_steps"]["slope"] <= 0.57, "P3 Rho slope outside [0.43, 0.57]"),
        (0.17 <= p3["ols_g2_over_csidh"]["slope"] <= 0.33, "P3 G2/CSIDH ratio slope outside [0.17, 0.33]"),
        (0.17 <= p3["ols_rho_over_csidh"]["slope"] <= 0.33, "P3 Rho/CSIDH ratio slope outside [0.17, 0.33]"),
        (abs(p3["ols_norm_csidh"]["slope"]) < 0.08 and abs(p3["ols_norm_g2"]["slope"]) < 0.08 and abs(p3["ols_norm_rho"]["slope"]) < 0.08, "P3 normalized slopes not flat"),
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
        and "0 custom axioms" not in ln
        and "0 native_decide" not in ln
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
    if thm_count < 65 or art.get("lean_theorem_count") != thm_count:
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
                    f"Wave 71B verified: P1 18/18 Eichler-Deuring & Ramanujan (max |lam2|={p1['max_lambda2_abs']:.4f}, "
                    f"DG slope {p1['ols_dg_nodes']['slope']:.4f} vs G2 {p1['ols_g2_nodes']['slope']:.4f}), "
                    f"P2 448/448 comm & 224/224 CSIDH (slope {p2['ols_csidh_steps']['slope']:.4f}) vs 224/224 cycle collapse (0 rank gain), "
                    f"P3 384/384 solves (CSIDH {p3['ols_csidh_steps']['slope']:.4f}, G2 {p3['ols_g2_nodes']['slope']:.4f}, "
                    f"Rho {p3['ols_rho_steps']['slope']:.4f}, 20b gap {p3['bits_20_rho_over_csidh']:.1f}x), "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
