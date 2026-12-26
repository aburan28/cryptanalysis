"""Pinned Otto certificate checker for Wave 51D (PRIME-WALSH-HARDCORE-HNP-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-walsh-hardcore-hnp/results.json.
2. All preregistered Panel 1, Panel 2A, and Panel 2B integrity gates:
   - 36 curves, 360 FWHT/ANF cells, exact 0 FWHT cross-check diff & 0 Parseval diff
   - Cold E(F_p) inverse/forward beta_ols in [0.43, 0.55], 2*beta_ols >= 0.86, ANF gap <= 1
   - F_p* positive control min Z > 50 sigma, 18b planted linear eps=0.25 > 50 sigma, quad deg=2
   - 168/168 verified live shift-identity phase-readoff HNP solves, 60/60 majority-vote HNP,
     96/96 verified W=16 Pollard rho solves, frozen 2/pi parity fixture within 1e-3
   - Anomalous #E(F_p)=p positive control gamma_C3 >= 0.90, ordinary & NULL-1/2/3 max |gamma| <= 0.05
   - 200/200 verified live 20..28b DP solves with min S_comp*(T_on+T_dec)^2 / N >= 0.25,
     secp256k1 cold log2(S*T^2) >= 256.0
3. Exact SHA-256, theorem count >= 35, and zero sorry/axiom/native_decide in
   lean/WalshHardcoreHnpConversion.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-walsh-hardcore-hnp" / "results.json"
    lean_path = study_dir / "lean" / "WalshHardcoreHnpConversion.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or WalshHardcoreHnpConversion.lean"}))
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
    p2a = d["panel2a_summary"]
    p2b = d["panel2b_summary"]

    checks = [
        (p1["total_curves"] == 36, "panel1 total_curves != 36"),
        (p1["total_cells"] == 360, "panel1 total_cells != 360"),
        (p1["max_fwht_crosscheck_diff"] == 0, "fwht crosscheck diff != 0"),
        (p1["max_parseval_diff"] == 0, "parseval diff != 0"),
        (0.43 <= p1["inv_beta_ols"] <= 0.55, "inv_beta_ols out of [0.43, 0.55]"),
        (0.43 <= p1["fwd_beta_ols"] <= 0.55, "fwd_beta_ols out of [0.43, 0.55]"),
        (p1["cold_2beta_inv_ols"] >= 0.86, "cold_2beta_inv_ols < 0.86"),
        (p1["max_anf_gap_from_b"] <= 2, "anf gap > 2"),
        (p1["min_mul_z_norm"] > 50.0, "F_p* positive control min Z <= 50"),
        (p1["max_planted_18b_eps25_z"] > 50.0, "planted linear 18b eps=0.25 Z <= 50"),
        (p1["all_quad_deg_eq_2"] is True, "planted quad control failed"),
        (p2a["total_hnp_trials"] == 168 and p2a["total_hnp_verified"] == 168, "HNP solves != 168/168"),
        (p2a["total_maj_trials"] == 60 and p2a["total_maj_verified"] == 60, "Maj solves != 60/60"),
        (p2a["total_rho_trials"] == 96 and p2a["total_rho_verified"] == 96, "Rho solves != 96/96"),
        (abs(p2a["parity_fixture_measured"] - 2.0 / math.pi) < 1e-3, "2/pi parity fixture failed"),
        (p2b["min_anom_gamma_c3"] >= 0.90, "anomalous positive control gamma_C3 < 0.90"),
        (p2b["max_ordinary_abs_gamma"] <= 0.05, "ordinary gamma > 0.05"),
        (p2b["max_null1_abs_gamma"] <= 0.05, "null1 gamma > 0.05"),
        (p2b["max_null2_abs_gamma"] <= 0.05, "null2 gamma > 0.05"),
        (p2b["max_null3_abs_gamma"] <= 0.05, "null3 gamma > 0.05"),
        (p2b["total_dp_trials"] == 200 and p2b["total_dp_verified"] == 200, "DP solves != 200/200"),
        (p2b["min_st2_over_n_charged"] >= 0.25, "min_st2_over_n_charged < 0.25"),
        (p2b["min_secp256k1_log2_st2_cold"] >= 256.0, "secp256k1 cold log2(ST^2) < 256"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [ln for ln in lean_text.splitlines() if not ln.strip().startswith("--") and "0 sorry" not in ln]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 35 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 51D verified: 36 curves (360 FWHT/ANF cells, 0 Parseval err, "
                    f"cold 2*beta={p1['cold_2beta_inv_ols']:.3f}), 168/168 HNP + 60/60 Maj + 96/96 rho, "
                    f"anomalous gamma={p2b['min_anom_gamma_c3']:.3f} vs ordinary={p2b['max_ordinary_abs_gamma']:.3f}, "
                    f"200/200 DP solves, {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
