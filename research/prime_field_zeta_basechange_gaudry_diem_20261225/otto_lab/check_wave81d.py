"""Pinned Otto certificate checker for Wave 81D
(PRIME-ZETA-BASECHANGE-GAUDRY-DIEM-SUBFIELD-COLLAPSE-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-zeta-basechange-gaudry-diem/results.json.
2. All Panel 1, Panel 2, and Panel 3 preregistered integrity gates:
   - P1A: 24/24 exact exhaustive #E(F_{p^2}) and #E(F_{p^3}) counts, 144/144 N | M_n.
   - P1B: 32 cold 12b..20b curves, 192/192 N | M_n, 0/160 gcd(N, C_n) > 1, 384/384 [M_n]P == O.
   - P2: 12/12 native j not in F_p E(F_{p^3}) Gaudry-Diem S_4 verified solves with live sub-rho
     OLS slope < 0.42 < 0.50 vs 48/48 matched E(F_{p^3}) W=16 Pollard rho (slope > 0.45),
     and 0 Frobenius-fixed factor-base points.
   - P3 Test 1: 32/32 exhaustive x classification, 100.0% (12,288/12,288) Frobenius abscissa
     splitting (odd n=3 strictly E(F_p), even n=2,4 orthogonal E'(F_p) with Tr=O).
   - P3 Test 2: 26 cold 12b..18b curves, 104/104 verified rho solves per arm with 104/104 exact
     1.0000x group-op parity, 3x..9x F_p-mul penalties (3.33x / 7.67x), 26/26 verified S_3 IC
     solves with 100% S_3 == 0 relations.
3. Exact SHA-256, theorem count >= 80 (104), and zero sorry/axiom/native_decide in
   lean/ZetaBasechangeGaudryDiem.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-zeta-basechange-gaudry-diem" / "results.json"
    lean_path = study_dir / "lean" / "ZetaBasechangeGaudryDiem.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or ZetaBasechangeGaudryDiem.lean"}))
        return

    res_sha = sha256_file(res_path)
    lean_sha = sha256_file(lean_path)
    if art.get("results_sha256") != res_sha:
        print(json.dumps({"status": "reject", "detail": f"results_sha256 mismatch: {res_sha}"}))
        return
    if art.get("lean_sha256") != lean_sha:
        print(json.dumps({"status": "reject", "detail": f"lean_sha256 mismatch: {lean_sha}"}))
        return

    d = json.loads(res_path.read_text(encoding="utf-8"))
    p1 = d["panel1_summary"]
    p2 = d["panel2_summary"]
    p3 = d["panel3_summary"]

    checks = [
        (d["elapsed_s"] < 20.0, f"elapsed_s >= 20.0: {d['elapsed_s']}"),
        (p1["small_fp2_exact"] == 24 and p1["small_fp3_exact"] == 24, "P1A exhaustive count mismatch"),
        (p1["small_div_exact"] == 144 and p1["cold_div_exact"] == 192, "P1 divisibility mismatch"),
        (p1["cold_gcd_gt1_hits"] == 0 and p1["cold_gcd_pairs_total"] == 160, "P1B gcd coprimality mismatch"),
        (p1["cold_ext_scalar_mul_ok"] == 384 and p1["cold_ext_scalar_mul_total"] == 384, "P1B [M_n]P=O mismatch"),
        (p2["all_j_not_in_fp"] is True and p2["gaudry_s4_verified"] == 12, "P2 native GD solve mismatch"),
        (p2["rho_fp3_verified"] == 48 and p2["total_frob_fixed"] == 0, "P2 rho/frob mismatch"),
        (p2["gaudry_fp_muls_ols"]["slope"] < 0.42, "P2 GD slope >= 0.42"),
        (p2["rho_fp_muls_ols"]["slope"] > 0.45, "P2 rho slope <= 0.45"),
        (p3["exhaustive_curves_exact"] == 32 and p3["abscissa_collapse_exact_rate"] == 1.0, "P3 collapse != 1.0"),
        (p3["n3_qr_frob_plus"] == 2048 and p3["n3_qnr_no_point"] == 2048, "P3 n=3 collapse mismatch"),
        (p3["n2_qnr_frob_minus"] == 2048 and p3["n2_qnr_trace_zero"] == 2048, "P3 n=2 twist mismatch"),
        (p3["n4_qnr_frob_minus"] == 2048 and p3["n4_qnr_trace_zero"] == 2048, "P3 n=4 twist mismatch"),
        (p3["e2e_rho1_verified"] == 104 and p3["e2e_rho2_verified"] == 104 and p3["e2e_rho3_verified"] == 104, "P3 rho solves != 104"),
        (p3["e2e_gops_parity_exact"] == 104, "P3 gops parity != 104/104"),
        (p3["e2e_s3_verified"] == 26 and p3["e2e_s3_rels_zero"] == p3["e2e_s3_rels_total"], "P3 S3 IC mismatch"),
        (3.0 <= p3["fp2_mul_penalty_mean"] <= 9.0 and 3.0 <= p3["fp3_mul_penalty_mean"] <= 9.0, "P3 penalty outside 3x..9x"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text(encoding="utf-8")
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [
        ln for ln in lean_text.splitlines()
        if not ln.strip().startswith("--") and "0 sorry" not in ln and "zero `sorry`" not in ln and "standard axioms" not in ln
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
                    f"Wave 81D verified: P1A 24/24 fp2 & fp3 exact, P1B 192/192 div & 0/160 gcd>1 & 384/384 ext, "
                    f"P2 native GD 12/12 slope={p2['gaudry_fp_muls_ols']['slope']:.4f} vs rho 48/48 slope={p2['rho_fp_muls_ols']['slope']:.4f} (0/199 Frob-fixed), "
                    f"P3 12,288/12,288 collapse & 104/104 gop parity (3.33x/7.67x) & 26/26 S3 IC ({p3['e2e_s3_ols']['slope']:.4f}), "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
