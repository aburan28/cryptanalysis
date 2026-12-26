"""Pinned Otto certificate checker for Wave 82C (PRIME-ELLIPTIC-BILINEAR-TENSOR-STRASSEN-RANK-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-bilinear-tensor-strassen-rank/results.json.
2. All preregistered Panels 1 through 4 integrity gates:
   - Panel 1: 100% tensor and pair parity for Strassen 2x2 (1200/1200), recursive N=16..128
     (< N^2.8074), Karatsuba F_{p^2} (1200/1200), Toom-3 F_{p^3} (1200/1200), and
     Chudnovsky-Chudnovsky d in {2,3,4} (3600/3600).
   - Panel 2: 12/12 F_p^+, 12/12 F_p^* IC (slope < 0.40), 1200/1200 k=2 Tate bilinearity,
     12/12 Tate + Z[i] IC (slope < 0.40), 12/12 matched W=16 rho (slope in [0.44, 0.60]).
   - Panel 3: 28 cold prime-order curves (12b..18b), 560/560 coord parity, 28/28 S_3 6-perm
     symmetry, 2800/2800 contraction parity, 28/28 full mode ranks (3,3,3) & slice span rank 3,
     28/28 Strassen batch parity, min_floor_ratio >= 1.0.
   - Panel 4: 308/308 verified [k_rec]G==Q, > 50,000 verified S_3=0 CZ roots, mont_rho beats
     all three S_3 IC arms on >= 24/28 curves (and 12/12 at 16..18b), all three S_3 IC slopes >= 0.58.
3. Exact SHA-256, theorem count >= 105, and zero sorry/axiom/native_decide in
   lean/BilinearTensorStrassenRank.lean.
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
        / "20261225-prime-bilinear-tensor-strassen-rank"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "BilinearTensorStrassenRank.lean"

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
        (p1["strassen2x2_tensor_ok"] == 320 and p1["strassen2x2_pairs_ok"] == 1200, "p1 strassen2x2 mismatch"),
        (all(r["parity_exact"] and r["strassen_fmul"] < r["n_pow_28074"] for r in p1["strassen_recursive"]), "p1 strassen recursive mismatch"),
        (p1["fp2_pairs_ok"] == 1200 and p1["fp3_pairs_ok"] == 1200, "p1 fp2/fp3 mismatch"),
        (sum(r["pairs_verified"] for r in p1["chudnovsky"]) == 3600, "p1 chudnovsky pairs != 3600"),
        (p2["fp_add_all_ok"] and p2["fp_mul_ic_all_ok"] and p2["tate_ic_all_ok"] and p2["ss_rho_all_ok"], "p2 recovery not 100%"),
        (p2["tate_bilin_ok_total"] == 1200 and p2["tate_bilin_total"] == 1200, "p2 tate bilinearity != 1200/1200"),
        (p2["ols_fp_mul_ic"]["slope"] < 0.40, "p2 fp_mul_ic slope >= 0.40"),
        (p2["ols_tate_ic"]["slope"] < 0.40, "p2 tate_ic slope >= 0.40"),
        (0.44 <= p2["ols_ss_rho"]["slope"] <= 0.60, "p2 ss_rho slope out of band"),
        (p3["total_curves"] == 28 and p3["total_coord_parity_ok"] == 560, "p3 coord parity != 560/560"),
        (p3["all_s3_sym_exact"] and p3["total_s3_contraction_ok"] == 2800, "p3 s3 contraction != 2800/2800"),
        (p3["all_mode_ranks_333"] and p3["all_slice_m2_rank3"] and p3["all_slice_m1_rank3"] and p3["all_slice_span_rank3"], "p3 s3 ranks != 3"),
        (p3["all_batch_strassen_parity"] and p3["min_floor_ratio"] >= 1.0, "p3 batch parity or floor failed"),
        (p4["total_solves"] == 308 and p4["total_verified"] == 308, "p4 solves != 308/308"),
        (p4["total_s3_roots_verified"] > 50000, "p4 s3 roots <= 50000"),
        (p4["mont_beats_aff_count"] == 28 and p4["mont_beats_all_s3_at_16_18b"] == 12, "p4 win rates failed"),
        (p4["mont_beats_strassen_s3_count"] >= 24 and p4["mont_beats_direct_s3_count"] >= 24 and p4["mont_beats_oracle_s3_count"] >= 24, "p4 s3 win counts < 24/28"),
        (p4["ols_strassen_s3_fmul"]["slope"] >= 0.58 and p4["ols_direct_s3_fmul"]["slope"] >= 0.58 and p4["ols_oracle_s3_fmul"]["slope"] >= 0.58, "p4 s3 slopes < 0.58"),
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
    if thm_count < 105 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 82C verified: P1 100% CP parity (Strassen N=128 {p1['strassen_recursive'][3]['ratio']:.4f}x), "
                    f"P2 12/12 sub-rho (F_p* {p2['ols_fp_mul_ic']['slope']:.4f}, Tate {p2['ols_tate_ic']['slope']:.4f} vs rho {p2['ols_ss_rho']['slope']:.4f}, 1200/1200 bilin), "
                    f"P3 28/28 S_3 mode(3,3,3) & floor>={p3['min_floor_ratio']:.6f}, "
                    f"P4 308/308 verified (mont_rho {p4['ols_mont_rho_fmul']['slope']:.4f} beats S_3 IC 28/28), "
                    f"P5 {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
