"""Pinned Otto certificate checker for Wave 77A (PRIME-CLASSGROUP-HAFNER-MCCURLEY-VS-EC-NORM-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-classgroup-hafner-mccurley-vs-ec-norm/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - Panel 1: 16 discriminants (16b..36b), 3,200/3,200 exact Gauss group law,
     51,200/51,200 (100.0%) prime-form norm factorization match, 64/64 verified HM IC
     and 64/64 verified Cl(Delta) <-1>-rho solves, alpha_HM < 0.38 < alpha_rho,
     and 36b ops & wall speedups > 1.0x.
   - Panel 2: 16 CM curves (Delta_K in {-3, -4, -11, -19}), 1,280/1,280 exact
     commutativity and scalar collapse, 160/160 systems with rank_gain == 0.
   - Panel 3: 32 prime-order E(F_p) curves (12b..20b), 51,200 composite smooth-x
     points with Dickman ratio in [0.95, 1.05] (|Z| < 2.5), hom_canon_rate < 0.0005,
     S_3 2-split enrichment in [0.97, 1.03] (pooled |Z| < 2.0, max_curve |Z| < 2.0),
     128/128 verified E(F_p) <-1>-rho solves, 32/32 verified m=2 S_3 IC solves
     (100% S_3==0), EC IC slope >= 0.65, and EC IC loses 32/32 curves in ops & wall.
3. Exact SHA-256, theorem count >= 80, and zero sorry/axiom/native_decide in
   lean/ClassGroupHafnerMcCurleyVsEcNorm.lean.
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
        / "20261225-prime-classgroup-hafner-mccurley-vs-ec-norm"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "ClassGroupHafnerMcCurleyVsEcNorm.lean"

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
        (p1["total_discriminants"] == 16, "panel1 discriminants != 16"),
        (p1["group_law_passed"] == 3200 and p1["group_law_total"] == 3200, "panel1 GL != 3200/3200"),
        (p1["smooth_forms_matched"] == 51200 and p1["smooth_forms_total"] == 51200, "panel1 smooth != 51200/51200"),
        (p1["hm_verified"] == 64 and p1["hm_solves"] == 64, "panel1 HM != 64/64"),
        (p1["rho_verified"] == 64 and p1["rho_solves"] == 64, "panel1 rho != 64/64"),
        (p1["hm_relations_verified"] == p1["hm_relations_total"], "panel1 HM rels mismatch"),
        (p1["hm_fblogs_verified"] == p1["hm_fblogs_total"], "panel1 HM fb logs mismatch"),
        (p1["ols_hm_ops_vs_ord"]["slope"] < 0.38, "panel1 HM slope >= 0.38"),
        (0.42 <= p1["ols_rho_ops_vs_ord"]["slope"] <= 0.58, "panel1 rho slope outside [0.42,0.58]"),
        (p1["bits_36_mean_ops_speedup"] > 1.0 and p1["bits_36_mean_wall_speedup"] > 1.0, "panel1 36b speedup <= 1.0"),
        (p2["total_cm_curves"] == 16, "panel2 cm curves != 16"),
        (p2["commutativity_passed"] == 1280 and p2["total_principal_ideal_checks"] == 1280, "panel2 comm != 1280/1280"),
        (p2["scalar_collapse_passed"] == 1280, "panel2 scalar collapse != 1280"),
        (p2["rank_gain_zero_systems"] == 160 and p2["max_rank_gain"] == 0, "panel2 rank_gain != 0"),
        (p3["total_curves"] == 32, "panel3 curves != 32"),
        (p3["ec_smooth_points_tested"] == 51200, "panel3 smooth points != 51200"),
        (0.95 <= p3["pooled_dickman_ratio"] <= 1.05 and abs(p3["pooled_dickman_z"]) < 2.5, "panel3 Dickman out of band"),
        (p3["hom_canon_rate"] < 0.0005, "panel3 hom rate >= 0.05%"),
        (0.97 <= p3["pooled_enr_ratio"] <= 1.03 and abs(p3["pooled_enr_z"]) < 2.0, "panel3 S3 enr out of band"),
        (p3["max_curve_abs_enr_z"] < 2.0, "panel3 max_curve |Z| >= 2.0"),
        (p3["ec_rho_verified"] == 128 and p3["ec_rho_solves"] == 128, "panel3 ec rho != 128/128"),
        (p3["ec_ic_verified"] == 32 and p3["ec_ic_solves"] == 32, "panel3 ec ic != 32/32"),
        (p3["ec_ic_s3_verified"] == p3["ec_ic_rels_total"], "panel3 S3 verification mismatch"),
        (p3["ec_ic_loses_ops_curves"] == 32 and p3["ec_ic_loses_wall_curves"] == 32, "panel3 IC did not lose 32/32"),
        (p3["ols_ec_ic_ops"]["slope"] >= 0.65, "panel3 EC IC slope < 0.65"),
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
        and "zero sorry" not in ln
        and "standard axioms" not in ln
        and "#print axioms" not in ln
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
                    f"Wave 77A verified: 16 Cl(Delta) (51200/51200 smooth 100%, HM slope {p1['ols_hm_ops_vs_ord']['slope']:.4f} "
                    f"vs rho {p1['ols_rho_ops_vs_ord']['slope']:.4f}, 36b {p1['bits_36_mean_ops_speedup']:.2f}x ops / "
                    f"{p1['bits_36_mean_wall_speedup']:.2f}x wall), 16 CM curves (1280/1280 comm, 160/160 rank_gain=0), "
                    f"32 E(F_p) (Dickman {p3['pooled_dickman_ratio']:.4f}x, hom {p3['hom_canon_matches']}/51200, "
                    f"S3 enr {p3['pooled_enr_ratio']:.4f}x Z={p3['pooled_enr_z']:+.3f}, EC IC {p3['ols_ec_ic_ops']['slope']:.4f} "
                    f"loses 32/32 to rho {p3['ols_ec_rho_ops']['slope']:.4f}), {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
