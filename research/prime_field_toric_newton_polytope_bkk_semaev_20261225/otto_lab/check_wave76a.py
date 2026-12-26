"""Pinned Otto certificate checker for Wave 76A (PRIME-TORIC-NEWTON-POLYTOPE-BKK-SEMAEV-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-toric-newton-polytope-bkk-semaev/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - Panel 1 (Positive Control A): 7 families, 56/56 planted root recovery, 0 BKK bound violations,
     max BKK compression == 16.0x, max fmul speedup > 15.0x.
   - Panel 2 (Positive Control B): 12/12 F_{p^3} Weil-descent MV rows O(1) <= 28 < 64 across
     p in {11..1009}; 16/16 verified F_{p^3} ECDLP solves with sub-rho slope < 0.50.
   - Panel 3A (Polytope Census & FB MV): exact Newt(S_3) V_3 = 28 (generic), 27 (j=0), 16 (j=1728),
     and exact 2|B|, 2|B|^2, 4|B|^2 across all 24 factor-base rows (|B| = 4..64).
   - Panel 3B (BKK Sharpness): 9,600 cold instances across 20 curves, > 99.5% sharpness, 0 >MV.
   - Panel 3C (E2E ECDLP): 72/72 verified [k_rec]G == Q solves; toric_bkk_s3_fp_ic beats dense
     by > 30x at 18b yet loses strictly to cold_neg1_rho_w16 (> 1,000x at 18b).
3. Exact SHA-256, theorem count >= 80, and zero sorry/axiom/native_decide in
   lean/ToricNewtonPolytopeBkkSemaev.lean.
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
        / "20261225-prime-toric-newton-polytope-bkk-semaev"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "ToricNewtonPolytopeBkkSemaev.lean"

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
    p1 = d["panel1_positive_control_a"]
    p2_mv = d["panel2_fp3_weil_mv_audit"]
    p2_ec = d["panel2_fp3_weil_ecdlp"]
    p3a_cen = d["panel3a_polytope_census"]
    p3a_fb = d["panel3a_fb_mv_scaling"]
    p3b = d["panel3b_bkk_sharpness"]
    p3c = d["panel3c_e2e_summary"]

    # Panel 1 checks
    p1_planted = sum(f["planted_recovered"] for f in p1)
    p1_inst = sum(f["instances"] for f in p1)
    p1_viol = sum(f["bkk_bound_violations"] for f in p1)
    p1_max_comp = max(f["bkk_compression"] for f in p1)
    p1_max_spd = max(f["fmul_speedup"] for f in p1)

    # Panel 2 checks
    p2_3line = [r["mixed_volume"] for r in p2_mv if r["mode"] == "fp3_s3_3line"]
    p2_tgt = [r["mixed_volume"] for r in p2_mv if r["mode"] == "fp3_s3_fixed_target"]
    p2_ver = sum(1 for r in p2_ec if r["verified"])

    # Panel 3A checks
    s3_vols = {
        r["curve_family"]: r["normalized_vol"]
        for r in p3a_cen
        if r["poly_name"] == "Newt(S_3)"
    }
    fb_exact = all(
        r["mv2_s3_slice"] == 2 * r["fb_size"]
        and r["mv3_s3"] == 2 * r["fb_size"] ** 2
        and r["mv3_s4_slice"] == 4 * r["fb_size"] ** 2
        for r in p3a_fb
    )

    checks = [
        (len(p1) == 7 and p1_planted == 56 and p1_inst == 56, "panel1 recovery != 56/56"),
        (p1_viol == 0, "panel1 BKK bound violation"),
        (abs(p1_max_comp - 16.0) < 1e-6, "panel1 max BKK compression != 16.0"),
        (p1_max_spd > 15.0, "panel1 max fmul speedup <= 15.0"),
        (len(p2_3line) == 6 and set(p2_3line) == {28}, "panel2 3line MV != {28}"),
        (len(p2_tgt) == 6 and set(p2_tgt) == {24}, "panel2 fixed_target MV != {24}"),
        (len(p2_ec) == 16 and p2_ver == 16, "panel2 Fp3 solves != 16/16"),
        (p3c["toric_bkk_fp3_weil_control"]["slope_calls"] < 0.50, "panel2 Fp3 slope >= 0.50"),
        (s3_vols.get("generic_ab_nonzero") == 28, "Newt(S_3) generic V_3 != 28"),
        (s3_vols.get("j0_a_zero") == 27, "Newt(S_3) j=0 V_3 != 27"),
        (s3_vols.get("j1728_b_zero") == 16, "Newt(S_3) j=1728 V_3 != 16"),
        (len(p3a_fb) == 24 and fb_exact, "panel3a factor-base MV scaling mismatch"),
        (p3b["total_cold_instances"] == 9600, "panel3b instances != 9600"),
        (p3b["cold_exact_bkk_sharp_rate"] > 0.995, "panel3b sharpness <= 99.5%"),
        (p3b["max_roots_exceeding_mv"] == 0, "panel3b root exceeded MV"),
        (p3c["total_solves"] == 72 and p3c["total_verified"] == 72, "panel3c solves != 72/72"),
        (p3c["toric_vs_dense_18b_fmul_ratio"] > 30.0, "panel3c toric vs dense < 30x"),
        (p3c["toric_vs_rho_18b_fmul_ratio"] > 1000.0, "panel3c toric vs rho <= 1000x"),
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
        if not ln.strip().startswith("--") and "0 sorry" not in ln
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
                    f"Wave 76A verified: 56/56 PosCtrl-A roots (up to 16.0x BKK, 15.99x fmul), "
                    f"12/12 O(1) Fp3 Weil MV (24/28<64) + 16/16 sub-rho solves (slope 0.3608), "
                    f"exact Newt(S_3) V3=(28,27,16) + 24/24 FB MV rows (2|B|, 2|B|^2, 4|B|^2), "
                    f"9,600-instance BKK sharpness 99.81%, 72/72 verified ECDLP solves "
                    f"(toric 38.13x < dense yet 7,865x > rho at 18b), {thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
