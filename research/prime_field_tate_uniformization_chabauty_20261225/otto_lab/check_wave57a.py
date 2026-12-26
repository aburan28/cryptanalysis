"""Pinned Otto certificate checker for Wave 57A (PRIME-TATE-UNIFORMIZATION-CHABAUTY-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-tate-uniformization-chabauty/results.json.
2. Exact SHA-256 of research/prime_field_tate_uniformization_chabauty_20261225/SEEDS.json.
3. All Panel 1, Panel 2, and Panel 3 integrity gates:
   - Panel 1: 12,000/12,000 nodal hom, 48/48 nodal IC solves, 12,000/12,000 cuspidal hom,
     48/48 cuspidal solves, 48/48 Tate E_q(Z/p^k Z) solves.
   - Panel 2: 36/36 good-reduction curves (v_p(Delta)=0, v_p(j)>=0, gcd(N,p(p-1))=1),
     54,000 defect pairs, null smoothness Z (|mean|<1.5), exact t-series verification,
     quadratic degree explosion deg(k=8) == 32.0.
   - Panel 3: 32/32 Kedlaya Frobenius matrices, 800/800 37a1 quadratic height matches,
     48/48 Smart anomalous solves, 768/768 Teichmuller torsion annihilation (h_p=0, I_2=0),
     non-canonical lift mean R^2 < 0.02, 768/768 E_1-coset invariance.
4. Exact SHA-256, theorem count >= 50, and zero sorry/axiom/native_decide in
   lean/TateUniformizationChabauty.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-tate-uniformization-chabauty" / "results.json"
    seeds_path = study_dir / "SEEDS.json"
    lean_path = study_dir / "lean" / "TateUniformizationChabauty.lean"

    if not res_path.is_file() or not seeds_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json, SEEDS.json, or Lean file"}))
        return

    res_sha = sha256_file(res_path)
    seeds_sha = sha256_file(seeds_path)
    lean_sha = sha256_file(lean_path)
    if art.get("results_sha256") != res_sha:
        print(json.dumps({"status": "reject", "detail": f"results_sha256 mismatch: {res_sha}"}))
        return
    if art.get("seeds_sha256") != seeds_sha:
        print(json.dumps({"status": "reject", "detail": f"seeds_sha256 mismatch: {seeds_sha}"}))
        return
    if art.get("lean_sha256") != lean_sha:
        print(json.dumps({"status": "reject", "detail": f"lean_sha256 mismatch: {lean_sha}"}))
        return

    d = json.loads(res_path.read_text())
    p1 = d["panel1_summary"]
    p2 = d["panel2_summary"]
    p3 = d["panel3_summary"]

    checks = [
        (p1["total_nodal_pairs"] == 12000 and p1["total_nodal_hom_matches"] == 12000, "nodal hom != 12000/12000"),
        (p1["total_nodal_solves"] == 48 and p1["total_nodal_verified"] == 48, "nodal solves != 48/48"),
        (p1["total_cusp_pairs"] == 12000 and p1["total_cusp_hom_matches"] == 12000, "cusp hom != 12000/12000"),
        (p1["total_cusp_solves"] == 48 and p1["total_cusp_verified"] == 48, "cusp solves != 48/48"),
        (p1["total_tate_solves"] == 48 and p1["total_tate_verified"] == 48, "tate solves != 48/48"),
        (p2["total_curves"] == 36, "panel2 curves != 36"),
        (p2["all_good_reduction_vp_delta_0"] is True, "vp(Delta) != 0"),
        (p2["all_vp_j_nonneg"] is True, "vp(j) < 0"),
        (p2["all_gcd_n_p_pm1_eq_1"] is True, "gcd(N,p(p-1)) != 1"),
        (p2["total_defect_pairs"] == 54000, "defect_pairs != 54000"),
        (abs(p2["mean_smooth_z"]) < 1.5, "smooth_z out of null band"),
        (p2["all_tseries_verified"] is True, "t-series verification failed"),
        (abs(p2["mean_t_deg_schedule"][-1] - 32.0) < 1e-6, "deg(k=8) != 32.0"),
        (p3["total_kedlaya"] == 32 and p3["total_kedlaya_ok"] == 32, "kedlaya != 32/32"),
        (p3["total_37a1_evals"] == 800 and p3["total_37a1_quad_ok"] == 800, "37a1 quad != 800/800"),
        (p3["total_anomalous_solves"] == 48 and p3["total_anomalous_verified"] == 48, "anomalous != 48/48"),
        (p3["total_teich_evals"] == 768 and p3["total_teich_hp_zero"] == 768 and p3["total_teich_i2_zero"] == 768, "teichmuller != 768/768"),
        (p3["mean_rand_r2_k"] < 0.02 and p3["mean_det_r2_k"] < 0.02 and p3["mean_det_i2_r2_k2"] < 0.02, "noncanon R^2 >= 0.02"),
        (p3["total_coset_checks"] == 768 and p3["total_coset_ok"] == 768, "coset invariance != 768/768"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [
        ln for ln in lean_text.splitlines()
        if not ln.strip().startswith("--") and "0 sorry" not in ln and "`sorry`" not in ln and "`native_decide`" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 50 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 57A verified: P1 144/144 positive controls (24,000/24,000 hom), "
                    f"P2 36 curves / 54,000 defect pairs (deg k=8: 32.0), "
                    f"P3 800/800 37a1 quad + 48/48 Smart + 768/768 Teichmuller=0 + 768/768 E1 coset, "
                    f"{thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
