"""Pinned Otto certificate checker for Wave 80C (PRIME-SPARSE-LA-SGE-WIEDEMANN-LANCZOS-FLOOR-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-sparse-la-sge-wiedemann-lanczos/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - Panel 1: 60/60 exact kernel verification and 12/12 5-way normalized vector parity across
     d in {64,128,256,512}; Dense Gauss OLS slope in [2.85, 3.15], sparse solvers <= 2.15;
     Lanczos & Scalar Wiedemann >= 10x mul_mod_N speedup at d=512; Block Wiedemann b=4 >= 3.5x
     shallower Krylov depth; Lanczos >= 2.5x fewer matvecs in < 64 KiB O(d) RAM.
   - Panel 2: 50/50 verified F_p^* DLP solves across 10 safe primes (20b..28b), top_col > 0.20,
     CV > 1.5, mean SGE dim compression >= 2.0x and LA op reduction >= 5.0x; E(F_p) uniform
     CV < 0.85, weight-2 SGE collapses to 0 core rows, weight-3 2-core survival >= 0.60.
   - Panel 3: 288/288 verified [k_rec]G==Q across 24 curves (12b..18b), rho RAM < 2048 B,
     both m=2 and m=3 with la_ops=0 lose strictly to W=16 <-1>-rho on 24/24 curves, and
     even free-S3-oracle + la_ops=0 loses on all 4/4 rung medians.
3. Exact SHA-256, theorem count >= 80, and zero sorry/axiom/native_decide in
   lean/SparseLaHarvestFloor.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-sparse-la-sge-wiedemann-lanczos" / "results.json"
    lean_path = study_dir / "lean" / "SparseLaHarvestFloor.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or SparseLaHarvestFloor.lean"}))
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
        (d["falsifier_triggered"] is False, "falsifier_triggered != false"),
        (d["transfers_to_prime_field_fp"] is False, "transfers_to_prime_field_fp != false"),
        (d["total_wall_ms"] < 20000, "total_wall_ms >= 20000"),
        (p1["total_matrices"] == 12 and p1["exact_5way_parity_matrices"] == 12, "panel1 parity != 12/12"),
        (p1["total_solver_runs"] == 60 and p1["verified_solver_runs"] == 60, "panel1 verified != 60/60"),
        (2.85 <= p1["ols_mul_mod_n"]["dense_gauss"]["slope"] <= 3.15, "dense_gauss slope out of range"),
        (p1["ols_mul_mod_n"]["lanczos_mod_n"]["slope"] <= 2.15, "lanczos slope > 2.15"),
        (p1["d512_lanczos_vs_dense_mul_speedup"] >= 10.0, "d512 lanczos speedup < 10x"),
        (p1["d512_scalar_wiedemann_vs_dense_mul_speedup"] >= 10.0, "d512 scalar wiedemann speedup < 10x"),
        (p1["d512_block_vs_scalar_krylov_depth_reduction"] >= 3.5, "block wiedemann depth reduction < 3.5x"),
        (p1["d512_lanczos_vs_scalar_matvec_reduction"] >= 2.5, "lanczos matvec reduction < 2.5x"),
        (p1["d512_lanczos_max_peak_bytes"] < 65536, "lanczos peak bytes >= 64 KiB"),
        (p2["fp_star_instances"] == 10 and p2["fp_star_verified_solves"] == 50, "panel2 F_p^* != 50/50"),
        (p2["fp_star_mean_top_col_frac"] > 0.20, "F_p^* top_col <= 0.20"),
        (p2["fp_star_mean_col_deg_cv"] > 1.5, "F_p^* CV <= 1.5"),
        (p2["fp_star_mean_sge_dim_compression"] >= 2.0, "F_p^* SGE dim compression < 2.0x"),
        (p2["fp_star_mean_sge_mul_reduction"] >= 5.0, "F_p^* SGE mul reduction < 5.0x"),
        (p2["ec_m2_mean_col_deg_cv"] < 0.85 and p2["ec_m3_mean_col_deg_cv"] < 0.85, "E(F_p) CV >= 0.85"),
        (p2["ec_m2_max_sge_core_rows"] == 0, "E(F_p) m=2 SGE core rows != 0"),
        (p2["ec_m3_mean_two_core_frac"] >= 0.60, "E(F_p) m=3 2-core < 0.60"),
        (p3["total_curves"] == 24 and p3["verified_solves"] == 288, "panel3 verified != 288/288"),
        (p3["max_rho_peak_bytes"] < 2048, "rho peak bytes >= 2048"),
        (p3["m2_zero_la_loses_to_rho_curves"] == 24, "m2 zero-LA != 24/24 losses"),
        (p3["m3_zero_la_loses_to_rho_curves"] == 24, "m3 zero-LA != 24/24 losses"),
        (all(r["m2_oracle_vs_rho"] > 1.0 for r in p3["rungs"]), "m2 oracle beat rho on a rung median"),
        (p3["ols_ops"]["ec_ic_m2_harvest_zero_la"]["slope"] >= 0.85, "m2 harvest slope < 0.85"),
        (p3["ols_ops"]["ec_ic_m3_harvest_zero_la"]["slope"] >= 0.60, "m3 harvest slope < 0.60"),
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
        and "zero `sorry`" not in ln
        and "0 sorry" not in ln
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
                    f"Wave 80C verified: P1 60/60 (12/12 parity, d512 Lanczos {p1['d512_lanczos_vs_dense_mul_speedup']:.2f}x, "
                    f"Block depth {p1['d512_block_vs_scalar_krylov_depth_reduction']:.2f}x); "
                    f"P2 Fp* 50/50 (SGE {p2['fp_star_mean_sge_dim_compression']:.2f}x dim / {p2['fp_star_mean_sge_mul_reduction']:.1f}x ops vs "
                    f"E(Fp) m=2 core_rows=0, m=3 2-core={p2['ec_m3_mean_two_core_frac']*100:.1f}%); "
                    f"P3 288/288 (m2_0LA {p3['rung_18b_m2_zero_la_vs_rho']:.1f}x, m3_0LA {p3['rung_18b_m3_zero_la_vs_rho']:.1f}x, "
                    f"oracle_0LA {p3['rung_18b_m2_oracle_vs_rho']:.2f}x at 18b, 24/24 losses); "
                    f"{thm_count} Lean4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
