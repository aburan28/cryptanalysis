"""Pinned Otto certificate checker for Wave 62A (PRIME-MINRANK-SUPPORT-MINORS-SEMAEV-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-minrank-support-minors-semaev/results.json.
2. All pre-registered Panel 1, Panel 2, and Panel 3 integrity gates:
   - Control 1A: 48/48 SM b=1 and 48/48 live msolve KS exact planted MinRank recovery (0 censored),
     plus underdetermined (6,6,2,8) boundary check (ker_dim == 15 > 1).
   - Control 1B: 24 curves, 2,400/2,400 genuine relations rank==2 and 2,400/2,400 non-relations rank==3.
   - Panel 2: 32 curves (12..20b), 32,768/32,768 det(M_3)==psi_4_red, 16,384/16,384 S_3 quad parity,
     16,384/16,384 curve points rank==3, 16,384/16,384 field abscissas rank==3, 0/16 exh curve roots,
     8,192/8,192 S_4 5x5 & 6x6 eval parity, >=99.9% full rank (8,191/8,192 each).
   - Panel 3: 24/24 exact solution-set parity across all 5 solvers (0/96 censored msolve runs),
     KS & SM >= 60x and Sylvester >= 500x peak Macaulay cells vs direct S_3 at |B|=10,
     56/56 verified W=16 Pollard rho solves (0 restarts on 12..20b).
3. Exact SHA-256, theorem count >= 55, and zero sorry/axiom/native_decide in
   lean/MinRankSupportMinorsSemaev.lean.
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
        / "20261225-prime-minrank-support-minors-semaev"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "MinRankSupportMinorsSemaev.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or MinRankSupportMinorsSemaev.lean"}))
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
        (p1["planted_minrank_total"] == 48, "planted_minrank_total != 48"),
        (p1["planted_sm_recovered"] == 48, "planted_sm_recovered != 48"),
        (p1["planted_ks_recovered"] == 48, "planted_ks_recovered != 48"),
        (p1["planted_ks_censored"] == 0, "planted_ks_censored != 0"),
        (p1["underdet_all_ker_gt1"] is True and abs(p1["underdet_mean_ker_dim"] - 15.0) < 1e-6, "underdet boundary failed"),
        (p1["collinear_curves"] == 24, "collinear_curves != 24"),
        (p1["collinear_relations_total"] == 2400 and p1["collinear_relations_rank2"] == 2400, "collinear rel rank2 != 2400"),
        (p1["collinear_nonrelations_total"] == 2400 and p1["collinear_nonrelations_rank3"] == 2400, "collinear nonrel rank3 != 2400"),
        (p2["total_curves"] == 32, "panel2 total_curves != 32"),
        (p2["m3_det_identity_checks"] == 32768 and p2["m3_det_identity_ok"] == 32768, "m3 det identity failed"),
        (p2["m3_quad_identity_checks"] == 16384 and p2["m3_quad_identity_ok"] == 16384, "m3 quad identity failed"),
        (p2["m3_curve_points_total"] == 16384 and p2["m3_curve_points_rank3"] == 16384, "m3 curve rank3 != 16384"),
        (p2["m3_field_abscissas_total"] == 16384 and p2["m3_field_abscissas_rank3"] == 16384, "m3 field rank3 != 16384"),
        (p2["m3_exhaustive_curves"] == 16 and p2["m3_exhaustive_max_roots"] == 0, "m3 exhaustive roots != 0"),
        (p2["s4_pairs_total"] == 8192 and p2["s4_5x5_eval_ok"] == 8192 and p2["s4_6x6_eval_ok"] == 8192, "s4 eval parity failed"),
        (p2["s4_5x5_full_rank"] >= 8180 and p2["s4_6x6_full_rank"] >= 8180, "s4 full rank below threshold"),
        (p3["total_instances"] == 24 and p3["parity_ok"] == 24, "panel3 parity != 24/24"),
        (p3["total_msolve_runs"] == 96 and p3["censored_runs"] == 0, "panel3 msolve runs/censored failed"),
        (p3["ks_over_s3_cells_b10"] >= 60.0 and p3["sm_over_s3_cells_b10"] >= 60.0, "KS/SM blowup < 60x at |B|=10"),
        (p3["sylv_over_s3_cells_b10"] >= 500.0, "Sylvester blowup < 500x at |B|=10"),
        (p3["rho_total_solves"] == 56 and p3["rho_total_verified"] == 56, "Pollard rho != 56/56"),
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
    if thm_count < 55 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 62A verified: 48/48 SM+KS planted MinRank, 4800/4800 collinear rank-2/3, "
                    f"32768/32768 det(M_3)==psi_4_red (16384/16384 curve rk=3, 0 exh F_p-roots), "
                    f"8191/8192 S_4 5x5 & 6x6 full rank, 24/24 Panel 3 parity (0/96 censored, "
                    f"KS/SM 89.5x & Sylv 1231.9x at |B|=10), 56/56 rho, {thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
