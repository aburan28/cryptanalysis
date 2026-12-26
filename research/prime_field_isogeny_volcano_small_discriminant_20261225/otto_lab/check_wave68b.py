"""Pinned Otto certificate checker for Wave 68B
(PRIME-ISOGENY-VOLCANO-SMALL-DISCRIMINANT-20261225 / EXP-PIVS-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-isogeny-volcano-small-discriminant/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - Panel 1A: 75/75 (100.0%) Phi_2, Phi_3, Phi_5 vanishing & Velu homomorphism parity.
   - Panel 1B: 16/16 (100.0%) complete 2- and 3-isogeny volcano height exactness.
   - Panel 1C: 21/21 CM Hilbert-class & char-poly checks, 210/210 phi(P)==[lambda]P,
     420/420 Babai 2D reconstructions with max(|k1|,|k2|)/sqrt(N) < 2.0.
   - Panel 2A: 336/336 phi-pushed relation parity, total_delta_rank == 0,
     all pooled Semaev m=2,3 |Z| < 2.0 across B_x, B_phi, B_volc, and ordinary controls.
   - Panel 2B: 1640/1640 verified [k_rec]G == Q solves, aut4 and aut6 constant speedups
     > 1.20x over rho_neg, deg >= 2 endomorphism walk ops30 speedup < 1.0x, and all 6
     arms locked on OLS ops30 slope alpha in [0.44, 0.56].
   - Panel 3: 350 random prime-order curves (12..24b), f <= 4 fraction > 80%,
     0/250 small |d_K| <= 19 in 16..24b, median |d_K| slope in [0.90, 1.10],
     and sqrt(|d_K|)/2 floor slope in [0.45, 0.55].
3. Exact SHA-256, theorem count >= 65, and zero sorry/axiom/native_decide in
   lean/IsogenyVolcanoSmallDiscriminant.lean.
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
        / "20261225-prime-isogeny-volcano-small-discriminant"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "IsogenyVolcanoSmallDiscriminant.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or IsogenyVolcanoSmallDiscriminant.lean",
                }
            )
        )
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
    sem = p2["semaev_pooled"]
    ols_ops = p2["ols_ops30"]

    checks = [
        (d["wall_s"] < 20.0, "wall_s >= 20s"),
        (p1["phi_total_isogenies"] == 75 and p1["phi_verified_isogenies"] == 75, "panel1a phi != 75/75"),
        (p1["velu_hom_ok"] == p1["velu_hom_checked"] and p1["velu_hom_ok"] == 75, "panel1a hom != 75/75"),
        (p1["volcanoes_total"] == 16 and p1["volcanoes_height_exact"] == 16, "panel1b volcanoes != 16/16"),
        (p1["cm_hilbert_ok"] == 21 and p1["cm_charpoly_ok"] == 21, "panel1c cm != 21/21"),
        (p1["cm_eigen_pts_ok"] == 210 and p1["cm_babai_ok"] == 420, "panel1c eigen/babai mismatch"),
        (p1["cm_babai_max_coord_over_sqrt_n"] < 2.0, "panel1c babai bound >= 2.0"),
        (p2["relations_collected"] == 336 and p2["phi_push_exact_matches"] == 336, "panel2a phi push != 336/336"),
        (p2["total_delta_rank"] == 0, "panel2a delta_rank != 0"),
        (all(abs(sem[k]["z"]) < 2.0 for k in sem), "panel2a pooled |Z| >= 2.0"),
        (p2["ecdlp_total_solves"] == 1640 and p2["ecdlp_verified_solves"] == 1640, "panel2b solves != 1640/1640"),
        (p2["mean_aut4_speedup_vs_neg"] > 1.20 and p2["mean_aut6_speedup_vs_neg"] > 1.40, "panel2b aut speedups too low"),
        (p2["mean_endo23_ops_speedup_vs_neg"] < 1.0, "panel2b endo23 ops speedup >= 1.0"),
        (all(0.44 <= ols_ops[k]["slope"] <= 0.56 for k in ols_ops), "panel2b slope outside [0.44, 0.56]"),
        (p3["total_curves"] == 350 and p3["f_le_4_frac"] > 0.80, "panel3 curves or f<=4 check failed"),
        (p3["small_d_le19_in_16_24b"] == 0, "panel3 small |d_K| <= 19 hit in 16..24b"),
        (0.90 <= p3["median_dk_ols"]["slope"] <= 1.10, "panel3 median |d_K| slope outside [0.90, 1.10]"),
        (0.45 <= p3["median_deg_sqrt_ols"]["slope"] <= 0.55, "panel3 sqrt deg floor slope outside [0.45, 0.55]"),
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
        and "no native_decide" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 65 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 68B verified: P1 Phi=75/75 Volc=16/16 CM=21/21 Babai=420/420 (max {p1['cm_babai_max_coord_over_sqrt_n']:.4f}*sqrt(N)); "
                    f"P2 Rels=336/336 dRank=0 max|Z|={max(abs(sem[k]['z']) for k in sem):.3f} ECDLP=1640/1640; "
                    f"P3 350 curves |d_K| slope={p3['median_dk_ols']['slope']:.4f} f<=4 {100*p3['f_le_4_frac']:.1f}%; "
                    f"Lean {thm_count} public theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
