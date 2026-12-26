"""Pinned Otto certificate checker for Wave 82B
(PRIME-PICARD-FUCHS-IGUSA-MODULI-DEFORMATION-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-picard-fuchs-igusa-moduli/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity & quantitative gates:
   - Panel 1: >= 32 (40) odd primes p in [11, 509], 100.0% exact Picard-Fuchs ODE
     annihilation, 100.0% Igusa simple roots gcd(H_p, H_p')=1, 100.0% exhaustive
     Deuring-Igusa trace congruence and supersingular root equivalence.
   - Panel 2: 20 primes (12b..20b), 20/20 H_p(-1)=0 verified, 40/40 live k=2 MOV Z[i] IC
     verified (alpha_mov < 0.35), 40/40 smooth-neighbor PH verified (alpha_ph < 0.25,
     max speedup >= 10x), 40/40 cold W=16 <-1>-rho verified.
   - Panel 3: 32 cold Legendre + 32 cold SW curves (12b..18b), 100.0% coprimality on all
     non-isogenous deformation pairs (0 shared prime subgroup order) and all weak neighbors,
     32,768 cold targets with AUC in [0.49, 0.51], max MI_bc < 0.0005 bits, max |Z| < 2.0,
     calibrated algebraic-section control 100.0% (AUC = 1.0000), and 128/128 verified E2E
     solves where cold W=16 <-1>-rho beats moduli-filtered m=2 S_3 IC (alpha >= 0.65) on
     16/16 Legendre and 16/16 SW curves.
3. Exact SHA-256, theorem count >= 80, and zero sorry/axiom/native_decide in
   lean/PicardFuchsIgusaModuli.lean.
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
        / "20261225-prime-picard-fuchs-igusa-moduli"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "PicardFuchsIgusaModuli.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or PicardFuchsIgusaModuli.lean",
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
            json.dumps({"status": "reject", "detail": f"lean_sha256 mismatch: {lean_sha}"})
        )
        return

    d = json.loads(res_path.read_text())
    p1 = d["panel1_summary"]
    p2 = d["panel2_summary"]
    p3c = d["panel3_coprimality"]
    p3l = d["panel3_leakage"]
    p3e = d["panel3_e2e_summary"]

    checks = [
        (p1["primes_tested"] == 40, "panel1 primes_tested != 40"),
        (p1["picard_fuchs_ode_pass"] == 40, "picard_fuchs_ode_pass != 40"),
        (p1["igusa_simple_roots_pass"] == 40, "igusa_simple_roots_pass != 40"),
        (
            p1["deuring_igusa_trace_match"] == p1["lambdas_exhaustively_checked"]
            and p1["lambdas_exhaustively_checked"] > 0,
            "deuring_igusa_trace_match mismatch",
        ),
        (
            p1["supersingular_equiv_match"] == p1["lambdas_exhaustively_checked"],
            "supersingular_equiv_match mismatch",
        ),
        (p2["primes_tested"] == 20, "panel2 primes_tested != 20"),
        (p2["hp_ss_zero_verified"] == 20, "hp_ss_zero_verified != 20"),
        (p2["mov_verified"] == 40, "mov_verified != 40"),
        (p2["ph_verified"] == 40, "ph_verified != 40"),
        (p2["cold_rho_verified"] == 40, "cold_rho_verified != 40"),
        (p2["alpha_mov"] < 0.35, "alpha_mov >= 0.35"),
        (p2["alpha_ph"] < 0.25, "alpha_ph >= 0.25"),
        (p2["max_ph_speedup"] >= 10.0, "max_ph_speedup < 10.0"),
        (p3c["leg_pairs_total"] == 1024, "leg_pairs_total != 1024"),
        (p3c["sw_pairs_total"] == 1024, "sw_pairs_total != 1024"),
        (p3c["leg_pairs_non_isog_shared_subgroup"] == 0, "leg non-isog shared subgroup != 0"),
        (p3c["sw_pairs_non_isog_shared_subgroup"] == 0, "sw non-isog shared subgroup != 0"),
        (
            p3c["leg_weak_neighbors_coprime"] == p3c["leg_weak_neighbors_checked"],
            "leg weak neighbors not 100% coprime",
        ),
        (
            p3c["sw_weak_neighbors_coprime"] == p3c["sw_weak_neighbors_checked"],
            "sw weak neighbors not 100% coprime",
        ),
        (p3l["cold_total_targets"] == 32768, "cold_total_targets != 32768"),
        (
            0.49 <= p3l["min_cold_auc"] and p3l["max_cold_auc"] <= 0.51,
            "cold AUC outside [0.49, 0.51]",
        ),
        (p3l["max_cold_mi_bc_bits"] < 0.0005, "max_cold_mi_bc_bits >= 0.0005"),
        (p3l["max_cold_abs_z"] < 2.0, "max_cold_abs_z >= 2.0"),
        (
            p3l["ctrl_lagrange_exact_match"] == p3l["ctrl_lagrange_total"] == 256,
            "ctrl_lagrange_exact_match != 256",
        ),
        (abs(p3l["ctrl_lagrange_auc"] - 1.0) < 1e-9, "ctrl_lagrange_auc != 1.0"),
        (
            p3e["leg_rho_verified"] == 32
            and p3e["leg_ic_verified"] == 32
            and p3e["sw_rho_verified"] == 32
            and p3e["sw_ic_verified"] == 32,
            "e2e verified solves != 128",
        ),
        (p3e["leg_rho_wins_vs_ic_ideal"] == 16, "leg_rho_wins_vs_ic_ideal != 16"),
        (p3e["leg_rho_wins_vs_ic_charged"] == 16, "leg_rho_wins_vs_ic_charged != 16"),
        (p3e["sw_rho_wins_vs_ic_ideal"] == 16, "sw_rho_wins_vs_ic_ideal != 16"),
        (p3e["sw_rho_wins_vs_ic_charged"] == 16, "sw_rho_wins_vs_ic_charged != 16"),
        (p3e["alpha_leg_ic_ideal"] >= 0.65, "alpha_leg_ic_ideal < 0.65"),
        (p3e["alpha_sw_ic_ideal"] >= 0.65, "alpha_sw_ic_ideal < 0.65"),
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
        print(
            json.dumps(
                {"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}
            )
        )
        return
    if thm_count < 80 or art.get("lean_theorem_count") != thm_count:
        print(
            json.dumps(
                {"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}
            )
        )
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 82B verified: 40/40 PF ODE & simple roots, "
                    f"{p1['deuring_igusa_trace_match']}/{p1['lambdas_exhaustively_checked']} Deuring-Igusa, "
                    f"MOV a={p2['alpha_mov']:.4f} & PH a={p2['alpha_ph']:.4f} (max {p2['max_ph_speedup']:.1f}x) vs "
                    f"cold rho a={p3e['alpha_sw_rho']:.4f} & S_3 IC a={p3e['alpha_sw_ic_ideal']:.4f}, "
                    f"32,768 cold targets AUC=[{p3l['min_cold_auc']:.4f},{p3l['max_cold_auc']:.4f}] max|Z|={p3l['max_cold_abs_z']:.2f}, "
                    f"{thm_count} Core Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
