"""Pinned Otto certificate checker for Wave 72D (PRIME-ALGEBRAIC-TORUS-T2-T6-XTR-RATIONALITY-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-algebraic-torus-t2-t6-xtr-rationality/results.json.
2. All preregistered Panel 1A, Panel 1B, Panel 2, and Panel 3 integrity gates:
   - Panel 1A: 14,000/14,000 (100.0%) T_2 Cayley bijection & group law and
     14,000/14,000 (100.0%) T_6 XTR trace recurrence verifications.
   - Panel 1B: 64/64 (100.0%) verified T_2(F_p) solves across 16..30b;
     Z[i] IC ops30 slope <= 0.38 and gops slope <= 0.30 vs rho slope in [0.43, 0.57];
     speedup >= 3.0x at 28b and >= 6.0x at 30b in group_ops (> 1.5x in ops30).
   - Panel 2: 140,000/140,000 (100.0%) T_2 Cayley law vs <= 0.01% E(F_p) coordinate
     coincidences; 100.0% valid T_2 Z[i] relation lifting vs 0 valid E(F_p) relations;
     64/64 (100.0%) cold prime-order E(F_p) coprime to Phi_1,2,3,4,6,12 (0/384 hits,
     min k_emb > 12) and 7/7 supersingular y^2 = x^3 + x controls detected.
   - Panel 3: 84/84 (100.0%) verified 3-way solves separating T_2 Z[i] IC (<= 0.38)
     from T_2 W=16 rho and cold E(F_p) W=16 rho ([0.43, 0.58]).
3. Exact SHA-256, theorem count >= 65, and zero sorry/axiom/native_decide in
   lean/AlgebraicTorusT2T6XtrRationality.lean.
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
        / "20261225-prime-algebraic-torus-t2-t6-xtr-rationality"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "AlgebraicTorusT2T6XtrRationality.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or AlgebraicTorusT2T6XtrRationality.lean",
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
    p1a = d["panel1a_summary"]
    p1b = d["panel1b_summary"]
    p2 = d["panel2_summary"]
    p3 = d["panel3_summary"]

    checks = [
        (d["wall_s"] < 20.0, f"wall_s >= 20s: {d['wall_s']}"),
        (
            p1a["cayley_total"] == 14000
            and p1a["cayley_verified"] == 14000
            and p1a["cayley_mul_law_verified"] == 14000
            and p1a["xtr_total"] == 14000
            and p1a["xtr_verified"] == 14000,
            "panel1a Cayley/XTR verification < 100%",
        ),
        (
            p1b["total_targets"] == 32
            and p1b["ic_verified"] == 32
            and p1b["rho_verified"] == 32,
            "panel1b verification < 64/64",
        ),
        (p1b["ic_slope_ops30"] <= 0.38, "p1b ic_slope_ops30 > 0.38"),
        (p1b["ic_slope_gops"] <= 0.30, "p1b ic_slope_gops > 0.30"),
        (0.43 <= p1b["rho_slope_ops30"] <= 0.57, "p1b rho slope out of [0.43, 0.57]"),
        (p1b["speedup_28b_gops"] >= 3.0, "28b gops speedup < 3.0x"),
        (p1b["speedup_30b_gops"] >= 6.0, "30b gops speedup < 6.0x"),
        (p1b["speedup_28b_ops30"] >= 1.5, "28b ops30 speedup < 1.5x"),
        (
            p2["total_hom_triples"] == 140000
            and p2["t2_cayley_law_hits"] == 140000,
            "T_2 Cayley law != 140k/140k",
        ),
        (p2["ec_cayley_law_rate"] <= 0.0001, "EC Cayley rate > 0.01%"),
        (p2["ec_mul_hom_rate"] <= 0.0001, "EC mul rate > 0.01%"),
        (
            p2["t2_proj_valid_relations"] == p2["t2_proj_smooth_total"]
            and p2["t2_aff_valid_relations"] == p2["t2_aff_smooth_total"]
            and p2["ec_valid_relations"] == 0,
            "relation lifting separation violated",
        ),
        (
            p2["cyclotomic_curves_total"] == 64
            and p2["cyclotomic_all_coprime"] == 64
            and p2["cyclotomic_cold_hits"] == 0
            and p2["cyclotomic_min_k_emb"] > 12,
            "cyclotomic 64/64 coprimality failed",
        ),
        (
            p2["ss_controls_total"] == 7 and p2["ss_controls_detected"] == 7,
            "supersingular controls < 7/7",
        ),
        (
            p3["total_solves"] == 84 and p3["total_verified"] == 84,
            "panel3 verified != 84/84",
        ),
        (
            p3["slope_t2_ic_ops30_q"] <= 0.38
            and 0.43 <= p3["slope_t2_rho_ops30_q"] <= 0.58
            and 0.43 <= p3["slope_ec_rho_ops30_n"] <= 0.58,
            "panel3 slope separation violated",
        ),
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
        and "Zero `sorry`" not in ln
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
                    f"Wave 72D verified: P1A 14k/14k Cayley (2x) & 14k/14k XTR (3x); "
                    f"P1B 64/64 T_2 solves (IC ops30={p1b['ic_slope_ops30']:.3f} gops={p1b['ic_slope_gops']:.3f} "
                    f"vs rho={p1b['rho_slope_ops30']:.3f}, 28b {p1b['speedup_28b_gops']:.2f}x / 30b {p1b['speedup_30b_gops']:.2f}x gops); "
                    f"P2 140k triples (100% vs 0.000% Cayley), 64/64 cold E(F_p) coprime to Phi_1..12 (min k={p2['cyclotomic_min_k_emb']}) "
                    f"& 7/7 SS k=2 controls; P3 84/84 solves ({p3['slope_t2_ic_ops30_q']:.3f} < {p3['slope_t2_rho_ops30_q']:.3f}, "
                    f"{p3['slope_ec_rho_ops30_n']:.3f}); {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
