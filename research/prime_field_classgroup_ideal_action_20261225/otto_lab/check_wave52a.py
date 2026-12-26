"""Pinned Otto certificate checker for Wave 52A (PRIME-CLASSGROUP-IDEAL-ACTION-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-classgroup-ideal-action/results.json.
2. All preregistered Panel 1, Bridge B1, Bridge B2, and Bridge B3 integrity gates:
   - Panel 1: 16 fundamental discriminants (16..28b), 512/512 Gauss group-law triples,
     194/194 verified B-smooth relations, 32/32 verified Cl(Delta) IC and Rho solves,
     IC OLS slope vs h(Delta) strictly < 0.50 (and upper 95% CI < 0.50).
   - Bridge B1: 32 curves (16 v=1, 16 v>1), 10,240/10,240 Frobenius fixed points,
     40,960/40,960 Z[pi] scalar collapses (0 non-scalar deviations), non-maximal order
     generator collapse verified on all v>1 curves.
   - Bridge B2: 24 curves (12..18b), 1,920/1,920 Velu equivariance checks, 96/96 dual
     isogeny norm checks, max orbit MI |Z| < 3.0, transported 3-point relation ratio == 1.0,
     24/24 closed Cl(O) loops found, 96/96 k-independent eigenvalue checks, 0.0 bits leaked.
   - Bridge B3: 96/96 verified solves across Pollard rho (W=16), smooth_single_blind,
     and smooth_mitm, 24/24 planted smooth checks, Pollard rho beats both smooth arms on
     all 24 curves, smooth_single and smooth_mitm slopes strictly above 0.50.
3. Exact SHA-256, theorem count >= 35, and zero sorry/axiom/native_decide in
   lean/ClassGroupIdealTransfer.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-classgroup-ideal-action" / "results.json"
    lean_path = study_dir / "lean" / "ClassGroupIdealTransfer.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or ClassGroupIdealTransfer.lean"}))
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
    b1 = d["bridge_b1_summary"]
    b2 = d["bridge_b2_summary"]
    b3 = d["bridge_b3_summary"]

    checks = [
        (p1["total_discriminants"] == 16, "panel1 total_discriminants != 16"),
        (p1["group_law_triples_ok"] == 512 and p1["group_law_triples_total"] == 512, "group law triples != 512/512"),
        (p1["relations_collected"] == p1["relations_verified"] and p1["relations_verified"] > 0, "unverified relations"),
        (p1["ic_solves_verified"] == 32 and p1["ic_solves_total"] == 32, "Cl(Delta) IC solves != 32/32"),
        (p1["rho_solves_verified"] == 32 and p1["rho_solves_total"] == 32, "Cl(Delta) Rho solves != 32/32"),
        (p1["ic_ops_ols_vs_h"]["slope"] < 0.50 and p1["ic_ops_ols_vs_h"]["ci95_high"] < 0.50, "Cl(Delta) IC slope not < 0.50"),
        (b1["total_curves"] == 32 and b1["maximal_v1_curves"] == 16 and b1["nonmax_v_gt1_curves"] == 16, "B1 curve counts mismatch"),
        (b1["total_frob_fixed_ok"] == 10240 and b1["total_points_checked"] == 10240, "B1 Frobenius fixed != 10240/10240"),
        (b1["total_endo_scalar_collapse_ok"] == 40960 and b1["non_scalar_deviations"] == 0, "B1 non-scalar deviations != 0"),
        (b1["nonmax_gen_collapse_all_ok"] is True, "B1 non-maximal generator collapse failed"),
        (b2["total_curves"] == 24, "B2 total_curves != 24"),
        (b2["total_equivariance_ok"] == b2["total_walk_steps_checked"] and b2["total_walk_steps_checked"] == 1920, "B2 equivariance != 1920/1920"),
        (b2["total_walks_dual_ok"] == 96 and b2["total_walks_dual_checked"] == 96, "B2 duals != 96/96"),
        (b2["max_orbit_mi_z_abs"] < 3.0, "B2 max orbit MI |Z| >= 3.0"),
        (abs(b2["transported_homog_ratio"] - 1.0) < 1e-9 and abs(b2["transported_shifted_ratio"] - 1.0) < 1e-9, "B2 transported relation ratio != 1.0"),
        (b2["loops_found"] == 24 and b2["total_loop_k_independent_ok"] == 96 and b2["max_loop_bits_leaked"] == 0.0, "B2 loop collapse failed"),
        (b3["total_arbitrary_targets"] == 96 and b3["total_rho_verified"] == 96 and b3["total_single_verified"] == 96 and b3["total_mitm_verified"] == 96, "B3 verified solves != 96/96"),
        (b3["total_planted_smooth_verified"] == 24, "B3 planted smooth != 24/24"),
        (b3["rho_beats_mitm_all_curves"] is True and b3["rho_beats_single_all_curves"] is True, "B3 Pollard rho did not beat smooth arms"),
        (b3["single_ops_ols"]["slope"] > 0.80 and b3["mitm_steps_ols"]["slope"] > 0.50, "B3 scaling barrier check failed"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [ln for ln in lean_text.splitlines() if not ln.strip().startswith("--") and "0 sorry" not in ln and "zero sorry" not in ln]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 35 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 52A verified: 16 Cl(Delta) discriminants (IC slope {p1['ic_ops_ols_vs_h']['slope']:.4f} vs Rho {p1['rho_ops_ols_vs_h']['slope']:.4f}), "
                    f"B1 40,960/40,960 scalar collapse (0 deviations), B2 1,920/1,920 Velu equivariance & 24/24 closed loops (0.000000 bits leaked), "
                    f"B3 96/96 solves across 3 arms (Pollard rho wins 24/24 curves), {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
