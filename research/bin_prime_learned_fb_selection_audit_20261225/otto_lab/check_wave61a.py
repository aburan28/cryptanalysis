"""Pinned Otto certificate checker for Wave 61A (BIN-PRIME-LEARNED-FB-SELECTION-AUDIT-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-bin-prime-learned-fb-selection-audit/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - Panel 1: 30/30 composite subfield top-1 accuracy, 30/30 gate open, min speedup > 10x,
     and gated A/A permutation null top-1 rate < 0.15.
   - Panel 2: 3,072 prime-degree subspaces with 0 rigidity violations (dim(V cap V^2) <= k-1
     and dim(V*V) >= k+1), normalized m=2 top-1/mean in [0.97, 1.03], raw full/hand in [0.97, 1.03],
     max A/A split-half dev <= 0.03, 64/64 verified binary E2E solves, pt beats algebraic S_3
     on 16/16 targets, and <-1, tau> Koblitz Pollard rho beats both on 16/16 targets.
   - Panel 3: 24 prime-order E(F_p) curves (12 holdout, 1,536 matched-size bases), both gates
     closed, held-out OOS R^2 <= 0.05, top-1/mean in [0.97, 1.03], A/A split-half within 0.03,
     96/96 verified E2E solves, W=16 Pollard rho beats IC on 24/24 curves with < 2048 B RAM,
     and transfers_to_prime_field_fp == false.
3. Exact SHA-256, theorem count >= 55, and zero sorry/axiom/native_decide in
   lean/LearnedFbSelectionAudit.lean.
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
        / "20261225-bin-prime-learned-fb-selection-audit"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "LearnedFbSelectionAudit.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or LearnedFbSelectionAudit.lean",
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
            json.dumps(
                {"status": "reject", "detail": f"lean_sha256 mismatch: {lean_sha}"}
            )
        )
        return

    d = json.loads(res_path.read_text())
    p1 = d["panel1_summary"]
    p2 = d["panel2_summary"]
    p3 = d["panel3_summary"]

    checks = [
        (d.get("transfers_to_prime_field_fp") is False, "transfers_to_prime_field_fp != false"),
        (p1["total_seeds"] == 30 and p1["total_top1_hits"] == 30, "panel1 top1 != 30/30"),
        (p1["total_gate_open"] == 30, "panel1 gate_open != 30/30"),
        (p1["min_subfield_speedup"] > 10.0, "panel1 min_subfield_speedup <= 10x"),
        (p1["mean_aa_perm_top1_rate"] < 0.15, "panel1 gated A/A perm rate >= 0.15"),
        (p2["total_subspaces"] == 3072, "panel2 total_subspaces != 3072"),
        (
            p2["total_rigidity_cap_violations"] == 0
            and p2["total_rigidity_vv_violations"] == 0,
            "panel2 rigidity violations != 0",
        ),
        (
            0.97 <= p2["mean_norm_m2_top1_over_mean"] <= 1.03,
            "panel2 norm_m2 top1/mean outside [0.97, 1.03]",
        ),
        (
            0.97 <= p2["mean_raw_full_over_hand_max_fb"] <= 1.03,
            "panel2 raw_full/hand outside [0.97, 1.03]",
        ),
        (p2["max_aa_split_dev"] <= 0.03, "panel2 split-half dev > 0.03"),
        (
            p2["total_e2e_solves"] == 64 and p2["total_e2e_verified"] == 64,
            "panel2 e2e solves != 64/64",
        ),
        (p2["pt_beats_alg_count"] == 16, "panel2 pt did not beat alg on 16/16"),
        (
            p2["rho_beats_pt_and_ridge_count"] == 16,
            "panel2 tau-rho did not beat pt+ridge on 16/16",
        ),
        (
            p3["total_curves"] == 24
            and p3["holdout_curves"] == 12
            and p3["total_bases_evaluated"] == 1536,
            "panel3 curve/base counts mismatch",
        ),
        (
            (not p3["gate_open_struct"]) and (not p3["gate_open_full"]),
            "panel3 validation gate unexpectedly opened",
        ),
        (
            p3["holdout_oos_r2_struct"] <= 0.05 and p3["holdout_oos_r2_full"] <= 0.05,
            "panel3 holdout OOS R^2 > 0.05",
        ),
        (
            0.97 <= p3["holdout_top1_over_mean"] <= 1.03,
            "panel3 holdout top1/mean outside [0.97, 1.03]",
        ),
        (abs(p3["aa_split_half_ratio"] - 1.0) <= 0.03, "panel3 split-half dev > 0.03"),
        (
            p3["total_e2e_solves"] == 96 and p3["total_e2e_verified"] == 96,
            "panel3 e2e solves != 96/96",
        ),
        (p3["rho_beats_ic_all_curves"] == 24, "panel3 rho did not beat IC on 24/24"),
        (p3["max_rho_peak_bytes"] < 2048, "panel3 rho peak bytes >= 2048"),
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
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "forbidden sorry/axiom/native_decide in Lean",
                }
            )
        )
        return
    if thm_count < 55 or art.get("lean_theorem_count") != thm_count:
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
                    f"Wave 61A verified: P1 30/30 subfield top-1 (min {p1['min_subfield_speedup']:.1f}x), "
                    f"P2 3072 subspaces (0 rig viol, norm top1/mean={p2['mean_norm_m2_top1_over_mean']:.4f}, 64/64 E2E, rho 16/16), "
                    f"P3 24 F_p curves (OOS R2={p3['holdout_oos_r2_full']:.4f}, 96/96 E2E, rho 24/24), "
                    f"P4 {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
