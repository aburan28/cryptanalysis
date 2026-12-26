"""Pinned Otto certificate checker for Wave 85A
(PRIME-POLLARD-KANGAROO-GAUDRY-SCHOST-INTERVAL-WALL-20261225, EXP-PPKG-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-pollard-kangaroo-interval-wall/results.json.
2. Exact SHA-256, theorem count >= 105, and zero sorry/axiom/native_decide in
   lean/PollardKangarooIntervalWall.lean.
3. All preregistered Panel 1, Panel 2, Panel 3A, Panel 3B, and Panel 4 invariants:
   - Panel 1: 24 curves, 672/672 verified, W=N^(1/2) slopes in [0.20, 0.30],
     W=N^(3/4) slopes in [0.33, 0.42], cold rho slope in [0.45, 0.55],
     20b & 22b GPR W=N^(1/2) speedup >= 10x vs cold rho.
   - Panel 2: 24 curves, 768/768 verified (192/alg), strict hierarchy
     C(rho) < C(gpr) < C(gs4) < C(2k) within preregistered bands.
   - Panel 3A: 20 curves, 320/320 verified, log2(M) OLS slope in [0.42, 0.58],
     M=64 / M=1 >= 5.5x.
   - Panel 3B: 28 curves, 28,000 targets, all 4 coordinate observables inside
     AUC in [0.493, 0.507] and MI_bc <= 0.0002 bits.
   - Panel 4: 28 curves, 504/504 verified, cold rho achieves lowest C among all
     cold arms, split_16bucket_kangaroo >= 3.5x worse than 2k and >= 7.0x worse than rho.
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
        / "20261225-prime-pollard-kangaroo-interval-wall"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "PollardKangarooIntervalWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or PollardKangarooIntervalWall.lean",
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
    p3a = d["panel3a_summary"]
    p3b = d["panel3b_summary"]
    p4 = d["panel4_summary"]

    arms_map = {a["name"]: a for a in p4["arms"]}

    checks = [
        (p1["total_curves"] == 24, "panel1 total_curves != 24"),
        (p1["total_trials"] == 672 and p1["total_verified"] == 672, "panel1 verified != 672/672"),
        (0.20 <= p1["ols_2k_half"]["slope"] <= 0.30, "panel1 2k W=N^1/2 slope out of [0.20, 0.30]"),
        (0.20 <= p1["ols_gs4_half"]["slope"] <= 0.30, "panel1 gs4 W=N^1/2 slope out of [0.20, 0.30]"),
        (0.20 <= p1["ols_gpr_half"]["slope"] <= 0.30, "panel1 gpr W=N^1/2 slope out of [0.20, 0.30]"),
        (0.33 <= p1["ols_2k_3q"]["slope"] <= 0.42, "panel1 2k W=N^3/4 slope out of [0.33, 0.42]"),
        (0.33 <= p1["ols_gs4_3q"]["slope"] <= 0.42, "panel1 gs4 W=N^3/4 slope out of [0.33, 0.42]"),
        (0.33 <= p1["ols_gpr_3q"]["slope"] <= 0.42, "panel1 gpr W=N^3/4 slope out of [0.33, 0.42]"),
        (0.45 <= p1["ols_rho_cold"]["slope"] <= 0.55, "panel1 cold rho slope out of [0.45, 0.55]"),
        (p1["speedup_gpr_half_vs_rho_20b"] >= 10.0, "panel1 20b speedup < 10x"),
        (p1["speedup_gpr_half_vs_rho_22b"] >= 10.0, "panel1 22b speedup < 10x"),
        (p2["total_curves"] == 24 and p2["solves_per_alg"] == 192, "panel2 shape mismatch"),
        (p2["total_trials"] == 768 and p2["total_verified"] == 768, "panel2 verified != 768/768"),
        (p2["strict_hierarchy_holds"] is True, "panel2 strict hierarchy failed"),
        (0.85 <= p2["pollard_rho_w16_neg"]["c_mean"] <= 1.08, "panel2 rho C out of band"),
        (1.30 <= p2["gpr_neg_kangaroo"]["c_mean"] <= 1.60, "panel2 gpr C out of band"),
        (1.60 <= p2["gaudry_schost_4_kangaroo"]["c_mean"] <= 1.90, "panel2 gs4 C out of band"),
        (1.95 <= p2["standard_2_kangaroo"]["c_mean"] <= 2.25, "panel2 2k C out of band"),
        (p3a["total_curves"] == 20 and p3a["total_trials"] == 320 and p3a["total_verified"] == 320, "panel3a verified != 320/320"),
        (0.42 <= p3a["ols_log2_m"]["slope"] <= 0.58, "panel3a log2(M) slope out of [0.42, 0.58]"),
        (p3a["m64_over_m1_ratio"] >= 5.5, "panel3a M64/M1 ratio < 5.5"),
        (p3b["total_curves"] == 28 and p3b["total_targets"] == 28000, "panel3b targets != 28000"),
        (p3b["max_abs_auc_dev_from_half"] <= 0.007, "panel3b AUC out of [0.493, 0.507]"),
        (p3b["max_mi_bc_bits"] <= 0.0002, "panel3b MI_bc > 0.0002 bits"),
        (p4["total_curves"] == 28 and p4["total_trials"] == 504 and p4["total_verified"] == 504, "panel4 verified != 504/504"),
        (
            arms_map["pollard_rho_w16_neg"]["c_mean"]
            < arms_map["gpr_neg_kangaroo_full"]["c_mean"]
            < arms_map["gaudry_schost_4k_full"]["c_mean"]
            < arms_map["standard_2k_full"]["c_mean"]
            < arms_map["split_16bucket_kangaroo"]["c_mean"],
            "panel4 cold arm ordering failed",
        ),
        (p4["split16_over_2k_ratio"] >= 3.5, "panel4 split16/2k < 3.5"),
        (p4["split16_over_rho_ratio"] >= 7.0, "panel4 split16/rho < 7.0"),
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
                {
                    "status": "reject",
                    "detail": "forbidden sorry/axiom/native_decide in Lean",
                }
            )
        )
        return
    if thm_count < 105 or art.get("lean_theorem_count") != thm_count:
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": f"lean theorem count mismatch: {thm_count}",
                }
            )
        )
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 85A verified: 2,264/2,264 exact [k_rec]G==Q | "
                    f"P1 20b/22b speedup {p1['speedup_gpr_half_vs_rho_20b']:.2f}x/{p1['speedup_gpr_half_vs_rho_22b']:.2f}x | "
                    f"P2 C: {p2['pollard_rho_w16_neg']['c_mean']:.3f} < {p2['gpr_neg_kangaroo']['c_mean']:.3f} < "
                    f"{p2['gaudry_schost_4_kangaroo']['c_mean']:.3f} < {p2['standard_2_kangaroo']['c_mean']:.3f} | "
                    f"P3A slope +{p3a['ols_log2_m']['slope']:.3f} (M64/M1={p3a['m64_over_m1_ratio']:.2f}x) | "
                    f"P3B 28k targets max|AUC-0.5|={p3b['max_abs_auc_dev_from_half']:.4f}, MI_bc={p3b['max_mi_bc_bits']:.6f}b | "
                    f"P5 {thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
