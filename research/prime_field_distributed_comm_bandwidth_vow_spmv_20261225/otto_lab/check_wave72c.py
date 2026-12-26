"""Pinned Otto certificate checker for Wave 72C
(PRIME-DISTRIBUTED-COMMUNICATION-BANDWIDTH-VOW-SPMV-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-distributed-comm-bandwidth-vow-spmv/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - 100% verified [k_rec]G==Q across all 400 live cold solves (P1: 128 vOW + 32 BSGS + 32 IC;
     P2: 144 vOW + 36 BSGS + 28 IC) and 100% strict parallel work conservation.
   - Panel 1 vOW P-scaling slope in [-1.08, -0.82] and remote-shard fraction error < 0.03
     against exact (P - 1)/P for both BSGS and SpMV.
   - Panel 2 P=16: vOW RAM & B_net slopes < 0.15 vs BSGS ~0.50 (M*T ~0.65 vs ~0.97);
     20b BSGS/vOW RAM >= 15x, B_net >= 25x, M*T >= 12x;
     18b IC/vOW Work >= 50x, RAM >= 40x, B_net >= 2000x, M*T >= 5000x; IC B_net slope in [0.60, 0.78].
   - Panel 3 256b P=2^20: F_p* L_p[1/2] SpMV below sqrt(p) by > 50b; E(F_p) 2D-mesh SpMV
     exceeds vOW(opt) by > 80b and vOW(d=30) by > 40b.
3. Exact SHA-256, theorem count >= 65, and zero sorry/axiom/native_decide in
   lean/DistributedCommBandwidthVowSpmv.lean.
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
        / "20261225-prime-distributed-comm-bandwidth-vow-spmv"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "DistributedCommBandwidthVowSpmv.lean"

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
    p1 = d["panel1_summary"]
    p2 = d["panel2_summary"]
    p3 = d["panel3_summary"]["at_256b"]
    ols16 = p2["ols_p16"]
    dom = p2["dominance_ratios"]

    checks = [
        (p1["vow_solves"] == 128 and p1["vow_verified"] == 128, "p1 vOW != 128/128"),
        (p1["bsgs_solves"] == 32 and p1["bsgs_verified"] == 32, "p1 BSGS != 32/32"),
        (p1["ic_solves"] == 32 and p1["ic_verified"] == 32, "p1 IC != 32/32"),
        (p1["work_conservation_all_ok"] is True, "p1 work conservation failed"),
        (-1.08 <= p1["vow_p_latency_ols_18_20b"]["slope"] <= -0.82, "p1 vOW P-slope out of range"),
        (p1["max_bsgs_remote_frac_err"] < 0.03, "p1 BSGS remote frac err >= 0.03"),
        (p1["max_spmv_cross_frac_err"] < 0.03, "p1 SpMV cross frac err >= 0.03"),
        (p2["vow_solves"] == 144 and p2["vow_verified"] == 144, "p2 vOW != 144/144"),
        (p2["bsgs_solves"] == 36 and p2["bsgs_verified"] == 36, "p2 BSGS != 36/36"),
        (p2["ic_solves"] == 28 and p2["ic_verified"] == 28, "p2 IC != 28/28"),
        (p2["work_conservation_all_ok"] is True, "p2 work conservation failed"),
        (ols16["dist_vow_dp"]["ram"]["slope"] < 0.15, "p2 vOW RAM slope >= 0.15"),
        (ols16["dist_vow_dp"]["bnet"]["slope"] < 0.15, "p2 vOW B_net slope >= 0.15"),
        (0.46 <= ols16["dist_bsgs"]["ram"]["slope"] <= 0.54, "p2 BSGS RAM slope out of range"),
        (0.92 <= ols16["dist_bsgs"]["mt"]["slope"] <= 1.08, "p2 BSGS M*T slope out of range"),
        (0.60 <= ols16["dist_ic_m2_spmv"]["bnet"]["slope"] <= 0.78, "p2 IC B_net slope out of range"),
        (1.15 <= ols16["dist_ic_m2_spmv"]["mt"]["slope"] <= 1.50, "p2 IC M*T slope out of range"),
        (dom["bsgs_over_vow_20b_p16"]["ram"] >= 15.0, "20b P=16 BSGS/vOW RAM < 15x"),
        (dom["bsgs_over_vow_20b_p16"]["bnet"] >= 25.0, "20b P=16 BSGS/vOW B_net < 25x"),
        (dom["bsgs_over_vow_20b_p16"]["mt"] >= 12.0, "20b P=16 BSGS/vOW M*T < 12x"),
        (dom["ic_over_vow_18b_p16"]["work"] >= 50.0, "18b P=16 IC/vOW Work < 50x"),
        (dom["ic_over_vow_18b_p16"]["ram"] >= 40.0, "18b P=16 IC/vOW RAM < 40x"),
        (dom["ic_over_vow_18b_p16"]["bnet"] >= 2000.0, "18b P=16 IC/vOW B_net < 2000x"),
        (dom["ic_over_vow_18b_p16"]["mt"] >= 5000.0, "18b P=16 IC/vOW M*T < 5000x"),
        (p3["fp_star_lhalf_below_sqrt_p_bits"] > 50.0, "256b F_p* L[1/2] margin <= 50b"),
        (p3["gap_ic2d_over_vow_opt_bits"] > 80.0, "256b 2D-mesh/vOW(opt) gap <= 80b"),
        (p3["gap_ic2d_over_vow_d30_bits"] > 40.0, "256b 2D-mesh/vOW(d=30) gap <= 40b"),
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
        and not ln.strip().startswith("/-")
        and "0 sorry" not in ln
        and "custom axioms" not in ln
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
                    f"Wave 72C verified: 400/400 solves (vOW P-slope {p1['vow_p_latency_ols_18_20b']['slope']:.4f}, "
                    f"BSGS/SpMV remote err {p1['max_bsgs_remote_frac_err']:.4f}/{p1['max_spmv_cross_frac_err']:.4f}), "
                    f"20b P=16 BSGS/vOW {dom['bsgs_over_vow_20b_p16']['ram']:.1f}x RAM / {dom['bsgs_over_vow_20b_p16']['bnet']:.1f}x B_net, "
                    f"18b P=16 IC/vOW {dom['ic_over_vow_18b_p16']['work']:.1f}x W / {dom['ic_over_vow_18b_p16']['ram']:.1f}x M / "
                    f"{dom['ic_over_vow_18b_p16']['bnet']:.1f}x B / {dom['ic_over_vow_18b_p16']['mt']:.1f}x MT, "
                    f"256b 2D-mesh gap {p3['gap_ic2d_over_vow_opt_bits']:.1f}b, {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
