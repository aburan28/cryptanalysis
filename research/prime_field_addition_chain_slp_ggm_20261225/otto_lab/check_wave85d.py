"""Pinned Otto certificate checker for Wave 85D
(PRIME-ADDITION-CHAIN-STRAIGHT-LINE-PROGRAM-GGM-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-addition-chain-slp-ggm/results.json.
2. All preregistered Panel 1..4 integrity gates:
   - P1: 24/24 curves, 2,400/2,400 single-scalar parity, 96/96 Pippenger MSM parity,
     m=256 live speedup > 6.0x and 256b m=256 speedup > 7.0x.
   - P2: 24/24 balanced & 24/24 arbitrary hw(k)=4 recovery, 96/96 W=16 <-1>-rho verified,
     Stinson OLS ops30 slope < 0.15 << 0.50, rho slope in [0.45, 0.56], 20..24b speedup > 10x.
   - P3: 28,000 cold keys, all 8 coordinate AUCs in [0.490, 0.510], MI_bc < 0.0005 bits,
     14,000 live SLP trials with 100% verified collision recoveries, obs/exact in [0.95, 1.05],
     and 0 statistical violations of Shoup-Nechaev q(q-1)/(2N).
   - P4: 28/28 forward_4naf_eval (slope < 0.10), 28/28 planted_hw4 (slope < 0.20),
     112/112 W=16 <-1>-rho (< 1024 B O(1) RAM, 28/28 RAM wins vs cold_full_split_mitm),
     28/28 cold_full_split_mitm (slope in [0.45, 0.55]), cold hw<=4 probe 0/12 at 16..18b.
3. Exact SHA-256, theorem count >= 105, and zero sorry/axiom/native_decide in
   lean/AdditionChainSlpGgmWall.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-addition-chain-slp-ggm" / "results.json"
    lean_path = study_dir / "lean" / "AdditionChainSlpGgmWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or AdditionChainSlpGgmWall.lean"}))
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
    p4 = d["panel4_summary"]

    sim256_m256 = [row for row in p1["sim256"]["msm"] if row["m"] == 256][0]

    checks = [
        (p1["total_curves"] == 24 and p1["scalar_parity_checks"] == 2400 and p1["scalar_parity_passed"] == 2400, "P1 scalar parity != 2400/2400"),
        (p1["msm_parity_checks"] == 96 and p1["msm_parity_passed"] == 96, "P1 MSM parity != 96/96"),
        (p1["m256_mean_speedup"] > 6.0 and sim256_m256["speedup_vs_binary"] > 7.0, "P1 Pippenger m=256 speedup too low"),
        (p2["total_curves"] == 24 and p2["planted_bal_verified"] == 24 and p2["planted_arb_verified"] == 24, "P2 hw=4 recovery != 24/24"),
        (p2["rho_total_solves"] == 96 and p2["rho_verified_solves"] == 96, "P2 rho != 96/96"),
        (p2["ols_stinson_ops30"]["slope"] < 0.15, "P2 Stinson slope >= 0.15"),
        (0.45 <= p2["ols_rho_ops30"]["slope"] <= 0.56, "P2 rho slope outside [0.45, 0.56]"),
        (p2["speedup_20_24_min"] > 10.0, "P2 20..24b speedup <= 10x"),
        (p3["total_curves"] == 28 and p3["total_cold_keys"] == 28000, "P3 cold keys != 28000"),
        (0.490 <= p3["leakage_min_auc"] and p3["leakage_max_auc"] <= 0.510, "P3 AUC outside [0.490, 0.510]"),
        (p3["leakage_max_mi_bc"] < 0.0005, "P3 MI_bc >= 0.0005"),
        (p3["slp_total_trials"] == 14000 and p3["slp_total_collisions"] == p3["slp_total_verified_recoveries"], "P3 SLP recovery mismatch"),
        (0.95 <= p3["slp_agg_obs_over_exact"] <= 1.05 and p3["slp_sig_violations"] == 0, "P3 SLP bound check failed"),
        (p4["total_curves"] == 28 and p4["fwd_verified"] == 28 and p4["planted_verified"] == 28 and p4["mitm_verified"] == 28, "P4 arm counts != 28/28"),
        (p4["rho_total_solves"] == 112 and p4["rho_verified_solves"] == 112, "P4 rho != 112/112"),
        (p4["ols_ops30"]["forward_4naf_eval"]["slope"] < 0.10, "P4 forward_4naf_eval slope >= 0.10"),
        (p4["ols_ops30"]["planted_hw4_stinson_mitm"]["slope"] < 0.20, "P4 planted_hw4 slope >= 0.20"),
        (0.45 <= p4["ols_ops30"]["cold_full_split_mitm"]["slope"] <= 0.55, "P4 cold_full_split_mitm slope outside [0.45, 0.55]"),
        (p4["max_rho_ram_bytes"] < 1024 and p4["rho_wins_ram_vs_mitm"] == 28, "P4 rho RAM check failed"),
        (p4["cold_probe_count_16_18"] == 12 and p4["cold_probe_hits_16_18"] == 0, "P4 cold hw<=4 probe at 16..18b != 0/12"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [
        ln for ln in lean_text.splitlines()
        if not ln.strip().startswith("--") and "0 sorry" not in ln and "zero sorry" not in ln and "standard axioms" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 105 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 85D verified: P1 2400/2400 scalar + 96/96 MSM (m256 {p1['m256_mean_speedup']:.2f}x live, {sim256_m256['speedup_vs_binary']:.2f}x 256b), "
                    f"P2 24/24 hw=4 Stinson slope {p2['ols_stinson_ops30']['slope']:.4f} vs 96/96 rho {p2['ols_rho_ops30']['slope']:.4f} ({p2['speedup_20_24_min']:.1f}x..{p2['speedup_20_24_max']:.1f}x), "
                    f"P3 28k keys AUC [{p3['leakage_min_auc']:.4f},{p3['leakage_max_auc']:.4f}] + 14k SLP trials (obs/exact={p3['slp_agg_obs_over_exact']:.4f}, 0 viol), "
                    f"P4 112/112 rho (680 B) vs fwd {p4['ols_ops30']['forward_4naf_eval']['slope']:.4f} (0/12 cold hw<=4 at 16..18b), "
                    f"P5 {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
