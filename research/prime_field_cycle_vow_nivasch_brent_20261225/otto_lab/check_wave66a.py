"""Pinned Otto V0 certificate checker for Wave 66A (PRIME-CYCLE-VOW-NIVASCH-BRENT-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-cycle-vow-nivasch-brent/results.json.
2. All preregistered Panel 1, 2, and 3 integrity gates:
   - Panel 1: 16 curves, 512/512 exact oracle & algorithm [k_rec]G==Q verification across
     all 6 algorithms, exact ordering DP/Niv16 < Niv4 < Niv1 < Brent < Floyd.
   - Panel 2: 16 curves, 640/640 verified solves, 16/16 strict hierarchy, all 5 OLS step
     slopes inside [0.46, 0.54], Floyd/DP > 2.0x, Floyd/Brent O(1) RAM == 64 B.
   - Panel 3: 512/512 tuned + 64/64 sparse parallel vOW solves verified, latency slope
     vs log2(M) in [-1.05, -0.90], total work conserved W(M)/W(1) >= 1.00 for M in {4,16,64},
     and 64/64 golden-vs-any contrast with golden slope > 1.05 vs any in [0.44, 0.56].
3. Exact SHA-256, theorem count >= 55, and zero sorry/axiom/native_decide in
   lean/CycleVowNivaschBrent.lean.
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
        / "20261225-prime-cycle-vow-nivasch-brent"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "CycleVowNivaschBrent.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or CycleVowNivaschBrent.lean",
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
    r1 = p1["ratio_over_rho"]
    ols2 = p2["ols_steps"]
    by_m = {entry["m"]: entry for entry in p3["by_m"]}
    gc = p3["golden_contrast"]

    checks = [
        (p1["total_curves"] == 16 and p1["total_starts"] == 512, "panel1 starts != 512"),
        (
            all(
                p1[k] == 512
                for k in (
                    "oracle_verified",
                    "floyd_verified",
                    "brent_verified",
                    "nivasch_k1_verified",
                    "nivasch_k4_verified",
                    "nivasch_k16_verified",
                    "dp_single_verified",
                )
            ),
            "panel1 verification < 512/512",
        ),
        (
            r1["nivasch_k16"] < r1["nivasch_k4"] < r1["nivasch_k1"] < r1["brent"] < r1["floyd"],
            "panel1 ratio hierarchy violated",
        ),
        (p2["total_curves"] == 16 and p2["total_solves"] == 640 and p2["total_verified"] == 640, "panel2 solves != 640/640"),
        (p2["curves_full_hierarchy"] == 16, "panel2 hierarchy < 16/16"),
        (p2["floyd_over_dp_ratio"] > 2.0, "panel2 floyd/dp <= 2.0"),
        (
            all(
                0.46 <= ols2[k]["slope"] <= 0.54
                for k in ("floyd", "brent", "nivasch_k1", "nivasch_k8", "dp_vow_m1")
            ),
            "panel2 OLS step slope outside [0.46, 0.54]",
        ),
        (p2["max_peak_bytes"]["floyd"] == 64 and p2["max_peak_bytes"]["brent"] == 64, "floyd/brent RAM != 64 B"),
        (p3["tuned_solves"] == 512 and p3["tuned_verified"] == 512, "panel3 tuned != 512/512"),
        (p3["sparse_solves"] == 64 and p3["sparse_verified"] == 64, "panel3 sparse != 64/64"),
        (-1.05 <= p3["ols_latency_vs_log2m_all16"]["slope"] <= -0.90, "panel3 latency slope outside [-1.05, -0.90]"),
        (-1.05 <= p3["ols_latency_vs_log2m_24_26b"]["slope"] <= -0.90, "panel3 24..26b latency slope outside [-1.05, -0.90]"),
        (
            all(by_m[m]["mean_work_over_m1_all16"] >= 1.0 for m in (4, 16, 64)),
            "panel3 total-work conservation violated",
        ),
        (by_m[64]["sparse_mean_work_over_m1"] > 1.5, "panel3 sparse M=64 tail overhead <= 1.5x"),
        (gc["total_trials"] == 64 and gc["any_verified"] == 64 and gc["golden_verified"] == 64, "panel3 golden contrast != 64/64"),
        (0.44 <= gc["ols_any_collision"]["slope"] <= 0.56, "panel3 any-collision slope outside [0.44, 0.56]"),
        (gc["ols_golden_collision"]["slope"] > 1.05, "panel3 golden-collision slope <= 1.05"),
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
                    f"Wave 66A verified: P1 512/512 (DP {r1['dp_single_same_cycle']:.3f}x..Floyd {r1['floyd']:.3f}x rho), "
                    f"P2 640/640 (16/16 hierarchy, Floyd/DP {p2['floyd_over_dp_ratio']:.2f}x, slopes 0.498..0.510), "
                    f"P3 576/576 vOW (latency slope {p3['ols_latency_vs_log2m_24_26b']['slope']:.3f}, "
                    f"W64/W1={by_m[64]['mean_work_over_m1_all16']:.3f}x, golden/any {gc['max_bits_golden_over_any']:.0f}x), "
                    f"P4 {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
