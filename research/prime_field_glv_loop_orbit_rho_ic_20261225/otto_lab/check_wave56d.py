"""Pinned Otto certificate checker for Wave 56D (PRIME-GLV-LOOP-ORBIT-RHO-IC-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-glv-loop-orbit-rho-ic/results.json.
2. All preregistered Panel 1, Panel 2A, and Panel 2B integrity gates:
   - 32 prime-order curves (14..24b), 56/56 unit checks in {2,3,4,6},
     48/48 non-unit endomorphisms > sqrt(N), log-log slope in [0.40, 0.60].
   - Panel 2A positive control: 12 curves, 49152/49152 exact point parity,
     mean GLV-2 M+S speedup >= 1.35x and mean wall speedup >= 1.35x.
   - Panel 2B cold ECDLP: 432/432 verified solves, incremental 1-add dominates
     fresh GLV-2 by >= 15x in M+S and >= 15x in wall time, a = -3 pure-add
     diff <= 3.0% and 25%-doubling mixed-walk saving <= 5.0%.
3. Exact SHA-256, theorem count >= 35 (53), and zero sorry/axiom/native_decide in
   lean/GlvLoopOrbitRhoIc.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-glv-loop-orbit-rho-ic" / "results.json"
    lean_path = study_dir / "lean" / "GlvLoopOrbitRhoIc.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or GlvLoopOrbitRhoIc.lean"}))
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
    p2a = d["panel2a_summary"]
    p2b = d["panel2b_summary"]

    checks = [
        (p1["total_curves"] == 32, "panel1 total_curves != 32"),
        (p1["total_unit_checks"] == 56, "panel1 unit checks != 56"),
        (p1["total_nonunit_endos"] == 48, "panel1 nonunit endos != 48"),
        (p1["all_units_in_2346"] is True, "panel1 unit orders not in {2,3,4,6}"),
        (p1["all_nonunits_gt_sqrt_n"] is True, "panel1 nonunit ord <= sqrt(N)"),
        (0.40 <= p1["nonunit_ord_ratio_log_slope"] <= 0.60, "panel1 log slope outside [0.40,0.60]"),
        (p2a["total_curves"] == 12, "panel2a total_curves != 12"),
        (p2a["total_scalars"] == 49152 and p2a["total_parity_matches"] == 49152, "panel2a parity failed"),
        (p2a["mean_speedup_ms_vs_binary"] >= 1.35, "panel2a mean M+S speedup < 1.35x"),
        (p2a["mean_speedup_wall_vs_binary"] >= 1.35, "panel2a mean wall speedup < 1.35x"),
        (p2b["total_cold_solves"] == 432 and p2b["total_cold_verified"] == 432, "panel2b solves != 432/432"),
        (p2b["min_inc_vs_glv2_ms_ratio"] >= 15.0, "panel2b inc/glv2 M+S ratio < 15x"),
        (p2b["min_inc_vs_glv2_wall_ratio"] >= 15.0, "panel2b inc/glv2 wall ratio < 15x"),
        (p2b["max_am3_pure_add_ms_diff_pct"] <= 3.0, "panel2b a=-3 pure-add diff > 3%"),
        (p2b["max_am3_mixed_saving_pct"] <= 5.0, "panel2b a=-3 mixed saving > 5%"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [ln for ln in lean_text.splitlines() if not ln.strip().startswith("--") and "0 sorry" not in ln]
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
                    f"Wave 56D verified: 32 curves (56/56 units in {{2,3,4,6}}, 48/48 non-units > sqrt(N)), "
                    f"49152/49152 GLV-2 parity ({p2a['mean_speedup_ms_vs_binary']:.2f}x M+S / "
                    f"{p2a['mean_speedup_wall_vs_binary']:.2f}x wall), 432/432 cold solves "
                    f"(inc/glv2 {p2b['min_inc_vs_glv2_ms_ratio']:.1f}x..{p2b['max_inc_vs_glv2_ms_ratio']:.1f}x M+S), "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
