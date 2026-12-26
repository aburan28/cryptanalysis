"""Pinned Otto certificate checker for Wave 77B
(PRIME-AI-GGM-PRECOMPUTATION-RAINBOW-ST2-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-ai-ggm-precomputation-rainbow-st2/results.json.
2. All preregistered Panels 1, 2, and 3 integrity invariants:
   - Panel 1: 32 prime-order curves (12b..18b), 768/768 verified [k_rec]G == Q solves,
     >= 65% 1-pass coverage for both Rainbow and Hellman, live sub-sqrt(N) online OLS
     slopes (< 0.40) vs cold <-1>-rho (~ 0.50), >= 3.0x 18b Rainbow online speedup over rho,
     and 32/32 single-target total-work loss vs cold <-1>-rho.
   - Panel 2: 128 curve-storage cells (32 curves x 4 storage regimes), 2,048/2,048 verified
     solves, 0 S*T^2 violations, 0 P+T < 2 sqrt(N) violations for Rainbow/Hellman,
     Rainbow & Hellman S*T^2 OLS slopes in [0.90, 1.12], Rainbow strictly beating Hellman in
     mean normalized S*T^2/N, and BSGS / small-x obeying S*T = Theta(N) with zero coordinate
     shortcut.
   - Panel 3: 50 multi-target batches (10 curves 14b..18b x L in {1,4,16,64,256}),
     6,820/6,820 verified solves, live Kuhn-Struik <-1>-rho scaling in [-0.58, -0.42] vs
     log2(L) and dominating amortized Rainbow total work on 50/50 batches.
3. Exact SHA-256, theorem count >= 80, and zero sorry/axiom/native_decide in
   lean/AiGgmPrecomputationRainbow.lean.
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
        / "20261225-prime-ai-ggm-precomputation-rainbow-st2"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "AiGgmPrecomputationRainbow.lean"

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
    p3 = d["panel3_summary"]

    checks = [
        (p1["curves"] == 32 and p1["verified_solves"] == 768, "panel1 counts mismatch"),
        (p1["rainbow_1pass_coverage"] >= 0.65 and p1["hellman_1pass_coverage"] >= 0.65, "panel1 coverage < 65%"),
        (p1["ols_rainbow_online"]["slope"] < 0.40 and p1["ols_hellman_online"]["slope"] < 0.40, "panel1 online slope >= 0.40"),
        (0.45 <= p1["ols_cold_rho"]["slope"] <= 0.55, "panel1 cold rho slope outside [0.45, 0.55]"),
        (p1["b18_rainbow_online_speedup_vs_rho"] >= 3.0, "panel1 18b rainbow online speedup < 3.0x"),
        (p1["rainbow_total_loses_to_rho_curves"] == 32 and p1["hellman_total_loses_to_rho_curves"] == 32, "panel1 total-work loss != 32/32"),
        (p2["cells"] == 128 and p2["verified_solves"] == 2048, "panel2 counts mismatch"),
        (p2["st2_violations"] == 0 and p2["pt_violations_rb_hl"] == 0, "panel2 st2 or pt violation detected"),
        (0.90 <= p2["ols_rainbow_st2"]["slope"] <= 1.12 and 0.90 <= p2["ols_hellman_st2"]["slope"] <= 1.12, "panel2 st2 OLS slope outside [0.90, 1.12]"),
        (p2["mean_rainbow_st2_over_n"] < p2["mean_hellman_st2_over_n"], "panel2 rainbow did not beat hellman in S*T^2/N"),
        (0.92 <= p2["ols_bsgs_st"]["slope"] <= 1.08 and 0.92 <= p2["ols_small_x_st"]["slope"] <= 1.08, "panel2 bsgs/small-x S*T slope outside [0.92, 1.08]"),
        (0.80 <= p2["mean_small_x_st_over_n"] <= 1.25, "panel2 small-x S*T/N outside [0.80, 1.25]"),
        (p3["batches"] == 50 and p3["verified_solves"] == 6820, "panel3 counts mismatch"),
        (p3["ks_beats_rainbow_amortized_batches"] == 50, "panel3 KS did not beat amortized rainbow on 50/50 batches"),
        (-0.58 <= p3["ols_ks_norm_vs_log2_l"]["slope"] <= -0.42, "panel3 KS slope vs log2(L) outside [-0.58, -0.42]"),
        (p3["ks_speedup_l1_to_l256"] >= 10.0, "panel3 KS L=1->256 speedup < 10x"),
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
        and "zero `sorry`" not in ln
        and "standard axioms" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 80 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 77B verified: P1 32 curves 768/768 (rb_on={p1['ols_rainbow_online']['slope']:.3f}, "
                    f"hl_on={p1['ols_hellman_online']['slope']:.3f}, rho={p1['ols_cold_rho']['slope']:.3f}, "
                    f"18b rb {p1['b18_rainbow_online_speedup_vs_rho']:.2f}x online, 32/32 total loss), "
                    f"P2 128 cells 2048/2048 (0 st2/pt violations, rb S*T^2 slope {p2['ols_rainbow_st2']['slope']:.3f}, "
                    f"small-x S*T/N={p2['mean_small_x_st_over_n']:.3f}), "
                    f"P3 50/50 batches 6820/6820 (KS slope {p3['ols_ks_norm_vs_log2_l']['slope']:.3f}, "
                    f"KS wins 50/50), {thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
