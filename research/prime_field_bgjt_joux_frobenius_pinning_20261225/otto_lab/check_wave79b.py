"""Pinned Otto certificate checker for Wave 79B (PRIME-BGJT-JOUX-FROBENIUS-PINNING-VS-EC-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-bgjt-joux-frobenius-pinning/results.json.
2. All preregistered Panels A, B, C, and D integrity gates:
   - Panel A: 14/14 small-characteristic F_{q^{2n}}^* fields full rank (q^2 - 1),
     42/42 Joux+BGJT and 42/42 matched W=16 Pollard rho solves verified g^{k_rec}==h,
     alpha_joux < 0.30 vs alpha_fq_rho in [0.45, 0.55], and 29b ops & wall speedup > 1.0x.
   - Panel B: 336/336 independent 4x4 F_q-linear BGJT degree-2 -> degree-1 descents
     verified for both multiplicative identity and discrete-log consistency.
   - Panel C: 36/36 cold prime-order E(F_p) curves (12..20b), 9,216/9,216 Frob_p(x)==x,
     11/11 binomial collapse primes exact 2-term X^q-X, mean P_B(128) density > 0.995
     (> 60x sparsity chasm), 0/46,080 PGL_2(F_p) systematic group relations,
     46,080/46,080 cardinality preservation, |Z| < 2.0, and S_3 2-split yield in [0.95, 1.05].
   - Panel D: 108/108 E(F_p) W=16 <-1>-rho (alpha in [0.45, 0.55]) and 36/36 m=2 S_3 IC
     verified solves, with m=2 S_3 IC losing strictly to rho on 36/36 curves.
3. Exact SHA-256, theorem count >= 80, and zero sorry/axiom/native_decide in
   lean/BgjtJouxFrobeniusPinning.lean.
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
        / "20261225-prime-bgjt-joux-frobenius-pinning"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "BgjtJouxFrobeniusPinning.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or BgjtJouxFrobeniusPinning.lean",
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
    pa = d["panel_a_summary"]
    pb = d["panel_b_summary"]
    pc = d["panel_c_summary"]
    pd = d["panel_d_summary"]

    checks = [
        (pa["total_fields_including_q5"] == 14 and pa["full_rank_fields"] == 14, "panel_a full_rank != 14/14"),
        (pa["total_joux_verified"] == 42 and pa["total_rho_verified"] == 42, "panel_a solves != 42/42"),
        (pa["ols_joux_cold_ops"]["slope"] < 0.30, "alpha_joux >= 0.30"),
        (0.45 <= pa["ols_fq_rho_ops"]["slope"] <= 0.55, "alpha_fq_rho outside [0.45, 0.55]"),
        (pa["top_29b_ops_speedup"] > 1.0 and pa["top_29b_wall_speedup"] > 1.0, "29b Joux did not beat rho in ops & wall"),
        (pb["quadratics_tested"] == 336 and pb["mult_identity_verified"] == 336 and pb["dlog_consistency_verified"] == 336, "panel_b BGJT != 336/336"),
        (pc["total_curves"] == 36 and pc["total_frob_fixed"] == pc["total_frob_probes"] == 9216, "panel_c Frob triviality != 9216/9216"),
        (pc["binomial_primes_verified"] == 11 and pc["mean_pb_density_128"] > 0.995 and pc["sparsity_chasm_ratio_128"] > 60.0, "panel_c sparsity chasm failed"),
        (pc["total_pgl2_probes"] == 46080 and pc["total_pgl2_systematic_relations"] == 0 and pc["total_pgl2_cardinality_preserved"] == 46080, "panel_c PGL_2 null failed"),
        (abs(pc["pooled_pgl2_fb_z"]) < 2.0 and pc["max_band_pgl2_fb_abs_z"] < 2.0, "panel_c PGL_2 hit-rate |Z| >= 2.0"),
        (0.95 <= pc["pooled_s3_yield_ratio"] <= 1.05, "panel_c S_3 yield ratio outside [0.95, 1.05]"),
        (pd["ec_rho_verified"] == 108 and pd["ec_s3_ic_verified"] == 36, "panel_d verified solves != 108+36"),
        (0.45 <= pd["ols_ec_rho_ops"]["slope"] <= 0.55, "alpha_ec_rho outside [0.45, 0.55]"),
        (pd["ec_s3_ic_loses_to_rho_curves"] == 36 and pd["bits_20_mean_s3_loss_vs_rho"] > 10.0, "panel_d S_3 IC did not lose 36/36"),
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
        and "custom axioms" not in ln
        and "0 native_decide" not in ln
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
                    f"Wave 79B verified: 14/14 full-rank F_q2n* fields (alpha_joux {pa['ols_joux_cold_ops']['slope']:.4f} "
                    f"vs rho {pa['ols_fq_rho_ops']['slope']:.4f}, 29b {pa['top_29b_ops_speedup']:.2f}x ops / "
                    f"{pa['top_29b_wall_speedup']:.2f}x wall), 336/336 BGJT deg2->1 descents, "
                    f"36/36 cold E(F_p) curves (0/46080 PGL2 rels, P_B(128)={pc['mean_pb_density_128']:.5f}, "
                    f"108/108 rho + 36/36 S3 IC losing 36/36), {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
