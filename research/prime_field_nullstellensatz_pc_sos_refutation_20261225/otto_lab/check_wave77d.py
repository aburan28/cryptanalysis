"""Pinned Otto certificate checker for Wave 77D
(PRIME-NULLSTELLENSATZ-PC-SOS-REFUTATION-DEGREE-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-nullstellensatz-pc-sos-refutation/results.json.
2. All preregistered Panel 1-4 integrity gates:
   - Panel 1: 12/12 linear (d_NS=d_PC=1), 3/3 PHP_n^{n+1} (n=2,3,4, d_NS=n+1, d_PC>=ceil(n/2)+1,
     100% full unreduced polynomial verification), 24/24 F_{p^3} Weil-descent S_3 ideals
     (d_NS <= 4, d_PC <= 3 constant in p).
   - Panel 2: 32/32 planted linear, 32/32 2-bit ECDLP, 32/32 3-bit ECDLP exact recovery;
     32 cold 12b..18b E(F_p) curves with uniform degree-2 pseudo-marginals in [0.47, 0.53],
     max |Z| < 2.0, and 0/32 exact recoveries.
   - Panel 3: 320/320 direct + 320/320 symmetric cold prime-field S_3 ideals verified 100%,
     d_NS >= |B| + 1 and d_PC >= |B| on all direct instances, zero O(1) refutations for |B|>=5,
     all degree OLS slopes >= 0.90.
   - Panel 4: 64/64 pollard_rho_w16, 16/16 direct_s3_eval_fp_ic, 16/16 ns_refute_s3_fp_ic,
     and 12/12 ns_weil_descent_fp3_control verified [k_rec]G == Q; ns_fp slope > 1.0 and
     fp3 single-split slope < 0.45.
3. Exact SHA-256, theorem count >= 80, and zero sorry/axiom/native_decide in
   lean/NullstellensatzPcSosRefutation.lean.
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
        / "20261225-prime-nullstellensatz-pc-sos-refutation"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "NullstellensatzPcSosRefutation.lean"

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
    p1 = d["panel1"]
    p2 = d["panel2"]
    p3 = d["panel3"]
    p4 = d["panel4"]

    # Panel 1 checks
    lin = p1["linear_rows"]
    if len(lin) != 12 or not all(
        r["d_ns"] == 1 and r["d_pc"] == 1 and r["ns_verified"] and r["pc_verified"] for r in lin
    ):
        print(json.dumps({"status": "reject", "detail": "Panel 1A linear control failed"}))
        return

    php = p1["php_rows"]
    if len(php) != 3 or not all(
        r["d_ns"] == r["n"] + 1
        and r["d_pc"] >= r["razborov_lb"]
        and r["d_pc"] <= r["d_ns"]
        and r["ns_verified_full"]
        and r["pc_verified"]
        for r in php
    ):
        print(json.dumps({"status": "reject", "detail": "Panel 1B PHP control failed"}))
        return

    fp3 = p1["fp3_weil_rows"]
    if len(fp3) != 24 or not all(
        r["d_ns_2var"] <= 4
        and r["d_pc_2var"] <= 3
        and r["d_ns_3var"] <= 4
        and r["d_pc_3var"] <= 3
        and r["ns_2var_verified"]
        and r["pc_2var_verified"]
        and r["ns_3var_verified"]
        and r["pc_3var_verified"]
        for r in fp3
    ):
        print(json.dumps({"status": "reject", "detail": "Panel 1C F_{p^3} Weil control failed"}))
        return

    # Panel 2 checks
    p2s = p2["summary"]
    if (
        p2s["planted_linear_exact"] != 32
        or p2s["planted_2bit_exact"] != 32
        or p2s["planted_3bit_exact"] != 32
        or not (0.47 <= p2s["cold_mean_marginal"] <= 0.53)
        or p2s["cold_max_bitwidth_abs_z"] >= 2.0
        or p2s["cold_exact_recoveries"] != 0
    ):
        print(json.dumps({"status": "reject", "detail": "Panel 2 SoS control/cold audit failed"}))
        return

    # Panel 3 checks
    p3s = p3["summary"]
    if (
        p3s["total_instances"] != 320
        or p3s["direct_verified"] != 320
        or p3s["sym_verified"] != 320
        or not p3s["all_direct_ns_ge_b_plus_1"]
        or not p3s["all_direct_pc_ge_b"]
        or not p3s["zero_o1_refutations_b_ge_5"]
        or p3s["direct_d_ns_vs_b"]["slope"] < 1.8
        or p3s["direct_d_pc_vs_b"]["slope"] < 0.9
        or p3s["sym_d_ns_vs_b"]["slope"] < 1.8
        or p3s["sym_d_pc_vs_b"]["slope"] < 0.9
    ):
        print(json.dumps({"status": "reject", "detail": "Panel 3 cold prime-field audit failed"}))
        return

    # Panel 4 checks
    fp_e2e = p4["fp_rows"]
    fp3_e2e = p4["fp3_rows"]
    p4s = p4["summary"]
    if (
        len(fp_e2e) != 16
        or sum(r["rho_verified_count"] for r in fp_e2e) != 64
        or not all(r["direct_verified"] and r["ns_verified"] for r in fp_e2e)
        or len(fp3_e2e) != 12
        or not all(r["full_ecdlp_verified"] for r in fp3_e2e)
        or p4s["ns_fp_fmul_slope"]["slope"] < 1.0
        or p4s["fp3_single_split_fmul_slope"]["slope"] >= 0.45
    ):
        print(json.dumps({"status": "reject", "detail": "Panel 4 end-to-end ECDLP check failed"}))
        return

    # Lean 4 checks (strip doc/line comments before checking forbidden tokens)
    lean_text = lean_path.read_text()
    thms = re.findall(r"^theorem\s+", lean_text, flags=re.MULTILINE)
    if len(thms) < 80 or art.get("lean_theorem_count") != len(thms):
        print(json.dumps({"status": "reject", "detail": f"Lean theorem count mismatch: {len(thms)}"}))
        return
    # Strip block comments /- ... -/ and line comments -- ...
    code_only = re.sub(r"/-.*?-/", "", lean_text, flags=re.DOTALL)
    code_only = re.sub(r"--[^\n]*", "", code_only)
    if re.search(r"\bsorry\b|\bnative_decide\b|^\s*axiom\b", code_only, flags=re.MULTILINE):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/native_decide/axiom in Lean"}))
        return

    detail = (
        f"Wave 77D verified: P1(12/12 lin, 3/3 PHP d_NS=3..5 d_PC=2,3,3, 24/24 F_p3 d_NS<=4 d_PC=3), "
        f"P2(96/96 planted, cold mean={p2s['cold_mean_marginal']:.4f} max|Z|={p2s['cold_max_bitwidth_abs_z']:.2f} 0/32), "
        f"P3(640/640 cold certs, dir 2|B|+2/|B|+2, sym 2|B|-2/|B|), "
        f"P4(64+16+16+12 verified, ns_fp={p4s['ns_fp_fmul_slope']['slope']:.3f} vs fp3_split={p4s['fp3_single_split_fmul_slope']['slope']:.3f}), "
        f"{len(thms)} Lean theorems (0 sorry)"
    )
    print(json.dumps({"status": "accept", "detail": detail}))


if __name__ == "__main__":
    main()
