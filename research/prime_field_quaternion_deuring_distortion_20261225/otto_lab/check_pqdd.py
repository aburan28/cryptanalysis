"""Pinned Otto certificate checker for Wave 79C
(PRIME-QUATERNION-DEURING-DISTORTION-VS-ORDINARY-FP-20261225 / EXP-PQDD-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-quaternion-deuring-distortion/results.json.
2. All preregistered Panel 1, Panel 2, Panel 3A, Panel 3B, and Panel 3C integrity gates:
   - Panel 1: 20 supersingular E_0 curves (12b..20b), 2560/2560 exact iota^2=-1, pi^2=-p,
     strict anti-commutativity (iota o pi = -pi o iota, !=), and Euler 4-square norm action;
     640/640 non-vacuous E_0(F_{p^3}) pi^2 = -p != id; 1280/1280 non-degenerate distortion
     self-pairing e_N(P, iota(P)) != 1 + order N + bilinearity + scalar==1;
     80/80 verified Z[i] MOV IC solves with alpha_mov < 0.35 << 0.50 beating 80/80 E_0 rho at 20b.
   - Panel 2: 28 supersingular primes (12b..24b), 112/112 KLPT Cornacchia smooth-norm equations
     solved in <= 50 trials (mean <= 15), 112/112 exact norm, 896/896 E_0(F_{p^2}) degree checks.
   - Panel 3A: 40 unfiltered cold ordinary prime-order E(F_p) curves (12b..20b),
     OLS log_2|D_E| vs log_2 p slope in [0.95, 1.05], 0 non-scalar endomorphisms below |D_E|/4,
     and < 5% (0/160) smooth rank-2 hits vs 100% rank-4 KLPT.
   - Panel 3B: 2560/2560 Frob_p(P) == P, 0/40 distortion maps, 1280/1280 Weil self-pairing
     collapse e_N(P, [lambda]P) == 1.
   - Panel 3C: 160/160 verified cold W=16 <-1>-rho solves (O(1) RAM), 40/40 verified m=2 S_3 IC
     solves (100% S_3 == 0 across all collected relations), alpha_ord_ic >= 0.65, losing 20/20
     curves to cold <-1>-rho.
3. Exact SHA-256, theorem count >= 80, and zero sorry/axiom/native_decide in
   lean/PrimeQuaternionDeuringDistortion.lean.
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
        / "20261225-prime-quaternion-deuring-distortion"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "PrimeQuaternionDeuringDistortion.lean"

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
        (p1["ss_curves"] == 20, "p1 ss_curves != 20"),
        (p1["quat_points_total"] == 2560 and p1["iota_sq_ok"] == 2560, "p1 iota_sq != 2560"),
        (p1["pi_sq_ok"] == 2560 and p1["anticomm_ok"] == 2560, "p1 pi_sq/anticomm != 2560"),
        (p1["anticomm_strict_ne"] == 2560 and p1["norm_action_ok"] == 2560, "p1 strict_ne/norm != 2560"),
        (p1["fp3_nonvacuous_total"] == 640 and p1["fp3_nonvacuous_ok"] == 640, "p1 fp3 != 640"),
        (p1["pairing_checks_total"] == 1280 and p1["pairing_nondeg_ok"] == 1280, "p1 pairing nondeg != 1280"),
        (p1["pairing_order_ok"] == 1280 and p1["pairing_bilin_ok"] == 1280, "p1 pairing order/bilin != 1280"),
        (p1["pairing_scalar_annih_ok"] == 1280, "p1 pairing scalar annih != 1280"),
        (p1["mov_solves_total"] == 80 and p1["mov_solves_verified"] == 80, "p1 mov solves != 80/80"),
        (p1["ss_rho_solves_total"] == 80 and p1["ss_rho_solves_verified"] == 80, "p1 ss_rho != 80/80"),
        (p1["ols_ss_mov"]["slope"] < 0.35, "p1 alpha_mov >= 0.35"),
        (p1["mov_speedup_vs_ss_rho_20b"] > 1.5, "p1 MOV did not beat E_0 rho by > 1.5x at 20b"),
        (0.42 <= p1["ols_ss_rho"]["slope"] <= 0.60, "p1 alpha_ss_rho out of bounds"),
        (p2["klpt_primes"] == 28 and p2["equations_total"] == 112, "p2 counts mismatch"),
        (p2["equations_solved"] == 112 and p2["exact_norm_verified"] == 112, "p2 solved/norm != 112"),
        (p2["max_trials"] <= 50 and p2["mean_trials"] <= 15.0, "p2 trials exceeded polylog bound"),
        (p2["e0_degree_verify_total"] == 896 and p2["e0_degree_verify_ok"] == 896, "p2 e0 deg verify != 896"),
        (p3["ord_curves"] == 40, "p3 ord_curves != 40"),
        (0.95 <= p3["ols_log2_de_vs_p"]["slope"] <= 1.05, "p3 |D_E| slope out of [0.95, 1.05]"),
        (p3["below_wall_targets_checked"] > 100000 and p3["below_wall_nonscalar_hits"] == 0, "p3 below wall hits != 0"),
        (p3["smooth_rank2_targets_tested"] == 160 and p3["smooth_rank2_hits"] == 0, "p3 smooth rank2 hits != 0"),
        (p3["frob_points_total"] == 2560 and p3["frob_points_fixed"] == 2560, "p3 frob fixed != 2560"),
        (p3["distortion_map_curves"] == 0, "p3 distortion maps != 0"),
        (p3["pairing_checks_total"] == 1280 and p3["pairing_annih_ok"] == 1280, "p3 pairing annih != 1280"),
        (p3["ord_rho_solves_total"] == 160 and p3["ord_rho_solves_verified"] == 160, "p3 ord rho != 160/160"),
        (p3["ord_ic_curves"] == 20 and p3["ord_ic_solves_total"] == 40 and p3["ord_ic_solves_verified"] == 40, "p3 ord IC != 40/40"),
        (p3["ord_ic_s3_relations_total"] > 3000 and p3["ord_ic_s3_relations_verified"] == p3["ord_ic_s3_relations_total"], "p3 S3 verify mismatch"),
        (p3["all_ic_curves_lose_to_rho"] is True and p3["min_ic_over_rho_ops_ratio"] > 10.0, "p3 IC did not lose 20/20 to rho"),
        (p3["ols_ord_ic"]["slope"] >= 0.65, "p3 alpha_ord_ic < 0.65"),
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
        and "zero sorry" not in ln.lower()
        and "0 sorry" not in ln.lower()
        and "zero axiom" not in ln.lower()
        and "zero native_decide" not in ln.lower()
        and "#print axioms" not in ln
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
                    f"Wave 79C verified: P1 20 E_0 curves (2560/2560 quat+anticomm+norm, 640/640 F_p3, "
                    f"1280/1280 nondeg pairing, 80/80 Z[i] MOV alpha={p1['ols_ss_mov']['slope']:.4f} "
                    f"beating E_0 rho {p1['mov_speedup_vs_ss_rho_20b']:.2f}x at 20b), "
                    f"P2 28 primes 112/112 KLPT Cornacchia (mean={p2['mean_trials']:.2f}, max={p2['max_trials']}<=50, "
                    f"896/896 E_0 deg verified), "
                    f"P3 40 cold ordinary curves (|D_E| slope={p3['ols_log2_de_vs_p']['slope']:.4f}, "
                    f"0/{p3['below_wall_targets_checked']} below |D_E|/4, 0/160 smooth rank-2, "
                    f"2560/2560 Frob fixed, 0/40 distortion, 1280/1280 Weil==1, "
                    f"160/160 rho alpha={p3['ols_ord_rho']['slope']:.4f} beating 40/40 m=2 S_3 IC "
                    f"alpha={p3['ols_ord_ic']['slope']:.4f} on 20/20 curves), "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
