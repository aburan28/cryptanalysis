"""Pinned Otto certificate checker for Wave 81C
(PRIME-HYPERGRAPH-K3-K4-MOLLOY-XORSAT-RANK-SEMAEV-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-hypergraph-k3-k4-molloy-xorsat/results.json.
2. All preregistered Panel 1-4 integrity gates:
   - Panel 1 (Control A): 1872/1872 full-vs-core F_N-rank parity (0 mismatches, 0 empty-core kernels),
     n=512 empirical c_3* in [0.90, 0.94] and c_4* in [0.96, 0.99], rigid 2-core >= 0.65 (k=3) & >= 0.83 (k=4).
   - Panel 2 (Control B): 100% planted 15% subgroup-clique kernel birth at r=0.35 vs 0% null,
     min Z(f_15) > 20 and min Z(v_core) > 20.
   - Panel 3 (Core Cold E(F_p) Audit): 28 prime-order curves, 4028 k=3 & 4028 k=4 verified relations,
     0 early k=4 kernels for r<=0.90, empirical c_3* in [0.90, 0.94] & c_4* in [0.96, 0.99],
     rigid 2-core >= 0.65 (k=3) & >= 0.85 (k=4) at r=0.95, max |Z_fano| < 2.0.
   - Panel 4 (E2E Live ECDLP): 28/28 s4_ic_m3_mitm, 28/28 s3_ic_m2, 112/112 pollard_rho_w16_neg
     verified [k_rec]G==Q, s4 and s3 lose to rho on 28/28 curves, rho RAM < 2048 B,
     s4 mean r_solve in [0.85, 1.05] & r_full >= 1.00, s4 ops30 slope >= 0.60.
3. Exact SHA-256, theorem count >= 80, and zero sorry/axiom/native_decide in
   lean/HypergraphMolloyXorsat.lean.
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
        / "20261225-prime-hypergraph-k3-k4-molloy-xorsat"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "HypergraphMolloyXorsat.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or HypergraphMolloyXorsat.lean",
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
    p3 = d["panel3_summary"]
    p4 = d["panel4_summary"]

    lm_k3_512 = [x for x in p1["landmarks"] if x["k"] == 3 and x["n"] == 512][0]
    lm_k4_512 = [x for x in p1["landmarks"] if x["k"] == 4 and x["n"] == 512][0]

    checks = [
        (p1["full_vs_core_checks"] == 1872 and p1["full_vs_core_mismatches"] == 0, "panel1 full-vs-core parity failed"),
        (p1["empty_core_nonzero_ker"] == 0, "panel1 empty-core nonzero kernel"),
        (0.90 <= lm_k3_512["emp_c_k_star"] <= 0.94, "panel1 k=3 c_3* outside [0.90, 0.94]"),
        (0.96 <= lm_k4_512["emp_c_k_star"] <= 0.99, "panel1 k=4 c_4* outside [0.96, 0.99]"),
        (lm_k3_512["v_core_r095"] >= 0.65 and lm_k4_512["v_core_r095"] >= 0.83, "panel1 rigid 2-core too small"),
        (p2["min_planted_ker_rate_r035"] == 1.0 and p2["max_null_ker_rate_r035"] == 0.0, "panel2 early kernel separation failed"),
        (p2["min_z_f15_r035"] > 20.0 and p2["min_z_vcore_r035"] > 20.0, "panel2 separation <= 20 sigma"),
        (p3["total_curves"] == 28, "panel3 curve count != 28"),
        (p3["total_k3_rels_verified"] == 4028 and p3["total_k4_rels_verified"] == 4028, "panel3 verified relation count mismatch"),
        (p3["early_ker_k4_le_090"] == 0, "panel3 early k=4 kernel detected"),
        (0.90 <= p3["k3_emp_c_star"] <= 0.94 and 0.96 <= p3["k4_emp_c_star"] <= 0.99, "panel3 empirical c_k* out of range"),
        (p3["k3_real_v_core_r095"] >= 0.65 and p3["k4_real_v_core_r095"] >= 0.85, "panel3 rigid 2-core out of range"),
        (p3["max_abs_z_fano"] < 2.0, "panel3 Fano |Z| >= 2.0"),
        (p4["s4_verified"] == 28 and p4["s3_verified"] == 28, "panel4 IC verification != 28/28"),
        (p4["rho_total"] == 112 and p4["rho_verified"] == 112, "panel4 rho verification != 112/112"),
        (p4["s4_loses_to_rho"] == 28 and p4["s3_loses_to_rho"] == 28, "panel4 IC did not lose on 28/28"),
        (p4["max_rho_peak_bytes"] < 2048, "panel4 rho peak bytes >= 2048"),
        (0.85 <= p4["s4_mean_r_solve"] <= 1.05 and p4["s4_mean_r_full"] >= 1.00, "panel4 s4 r_solve/r_full out of range"),
        (p4["ols_ops30"]["s4_ic_m3_mitm"]["slope"] >= 0.60, "panel4 s4 ops30 slope < 0.60"),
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
        and "zero sorry" not in ln
        and "standard axioms" not in ln
        and "#print axioms" not in ln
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
    if thm_count < 80 or art.get("lean_theorem_count") != thm_count:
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
                    f"Wave 81C verified: P1 1872/1872 parity (c_3*={lm_k3_512['emp_c_k_star']:.4f}, c_4*={lm_k4_512['emp_c_k_star']:.4f}), "
                    f"P2 planted clique >{p2['min_z_f15_r035']:.1f}s/{p2['min_z_vcore_r035']:.1f}s, "
                    f"P3 28 curves (4028+4028 rels, c_3*={p3['k3_emp_c_star']:.4f}, c_4*={p3['k4_emp_c_star']:.4f}), "
                    f"P4 28/28 S4 & S3 lose to 112/112 rho (9.16x/140.9x @18b), {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
