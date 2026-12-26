"""Pinned Otto V0 certificate checker for Wave 100C
(PRIME-QUANTUM-PERIOD-FINDING-SHOR-SIMON-CLASSICAL-SIM-EC-20261225, EXP-PQPF-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-quantum-period-finding-classical-sim-ec/results.json.
2. Exact SHA-256, public theorem count >= 150, and zero sorry/axiom/native_decide in
   lean/QuantumPeriodFindingClassicalSimEcWall.lean.
3. All preregistered Panel 1A, 1B, 2, 3A, 3B, and 4 integrity gates.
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
        / "20261225-prime-quantum-period-finding-classical-sim-ec"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "QuantumPeriodFindingClassicalSimEcWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or QuantumPeriodFindingClassicalSimEcWall.lean",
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
    p1a = d["panel1a_summary"]
    p1b = d["panel1b_summary"]
    p2 = d["panel2_summary"]
    p3a = d["panel3a_summary"]
    p3b = d["panel3b_summary"]
    p3b_ctrl = d["panel3b_controls"]
    p4 = d["panel4_summary"]

    checks = [
        (p1a["total_instances"] == 32 and p1a["verified_count"] == 32, "Simon verified != 32/32"),
        (p1a["classical_verified_count"] == 32, "Simon classical verified != 32/32"),
        (p1a["quantum_query_ols_in_n"] < 0.35, "Simon quantum OLS >= 0.35"),
        (p1a["max_off_ortho_prob"] < 1e-12, "Simon off-ortho prob >= 1e-12"),
        (p1b["total_curves"] == 16 and p1b["verified_count"] == 16, "Shor 2D-QFT != 16/16"),
        (p1b["max_ridge_prob_err"] < 1e-12, "Shor ridge prob err >= 1e-12"),
        (p1b["max_offridge_prob"] < 1e-12, "Shor off-ridge prob >= 1e-12"),
        (p2["dft_total"] == 16 and p2["dft_verified"] == 16, "Full DFT != 16/16"),
        (abs(p2["dft_oracle_ols"] - 2.0) < 1e-3, "Full DFT oracle OLS != 2.0"),
        (p2["linear_total"] == 24 and p2["linear_verified"] == 24, "Linear phase != 24/24"),
        (abs(p2["linear_query_ols"]) < 1e-6, "Linear phase OLS != 0.0"),
        (p3a["total_curves"] == 28, "Panel 3A curves != 28"),
        (p3a["max_cf_fiber_snr_dev"] < 1e-12, "Collision-free fiber |SNR - 1| >= 1e-12"),
        (p3a["incoh_cf_solved_count"] == 0, "Collision-free sub-birthday solves != 0"),
        (p3a["coord_solved_count"] == 0, "Coord-weighted sub-birthday solves != 0"),
        (p3b["total_curves"] == 16 and p3b["full_rank_count"] == 16, "MPS full rank != 16/16"),
        (p3b["any_exceeds_ey_bound"] == 0, "MPS curve exceeded chi/N bound"),
        (abs(p3b["min_entropy_ratio"] - 1.0) < 1e-9, "S_vN/log2(N) != 1.0"),
        (all(c["passed"] for c in p3b_ctrl), "Panel 3B low-rank control failed"),
        (p4["total_curves"] == 28 and p4["total_targets"] == 112 and p4["total_verified"] == 112, "Rho != 112/112"),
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
        and "no custom axioms" not in ln
        and "no native_decide" not in ln
        and "standard axioms" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 150 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 100C verified: Simon 32/32 (OLS {p1a['quantum_query_ols_in_n']:.3f} vs {p1a['classical_query_ols_in_n']:.3f}), "
                    f"Shor 2D-QFT 16/16 (off-ridge <= {p1b['max_offridge_prob']:.2e}), FullDFT 16/16 (OLS {p2['dft_oracle_ols']:.2f}), "
                    f"LinPhase 24/24 (OLS 0.00), SubBday {p3a['collision_free_runs']}/28 cf (max|SNR-1|={p3a['max_cf_fiber_snr_dev']:.1e}, 0 solves), "
                    f"MPS chi=N 16/16 (S_vN/log2N={p3b['min_entropy_ratio']:.6f}), Rho 112/112 (OLS {p4['rho_ops_ols']:.3f}), "
                    f"{thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
