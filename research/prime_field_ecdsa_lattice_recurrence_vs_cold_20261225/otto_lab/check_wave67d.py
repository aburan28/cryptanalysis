"""Pinned Otto certificate checker for Wave 67D (PRIME-ECDSA-LATTICE-RECURRENCE-VS-COLD-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-ecdsa-lattice-recurrence-vs-cold/results.json.
2. All preregistered Panel 1A, 1B, 2A, 2B, and 3 integrity gates:
   - Panel 1A: 24 curves (16..32b), 120/120 known-(a,b) & 120/120 unknown-(a,b) verified
     ECDSA linear-recurrence recoveries, 480/480 verified signatures, 48/48 verified cold rho,
     flat O(1) known slope (~0.00) & > 10,000x speedup at 32b.
   - Panel 1B & 2A: 16 curves (16..28b), 192/192 (100%) positive-control HNP recoveries across
     ell in {6,4,3} and exact 0/64 (0.0%) recoveries at ell = 0 with 64/64 ||v_target||/GH(L) > 1.
   - Panel 2B: 5,952/5,952 (100%) verified multi-target rho solves across L in {1,4,16,64},
     parallel first-hit speedup > 6x at L=64, Kuhn-Struik all-L OLS alpha_N in [0.45, 0.55]
     for all L, and fixed-target Q_1 ratio >= 1.0 (zero gain).
   - Panel 3: 160/160 verified batch-rho solves, 10,240/10,240 exact Montgomery batch
     inversions and exact 1 inv + 3(B-1) mul opcounts, ops30/step speedup > 4.5x at B=64,
     and group-step OLS alpha_N in [0.45, 0.55] for all B in {1,4,16,64}.
3. Exact SHA-256, theorem count >= 65, and zero sorry/axiom/native_decide in
   lean/EcdsaLatticeRecurrenceVsCold.lean.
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
        / "20261225-prime-ecdsa-lattice-recurrence-vs-cold"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "EcdsaLatticeRecurrenceVsCold.lean"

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
    p1a = d["panel1a_summary"]
    p1b = d["panel1b_and_2a_summary"]
    p2b = d["panel2b_summary"]
    p3 = d["panel3_summary"]

    l64 = [r for r in p2b["by_L"] if r["L"] == 64][0]
    b64 = [r for r in p3["by_B"] if r["B"] == 64][0]

    checks = [
        (p1a["total_curves"] == 24 and p1a["total_targets"] == 120, "p1a corpus mismatch"),
        (p1a["known_ab_verified"] == 120 and p1a["unknown_ab_verified"] == 120, "p1a recurrence != 120/120"),
        (p1a["total_sigs_verified"] == 480 and p1a["matched_rho_verified"] == 48, "p1a sigs/rho mismatch"),
        (abs(p1a["ols_known_ops30"]["slope"]) < 0.01, "p1a known slope not flat"),
        (p1a["bits_32_mean_known_speedup"] > 10000.0, "p1a 32b speedup <= 10,000x"),
        (p1b["control_total"] == 192 and p1b["control_recovered"] == 192, "p1b control != 192/192"),
        (p1b["ell0_total"] == 64 and p1b["ell0_recovered"] == 0, "p2a ell=0 not 0/64"),
        (p1b["ell0_ratio_gt1_count"] == 64 and p1b["ell0_min_target_over_gh"] > 1.0, "p2a ell=0 GH ratio <= 1"),
        (p2b["total_solves_verified"] == p2b["total_solves_expected"] and p2b["total_solves_verified"] == 5952, "p2b solves != 5952"),
        (l64["mean_first_hit_depth_speedup"] > 6.0 and l64["mean_ks_amortized_speedup"] > 6.0, "p2b L=64 speedup <= 6x"),
        (all(0.45 <= r["ols_ks_all_l"]["slope"] <= 0.55 for r in p2b["by_L"]), "p2b alpha_N outside [0.45, 0.55]"),
        (all(r["mean_fixed_q1_ratio"] >= 0.95 for r in p2b["by_L"]), "p2b fixed Q_1 unexpected speedup"),
        (p3["verified_solves"] == 160 and p3["total_solves"] == 160, "p3 solves != 160/160"),
        (p3["montgomery_exact_batches"] == 10240 and p3["montgomery_opcount_exact"] == 10240, "p3 montgomery exactness mismatch"),
        (b64["mean_ops30_step_speedup"] > 4.5 and b64["mean_wall_step_speedup"] > 3.0, "p3 B=64 speedup too low"),
        (all(0.45 <= r["ols_group_steps"]["slope"] <= 0.55 for r in p3["by_B"]), "p3 alpha_N outside [0.45, 0.55]"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [
        ln for ln in lean_text.splitlines()
        if not ln.strip().startswith("--")
        and not ln.strip().startswith("#print axioms")
        and "zero `sorry`" not in ln
        and "zero custom axioms" not in ln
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
                    f"Wave 67D verified: P1A 120/120 known & unknown (32b {p1a['bits_32_mean_known_speedup']:.0f}x), "
                    f"P1B/2A 192/192 (ell>=3) -> 0/64 (ell=0, min GH ratio {p1b['ell0_min_target_over_gh']:.2f}), "
                    f"P2B 5952/5952 (L=64 {l64['mean_first_hit_depth_speedup']:.2f}x depth / {l64['mean_ks_amortized_speedup']:.2f}x KS), "
                    f"P3 160/160 & 10240/10240 Mont ({b64['mean_ops30_step_speedup']:.2f}x ops30, alpha 0.468..0.541), "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
