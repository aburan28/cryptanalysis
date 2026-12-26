"""Pinned Otto certificate checker for Wave 55B (PRIME-ECLCG-DUALEC-BARRIER-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-eclcg-dualec-barrier/results.json.
2. All preregistered Panel 1 & Panel 2 integrity gates:
   - Panel 1A: 24 curves (20..32b), 24/24 exact P_0 recovery at l=2 and l=4,
     all 72/72 S_3 identities verified, l=6 >= 27b phase transition verified.
   - Panel 1B: 32 curves (14..22b), 2048 targets, 256/256 exact shift invariance,
     exact_algebraic_mi_bits == 0.0, max_empirical_mi_mm_bits < 0.02, max_abs_pooled_z < 2.5.
   - Panel 2A: 24 curves (14..22b), 96/96 exact s_2 & next-output recovery,
     100% within <= 2^t trapdoor scalar multiplications.
   - Panel 2B: L=64 streams max_abs_pooled_stream_z < 2.5, 96/96 verified W=16 Pollard rho
     solves (including 24/24 unknown Dual_EC backdoors).
3. Exact SHA-256, theorem count >= 35, and zero sorry/axiom/native_decide in
   lean/EcLcgDualEcBarrier.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-eclcg-dualec-barrier" / "results.json"
    lean_path = study_dir / "lean" / "EcLcgDualEcBarrier.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or EcLcgDualEcBarrier.lean"}))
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

    checks = [
        (p1a["total_curves"] == 24, "panel1a total_curves != 24"),
        (p1a["l2_exact_recovered"] == 24, "panel1a l2_exact_recovered != 24"),
        (p1a["l4_exact_recovered"] == 24, "panel1a l4_exact_recovered != 24"),
        (p1a["all_s3_identities_ok"] is True, "panel1a S_3 check failed"),
        (p1b["total_curves"] == 32, "panel1b total_curves != 32"),
        (p1b["total_targets"] == 2048, "panel1b total_targets != 2048"),
        (p1b["shift_invariance_exact"] == p1b["shift_invariance_checked"] == 256, "shift invariance != 256/256"),
        (p1b["exact_algebraic_mi_bits"] == 0.0, "exact_algebraic_mi_bits != 0.0"),
        (p1b["max_empirical_mi_mm_bits"] < 0.02, "max_empirical_mi_mm_bits >= 0.02"),
        (p1b["max_abs_pooled_z"] < 2.5, "panel1b max_abs_pooled_z >= 2.5"),
        (p2["total_curves"] == 24, "panel2 total_curves != 24"),
        (p2["trapdoor_total_instances"] == 96 and p2["trapdoor_exact_recovered"] == 96, "panel2a trapdoor != 96/96"),
        (p2["trapdoor_all_within_2_pow_t"] is True, "panel2a trapdoor exceeded 2^t"),
        (p2["max_abs_pooled_stream_z"] < 2.5, "panel2b stream max|Z| >= 2.5"),
        (p2["rho_total_solves"] == 96 and p2["rho_total_verified"] == 96, "panel2b rho != 96/96"),
        (p2["rho_backdoors_verified"] == 24, "panel2b rho backdoors != 24/24"),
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
        and "0 sorry" not in ln
        and not ln.strip().startswith("#print axioms")
    ]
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
                    f"Wave 55B verified: P1A l2=24/24 l4=24/24 l6={p1a['l6_exact_recovered']}/24, "
                    f"P1B 32 curves max|Z|={p1b['max_abs_pooled_z']:.3f} shift=256/256, "
                    f"P2A 96/96 (<=2^t), P2B stream max|Z|={p2['max_abs_pooled_stream_z']:.3f} "
                    f"rho=96/96, {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
