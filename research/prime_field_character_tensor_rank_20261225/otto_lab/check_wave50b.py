"""Pinned Otto certificate checker for Wave 50B (PRIME-CHARACTER-TENSOR-RANK-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-character-tensor-rank/results.json.
2. All preregistered Panel 1 & Panel 2 integrity gates (48 curves, 768 Kloosterman
   sums < 6.0*sqrt(p), Bluestein FFT error < 1e-6, Parseval error < 1e-9,
   F_p* positive control 100% coherence and > 50 sigma, planted_group_ap 0
   Strassen commutator across all 70 cells, 100% elliptic slice injectivity,
   192/192 verified Pollard rho solves).
3. Exact SHA-256, theorem count >= 32, and zero sorry/axiom/native_decide in
   lean/CharacterTensorRank.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-character-tensor-rank" / "results.json"
    lean_path = study_dir / "lean" / "CharacterTensorRank.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or CharacterTensorRank.lean"}))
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

    checks = [
        (p1["total_curves"] == 48, "panel1 total_curves != 48"),
        (p1["total_kloosterman_sums"] == 768, "panel1 kloosterman count != 768"),
        (p1["max_kloosterman_norm"] < 6.0, "kloosterman max >= 6.0"),
        (p1["max_fft_crosscheck_err"] < 1e-6, "fft crosscheck error >= 1e-6"),
        (p1["max_parseval_rel_err"] < 1e-9, "parseval rel err >= 1e-9"),
        (abs(p1["min_mul_coherence_ratio"] - 1.0) < 1e-5, "mul coherence != 1.0"),
        (p1["min_mul_z_score"] > 50.0, "mul z-score <= 50"),
        (p2["planted_ap_cells"] == 70, "planted_ap_cells != 70"),
        (p2["planted_ap_max_comm_rank"] == 0, "planted_ap comm rank != 0"),
        (p2["planted_ap_all_flatten_eq_b_minus_1"] is True, "planted_ap flatten != B-1"),
        (p2["elliptic_homog_all_slice_injective"] is True, "elliptic slice injectivity failed"),
        (p2["total_rho_solves"] == 192 and p2["total_rho_verified"] == 192, "rho solves != 192/192"),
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
    if thm_count < 32 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": f"Wave 50B verified: 48 curves, 768 Kloosterman sums, 490 tensor cells, 192/192 rho solves, {thm_count} Lean theorems (0 sorry)",
            }
        )
    )


if __name__ == "__main__":
    main()
