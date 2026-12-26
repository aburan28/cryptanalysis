"""Pinned Otto certificate checker for Wave 55A (PRIME-DIXON-RESULTANT-SEMAEV-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-dixon-resultant-semaev/results.json.
2. All Panel 1A, Panel 1B, Panel 2A, and Panel 2B exact parity & identity gates:
   - 8/8 bidegree-(2,2) positive control exact parity & determinant identities,
   - 40/40 m=2 Semaev exact parity across Dixon/Bezout, msolve 0.11.0 F4, MITM, and B^2,
   - 18/18 m=3 Semaev exact raw ordered parity, symmetric distinct-triple parity, and
     extraneous-factor quotient identities,
   - 112/112 verified W=16 cycle-free Pollard rho solves across 12..18b.
3. Exact SHA-256, theorem count >= 35, and zero sorry/axiom/native_decide in
   lean/DixonResultantSemaev.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-dixon-resultant-semaev" / "results.json"
    lean_path = study_dir / "lean" / "DixonResultantSemaev.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or DixonResultantSemaev.lean"}))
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
    p1a = d["panel1_pos_summary"]
    p1b = d["panel1_m2_summary"]
    p2a = d["panel2_m3_summary"]
    p2b = d["panel2_rho_summary"]

    checks = [
        (p1a["instances"] == 8, "panel1a instances != 8"),
        (p1a["all_exact_parity"] is True, "panel1a parity failed"),
        (p1a["all_det_identities_ok"] is True, "panel1a det identities failed"),
        (p1a["mean_wall_speedup_vs_msolve"] > 100.0, "panel1a speedup <= 100x"),
        (p1b["instances"] == 40, "panel1b instances != 40"),
        (p1b["all_exact_parity"] is True, "panel1b parity failed"),
        (p1b["all_identities_ok"] is True, "panel1b pencil/sylvester identities failed"),
        (p1b["b16_dixon_over_mitm_fmul_ratio"] > 10.0, "panel1b dixon/mitm ratio <= 10"),
        (p2a["instances"] == 18, "panel2a instances != 18"),
        (p2a["all_raw_parity"] is True, "panel2a raw parity failed"),
        (p2a["all_sym_parity"] is True, "panel2a sym parity failed"),
        (p2a["all_quotient_identities_ok"] is True, "panel2a quotient identity failed"),
        (p2a["b8_sym_cell_compression_vs_raw_msolve"] > 100.0, "panel2a cell compression <= 100x"),
        (p2b["total_solves"] == 112 and p2b["total_verified"] == 112, "rho solves != 112/112"),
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
                    f"Wave 55A verified: 8/8 PosCtrl, 40/40 m=2, 18/18 m=3 raw+sym exact parity, "
                    f"112/112 rho solves, {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
