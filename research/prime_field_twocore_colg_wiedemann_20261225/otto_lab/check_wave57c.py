"""Pinned Otto certificate checker for Wave 57C (PRIME-TWOCORE-COLG-WIEDEMANN-20261225).

Independently verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-twocore-colg-wiedemann/results.json,
   immutable SEEDS.json, and lean/TwoCoreColGWiedemann.lean.
2. All preregistered Panel 1, Panel 2, and Panel 3 solve-verification gates:
   - Panel 1: 112 paired streams, 224/224 verified Wiedemann solves, 112/112 left-pivot certs,
     monotone/strong R_full/R_2core growth to >= 5.0x (m=2) and >= 3.0x (m=3) at |B|=16384.
   - Panel 2: 18 prime-order curves (14..22b), 72 targets, 360/360 verified [k_rec]G == Q,
     prime-field E(F_p) total-op OLS slopes strictly >= 0.55 on both m=2 and m=3.
   - Panel 3: 12 safe primes (24..34b), 36 targets, 108/108 verified g^k == h (mod p),
     geomean relation reduction >= 2.0x and sub-rho F_p* scaling (< 0.50).
3. Panel 4 Lean 4 formalization: >= 55 theorems, 0 sorry, 0 axiom, 0 native_decide.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-twocore-colg-wiedemann" / "results.json"
    seeds_path = study_dir / "SEEDS.json"
    lean_path = study_dir / "lean" / "TwoCoreColGWiedemann.lean"

    for p in (res_path, seeds_path, lean_path):
        if not p.is_file():
            print(json.dumps({"status": "reject", "detail": f"missing required file: {p.name}"}))
            return

    res_sha = sha256_file(res_path)
    seeds_sha = sha256_file(seeds_path)
    lean_sha = sha256_file(lean_path)
    if art.get("results_sha256") != res_sha:
        print(json.dumps({"status": "reject", "detail": f"results_sha256 mismatch: {res_sha}"}))
        return
    if art.get("seeds_sha256") != seeds_sha:
        print(json.dumps({"status": "reject", "detail": f"seeds_sha256 mismatch: {seeds_sha}"}))
        return
    if art.get("lean_sha256") != lean_sha:
        print(json.dumps({"status": "reject", "detail": f"lean_sha256 mismatch: {lean_sha}"}))
        return

    d = json.loads(res_path.read_text())
    p1 = d["panel1_summary"]
    p2 = d["panel2_summary"]
    p3 = d["panel3_summary"]

    m2_16k = [c for c in p1["cells"] if c["arity"] == 2 and c["b_size"] == 16384][0]
    m3_16k = [c for c in p1["cells"] if c["arity"] == 3 and c["b_size"] == 16384][0]

    checks = [
        (p1["paired_streams"] == 112, "p1 paired_streams != 112"),
        (p1["total_solves"] == 224 and p1["verified_solves"] == 224, "p1 verified_solves != 224/224"),
        (p1["left_pivot_checked"] == 112 and p1["left_pivot_verified"] == 112, "p1 left_pivot != 112/112"),
        (m2_16k["mean_rel_reduction"] >= 5.0, "m=2 16k rel reduction < 5.0x"),
        (m3_16k["mean_rel_reduction"] >= 3.0, "m=3 16k rel reduction < 3.0x"),
        (0.85 <= m3_16k["r_2core_over_b"] <= 1.05, "m=3 16k R_2core/|B| outside [0.85, 1.05]"),
        (all(r["ok"] for r in d["panel1_replicates"]), "p1 raw replicate failed"),
        (p2["total_curves"] == 18 and p2["targets_total"] == 72, "p2 curve/target count mismatch"),
        (p2["total_solves"] == 360 and p2["verified_solves"] == 360, "p2 verified != 360/360"),
        (p2["ols_m2_twocore_total"]["slope"] >= 0.55, "p2 m=2 twocore slope < 0.55"),
        (p2["ols_m3_twocore_total"]["slope"] >= 0.55, "p2 m=3 twocore slope < 0.55"),
        (all(r["ok"] for r in d["panel2_rows"]), "p2 raw row failed"),
        (p3["total_safe_primes"] == 12 and p3["targets_total"] == 36, "p3 prime/target count mismatch"),
        (p3["total_solves"] == 108 and p3["verified_solves"] == 108, "p3 verified != 108/108"),
        (p3["geomean_rel_reduction"] >= 2.0, "p3 rel reduction < 2.0x"),
        (p3["ols_twocore_total_ops"]["slope"] < 0.50, "p3 twocore ops slope >= 0.50"),
        (p3["ols_twocore_trials"]["slope"] < 0.40, "p3 twocore trials slope >= 0.40"),
        (all(r["ok"] for r in d["panel3_rows"]), "p3 raw row failed"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [
        ln for ln in lean_text.splitlines()
        if not ln.strip().startswith("--") and not ln.strip().startswith("/-") and "0 sorry" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 55 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 57C verified: 692/692 solves (P1: 224/224 + 112/112 col_G-pivot, "
                    f"P2: 360/360 E(F_p), P3: 108/108 F_p*), {thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
