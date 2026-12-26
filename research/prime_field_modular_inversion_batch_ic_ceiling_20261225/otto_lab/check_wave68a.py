"""Pinned Otto certificate checker for Wave 68A (PRIME-MODULAR-INVERSION-BATCH-IC-CEILING-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-modular-inversion-batch-ic-ceiling/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - 100.0% Montgomery u64 REDC field (30,000/30,000) and curve (14,400/14,400) parity across 12 curves.
   - 100.0% B-way simultaneous batch-inversion parity (40,320/40,320), exact 1 + 3*(B-1) formula on all batches,
     and B = 64 wall-time speedup >= 5.0x.
   - 352/352 (100.0%) cold ECDLP solves verified [k_rec]G == Q across 20 prime-order curves (12..24b).
   - Positive control: engineered_ic_m2 beats naive_ic_m2 by >= 4.0x ops30 and >= 15.0x finv at 18..20b.
   - Matched engineered_rho_batch64_neg beats naive_rho_affine by >= 5.0x ops30 (16..24b), uses strictly
     constant O(1) RAM (< 32 KiB, min == max), and beats BOTH engineered_ic_m2 (>= 8.0x) and
     engineered_ic_m3 (>= 20.0x) in ops30 at 20b.
   - Panel 3 calibrated crossover ceiling: at K = 10^6, log2 N_0 <= 125b (alpha = 2/3) and <= 85b (alpha = 3/4),
     and at K = 1, 256b log2 disadvantage > 40b (m = 2) and > 60b (m = 3).
3. Exact SHA-256, theorem count >= 65, and zero sorry/axiom/native_decide in
   lean/ModularInversionBatchIcCeiling.lean.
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
        / "20261225-prime-modular-inversion-batch-ic-ceiling"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "ModularInversionBatchIcCeiling.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or ModularInversionBatchIcCeiling.lean",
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
    p1 = d["panel1"]
    p2 = d["panel2_summary"]
    p3 = d["panel3_crossover"]

    b64 = [r for r in p1["batch_rows"] if r["batch_size"] == 64][0]
    total_batch_inv = sum(r["total_inversions"] for r in p1["batch_rows"])
    total_batch_ok = sum(r["parity_matches"] for r in p1["batch_rows"])
    all_formula_ok = all(r["exact_formula_matches"] == 384 for r in p1["batch_rows"])

    p3_by = {(r["model"], int(r["extra_speedup_k"])): r for r in p3["rows"]}
    m2_k1 = p3_by[("engineered_ic_m2_ideal_2_3", 1)]
    m3_k1 = p3_by[("engineered_ic_m3_ideal_3_4", 1)]
    m2_k1e6 = p3_by[("engineered_ic_m2_ideal_2_3", 1000000)]
    m3_k1e6 = p3_by[("engineered_ic_m3_ideal_3_4", 1000000)]

    checks = [
        (p1["curves_tested"] == 12, "panel1 curves != 12"),
        (
            p1["field_ops_tested"] == 30000 and p1["field_ops_matched"] == 30000,
            "panel1 field parity != 30000/30000",
        ),
        (
            p1["curve_ops_tested"] == 14400 and p1["curve_ops_matched"] == 14400,
            "panel1 curve parity != 14400/14400",
        ),
        (
            total_batch_inv == 40320 and total_batch_ok == 40320 and all_formula_ok,
            "panel1 batch inv parity/formula failed",
        ),
        (b64["wall_speedup_vs_naive"] >= 5.0, "panel1 B=64 wall speedup < 5.0x"),
        (
            p2["total_solves"] == 352 and p2["total_verified"] == 352,
            "panel2 verified solves != 352/352",
        ),
        (p2["ic2_speedup_ops30_18_20b"] >= 4.0, "ic2 ops30 speedup < 4.0x"),
        (p2["ic2_speedup_finv_18_20b"] >= 15.0, "ic2 finv speedup < 15.0x"),
        (p2["rho_speedup_ops30_16_24b"] >= 5.0, "rho ops30 speedup < 5.0x"),
        (
            p2["rho_eng_min_ram_bytes"] == p2["rho_eng_max_ram_bytes"]
            and p2["rho_eng_max_ram_bytes"] < 32768,
            "rho_eng RAM not constant O(1) < 32 KiB",
        ),
        (p2["gap_ic2_vs_rho_ops30_20b"] >= 8.0, "20b ic2/rho ops30 gap < 8.0x"),
        (p2["gap_ic3_vs_rho_ops30_20b"] >= 20.0, "20b ic3/rho ops30 gap < 20.0x"),
        (m2_k1["log2_gap_256b"] > 40.0, "m2 K=1 256b gap <= 40b"),
        (m3_k1["log2_gap_256b"] > 60.0, "m3 K=1 256b gap <= 60b"),
        (m2_k1e6["crossover_bits_n0"] <= 125.0, "m2 K=1e6 crossover > 125b"),
        (m3_k1e6["crossover_bits_n0"] <= 85.0, "m3 K=1e6 crossover > 85b"),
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
        and "0 custom axioms" not in ln
        and "sorryAx" not in ln
        and "custom axioms" not in ln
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
                    f"Wave 68A verified: P1 100.0% parity (B=64 {b64['wall_speedup_vs_naive']:.2f}x wall), "
                    f"P2 352/352 verified (IC2 {p2['ic2_speedup_ops30_18_20b']:.2f}x ops30 / {p2['ic2_speedup_finv_18_20b']:.1f}x finv vs naive; "
                    f"20b gap IC2/Rho={p2['gap_ic2_vs_rho_ops30_20b']:.2f}x, IC3/Rho={p2['gap_ic3_vs_rho_ops30_20b']:.2f}x; "
                    f"Rho RAM={p2['rho_eng_max_ram_bytes']} B), "
                    f"P3 K=1e6 N0={m2_k1e6['crossover_bits_n0']:.2f}b (a=2/3) / {m3_k1e6['crossover_bits_n0']:.2f}b (a=3/4), "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
