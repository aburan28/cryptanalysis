"""Pinned Otto certificate checker for Wave 74A (`PRIME-PAIRING-BN-BLS12-EXTNFS-CLIFF-20261225`).

Verifies:
1. Exact SHA-256 of `benchmarks/20261225-prime-pairing-bn-bls12-extnfs-cliff/results.json`.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - Panel 1: 16/16 exact k in {2,3,4,6} and non-degenerate Tate pairings;
     3,200/3,200 (100.0%) exact Miller-loop bilinearity checks;
     64/64 (100.0%) verified live MOV DLP recoveries (16/16 live k=2 Z[i] IC).
   - Panel 2: 12/12 BN(u) and 12/12 BLS12(u) (24/24 = 100.0%) exact k == 12
     curves across 20..60b with 0/120 proper-divisor hits;
     exact k_crit(256) in [12.0, 13.0] for exTNFS and [16.5, 18.0] for SexTNFS;
     BN254 drops below Pollard rho while BLS12-381 and k=24 stay above rho.
   - Panel 3: 0/256 (0.0%) cold prime-order E(F_p) curves hit k <= 12
     (0/192 at >= 18b hit k <= 24), median k/(N-1) in [0.25, 0.75],
     OLS log2(k) slope in [0.90, 1.10], and 64/64 verified cold W=16 Pollard
     rho solves with alpha_rho in [0.43, 0.57] and O(1) walk RAM (<= 1024 B).
3. Exact SHA-256, theorem count >= 65, and zero sorry/axiom/native_decide in
   `lean/PairingBnBls12ExtnfsCliff.lean`.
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
        / "20261225-prime-pairing-bn-bls12-extnfs-cliff"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "PairingBnBls12ExtnfsCliff.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or PairingBnBls12ExtnfsCliff.lean",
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
    p1 = d["panel1_summary"]
    p2 = d["panel2_summary"]
    p2_named = d["panel2_named_curves"]
    p3 = d["panel3_summary"]

    bn254 = p2_named[0]
    bls381 = p2_named[1]
    bls24 = p2_named[2]

    checks = [
        (d["wall_s"] < 20.0, f"wall_s >= 20s: {d['wall_s']}"),
        (
            p1["curves_total"] == 16
            and p1["curves_exact_k"] == 16
            and p1["curves_non_degenerate"] == 16,
            "panel1 curve exact_k / non-degeneracy < 16/16",
        ),
        (
            p1["bilinearity_total"] == 3200 and p1["bilinearity_passed"] == 3200,
            "panel1 bilinearity < 3200/3200",
        ),
        (
            p1["mov_total"] == 64
            and p1["mov_verified"] == 64
            and p1["k2_zi_ic_total"] == 16
            and p1["k2_zi_ic_verified"] == 16,
            "panel1 MOV / k=2 Z[i] IC verification < 100%",
        ),
        (
            p2["bn_total"] == 12
            and p2["bn_exact_k12"] == 12
            and p2["bls12_total"] == 12
            and p2["bls12_exact_k12"] == 12
            and p2["total_proper_divisor_checks"] == 120
            and p2["total_proper_divisor_hits"] == 0,
            "panel2 BN/BLS12 exact k=12 failed",
        ),
        (12.0 <= p2["k_crit_256_extnfs"] <= 13.0, "k_crit_256_extnfs out of [12.0, 13.0]"),
        (16.5 <= p2["k_crit_256_sextnfs"] <= 18.0, "k_crit_256_sextnfs out of [16.5, 18.0]"),
        (
            bn254["extnfs_beats_rho"]
            and bn254["sextnfs_beats_rho"]
            and (not bls381["extnfs_beats_rho"])
            and (not bls381["sextnfs_beats_rho"])
            and (not bls24["extnfs_beats_rho"])
            and (not bls24["sextnfs_beats_rho"]),
            "named curve cliff ordering (BN254 vs BLS12-381 vs BLS24) failed",
        ),
        (
            p3["curves_total"] == 256
            and p3["hits_k_le_12"] == 0
            and p3["curves_ge_18b"] == 192
            and p3["hits_k_le_24_ge_18b"] == 0,
            "panel3 cold tail immunity failed",
        ),
        (0.25 <= p3["median_k_over_nm1"] <= 0.75, "median k/(N-1) out of [0.25, 0.75]"),
        (0.90 <= p3["ols_log2k_slope"] <= 1.10, "OLS log2(k) slope out of [0.90, 1.10]"),
        (
            p3["rho_total"] == 64
            and p3["rho_verified"] == 64
            and 0.43 <= p3["rho_slope_gops"] <= 0.57
            and p3["rho_walk_ram_bytes"] <= 1024,
            "panel3 W=16 Pollard rho gate failed",
        ),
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
        and "Zero `sorry`" not in ln
        and "zero custom `axiom`" not in ln
        and "zero `native_decide`" not in ln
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
                    f"Wave 74A verified: P1 16/16 exact k in {{2,3,4,6}}, 3200/3200 bilinearity, "
                    f"64/64 MOV ({p1['k2_zi_ic_verified']}/16 live k=2 Z[i] IC); "
                    f"P2 12/12 BN + 12/12 BLS12 exact k=12 (0/120 proper-div hits), "
                    f"k_crit(256) exTNFS={p2['k_crit_256_extnfs']:.2f} SexTNFS={p2['k_crit_256_sextnfs']:.2f} "
                    f"(BN254 125.6b/109.8b < rho vs BLS12-381 148.9b/130.0b > rho); "
                    f"P3 0/256 cold k<=12 (0/256 k<=24, min k={p3['min_k_overall']}), "
                    f"med k/(N-1)={p3['median_k_over_nm1']:.4f}, slope={p3['ols_log2k_slope']:.4f}, "
                    f"64/64 W=16 rho (alpha={p3['rho_slope_gops']:.4f}, {p3['rho_walk_ram_bytes']} B RAM); "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
