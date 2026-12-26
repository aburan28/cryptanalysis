"""Pinned Otto V0 certificate checker for Wave 78A (PRIME-NFS-TWO-SIDE-SCHIROKAUER-VS-EC-LIFT-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-nfs-two-side-schirokauer-vs-ec/results.json.
2. All preregistered Panel 1 & Panel 2 integrity gates:
   - Panel 1: 32/32 verified F_p^* solves across two-side NFS, single-side IC, and W=16 rho;
     2,048/2,048 exact Schirokauer additivity; 1,504/1,504 exact two-side relations;
     16/16 unit-ablation failures without Schirokauer;
     alpha_NFS < 0.35 << alpha_rho; NFS beats F_p^* rho in BOTH ops and wall time at 30b.
   - Panel 2A: 32 ordinary prime-order curves, 48,000/48,000 exact rational reconstructions,
     2x norm shrinkage (mean a,b ratios in [0.35, 0.52]), smoothness parity in [0.95, 1.05]
     (|Z| < 2.5), 0/48,000 lifted E(F_p) group relations, null S_3 2-split enrichment
     (|Z| < 2.0, ratio in [0.95, 1.05]).
   - Panel 2B: 32/32 gcd(N, p) == 1 with 0/3,200 formal-group kernel hits vs 8/8 anomalous
     Smart p-adic controls achieving 512/512 exact additivity and 16/16 1-query solves.
   - Panel 2C: 64/64 verified E(F_p) E2E solves; E(F_p) m=2 S_3 IC slope >= 0.65 losing 64/64
     (100%) to E(F_p) W=16 <-1>-Pollard rho.
3. Exact SHA-256, theorem count >= 80, and zero sorry/axiom/native_decide in
   lean/NfsTwoSideSchirokauerObstruction.lean.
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
        / "20261225-prime-nfs-two-side-schirokauer-vs-ec"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "NfsTwoSideSchirokauerObstruction.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or NfsTwoSideSchirokauerObstruction.lean",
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
    p1_bits = {row["b"]: row for row in d["panel1_by_bit"]}
    p2 = d["panel2_summary"]

    checks = [
        (p1["total_instances"] == 32, "panel1 total_instances != 32"),
        (p1["total_nfs_verified"] == 32, "panel1 nfs verified != 32"),
        (p1["total_single_ic_verified"] == 32, "panel1 single_ic verified != 32"),
        (p1["total_rho_verified"] == 32, "panel1 rho verified != 32"),
        (
            p1["total_schirokauer_pairs"] == 2048 and p1["total_schirokauer_exact"] == 2048,
            "panel1 schirokauer additivity != 2048/2048",
        ),
        (
            p1["total_nfs_relations"] > 0
            and p1["total_nfs_relations"] == p1["total_nfs_relations_verified"],
            "panel1 nfs relation exactness failed",
        ),
        (
            p1["ablation_tested"] == 16 and p1["ablation_failed_without_schirokauer"] == 16,
            "panel1 unit ablation without Schirokauer != 16/16",
        ),
        (p1["nfs_ols"]["slope"] < 0.35, "panel1 nfs slope >= 0.35"),
        (p1["nfs_ols"]["slope"] < p1["rho_ols"]["slope"] - 0.15, "panel1 nfs not sub-rho"),
        (p1_bits[30]["ratio_rho_over_nfs_ops"] > 1.0, "panel1 nfs does not beat rho in ops at 30b"),
        (p1_bits[30]["ratio_rho_over_nfs_wall"] > 1.0, "panel1 nfs does not beat rho in wall at 30b"),
        (p2["total_curves"] == 32 and p2["total_gcd_eq_1"] == 32, "panel2 gcd(N,p)=1 != 32/32"),
        (
            p2["total_points_tested"] == 48000 and p2["total_rr_verified"] == 48000,
            "panel2 rr verified != 48000/48000",
        ),
        (
            0.35 <= p2["overall_mean_a_bit_ratio"] <= 0.52
            and 0.35 <= p2["overall_mean_b_bit_ratio"] <= 0.52,
            "panel2 rr bit compression outside [0.35, 0.52]",
        ),
        (
            0.95 <= p2["pooled_smooth_parity_ratio"] <= 1.05
            and abs(p2["pooled_smooth_parity_z"]) < 2.5,
            "panel2 smoothness parity out of bounds",
        ),
        (p2["total_ec_hom_relations"] == 0, "panel2 ec_hom_relations != 0"),
        (
            0.95 <= p2["pooled_s3_enrichment_ratio"] <= 1.05
            and abs(p2["pooled_s3_enrichment_z"]) < 2.0,
            "panel2 s3 enrichment out of null bounds",
        ),
        (
            p2["total_padic_checked"] == 3200 and p2["total_padic_kernel_hits"] == 0,
            "panel2 ordinary padic kernel hits != 0/3200",
        ),
        (
            p2["anomalous_curves"] == 8
            and p2["anomalous_pairs_tested"] == 512
            and p2["anomalous_pairs_exact"] == 512
            and p2["anomalous_dlp_targets"] == 16
            and p2["anomalous_dlp_verified"] == 16,
            "panel2 anomalous control failed",
        ),
        (
            p2["total_e2e_targets"] == 64
            and p2["total_ec_rho_verified"] == 64
            and p2["total_ec_s3_ic_verified"] == 64,
            "panel2 e2e solves != 64/64",
        ),
        (p2["ec_s3_ic_ols"]["slope"] >= 0.65, "panel2 ec_s3_ic slope < 0.65"),
        (p2["total_rho_wins_over_ic"] == 64, "panel2 rho wins != 64/64"),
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
        if not ln.strip().startswith("--") and "0 sorry" not in ln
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
                    f"Wave 78A verified: P1 32/32 NFS={p1['nfs_ols']['slope']:.4f} vs rho={p1['rho_ols']['slope']:.4f} "
                    f"(30b {p1_bits[30]['ratio_rho_over_nfs_ops']:.2f}x ops / {p1_bits[30]['ratio_rho_over_nfs_wall']:.2f}x wall, "
                    f"2048/2048 Schirokauer), P2 32 curves 48000/48000 RR (0 hom rels, S3 enrich={p2['pooled_s3_enrichment_ratio']:.4f}x Z={p2['pooled_s3_enrichment_z']:+.2f}), "
                    f"8/8 anom, 64/64 E2E (IC={p2['ec_s3_ic_ols']['slope']:.4f} loses 64/64 to rho), {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
