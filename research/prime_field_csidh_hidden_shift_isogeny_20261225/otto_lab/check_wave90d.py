"""Pinned Otto certificate checker for Wave 90D
(PRIME-COMMUTATIVE-ISOGENY-CSIDH-HIDDEN-SHIFT-VS-ECDLP-20261225, EXP-PCSH-001).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-csidh-hidden-shift-isogeny/results.json.
2. All Panel 1-4 integrity gates:
   - P1: 14/14 CSIDH primes verified (112/112 commutativity, 112/112 twist inversion,
     112/112 dihedral hidden-shift, 14/14 MITM claw slope < 0.35 << 0.50,
     14/14 Cl(-4p) smooth-norm DLP slope < 0.38 << 0.50, 100% smooth relations verified
     on both Cl(-4p) and live Montgomery curves).
   - P2: 12/12 CRS small-discriminant ordinary CM curves verified (12/12 duality,
     12/12 MITM claw, max orbit <= 15, mean speedup > 30x vs sqrt(p), max |D|/p < 0.05).
   - P3: 28 cold prime-order E(F_p) curves, 0/168 rational ell-torsion hits,
     mean |Delta_pi|/p > 2.5 (Sato-Tate ~3.0), 100% live isogeny k-invariance
     (>= 3,500 checks across cold twist-rational and matched-prime 3-isogenies),
     28,000 cold targets with all AUCs in [0.490, 0.510] and all MI_bc <= 0.0005 bits.
   - P4: 112/112 verified W=16 negation Pollard rho solves (OLS slope in [0.45, 0.55]),
     0/28 cold CSIDH Velu probe solves, 0/28 cold isogeny k-transfer probe solves.
3. Exact SHA-256, public theorem count >= 115, and zero sorry/axiom/native_decide in
   lean/CsidhHiddenShiftIsogenyWall.lean.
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
        / "20261225-prime-csidh-hidden-shift-isogeny"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "CsidhHiddenShiftIsogenyWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or CsidhHiddenShiftIsogenyWall.lean",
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
            json.dumps(
                {"status": "reject", "detail": f"lean_sha256 mismatch: {lean_sha}"}
            )
        )
        return

    d = json.loads(res_path.read_text())
    p1 = d["panel1_summary"]
    p2 = d["panel2_summary"]
    p3 = d["panel3_summary"]
    p4 = d["panel4_summary"]

    checks = [
        (
            p1["total_primes"] == 14
            and p1["mitm_verified"] == 14
            and p1["smooth_dlp_verified"] == 14,
            "P1 CSIDH recoveries != 14/14",
        ),
        (
            p1["comm_passed"] == p1["comm_total"] == 112
            and p1["twist_passed"] == p1["twist_total"] == 112
            and p1["hidden_shift_passed"] == p1["hidden_shift_total"] == 112,
            "P1 commutativity/twist/hidden-shift != 112/112",
        ),
        (
            p1["total_smooth_rels"] >= 20
            and p1["total_smooth_rels_verified_cl"] == p1["total_smooth_rels"]
            and p1["total_smooth_rels_verified_mont"] == p1["total_smooth_rels"],
            "P1 smooth-norm relations verification mismatch",
        ),
        (
            p1["mitm_steps_ols"]["slope"] < 0.35
            and p1["smooth_norm_ops_ols"]["slope"] < 0.38,
            "P1 CSIDH slopes not strictly sub-sqrt(p)",
        ),
        (
            p2["total_curves"] == 12
            and p2["duality_verified"] == 12
            and p2["mitm_verified"] == 12,
            "P2 CRS != 12/12",
        ),
        (
            p2["max_orbit_len"] <= 15
            and p2["mean_speedup_vs_sqrt_p"] > 30.0
            and p2["max_disc_over_p"] < 0.05,
            "P2 CRS orbit/speedup/disc bound failed",
        ),
        (
            p3["total_curves"] == 28
            and p3["total_curve_ell_pairs"] == 168
            and p3["rational_ell_torsion_curves"] == 0
            and p3["rational_ell_torsion_pairs"] == 0,
            "P3A rational ell-torsion != 0/168",
        ),
        (
            p3["mean_delta_over_p"] > 2.5
            and p3["cold_twist_velu3_k_passed"] == p3["cold_twist_velu3_k_total"]
            and p3["cold_twist_velu3_k_total"] >= 500
            and p3["matched_iso_k_passed"] == p3["matched_iso_k_total"] == 2800,
            "P3B discriminant or isogeny k-invariance failed",
        ),
        (
            p3["total_cold_targets"] == 28000
            and 0.490 <= p3["auc_twist_half"] <= 0.510
            and 0.490 <= p3["auc_smooth_half"] <= 0.510
            and 0.490 <= p3["auc_dihedral_half"] <= 0.510
            and p3["mi_bc_twist_parity"] <= 0.0005
            and p3["mi_bc_smooth_parity"] <= 0.0005
            and p3["mi_bc_dihedral_parity"] <= 0.0005,
            "P3C leakage AUC/MI outside null bounds",
        ),
        (
            p4["total_rho_solves"] == 112
            and p4["rho_verified"] == 112
            and 0.45 <= p4["rho_ops_ols"]["slope"] <= 0.55,
            "P4 Pollard rho != 112/112 or slope outside [0.45, 0.55]",
        ),
        (
            p4["csidh_velu_probe_solves"] == 0
            and p4["isogeny_k_transfer_probe_solves"] == 0,
            "P4 cold probes != 0/28",
        ),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [ln for ln in lean_text.splitlines() if not ln.strip().startswith("--")]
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
    if thm_count < 115 or art.get("lean_theorem_count") != thm_count:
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
                    f"Wave 90D verified: P1 CSIDH 14/14 (MITM slope {p1['mitm_steps_ols']['slope']:.4f}, "
                    f"smooth-Cl slope {p1['smooth_norm_ops_ols']['slope']:.4f}, {p1['total_smooth_rels']}/{p1['total_smooth_rels']} rels), "
                    f"P2 CRS 12/12 (max orb {p2['max_orbit_len']}, {p2['mean_speedup_vs_sqrt_p']:.1f}x vs sqrt(p)), "
                    f"P3 0/168 ell-torsion, delta/p={p3['mean_delta_over_p']:.3f}, "
                    f"{p3['cold_twist_velu3_k_passed']+p3['matched_iso_k_passed']}/{p3['cold_twist_velu3_k_total']+p3['matched_iso_k_total']} k-inv, "
                    f"AUC ({p3['auc_twist_half']:.4f},{p3['auc_smooth_half']:.4f},{p3['auc_dihedral_half']:.4f}), "
                    f"P4 112/112 rho (slope {p4['rho_ops_ols']['slope']:.4f}) vs 0/28 probes, "
                    f"P5 {thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
