#!/usr/bin/env python3
"""Otto V0-certificate verifier for Wave 101A (EXP-PSEA-001)."""
import hashlib
import json
import re
import sys
from pathlib import Path


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def strip_lean_comments(text: str) -> str:
    text = re.sub(r"/-.*?-/", "", text, flags=re.S)
    text = re.sub(r"--[^\n]*", "", text)
    return text


def main() -> None:
    payload = json.loads(sys.stdin.read())
    art = payload.get("artifact", {})

    lab_dir = Path(__file__).resolve().parent
    study_dir = lab_dir.parent
    repo_root = study_dir.parent.parent

    res_path = (
        repo_root
        / "benchmarks"
        / "20261225-prime-modular-poly-atkin-elkies-sea-ec"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "ModularPolyAtkinElkiesSeaEcWall.lean"
    rec_matches = sorted(
        (repo_root / "benchmarks" / "records").glob(
            "*prime-modular-poly-atkin-elkies-sea-ec.json"
        )
    )

    if not res_path.is_file() or not lean_path.is_file() or not rec_matches:
        print(json.dumps({"status": "reject", "detail": "missing required artifact files"}))
        return

    res_sha = sha256_file(res_path)
    lean_sha = sha256_file(lean_path)
    if art.get("results_sha256") != res_sha or art.get("lean_sha256") != lean_sha:
        print(json.dumps({"status": "reject", "detail": "artifact sha256 mismatch"}))
        return

    rec = json.loads(rec_matches[-1].read_text())
    if rec.get("commit_dirty") is not False:
        print(json.dumps({"status": "reject", "detail": "benchrec commit_dirty is not false"}))
        return

    data = json.loads(res_path.read_text())
    p1 = data["panel1_summary"]
    p2 = data["panel2_summary"]
    p3 = data["panel3_summary"]
    p4 = data["panel4_summary"]

    # Panel 1 checks
    if (
        p1["prime_order_curves"] != 24
        or p1["phi2_parity_exact"] != 24
        or p1["phi3_parity_exact"] != 24
        or p1["psi5_parity_exact"] != 24
        or p1["prime_velu3_phi3_zero"] != p1["prime_velu3_total"]
        or p1["prime_velu3_trace_ok"] != p1["prime_velu3_total"]
        or p1["prime_velu5_trace_ok"] != p1["prime_velu5_total"]
        or p1["cofactor_3elkies_exact"] != 6
        or p1["cofactor_2iso_exact"] != 6
    ):
        print(json.dumps({"status": "reject", "detail": "Panel 1 verification mismatch"}))
        return

    # Panel 2 checks
    if (
        p2["chains"] != 24
        or p2["pairs_total"] != 2400
        or p2["scalar_pushforward_ok"] != 2400
        or p2["dual_composition_ok"] != 2400
        or p2["hops_phi3_zero"] != 96
        or p2["orders_invariant_ok"] != 120
    ):
        print(json.dumps({"status": "reject", "detail": "Panel 2 verification mismatch"}))
        return

    # Panel 3 checks
    if (
        p3["cold_curves"] != 28
        or p3["neighbors_tate_exact"] != p3["neighbors_checked"]
        or p3["weak_curve_escapes"] != 0
        or p3["phi_ell_target_independent_curves"] != 28
        or p3["cold_targets_total"] != 28000
        or p3["leaking_curves"] != 0
        or p3["max_abs_z"] >= 3.5
        or p3["cold_probe_solves"] != 0
    ):
        print(json.dumps({"status": "reject", "detail": "Panel 3 invariance/leakage check failed"}))
        return

    # Panel 4 checks
    if (
        p4["rho_orig_verified"] != 112
        or p4["rho_iso_verified"] != p4["rho_iso_total"]
        or p4["rho_iso_total"] == 0
        or abs(p4["welch_z_iso_vs_orig"]) >= 2.0
        or p4["sea_trace_ok"] != 28
        or p4["sea_ecdlp_solves"] != 0
        or p4["elkies_probe_ecdlp_solves"] != 0
    ):
        print(json.dumps({"status": "reject", "detail": "Panel 4 E2E check failed"}))
        return

    # Panel 5 Lean 4 checks
    lean_clean = strip_lean_comments(lean_path.read_text())
    if re.search(r"\b(sorry|axiom|native_decide|admit)\b", lean_clean):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_clean))
    if thm_count < 150 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 101A verified: P1A 24/24 parity ({p1['prime_velu3_trace_ok']}/{p1['prime_velu3_total']} v3, "
                    f"{p1['prime_velu5_trace_ok']}/{p1['prime_velu5_total']} v5) & P1B 12/12 SEA ctrls; "
                    f"P2 2400/2400 pushforwards & duals (96/96 Phi_3=0, 120/120 orders); "
                    f"P3 {p3['neighbors_tate_exact']}/{p3['neighbors_checked']} Tate exact (0 escapes, "
                    f"Cheb {p3['chebotarev_elkies_frac']:.4f}, 28000 Q AUC {p3['mean_auc']:.4f}, "
                    f"MI {p3['mean_mi_bc_bits']:.5f}b, max|Z| {p3['max_abs_z']:.3f}, 0/28 leak); "
                    f"P4 rho orig 112/112 ({p4['rho_orig_ops30_ols']['slope']:.4f}) vs iso "
                    f"{p4['rho_iso_verified']}/{p4['rho_iso_total']} ({p4['rho_iso_ops30_ols']['slope']:.4f}, "
                    f"Welch Z {p4['welch_z_iso_vs_orig']:+.3f}); {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
