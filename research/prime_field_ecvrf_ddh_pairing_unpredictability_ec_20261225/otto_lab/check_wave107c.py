"""Pinned Otto certificate checker for Wave 107C
(PRIME-ELLIPTIC-CURVE-VERIFIABLE-RANDOM-FUNCTION-VRF-DDH-PAIRING-WALL-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-ecvrf-ddh-pairing-unpredictability-ec/results.json.
2. All preregistered Panel 1-4 integrity gates:
   - Panel 1A: 24 curves, 240/240 completeness, 240/240 uniqueness, 240/240 tamper rejection.
   - Panel 1B: 16/16 supersingular k=2 curves broken & bilinearity verified, 160/160 real pass,
     160/160 random rejected, ROC-AUC == 1.0, MI_bc == 1.0, O(log p) distinguishing fmuls slope < 0.25.
   - Panel 2: 24 curves, 240/240 (100.0%) O(1) secret-key recoveries under DLEQ nonce reuse.
   - Panel 3A: 28/28 cold curves coprime to p^d - 1 for d <= 12, 28,000 DDH tuples,
     0/28 distinguishable, max |Z| < 3.5, 0 cold VRF DDH breaks.
   - Panel 3B: 28 cold curves, 14,000/14,000 honest & 14,000/14,000 HVZK-simulated proofs pass
     exact ECVRF verification, 0/28 distinguishable, max |Z| < 3.5, 0 cold transcript solves.
   - Panel 4: 112/112 verified W=16 negation Pollard rho solves, RAM < 1024 B, OLS slope in [0.40, 0.56],
     vs 0 cold VRF DDH / DLEQ transcript solves.
3. Exact SHA-256, theorem count >= 165, and zero sorry/axiom/native_decide in
   lean/EcvrfDdhPairingUnpredictabilityEcWall.lean.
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
        / "20261225-prime-ecvrf-ddh-pairing-unpredictability-ec"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "EcvrfDdhPairingUnpredictabilityEcWall.lean"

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
    p1b = d["panel1b_summary"]
    p2 = d["panel2_summary"]
    p3a = d["panel3a_summary"]
    p3b = d["panel3b_summary"]
    p4 = d["panel4_summary"]

    checks = [
        (
            p1a["curves"] == 24
            and p1a["total_proofs"] == 240
            and p1a["completeness_ok"] == 240
            and p1a["uniqueness_ok"] == 240
            and p1a["tamper_rejected"] == 240,
            "panel1a ECVRF gate failed",
        ),
        (
            p1b["curves"] == 16
            and p1b["curves_broken"] == 16
            and p1b["bilinearity_verified"] == 16
            and p1b["real_pass"] == 160
            and p1b["random_reject"] == 160
            and abs(p1b["pooled_roc_auc"] - 1.0) < 1e-9
            and abs(p1b["pooled_mi_bc_bits"] - 1.0) < 1e-9
            and p1b["distinguish_fmuls_ols"]["slope"] < 0.25,
            "panel1b k=2 pairing gate failed",
        ),
        (
            p2["curves"] == 24 and p2["total_pairs"] == 240 and p2["recovered_ok"] == 240,
            "panel2 nonce-reuse extraction gate failed",
        ),
        (
            p3a["curves"] == 28
            and p3a["coprime_d_le_12_count"] == 28
            and p3a["total_ddh_tuples"] == 28000
            and p3a["distinguishable_curves"] == 0
            and p3a["cold_vrf_ddh_breaks"] == 0
            and p3a["max_abs_z"] < 3.5,
            "panel3a cold DDH wall gate failed",
        ),
        (
            p3b["curves"] == 28
            and p3b["total_transcripts"] == 28000
            and p3b["real_verified"] == 14000
            and p3b["sim_verified"] == 14000
            and p3b["distinguishable_curves"] == 0
            and p3b["cold_transcript_key_solves"] == 0
            and p3b["max_abs_z"] < 3.5,
            "panel3b cold HVZK wall gate failed",
        ),
        (
            p4["curves"] == 28
            and p4["total_targets"] == 112
            and p4["rho_verified"] == 112
            and p4["rho_ram_bytes"] < 1024
            and 0.40 <= p4["rho_gops_ols"]["slope"] <= 0.56
            and p4["cold_vrf_ddh_solves"] == 0
            and p4["cold_dleq_transcript_solves"] == 0,
            "panel4 rho E2E gate failed",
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
        and not ln.strip().startswith("#print axioms")
        and "0 sorry" not in ln
        and "0 custom axioms" not in ln
        and "0 native_decide" not in ln
        and "standard kernel axioms" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 165 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 107C verified: P1A 240/240 VRF, P1B 16/16 k=2 pairing (AUC=1.0000, MI_bc=1.0000b, "
                    f"slope={p1b['distinguish_fmuls_ols']['slope']:.4f}), P2 240/240 O(1) nonce-reuse, "
                    f"P3A 0/28 dist (max|Z|={p3a['max_abs_z']:.3f}), P3B 14000/14000 sim & 0/28 dist "
                    f"(max|Z|={p3b['max_abs_z']:.3f}), P4 112/112 W=16 rho (slope={p4['rho_gops_ols']['slope']:.4f}, "
                    f"{p4['rho_ram_bytes']} B RAM), {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
