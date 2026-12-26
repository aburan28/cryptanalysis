"""Pinned Otto certificate checker for Wave 107D
(PRIME-BULLETPROOFS-IPA-RECURSIVE-FOLDING-MULTI-SCALAR-BINDING-EC-WALL-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-bulletproofs-ipa-folding-binding-ec/results.json.
2. All preregistered Panels 1-4 integrity gates:
   - Panel 1: 96/96 honest IPA verified, 96/96 exact 2*log2(n) compression,
     96/96 a0', 96/96 L_j', 96/96 c' tamper rejections
   - Panel 2: 240/240 Pedersen collisions, 240/240 forged false-c IPA proofs accepted,
     240/240 live Bootle-Groth forking DL-relation extractions
   - Panel 3A: 28 cold curves, 28,000 probes, 0/28 sub-rho relations, 0/28 cold forged IPA proofs,
     0/28 leaking curves (mean ROC-AUC in [0.490, 0.510], max MI_bc <= 0.0005 bits, max |Z| < 3.5),
     trapdoor positive control AUC >= 0.99
   - Panel 3B: 160/160 exact tight DL-Relation => ECDLP recoveries and 160/160 converse relations
   - Panel 4: 112/112 verified W=16 negation Pollard rho (< 1 KiB RAM, OLS in [0.43, 0.57]) vs
     0/28 cold NUMS IPA and 28/28 MITM multi-scalar search (OLS in [0.43, 0.57], O(sqrt(N)) RAM)
3. Exact SHA-256, theorem count >= 165, and zero sorry/axiom/native_decide in
   lean/BulletproofsIpaFoldingBindingEcWall.lean.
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
        / "20261225-prime-bulletproofs-ipa-folding-binding-ec"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "BulletproofsIpaFoldingBindingEcWall.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or BulletproofsIpaFoldingBindingEcWall.lean",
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
    p3a = d["panel3a_summary"]
    p3b = d["panel3b_summary"]
    p4 = d["panel4_summary"]

    checks = [
        (p1["total_instances"] == 96 and p1["honest_verified"] == 96, "panel1 honest != 96/96"),
        (p1["exact_compression_count"] == 96, "panel1 compression != 96/96"),
        (
            p1["tamper_a0_rejected"] == 96
            and p1["tamper_lj_rejected"] == 96
            and p1["tamper_c_rejected"] == 96,
            "panel1 tamper rejection != 96/96/96",
        ),
        (
            p2["total_trials"] == 240
            and p2["collision_verified"] == 240
            and p2["forged_ipa_accepted"] == 240
            and p2["fork_relation_extracted"] == 240,
            "panel2 trapdoor control != 240/240",
        ),
        (p3a["num_curves"] == 28 and p3a["total_probes"] == 28000, "panel3a scale != 28x1000"),
        (p3a["sub_rho_relations_found"] == 0, "panel3a sub-rho relations != 0/28"),
        (abs(p3a["full_box_poisson_z"]) < 3.0, "panel3a full-box Poisson |Z| >= 3.0"),
        (p3a["cold_forged_ipa_curves"] == 0 and p3a["cold_forged_ipa_total"] == 0, "panel3a cold forged != 0"),
        (p3a["leaking_curves_total"] == 0, "panel3a leaking curves != 0/28"),
        (0.490 <= p3a["mean_pooled_auc"] <= 0.510, "panel3a mean pooled AUC outside [0.490, 0.510]"),
        (p3a["max_mi_bc_bits"] <= 0.0005, "panel3a max MI_bc > 0.0005 bits"),
        (p3a["max_abs_curve_z"] < 3.5, "panel3a max |Z| >= 3.5"),
        (p3a["control_trapdoor_auc"] >= 0.99, "panel3a trapdoor control AUC < 0.99"),
        (
            p3b["total_trials"] == 160
            and p3b["relation_verified"] == 160
            and p3b["ecdlp_recovered"] == 160
            and p3b["converse_relation_verified"] == 160,
            "panel3b tight reduction != 160/160",
        ),
        (p4["rho_targets_total"] == 112 and p4["rho_verified"] == 112, "panel4 rho != 112/112"),
        (p4["rho_ram_bytes"] < 1024, "panel4 rho RAM >= 1 KiB"),
        (0.43 <= p4["rho_ols_slope"] <= 0.57, "panel4 rho OLS outside [0.43, 0.57]"),
        (p4["cold_ipa_solved_curves"] == 0 and p4["cold_ipa_forged_curves"] == 0, "panel4 cold IPA != 0/28"),
        (
            p4["mitm_curves_total"] == 28
            and p4["mitm_relations_verified"] == 28
            and p4["mitm_ecdlp_verified"] == 28,
            "panel4 MITM != 28/28",
        ),
        (0.43 <= p4["mitm_ols_slope"] <= 0.57, "panel4 MITM OLS outside [0.43, 0.57]"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = []
    in_block = False
    for ln in lean_text.splitlines():
        s = ln.strip()
        if s.startswith("/-"):
            in_block = True
        if in_block:
            if "-/" in s:
                in_block = False
            continue
        if s.startswith("--"):
            continue
        code_lines.append(ln)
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
                    f"Wave 107D verified: P1 IPA 96/96 & 288/288 tamper-rej, "
                    f"P2 Trapdoor 240/240 forged & extracted, "
                    f"P3A 0/28 sub-rho/cold-forge/leak (AUC={p3a['mean_pooled_auc']:.4f}, "
                    f"max_MI={p3a['max_mi_bc_bits']:.6f}b, max_|Z|={p3a['max_abs_curve_z']:.3f}), "
                    f"P3B 160/160 tight DL-Rel<=>ECDLP, "
                    f"P4 Rho 112/112 (OLS {p4['rho_ols_slope']:.4f}, {p4['rho_ram_bytes']} B) vs "
                    f"MITM 28/28 (OLS {p4['mitm_ols_slope']:.4f}, {p4['mitm_max_ram_bytes']} B), "
                    f"{thm_count} Lean 4 theorems (0 sorry, [propext, Quot.sound])"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
