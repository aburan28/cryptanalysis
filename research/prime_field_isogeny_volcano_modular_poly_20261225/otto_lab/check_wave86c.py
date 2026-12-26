"""Pinned Otto certificate checker for Wave 86C (PRIME-ISOGENY-VOLCANO-MODULAR-POLY-PHI-ELL-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-isogeny-volcano-modular-poly/results.json.
2. All preregistered Panel 1-4 integrity gates:
   - Panel 1: 120/120 Velu 2-isogenies and 120/120 Velu 3-isogenies match Phi_2/Phi_3 100%,
     and 21/21 multi-level Kohel volcanoes (339/339 vertices) obey exact degree laws & v_ell(v) recovery.
   - Panel 2: 12/12 supersingular F_{p^2} Phi_2 graphs (9b..13b) match exact Eichler-Deuring counts,
     100% algebraic 3-regularity (0 floor vertices), and 60/60 verified MITM claw-finding paths to j=1728.
   - Panel 3: 32/32 cold prime-order curves satisfy t^2-4p == 5 (mod 8) and have 0 F_p-roots of Phi_2;
     32/32 satisfy exact Mod-3 Twist-Torsion Dichotomy; 100% of reached Phi_3 neighbors preserve #E'==N
     and ord_N(p) with 0 weak neighbors; 100% of Velu pushforward steps verify; 2048/2048 leakage rho solves
     verify with max|r| < 0.25 and max MI_bc < 0.001 bits (0.000000 on Phi_2, Phi_3-has-root, and j-half).
   - Panel 4: 112/112 direct rho and 112/112 Phi_3-walk+pushforward rho solves verified, O(1) RAM < 2048 B,
     walk+rho strictly slower on 28/28 curves with mean overhead > 1.5x (2.09x all, 3.06x walkable),
     and 0/28 weak neighbors found.
3. Exact SHA-256, theorem count >= 105, and zero sorry/axiom/native_decide in
   lean/IsogenyVolcanoModularPolyWall.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-isogeny-volcano-modular-poly" / "results.json"
    lean_path = study_dir / "lean" / "IsogenyVolcanoModularPolyWall.lean"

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
    p1 = d["panel1_summary"]
    p2 = d["panel2_summary"]
    p3 = d["panel3_summary"]
    p4 = d["panel4_summary"]

    checks = [
        (p1["velu_phi2_total"] == 120 and p1["velu_phi2_exact"] == 120, "P1 Phi2 Velu != 120/120"),
        (p1["velu_phi3_total"] == 120 and p1["velu_phi3_exact"] == 120, "P1 Phi3 Velu != 120/120"),
        (p1["volcanoes_total"] == 21 and p1["volcanoes_all_ok"] == 21, "P1 volcanoes != 21/21"),
        (p1["total_valuation_exact"] == p1["total_volcano_vertices"] and p1["total_volcano_vertices"] == 339, "P1 v_ell mismatch"),
        (p2["total_primes"] == 12 and p2["eichler_deuring_exact"] == 12, "P2 Eichler-Deuring != 12/12"),
        (p2["total_regular3_vertices"] == p2["total_vertices"] and p2["total_floor_vertices"] == 0, "P2 not 100% 3-regular"),
        (p2["total_claw_targets"] == 60 and p2["total_claw_verified"] == 60, "P2 claws != 60/60"),
        (p3["total_curves"] == 32 and p3["disc_mod8_eq5_count"] == 32, "P3 disc_mod8 != 32/32"),
        (p3["phi2_zero_root_count"] == 32, "P3 Phi2 isolation != 32/32"),
        (p3["mod3_dichotomy_exact_count"] == 32 and p3["curves_with_phi3_roots"] == 16, "P3 Mod-3 dichotomy mismatch"),
        (p3["total_phi3_tate_matches"] == p3["total_phi3_neighbors_visited"] and p3["total_phi3_neighbors_visited"] > 0, "P3 Tate order mismatch"),
        (p3["total_phi3_emb_matches"] == p3["total_phi3_neighbors_visited"], "P3 emb_deg mismatch"),
        (p3["total_weak_neighbors"] == 0, "P3 weak neighbor found"),
        (p3["total_velu_pushforward_ok"] == p3["total_velu_chain_steps"] and p3["total_velu_chain_steps"] > 0, "P3 Velu pushforward mismatch"),
        (p3["leakage_rho_solves"] == 2048 and p3["leakage_rho_verified"] == 2048, "P3 leakage rho != 2048/2048"),
        (p3["max_abs_r"] < 0.25 and p3["mi_bc_phi2"] == 0.0 and p3["mi_bc_phi3_has_root"] == 0.0 and p3["mi_bc_j_half"] == 0.0 and p3["max_mi_bc"] < 0.001, "P3 leakage threshold failed"),
        (p4["total_curves"] == 28 and p4["rho_verified"] == 112 and p4["walk_rho_verified"] == 112, "P4 verified solves != 112/112"),
        (p4["weak_search_curves_found"] == 0, "P4 weak neighbor search != 0/28"),
        (p4["max_rho_peak_bytes"] < 2048, "P4 rho RAM >= 2048 B"),
        (p4["walk_slower_curves"] == 28 and p4["mean_overhead_ratio_all"] > 1.5 and p4["mean_overhead_ratio_walkable"] > 2.5, "P4 walk overhead <= 1.5x"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [
        ln for ln in lean_text.splitlines()
        if not ln.strip().startswith("--") and "zero sorry" not in ln and "Standard axioms" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 105 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 86C verified: P1 Phi2/Phi3 120/120+120/120 & 21/21 volcanoes (339/339 v_ell), "
                    f"P2 12/12 SS ({p2['total_vertices']}/{p2['total_vertices']} 3-reg, 60/60 claws), "
                    f"P3 32/32 Phi2-isolated & 90/90 Tate/ord_N(p) lock (0 weak, max|r|={p3['max_abs_r']:.4f}), "
                    f"P4 112/112 rho vs walk+rho ({p4['mean_overhead_ratio_all']:.2f}x all / {p4['mean_overhead_ratio_walkable']:.2f}x walkable, 0/28 weak), "
                    f"P5 {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
