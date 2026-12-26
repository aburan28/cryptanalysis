"""Pinned Otto certificate checker for Wave 58A (PRIME-TROPICAL-BERKOVICH-CHIPFIRING-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-tropical-berkovich-chipfiring/results.json.
2. All preregistered Panel 1-3 integrity gates:
   - Panel 1A: >= 48 (70/70) exact Baker-Norine Jac(G) DLP recoveries verified with L(G)*phi == D2 - k*D1,
     |Jac(G)| >= 44 bits, peak wall speedup > 100x over Pollard rho.
   - Panel 1B: 4 Tate curves (n in {5, 7, 11, 13}), >= 5,000 (6,000/6,000) exact Weierstrass &
     Berkovich skeleton trop(P+Q) == trop(P) + trop(Q) mod n homomorphisms, 400/400 O(1) mod-n DLPs.
   - Panel 2: 24/24 smooth good-reduction E(F_p) curves (v_p(Delta)=0, v_p(j)>=0, |Jac({v_0})|=1),
     288/288 exact homology rank rank(H_1) == R - |V| + c, 0 new discrete-log relations, mean |Z| < 2.0.
   - Panel 3: Char-0 E(Q) S_3 (300/300) and S_4 (120/120) 100.0% Kapranov min-attained-twice across
     all ell in {2, 3, 5, 7}; prime-field E(F_p) S_3 (>= 20,000 genuine vs >= 20,000 random) and S_4
     (4,800 vs 4,800) show 0 enrichment (max |Z| < 2.0 across all non-Archimedean & Archimedean channels).
3. Exact SHA-256, theorem count >= 55, and zero sorry/axiom/native_decide in
   lean/TropicalBerkovichChipFiring.lean.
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
        / "20261225-prime-tropical-berkovich-chipfiring"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "TropicalBerkovichChipFiring.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or TropicalBerkovichChipFiring.lean"}))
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
    p3 = d["panel3_summary"]

    checks = [
        (p1a["total_instances"] >= 48 and p1a["verified_instances"] == p1a["total_instances"], "Panel 1A Jac(G) DLP < 100%"),
        (p1a["max_kappa_bits"] >= 44.0, "Panel 1A max |Jac(G)| < 44 bits"),
        (p1a["max_wall_speedup_vs_expected_rho"] > 1000.0, "Panel 1A peak wall speedup <= 1000x"),
        (p1b["tate_curves"] == 4 and p1b["pairs_tested"] >= 5000, "Panel 1B Tate pairs < 5000"),
        (p1b["weierstrass_verified"] == p1b["pairs_tested"] and p1b["hom_verified"] == p1b["pairs_tested"], "Panel 1B Tate hom < 100%"),
        (p1b["dlp_targets"] == 400 and p1b["dlp_verified"] == 400, "Panel 1B Tate DLP < 100%"),
        (p2["total_curves"] == 24 and p2["good_reduction_curves"] == 24, "Panel 2 good-reduction != 24/24"),
        (p2["total_graphs"] == 288 and p2["h1_exact_matches"] == 288, "Panel 2 H_1 exact match != 288/288"),
        (p2["new_dlog_relations"] == 0, "Panel 2 new discrete-log relations != 0"),
        (p2["mean_abs_z_all"] < 2.0, "Panel 2 mean |Z| >= 2.0"),
        (p3["fp_curves"] == 24 and p3["s3_genuine"] >= 20000 and p3["s3_random"] >= 20000, "Panel 3 S_3 count < 20000"),
        (p3["s4_genuine"] == 4800 and p3["s4_random"] == 4800, "Panel 3 S_4 count != 4800"),
        (p3["eq_s3_all_100pct"] is True and p3["eq_s4_all_100pct"] is True, "Panel 3 E(Q) control < 100%"),
        (p3["s3_max_abs_z"] < 2.0 and p3["s4_max_abs_z"] < 2.0, "Panel 3 E(F_p) max |Z| >= 2.0"),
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
    if thm_count < 55 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 58A verified: {p1a['verified_instances']}/{p1a['total_instances']} Jac(G) DLP "
                    f"(max {p1a['max_kappa_bits']:.1f}b, {p1a['max_wall_speedup_vs_expected_rho']:.0f}x wall), "
                    f"{p1b['hom_verified']}/{p1b['pairs_tested']} Tate hom + {p1b['dlp_verified']}/{p1b['dlp_targets']} O(1) DLP, "
                    f"{p2['good_reduction_curves']}/24 good-red & {p2['h1_exact_matches']}/288 H1 (0 new rels, |Z|={p2['mean_abs_z_all']:.3f}), "
                    f"E(Q) 100% vs E(F_p) S3/S4 max|Z|={max(p3['s3_max_abs_z'], p3['s4_max_abs_z']):.3f}, {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
