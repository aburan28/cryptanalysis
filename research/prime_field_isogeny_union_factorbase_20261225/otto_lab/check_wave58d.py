"""Pinned Otto certificate checker for Wave 58D (PRIME-ISOGENY-UNION-FACTORBASE-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-isogeny-union-factorbase/results.json.
2. Exact SHA-256, theorem count >= 55, and zero sorry/axiom/native_decide in
   lean/IsogenyUnionFactorBase.lean.
3. All preregistered Panel 1A, Control 1B, Panel 2A, Panel 2B, Panel 2C, and Panel 3
   integrity gates and obstruction invariants.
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
        / "20261225-prime-isogeny-union-factorbase"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "IsogenyUnionFactorBase.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or IsogenyUnionFactorBase.lean",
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
    p2a = d["panel2a_overlap"]
    p2b = d["panel2b_pushforward"]
    p2c = d["panel2c_ic_vs_rho"]
    p3 = d["panel3_msolve"]

    ks = {row["k"]: row for row in p2c["k_summaries"]}

    checks = [
        (d["curve_count"] == 24, "curve_count != 24"),
        (p1["isogenies_tested"] == 72, "p1 isogenies_tested != 72"),
        (
            p1["pairs_tested"] == 11520
            and p1["on_curve_pass"] == 11520
            and p1["homomorphism_pass"] == 11520
            and p1["dual_isogeny_pass"] == 11520,
            "p1 exact isomorphism/dual != 11520/11520",
        ),
        (
            p1["control1b_planted_total"] == 384
            and p1["control1b_weak_recovered"] == 384
            and p1["control1b_direct_e0_hits"] < 60,
            "control 1b planted weak transport failed",
        ),
        (
            p2a["total_unordered_pairs"] == 672
            and abs(p2a["pooled_z"]) < 2.5
            and abs(p2a["full_m_pooled_z"]) < 2.5,
            "p2a overlap Z outside null",
        ),
        (
            p2b["trials"] == 57600
            and p2b["curve_point_checks"] == 403200
            and p2b["discrepancies"] == 0,
            "p2b pushforward discrepancies != 0",
        ),
        (
            p2c["targets_total"] == 48 and p2c["verified_solves_total"] == 240,
            "p2c verified solves != 240",
        ),
        (
            0.90 <= ks[2]["yield_ratio_vs_k1"] <= 1.10
            and 0.90 <= ks[4]["yield_ratio_vs_k1"] <= 1.10
            and 0.90 <= ks[8]["yield_ratio_vs_k1"] <= 1.10,
            "p2c yield ratio not invariant",
        ),
        (
            1.0
            < ks[2]["ops30_unb_ratio_vs_k1"]
            < ks[4]["ops30_unb_ratio_vs_k1"]
            < ks[8]["ops30_unb_ratio_vs_k1"]
            and 1.0
            < ks[2]["ops30_bat_ratio_vs_k1"]
            < ks[4]["ops30_bat_ratio_vs_k1"]
            < ks[8]["ops30_bat_ratio_vs_k1"],
            "p2c ops30 did not inflate strictly with K",
        ),
        (
            all(ks[k]["slope_unb"] >= 0.90 and ks[k]["slope_bat"] >= 0.90 for k in (1, 2, 4, 8))
            and p2c["rho_ops30_slope"] < 0.75,
            "p2c scaling slopes violated",
        ),
        (
            p3["instances_total"] == 12
            and p3["solution_set_parity_pass"] == 12
            and p3["planted_root_found_pass"] == 12
            and p3["mean_cell_blowup_deg3"] >= 5.0
            and p3["mean_cell_blowup_deg5"] >= 15.0,
            "p3 msolve parity or blowup gate failed",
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
        and "Zero `sorry`" not in ln
        and "0 sorry" not in ln
    ]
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
    if thm_count < 55 or art.get("lean_theorem_count") != thm_count:
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": f"Lean theorem count mismatch: found {thm_count}",
                }
            )
        )
        return

    detail = (
        f"Wave 58D verified: P1A {p1['homomorphism_pass']}/{p1['pairs_tested']} Velu iso/dual, "
        f"P1B {p1['control1b_weak_recovered']}/{p1['control1b_planted_total']} weak control (E0 {p1['control1b_direct_e0_hits']}), "
        f"P2A Z={p2a['pooled_z']:+.3f} (full-M Z={p2a['full_m_pooled_z']:+.3f}), "
        f"P2B {p2b['curve_point_checks']} checks (0 new rels), "
        f"P2C {p2c['verified_solves_total']}/240 solves (K=8 unb {ks[8]['ops30_unb_ratio_vs_k1']:.2f}x / bat {ks[8]['ops30_bat_ratio_vs_k1']:.2f}x vs K=1), "
        f"P3 msolve {p3['solution_set_parity_pass']}/12 exact parity (deg3 {p3['mean_cell_blowup_deg3']:.2f}x, deg5 {p3['mean_cell_blowup_deg5']:.2f}x), "
        f"Lean {thm_count} theorems (0 sorry)"
    )
    print(json.dumps({"status": "accept", "detail": detail}))


if __name__ == "__main__":
    main()
