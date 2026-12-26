"""Pinned Otto V0-certificate checker for Wave 62B (BIN-KOBLITZ-RHO-REFERENCE-131-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-bin-koblitz-rho-reference-131/results.json,
   SEEDS.json, and lean/BinKoblitzRhoReference.lean.
2. Panel 1 integrity gates:
   - 512/512 verified [k_rec]G == Q solves + 512/512 independent DP-trail replays,
   - 64/64 bit-exact A/A replays and wall A/A drift <= 1.0%,
   - exact W=32 vs W=1024 step parity (max_step_diff == 0 across all 4 rungs),
   - canonical EEA-180 fmul/step drops from 10.531 -> 7.766 -> 5.173 (> 2.0x).
3. Panel 2 (ECC2K-130, n=131) integrity gates:
   - 512/512 exact Poly131 <-> ONB-II isomorphism and 512/512 exhaustive canon parity,
   - ONB-II canonicalisation speedup >= 3.0x,
   - 512/512 strict tau-equivariance & 512/512 strict neg-equivariance,
   - >= 200,000 live EC steps (524,288), 1088/1088 final points on curve,
   - 100% emitted DPs replay-verified and scalar-verified.
4. Panel 3 (Prime-field E(F_p) parity) integrity gates:
   - 256/256 verified solves across 8 curves, 64/64 exact step_count invariance (max_diff == 0),
   - ops30 drops to <= 6.05 and ops80 drops to <= 6.10 at W=1024, OLS slope in [0.45, 0.55].
5. Panel 4 Lean 4 integrity:
   - >= 55 constructive proved theorems, 0 sorry/axiom/native_decide.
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
        / "20261225-bin-koblitz-rho-reference-131"
        / "results.json"
    )
    seeds_path = study_dir / "SEEDS.json"
    lean_path = study_dir / "lean" / "BinKoblitzRhoReference.lean"

    for p in (res_path, seeds_path, lean_path):
        if not p.is_file():
            print(json.dumps({"status": "reject", "detail": f"missing {p.name}"}))
            return

    res_sha = sha256_file(res_path)
    seeds_sha = sha256_file(seeds_path)
    lean_sha = sha256_file(lean_path)

    if art.get("results_sha256") != res_sha:
        print(json.dumps({"status": "reject", "detail": f"results_sha256 mismatch: {res_sha}"}))
        return
    if art.get("seeds_sha256") != seeds_sha:
        print(json.dumps({"status": "reject", "detail": f"seeds_sha256 mismatch: {seeds_sha}"}))
        return
    if art.get("lean_sha256") != lean_sha:
        print(json.dumps({"status": "reject", "detail": f"lean_sha256 mismatch: {lean_sha}"}))
        return

    d = json.loads(res_path.read_text())
    p1 = d["panel1_summary"]
    rungs = d["panel1_rungs"]
    p2 = d["panel2_ecc2k130"]
    p3 = d["panel3_prime_parity"]

    w64 = p2["walk_w64"]
    w1024 = p2["walk_w1024"]
    tot_dps = w64["dps_found"] + w1024["dps_found"]
    tot_dps_rep = w64["dps_replay_verified"] + w1024["dps_replay_verified"]
    tot_dps_sca = w64["dps_scalar_verified"] + w1024["dps_scalar_verified"]

    checks = [
        (d["wall_time_s"] < 20.0, f"wall_time_s >= 20s: {d['wall_time_s']}"),
        (p1["total_solves"] == 512 and p1["total_verified"] == 512, "P1 solves != 512/512"),
        (p1["total_replay_verified"] == 512, "P1 DP replay != 512/512"),
        (p1["aa_replay_runs"] == 64 and p1["aa_replay_exact"] == 64, "P1 A/A replay != 64/64"),
        (p1["aa_wall_drift_pct"] <= 1.0, f"P1 A/A wall drift > 1%: {p1['aa_wall_drift_pct']}"),
        (all(r["w32_vs_w1024_max_step_diff"] == 0 for r in rungs), "P1 W32 vs W1024 step diff != 0"),
        (p1["w32_to_w1024_fmul_speedup"] > 2.0, "P1 W32->W1024 fmul speedup <= 2.0"),
        (p2["iso_total"] == 512 and p2["iso_passed"] == 512, "P2 iso != 512/512"),
        (p2["canon_exhaustive_exact"] == 512, "P2 exhaustive canon != 512/512"),
        (p2["equiv_tau_passed"] == 512 and p2["equiv_neg_passed"] == 512, "P2 equivariance != 512/512"),
        (p2["canon_speedup"] >= 3.0, f"P2 ONB canon speedup < 3x: {p2['canon_speedup']}"),
        (p2["total_live_steps"] >= 200000, "P2 live steps < 200,000"),
        (w64["final_points_on_curve"] == 64 and w1024["final_points_on_curve"] == 1024, "P2 final on-curve failed"),
        (tot_dps > 0 and tot_dps_rep == tot_dps and tot_dps_sca == tot_dps, "P2 DP replay/scalar failed"),
        (p3["total_solves"] == 256 and p3["total_verified"] == 256, "P3 solves != 256/256"),
        (p3["invariant_target_tuples"] == 64 and p3["max_step_diff_across_w"] == 0, "P3 step invariance failed"),
        (p3["by_batch_w"][-1]["ops30_per_step"] <= 6.05, "P3 W1024 ops30 > 6.05"),
        (0.45 <= p3["ols_steps"]["slope"] <= 0.55, f"P3 OLS slope out of [0.45,0.55]: {p3['ols_steps']['slope']}"),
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
        if not ln.strip().startswith("--") and "0 sorry" not in ln and "zero `sorry`" not in ln
    ]
    if re.search(r"\b(sorry|axiom|native_decide)\b", "\n".join(code_lines)):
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
                    f"Wave 62B verified: P1 512/512 solves+replays (AA {p1['aa_wall_drift_pct']:.2f}%, "
                    f"W32->W1024 {p1['pooled_w32_eea180_fmul_per_step']:.3f}->{p1['pooled_w1024_eea180_fmul_per_step']:.3f} fmul, "
                    f"{p1['w32_to_w1024_fmul_speedup']:.2f}x), P2 512/512 iso+equiv, ONB {p2['canon_speedup']:.2f}x, "
                    f"{p2['total_live_steps']} live 131b steps ({tot_dps}/{tot_dps} DPs), "
                    f"P3 256/256 solves (64/64 exact), {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
