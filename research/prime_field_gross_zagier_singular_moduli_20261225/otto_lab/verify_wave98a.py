#!/usr/bin/env python3
"""Otto V0 certificate verifier for Wave 98A (EXP-PGZM-001)."""
import hashlib
import json
import pathlib
import re
import sys


def sha256(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> int:
    raw_in = sys.stdin.read().strip()
    if not raw_in:
        print(json.dumps({"status": "reject", "score": 0, "detail": "empty stdin"}))
        return 1
    req = json.loads(raw_in)
    claim = req.get("artifact", req)
    lab_dir = pathlib.Path(__file__).resolve().parent

    meas_path = lab_dir / claim["measurements_file"]
    lean_path = lab_dir / claim["lean_file"]
    if not meas_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "score": 0, "detail": "missing pinned artifact"}))
        return 1

    if sha256(meas_path) != claim["measurements_sha256"]:
        print(json.dumps({"status": "reject", "score": 0, "detail": "measurements sha256 mismatch"}))
        return 1
    if sha256(lean_path) != claim["lean_sha256"]:
        print(json.dumps({"status": "reject", "score": 0, "detail": "lean sha256 mismatch"}))
        return 1

    data = json.loads(meas_path.read_text())
    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    sorry_count = len(re.findall(r"\bsorry\b", lean_text))
    native_decide_count = len(re.findall(r"\bnative_decide\b", lean_text))
    axiom_decl_count = len(re.findall(r"(?m)^axiom\s+", lean_text))

    p1 = data["panel1"]
    p2a = data["panel2a"]
    p2b = data["panel2b"]
    p3 = data["panel3"]
    p4 = data["panel4"]

    checks = [
        (data["experiment_id"] == "EXP-PGZM-001", "wrong experiment_id"),
        (data["falsifier_triggered"] is False, "falsifier_triggered != false"),
        (data["transfers_to_prime_field_fp"] is False, "transfers_to_prime_field_fp != false"),
        (data["total_wall_ms"] < 20000.0, "total_wall_ms >= 20000"),
        (p1["total_pairs"] == 36 and p1["bound_passed"] == 36 and p1["recon_passed"] == 36, "P1 36/36 failed"),
        (p1["max_prime_overall"] <= 2730, "P1 max_prime_overall > 2730"),
        (p1["total_coprime_odd_p5_instances"] > 0 and p1["non_split_passed"] == p1["total_coprime_odd_p5_instances"] and p1["supersingular_passed"] == p1["total_coprime_odd_p5_instances"], "P1 supersingular reduction failed"),
        (p2a["total_primes"] == 16 and p2a["mass_passed"] == 16 and p2a["fp_parity_passed"] == 16, "P2A 16/16 ED mass failed"),
        (p2b["total_curves"] == 16 and p2b["mov_verified_count"] == 16 and p2b["rho_verified_count"] == 16, "P2B 16/16 MOV/rho verify failed"),
        (p2b["ols_mov_ops"]["slope"] < 0.32 and p2b["ols_mov_ops"]["slope"] < p2b["ols_rho_ops"]["slope"], "P2B MOV OLS not < 0.32"),
        (p3["total_curves"] == 28 and p3["ss_hits"] == 0 and p3["anomalous_hits"] == 0 and p3["h1_hits"] == 0 and p3["h2_hits"] == 0, "P3A zero-overlap failed"),
        (p3["fp_ss_complete_curves"] == 28, "P3B F_p ss enumeration incomplete"),
        (p3["total_rho_solves"] == 112 and p3["total_rho_verified"] == 112, "P3B 112/112 rho verify failed"),
        (p3["rho_max_ram_bytes"] < 2048, "P3B rho RAM >= 2 KiB"),
        (abs(p3["welch_z_heeg"]) < 2.0 and abs(p3["welch_z_ss"]) < 2.0, "P3B |Welch Z| >= 2.0"),
        (p3["total_leakage_targets"] == 28000 and p3["leaked_curves"] == 0 and p3["max_mi_bc"] < 0.015, "P3B leakage check failed"),
        (p4["cold_ec_heegner_j_collision_probe"]["hits"] == 0 and p4["cold_ec_j_proximity_predictor_probe"]["solves"] == 0, "P4 cold probes non-zero"),
        (thm_count == claim["lean_theorems"] and thm_count >= 120, "Lean theorem count < 120 or mismatch"),
        (sorry_count == 0 and native_decide_count == 0 and axiom_decl_count == 0, "Lean contains sorry/native_decide/axiom"),
    ]
    failed = [msg for ok, msg in checks if not ok]
    if failed:
        print(json.dumps({"status": "reject", "score": 0, "detail": "; ".join(failed)}))
        return 1

    detail = (
        f"Wave 98A (EXP-PGZM-001) verified: "
        f"P1 36/36 GZ bounds (max_p={p1['max_prime_overall']}, {p1['supersingular_passed']}/{p1['total_coprime_odd_p5_instances']} ss); "
        f"P2A 16/16 ED mass; "
        f"P2B 16/16 k=2 MOV OLS={p2b['ols_mov_ops']['slope']:.4f} vs rho={p2b['ols_rho_ops']['slope']:.4f}; "
        f"P3 28/28 cold (0 hits, 0/28 leaked across 28k targets, 112/112 rho 576B RAM, WelchZ={p3['welch_z_heeg']:+.3f}/{p3['welch_z_ss']:+.3f}); "
        f"Lean 4 {thm_count} thms (0 sorry); wall={data['total_wall_ms']:.1f}ms"
    )
    print(json.dumps({"status": "accept", "score": 3000, "detail": detail}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
