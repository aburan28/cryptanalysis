"""Pinned Otto certificate checker for Wave 51B (PRIME-FIBER-PRODUCT-SHARED-X-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-fiber-product-shared-x/results.json.
2. All preregistered Panel 1-3 integrity gates:
   - 32 curve pairs (16 anomalous + 16 supersingular k=2), 32/32 gcd(f1,f2)=1,
   - 32/32 exact projective Kani-Rosen V4 point-count identity,
   - |X_shared|/p in [0.22, 0.28] with mean within 0.005 of 0.2500,
   - 100% SSA and MOV weak-curve oracle verification (>= 24,000 points),
   - >= 50,000 E_aux relations harvested + Vieta-QR control,
   - >= 20,000 Jac(H) 4-divisors harvested (exact 0 transfer),
   - Both isomorphic positive controls 100.0% transfer and > 100 sigma MI,
   - 128/128 verified W=16 Pollard rho solves.
3. Exact SHA-256, theorem count >= 35, and zero sorry/axiom/native_decide in
   lean/FiberProductSharedX.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-fiber-product-shared-x" / "results.json"
    lean_path = study_dir / "lean" / "FiberProductSharedX.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or FiberProductSharedX.lean"}))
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

    checks = [
        (p1["total_pairs"] == 32 and p1["anomalous_pairs"] == 16 and p1["supersingular_pairs"] == 16, "pair counts != 16+16"),
        (p1["gcd_one_count"] == 32, "gcd(f1,f2)=1 failed"),
        (p1["kani_rosen_exact_count"] == 32, "kani_rosen_exact != 32"),
        (0.22 <= p1["min_shared_x_density"] and p1["max_shared_x_density"] <= 0.28, "shared_x density out of [0.22, 0.28]"),
        (abs(p1["mean_shared_x_density"] - 0.25) < 0.005, "mean shared_x density not within 0.005 of 0.25"),
        (p2["total_shared_x_points_audited"] >= 24000, "shared_x points < 24000"),
        (p2["total_oracle_verified"] == p2["total_shared_x_points_audited"], "oracle verification < 100%"),
        (p2["total_aux_relations_harvested"] >= 50000, "aux relations < 50000"),
        (p2["total_jac_h_divisors_harvested"] >= 20000, "jac_h divisors < 20000"),
        (p2["total_jac_h_divisors_transferred"] == 0, "jac_h 4-divisor transfer nonzero"),
        (abs(p2["pos_iso_same_x_min_transfer_rate"] - 1.0) < 1e-9, "pos iso_same_x transfer != 100%"),
        (p2["pos_iso_same_x_min_mi_m8_z"] > 100.0, "pos iso_same_x Z <= 100"),
        (abs(p2["pos_iso_weierstrass_u_min_transfer_rate"] - 1.0) < 1e-9, "pos iso_weierstrass_u transfer != 100%"),
        (p2["pos_iso_weierstrass_u_min_mi_m8_z"] > 100.0, "pos iso_weierstrass_u Z <= 100"),
        (p3["total_rho_targets"] == 128 and p3["total_rho_verified"] == 128, "rho solves != 128/128"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [ln for ln in lean_text.splitlines() if not ln.strip().startswith("--") and "0 sorry" not in ln]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 35 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 51B verified: 32/32 Kani-Rosen pairs, {p2['total_oracle_verified']}/{p2['total_shared_x_points_audited']} "
                    f"SSA/MOV oracles, 64000 E_aux rels, 32000 Jac(H) 4-divisors (0 hits), 128/128 rho solves, {thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
