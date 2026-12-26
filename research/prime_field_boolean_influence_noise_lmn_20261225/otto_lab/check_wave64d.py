"""Pinned Otto certificate checker for Wave 64D (PRIME-BOOLEAN-INFLUENCE-NOISE-LMN-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-boolean-influence-noise-lmn/results.json.
2. All preregistered Panel 1, Panel 2, and Panel 3 integrity gates:
   - Parseval error < 1e-12 and direct-vs-Fourier influence discrepancy < 1e-12 across all
     controls (16 1A + 4 1B) and all 120 prime-order E(F_p) FWHT spectra.
   - Control 1A min LMN accuracy >= 0.85 and 16/16 GL heavy-character detection & parity.
   - Control 1B live anomalous Smart lift: 87,040/87,040 exact recoveries and 100.0% LMN acc.
   - Panel 2: 24 curves / 120 spectra, 0 Fourier coefficients exceeding tau = 4*sqrt(b/2^b),
     max |pooled Z| < 2.0 on total influence, 16b per-bit influence, noise stability,
     distinct-point stability, and max Fourier coefficient; 0 cells reaching |Z| >= 3.0.
   - Panel 3: 16 curves / 80 LMN instances with |mean_acc - 0.50| < 0.01 and max |pooled Z| < 2.0
     in both O(b^2) and O(2^{b/2}) regimes, 0 GL heavy coefficients (80/80 parity), and
     64/64 verified W=16 Pollard rho solves.
3. Exact SHA-256, theorem count >= 55, and zero sorry/axiom/native_decide in
   lean/BooleanInfluenceNoiseLmn.lean.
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
        / "20261225-prime-boolean-influence-noise-lmn"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "BooleanInfluenceNoiseLmn.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(
            json.dumps(
                {
                    "status": "reject",
                    "detail": "missing results.json or BooleanInfluenceNoiseLmn.lean",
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
            json.dumps({"status": "reject", "detail": f"lean_sha256 mismatch: {lean_sha}"})
        )
        return

    d = json.loads(res_path.read_text())
    p1 = d["panel1_summary"]
    p2 = d["panel2_summary"]
    p3 = d["panel3_summary"]

    checks = [
        (p1["controls_1a_count"] == 16 and p1["controls_1b_count"] == 4, "panel1 control counts mismatch"),
        (p1["max_parseval_err"] < 1e-12 and p1["max_inf_discrepancy"] < 1e-12, "panel1 FWHT precision failed"),
        (p1["p1a_min_lmn_acc"] >= 0.85, "panel1a min LMN acc < 0.85"),
        (p1["p1a_gl_detected"] == 16 and p1["p1a_gl_parity_ok"] == 16, "panel1a GL detection/parity != 16/16"),
        (
            p1["p1b_total_smart_points"] == 87040
            and p1["p1b_verified_smart_points"] == 87040,
            "panel1b Smart lifts != 87040/87040",
        ),
        (abs(p1["p1b_min_lmn_acc"] - 1.0) < 1e-9, "panel1b LMN acc != 1.0"),
        (p2["total_curves"] == 24 and p2["total_spectra"] == 120, "panel2 curve/spectra counts mismatch"),
        (p2["max_parseval_err"] < 1e-12 and p2["max_inf_discrepancy"] < 1e-12, "panel2 FWHT precision failed"),
        (p2["total_heavy_coeffs_above_tau"] == 0, "panel2 unexpected heavy coefficients above tau"),
        (p2["max_abs_pooled_z_inf"] < 2.0, "panel2 max |Z| inf >= 2.0"),
        (p2["max_abs_pooled_z_bit_16"] < 2.0, "panel2 max |Z| 16b bit inf >= 2.0"),
        (p2["max_abs_pooled_z_stab"] < 2.0, "panel2 max |Z| stab >= 2.0"),
        (p2["max_abs_pooled_z_distinct"] < 2.0, "panel2 max |Z| distinct stab >= 2.0"),
        (p2["max_abs_pooled_z_wle"] < 3.0, "panel2 max |Z| wle >= 3.0"),
        (p2["max_abs_pooled_z_maxcoeff"] < 2.0, "panel2 max |Z| maxcoeff >= 2.0"),
        (p3["total_curves"] == 16 and p3["total_lmn_instances"] == 80, "panel3 counts mismatch"),
        (abs(p3["lmn_b2_mean_acc"] - 0.5) < 0.01, "panel3 LMN O(b^2) acc outside 0.50 +/- 0.01"),
        (abs(p3["lmn_sqrt_mean_acc"] - 0.5) < 0.01, "panel3 LMN O(2^{b/2}) acc outside 0.50 +/- 0.01"),
        (p3["max_abs_pooled_z_lmn_b2"] < 2.0 and p3["max_abs_pooled_z_lmn_sqrt"] < 2.0, "panel3 LMN pooled |Z| >= 2.0"),
        (p3["gl_heavy_total"] == 0 and p3["gl_parity_ok"] == 80, "panel3 GL heavy != 0 or parity != 80"),
        (p3["rho_total_solves"] == 64 and p3["rho_verified_solves"] == 64, "panel3 Pollard rho != 64/64"),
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
        and "0 sorry" not in ln
        and "standard axioms" not in ln
        and "#print axioms" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(
            json.dumps(
                {"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}
            )
        )
        return
    if thm_count < 55 or art.get("lean_theorem_count") != thm_count:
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
                    f"Wave 64D verified: 16/16 1A + 4/4 Smart 1B (87040/87040 lifts, min LMN {p1['p1a_min_lmn_acc']:.3f}), "
                    f"24 curves / 120 FWHT spectra (Parseval err {p2['max_parseval_err']:.1e}, 0 heavy coeffs in {p2['total_coeffs_checked']}), "
                    f"LMN {p3['lmn_b2_mean_acc']:.4f}/{p3['lmn_sqrt_mean_acc']:.4f}, 64/64 W=16 rho, "
                    f"{thm_count} Lean 4 theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
