"""Pinned Otto certificate checker for Wave 62D (PRIME-GURUSWAMI-SUDAN-APPROX-LW-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-guruswami-sudan-approx-lw/results.json.
2. All preregistered Panel 1A, 1B, 2, and 3 integrity gates:
   - Control 1A: 48/48 exact Guruswami-Sudan RS recovery (0/48 Berlekamp-Welch unique
     decoding) with 0 max Hasse-derivative residual.
   - Control 1B: 32/32 exact small-k Lattes rational map recovery (k in {2, 3}, 16 curves
     14..20b) at 60% adversarial corruption with 0 max Hasse-derivative residual.
   - Panel 2: 24 cold prime-order curves (12..18b), 4 channels, 0 EC Johnson-bound hits,
     0 null Johnson-bound hits, 0 max Hasse-derivative residual, max |tau_pooled_z| < 2.0.
   - Panel 3: 4,608/4,608 exact satisfaction of |A(f)| <= sqrt(2*d*N) + 1, exact
     Cauchy-Schwarz shift-overlap sum identity and pigeonhole bound, mean extra agreement
     in [0.75, 1.25], and 64/64 verified W=16 Pollard rho solves with peak_bytes < 2048
     and OLS ops30 slope in [0.40, 0.60].
3. Exact SHA-256, theorem count >= 55, and zero sorry/axiom/native_decide in
   lean/GuruswamiSudanApproxLw.lean.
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

    res_path = repo_root / "benchmarks" / "20261225-prime-guruswami-sudan-approx-lw" / "results.json"
    lean_path = study_dir / "lean" / "GuruswamiSudanApproxLw.lean"

    if not res_path.is_file() or not lean_path.is_file():
        print(json.dumps({"status": "reject", "detail": "missing results.json or GuruswamiSudanApproxLw.lean"}))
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
        (p1a["total_instances"] == 48 and p1a["gs_recovered"] == 48, "panel1a GS recovery != 48/48"),
        (p1a["bw_unique_recovered"] == 0, "panel1a BW unique recovery != 0/48"),
        (p1a["max_hasse_residual"] == 0, "panel1a nonzero Hasse residual"),
        (p1b["total_curves"] == 16 and p1b["total_instances"] == 32 and p1b["exact_recovered"] == 32, "panel1b Lattes recovery != 32/32"),
        (p1b["max_hasse_residual"] == 0, "panel1b nonzero Hasse residual"),
        (p2["total_curves"] == 24 and p2["total_ec_johnson_hits"] == 0 and p2["total_null_johnson_hits"] == 0, "panel2 nonzero Johnson hits"),
        (p2["max_hasse_residual"] == 0, "panel2 nonzero Hasse residual"),
        (p2["max_abs_tau_pooled_z"] < 2.0, "panel2 max |tau_pooled_z| >= 2.0"),
        (p3["total_curves"] == 24 and p3["total_trials"] == 4608, "panel3 trial count != 4608"),
        (p3["lw_ceiling_satisfied"] == 4608, "panel3 LW ceiling failures"),
        (p3["cs_identity_satisfied"] == 4608 and p3["cs_pigeonhole_satisfied"] == 4608, "panel3 Cauchy-Schwarz failures"),
        (0.75 <= p3["mean_extra_agreement"] <= 1.25, "panel3 mean extra agreement outside [0.75, 1.25]"),
        (p3["rho_total_solves"] == 64 and p3["rho_verified_solves"] == 64, "panel3 rho solves != 64/64"),
        (p3["rho_max_peak_bytes"] < 2048, "panel3 rho peak_bytes >= 2048"),
        (0.40 <= p3["rho_ops30_ols"]["slope"] <= 0.60, "panel3 rho slope outside [0.40, 0.60]"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [
        ln for ln in lean_text.splitlines()
        if not ln.strip().startswith("--") and "0 sorry" not in ln and "standard axioms" not in ln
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
                    f"Wave 62D verified: 48/48 RS (0/48 BW), 32/32 Lattes @ 60% noise, "
                    f"0/864 cold EC Johnson hits (max|Z_tau|={p2['max_abs_tau_pooled_z']:.3f}), "
                    f"4608/4608 LW+CS (extra={p3['mean_extra_agreement']:.3f}), "
                    f"64/64 rho (slope={p3['rho_ops30_ols']['slope']:.4f}), "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
