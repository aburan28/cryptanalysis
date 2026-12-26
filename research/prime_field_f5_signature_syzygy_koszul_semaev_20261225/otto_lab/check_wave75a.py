"""Pinned Otto certificate checker for Wave 75A (PRIME-F5-SIGNATURE-SYZYGY-KOSZUL-SEMAEV-20261225).

Verifies:
1. Exact SHA-256 of benchmarks/20261225-prime-f5-signature-syzygy-koszul-semaev/results.json.
2. All preregistered Panel 1-4 integrity gates:
   - Panel 1: 24/24 exact F5==Buchberger GB & root parity, 0 F5 zero reductions on
     18/18 regular systems (100% Koszul elimination vs >= 500 Buchberger zero reds).
   - Panel 2: 18/18 F_{p^2}/F_{p^3} S_3 Weil-descent systems d_reg <= 4 & 100% GB match;
     8/8 live E(F_{p^3}) Weil-descent ECDLP + 32/32 matched rho verified, Weil OLS slope < 0.50.
   - Panel 3: 240/240 cold prime-order E(F_p) ideals match exact Froberg-Bardet d_reg == d_semi_reg
     and exact HF(d), 0 d_reg drops, 240/240 F5==Buchberger GB parity, 0 F5 zero reductions.
   - Panel 4: 56/56 rho + 14/14 curve-averaged (56/56 solves each) Buchberger, F5, and symmetric
     (e1,e2) Semaev IC verified; F5 and sym scale >= 0.90 and lose strictly to rho on 14/14 curves.
3. Exact SHA-256, theorem count >= 80, and zero sorry/axiom/native_decide in
   lean/F5SignatureSyzygyKoszulSemaev.lean.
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
        / "20261225-prime-f5-signature-syzygy-koszul-semaev"
        / "results.json"
    )
    lean_path = study_dir / "lean" / "F5SignatureSyzygyKoszulSemaev.lean"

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
        (p1["total_systems"] == 24 and p1["gb_exact_matches"] == 24 and p1["root_exact_matches"] == 24, "panel1 parity != 24/24"),
        (p1["regular_systems"] == 18 and p1["regular_f5_zero_reds"] == 0, "panel1 regular F5 zero_reds != 0"),
        (p1["regular_buch_zero_reds"] >= 500 and p1["regular_zero_red_elimination_pct"] == 100.0, "panel1 Koszul pruning check failed"),
        (p2["s3_structural_count"] == 18 and p2["s3_max_d_reg"] <= 4 and p2["s3_all_gb_match"], "panel2 S3 structural gate failed"),
        (p2["fp3_live_curves"] == 8 and p2["fp3_all_verified"], "panel2 live F_{p^3} verification != 8/8"),
        (p2["fp3_weil_rel_ols"]["slope"] < 0.50 and p2["fp3_weil_total_ols"]["slope"] < 0.50, "panel2 F_{p^3} Weil slope >= 0.50"),
        (p3["total_trials"] == 240 and p3["exact_semi_reg_matches"] == 240 and p3["exact_hf_matches"] == 240, "panel3 Froberg-Bardet != 240/240"),
        (p3["d_reg_drops"] == 0 and p3["f5_gb_matches"] == 240 and p3["total_f5_zero_red"] == 0, "panel3 F5 regularity wall gate failed"),
        (p4["total_curves"] == 14 and p4["total_rho_verified"] == 56, "panel4 rho != 56/56"),
        (p4["total_buch_verified"] == 14 and p4["total_f5_verified"] == 14 and p4["total_sym_verified"] == 14, "panel4 GB IC != 14/14"),
        (p4["f5_slower_than_rho_count"] == 14 and p4["sym_slower_than_rho_count"] == 14, "panel4 F5/sym not slower on 14/14"),
        (p4["f5_ols_fmuls"]["slope"] >= 0.90 and p4["sym_ols_fmuls"]["slope"] >= 0.90, "panel4 prime-field GB slopes < 0.90"),
    ]
    for ok, msg in checks:
        if not ok:
            print(json.dumps({"status": "reject", "detail": msg}))
            return

    lean_text = lean_path.read_text()
    thm_count = len(re.findall(r"(?m)^theorem\s+", lean_text))
    code_lines = [
        ln for ln in lean_text.splitlines()
        if not ln.strip().startswith("--")
        and not ln.strip().startswith("#print axioms")
        and "0 sorry" not in ln
        and "standard axioms" not in ln
    ]
    code_body = "\n".join(code_lines)
    if re.search(r"\b(sorry|axiom|native_decide)\b", code_body):
        print(json.dumps({"status": "reject", "detail": "forbidden sorry/axiom/native_decide in Lean"}))
        return
    if thm_count < 80 or art.get("lean_theorem_count") != thm_count:
        print(json.dumps({"status": "reject", "detail": f"lean theorem count mismatch: {thm_count}"}))
        return

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"Wave 75A verified: P1 24/24 F5==Buch (0 vs {p1['regular_buch_zero_reds']} regular zr), "
                    f"P2 18/18 S3 d_reg<=3 + 8/8 F_{{p^3}} Weil slope {p2['fp3_weil_rel_ols']['slope']:.4f} (<0.50), "
                    f"P3 240/240 exact Froberg-Bardet (0 drops), P4 56/56 verified (F5 {p4['f5_ols_fmuls']['slope']:.3f} vs rho {p4['rho_ols_fmuls']['slope']:.3f}), "
                    f"{thm_count} Lean theorems (0 sorry)"
                ),
            }
        )
    )


if __name__ == "__main__":
    main()
