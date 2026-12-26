#!/usr/bin/env python3
import hashlib
import json
import pathlib
import sys

req = json.loads(sys.stdin.read())
claim = req["artifact"]
lab_dir = pathlib.Path(__file__).parent

m_path = lab_dir / claim["measurements_file"]
m_bytes = m_path.read_bytes()
assert hashlib.sha256(m_bytes).hexdigest() == claim["measurements_sha256"], "measurements sha256 mismatch"
data = json.loads(m_bytes.decode())

assert data["experiment"] == "NONKUMMER-ARTIN-SCHREIER-COVERS-20261225"
assert data["atlas_leads"] == [
    "LEAD-TRF-small-genus-cover-general",
    "LEAD-TRF-odd-prime-ghs-cover-floor",
]
assert data["falsifier_triggered"] is False
assert data["panel1_falsifier"] is False
assert data["panel2_falsifier"] is False
assert data["panel3_falsifier"] is False
assert data["transfers_to_prime_field_fp"] is False
assert data["elapsed_s"] < 40.0

# Panel 1 checks
assert data["panel1_total_covers"] == 60
assert data["panel1_exact_matches"] == 60
assert data["panel1_exact_match_rate"] == 1.0
assert data["panel1_nonisogeny_covers"] == 54
assert data["panel1_min_nonisogeny_genus"] == 3
assert data["panel1_genus2_count"] == 0
assert data["panel1_flex_isogenies"] == 6
p1 = data["panel1_records"]
assert len(p1) == 60
assert all(
    r["rh_match"] and r["palindrome_ok"] and r["le_divides_lc"] and r["direct_count_ok"]
    for r in p1
)
assert all(r["measured_genus"] >= r["ell"] >= 3 for r in p1 if r["ramification_r"] > 0)
assert all(
    r["measured_genus"] == 1 and r["l_c"] == r["l_e"]
    for r in p1
    if r["ramification_r"] == 0
)

# Panel 2 checks
assert data["panel2_total_covers"] == 48
assert data["panel2_exact_matches"] == 48
assert data["panel2_exact_match_rate"] == 1.0
assert data["panel2_ramified_min_genus"] == 3
p2 = data["panel2_records"]
assert len(p2) == 48
assert all(
    r["hasse_arf_match"]
    and r["deuring_shafarevich_match"]
    and r["palindrome_ok"]
    and r["le_divides_lc"]
    and r["direct_count_ok"]
    for r in p2
)
assert all(r["measured_genus"] > r["m_as"] for r in p2 if r["m_as"] >= 2)

# Panel 3 checks
assert data["panel3_pushforward_fp_checks"] == 1152
assert data["panel3_pushforward_fp_passed"] == 1152
assert data["panel3_pushforward_as_checks"] == 768
assert data["panel3_pushforward_as_passed"] == 768
assert data["panel3_pushforward_total_checks"] == 1920
assert data["panel3_pushforward_total_passed"] == 1920
assert data["panel3_total_solves"] == 480
assert data["panel3_total_verified"] == 480
assert data["panel3_exact_solve_rate"] == 1.0
assert data["panel3_rho_aa_max_drift"] == 0
assert data["panel3_min_fp_cover_vs_rho_ops30"] > 1.0
assert data["panel3_fp_18b_cover_vs_rho_ops30"] > 1.0
assert len(data["panel3_fp_rows"]) == 4
assert len(data["panel3_ext_rows"]) == 8

# Lean 4 checks
l_path = lab_dir / claim["lean_file"]
l_bytes = l_path.read_bytes()
assert hashlib.sha256(l_bytes).hexdigest() == claim["lean_sha256"], "lean sha256 mismatch"
l_text = l_bytes.decode()
assert "sorry" not in l_text
theorem_count = sum(1 for line in l_text.splitlines() if line.startswith("theorem "))
assert theorem_count == claim["lean_theorems"] == 36, f"expected 36 theorems, found {theorem_count}"

print(
    json.dumps(
        {
            "status": "accept",
            "score": int(data["panel3_pushforward_total_passed"] + data["panel3_total_verified"]),
            "detail": (
                f"panel1=60/60 exact (54/54 non-isogeny g>=ell>=3, 0 genus-2, 6/6 flex 3-isogenies), "
                f"panel2=48/48 exact Hasse-Arf+Deuring-Shafarevich (x-line g=4/7/10, Weil g=7..40), "
                f"panel3=1920/1920 pushforwards + 480/480 exact solves (0 rho A/A drift, "
                f"F_p cover_ic/rho={data['panel3_min_fp_cover_vs_rho_ops30']:.2f}x-{data['panel3_max_fp_cover_vs_rho_ops30']:.2f}x, "
                f"transfers_to_prime_field_fp=false), lean_theorems={theorem_count}, lean_sorry=0"
            ),
        }
    )
)
