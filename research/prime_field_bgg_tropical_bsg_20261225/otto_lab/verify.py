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

assert data["study_id"] == "PRIME-BGG-TROPICAL-BSG-20261225"
assert data["falsifier_triggered"] is False
assert data["elapsed_s"] < 45.0

# Panel 1: Rectangular BGG / Tate-Resolution Exterior-Algebra Kernel (IDEA-152)
p1 = data["panel1"]
assert p1["curve_count"] == 32
assert p1["j0_count"] == 8 and p1["j1728_count"] == 8 and p1["generic_count"] == 16
assert p1["total_d2_checks"] == p1["total_d2_zeros"] == 6848
assert p1["d2_zero_rate"] == 1.0
assert p1["curve_reg_drop_count"] == 0
assert p1["betti_exact_match_count"] == 32
assert p1["planted_split_drop_count"] == 32
assert p1["planted_split_s3_reg_drop_delta"] == 1
assert p1["planted_split_s4_reg_drop_delta"] == 1
assert len(p1["curves"]) == 32

# Panel 2: Tropical / BKK Exact Mixed Volume & msolve 0.11.0 Monomial-Order Audit
p2 = data["panel2"]
assert p2["toric_ctrl_bezout"] == 512
assert p2["toric_ctrl_mv_cayley"] == p2["toric_ctrl_mv_minkowski"] == p2["toric_ctrl_msolve_roots"] == 8
assert p2["toric_ctrl_collapse_factor"] == 64.0
assert p2["total_cells"] == 27
assert p2["cayley_minkowski_exact_matches"] == 27
assert p2["msolve_parity_ok_count"] == 27
assert abs(p2["s3_raw_mv_bezout_ratio"] - 0.5) < 1e-6
assert abs(p2["s4_raw_mv_bezout_ratio"] - (1.0 / 3.0)) < 1e-5
assert p2["s3_sym_min_mv_bezout_ratio"] > 0.35
assert len(p2["polytopes"]) == 12
assert len(p2["cells"]) == 27

# Panel 3: Elliptic Additive Energy E_+(A) & BSG Approximate-Subgroup Audit + W=16 Pollard Rho
p3 = data["panel3"]
assert p3["curve_count"] == 48
assert p3["velu_certified_count"] == 48
assert p3["rho_verified_count"] == 48
assert p3["max_coord_abs_z"] < 2.5
assert p3["min_coord_k_over_half_b_r13"] > 0.85
assert p3["planted_ap_max_k"] < 2.0
assert p3["planted_ap_mean_separation_r13"] > 100.0
assert p3["planted_ap_mean_separation_r12"] > 100.0
assert p3["planted_ap_exact_formula_matches"] == p3["planted_ap_total_cells"] == 96
assert len(p3["aggregates"]) == 14

# Panel 4: Zero-Dependency Core Lean 4 Formalization
import re
l_path = lab_dir / claim["lean_file"]
l_bytes = l_path.read_bytes()
assert hashlib.sha256(l_bytes).hexdigest() == claim["lean_sha256"], "lean sha256 mismatch"
l_text = l_bytes.decode()
code_no_block = re.sub(r"/-.*?-/", "", l_text, flags=re.S)
code_only = "\n".join(line.split("--", 1)[0] for line in code_no_block.splitlines())
assert not re.search(r"\bsorry\b", code_only), "found sorry in Lean proof body"
assert not re.search(r"^\s*axiom\b", code_only, flags=re.M), "found custom axiom in Lean file"
theorem_count = sum(1 for line in l_text.splitlines() if line.startswith("theorem "))
assert theorem_count == claim["lean_theorems"] == 52, f"expected 52 theorems, found {theorem_count}"

print(
    json.dumps(
        {
            "status": "accept",
            "score": int(p1["curve_count"] + p2["total_cells"] + p3["curve_count"] + theorem_count),
            "detail": (
                f"P1 curves=32 d2_zero=6848/6848 reg_drops=0 betti_match=32/32 split_drops=32/32, "
                f"P2 cells=27 cayley_mink=27/27 parity=27/27 S3_ratio=0.500 S4_ratio=0.333 toric=64.0x, "
                f"P3 curves=48 velu=48/48 rho=48/48 mean_S={p3['rho_mean_s']:.4f} max_coord_|Z|={p3['max_coord_abs_z']:.3f} "
                f"ap_sep_r13={p3['planted_ap_mean_separation_r13']:.1f}x ap_sep_r12={p3['planted_ap_mean_separation_r12']:.1f}x, "
                f"lean_theorems={theorem_count} sorry=0, elapsed={data['elapsed_s']:.3f}s"
            ),
        }
    )
)
