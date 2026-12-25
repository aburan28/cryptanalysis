#!/usr/bin/env python3
"""Pinned Otto V0-evaluator verifier for EXP-BIN-FFD-AUDIT-001."""

import hashlib
import json
import pathlib
import re
import sys

req = json.loads(sys.stdin.read())
claim = req["artifact"]
lab_dir = pathlib.Path(__file__).parent

m_path = lab_dir / claim["measurements_file"]
m_bytes = m_path.read_bytes()
assert hashlib.sha256(m_bytes).hexdigest() == claim["measurements_sha256"], "measurements sha256 mismatch"
m = json.loads(m_bytes.decode("utf-8"))

assert m["schema"] == "bin-ffd-audit/v1"
assert m["experiment_id"] == "EXP-BIN-FFD-AUDIT-001"
assert m["wall_s"] < 45.0, f"wall_s {m['wall_s']} >= 45s"

# Panel 1(a): exact n=n'=4, x_R=1 finite counterexample
p1a = m["panel1a_counterexample"]
assert p1a["sha256_matches_frozen"] is True
assert p1a["curve_y_witnesses"] == [6, 7]
assert p1a["set_or_bug_extra_masks"] == [1, 17, 129]
assert p1a["set_or_bug_eval_mismatches"] == 64
assert p1a["xor_eval_mismatches"] == 0
assert p1a["direct_ranks"] == [1, 11, 53]
assert p1a["direct_top_projections"] == [1, 10, 41]
assert p1a["direct_new_falls"] == [0, 0, 1]
assert p1a["closed_ranks"] == [1, 11, 79]
assert p1a["closed_top_projections"] == [1, 10, 56]
assert p1a["closed_new_falls"] == [0, 0, 12]
assert p1a["dual_closure_agree"] is True
assert p1a["witness_u0W_direct3_rank_before"] == 53
assert p1a["witness_u0W_direct3_rank_after"] == 54
assert p1a["d_fake_ff"] == 2
assert p1a["d_true_ff"] == 3
assert p1a["d_F4"] == 4
assert p1a["syz_vs_triv_d2"] == [1, 1]
assert p1a["parity_replay_80"]["seeded_80_dual_closure_agree"] == 80
assert p1a["all_checks_passed"] is True

# Panel 1(b): Nagao Lemma 4 & Prop. 5 refutations
p1b = m["panel1b_nagao"]
for wk in ("witness_a", "witness_b"):
    w = p1b[wk]
    assert w["d_fake_no_sfe"] == 2
    assert w["d_fake_with_sfe"] == 2
    assert w["fake_inert"] is True
    assert w["d_true_outside"] == 3
    assert w["d_true_inside"] == 3
    assert w["u4_holds"] is False
    assert w["refutes_both_placements"] is True
assert p1b["random_pairs"] == 400
assert p1b["random_fake_inert_count"] == 400
assert p1b["random_u4_false_positives"] == 0
assert p1b["random_u4_sound"] == p1b["random_u4_discharged"]
assert p1b["random_violations_inside"] > 0
lr = p1b["linear_recombination"]
assert lr["d_true_ff_original"] == 2
assert lr["d_true_ff_recombined"] == 3
assert lr["identical_solution_set"] is True
assert lr["ideal_equal_at_d3"] is True
assert p1b["coset_shift_d_f4_varies_cases"] >= 1
assert p1b["coset_shift_d_true_ff_varies_cases"] >= 1

# Panel 1(c): 128-instance gap ladder + prime-field controls
p1c = m["panel1c_gap_ladder"]
assert p1c["total_instances"] == 128
assert p1c["dual_closure_agree"] == 128
assert p1c["msolve_ok"] == 128
assert p1c["d_fake_le_d_true"] == 128
assert p1c["d_fake_lt_d_true"] >= 5
assert p1c["d_F4_gt_d_true"] >= 90
assert p1c["max_d_F4"] >= 5
assert p1c["m3_n11_d_F4_gt_4_count"] >= 1
for pc in p1c["prime_field_controls"]:
    assert pc["transfers_to_prime_field_fp"] is False
    assert pc["boolean_idempotent_elements"] == 2
    assert pc["frobenius_nonlinear_rate"] > 0.85

# Panel 2: omega = 9/4 operational barrier
p2 = m["panel2_omega_barrier"]
assert p2["omega_nine_quarters_c_exact"] == [3, 2]
assert abs(p2["kn_lit_n131_margin_bits"] - 8.16) < 1e-6
assert p2["transfers_to_prime_field_fp"] is False
for r in p2["rows"]:
    assert r["transfers_to_prime_field_fp"] is False
    if r["curve"] == "ECC2K-130" and abs(r["omega"] - 2.25) < 1e-6:
        assert r["margin_over_rho_min_bits"] >= 8.15
    if r["curve"] == "K-163" and abs(r["omega"] - 2.25) < 1e-6:
        assert r["margin_over_rho_min_bits"] > 0.0

# Panel 3: Lean 4 file digest, theorem count, zero sorry / native_decide
l_path = lab_dir / claim["lean_file"]
l_bytes = l_path.read_bytes()
assert hashlib.sha256(l_bytes).hexdigest() == claim["lean_sha256"], "lean sha256 mismatch"
lean_code = re.sub(r"/\-.*?\-/", "", l_bytes.decode("utf-8"), flags=re.S)
lean_code = "\n".join(line.split("--", 1)[0] for line in lean_code.splitlines())
assert not re.search(r"\bsorry\b", lean_code), "sorry token found"
assert not re.search(r"\bnative_decide\b", lean_code), "native_decide token found"
thm_count = len(re.findall(r"(?m)^\s*theorem\s+", lean_code))
assert thm_count == claim["lean_theorems"] == 43, f"expected 43 theorems, found {thm_count}"

score = 80 + 400 + 128 + thm_count
print(json.dumps({
    "status": "accept",
    "score": score,
    "detail": (
        f"wall={m['wall_s']:.3f}s (<45s), P1a_ok=true (d_fake=2<d_true=3<d_F4=4<d_reg=5, closed 1/11/79, new 0/0/12), "
        f"Nagao_L4={p1b['random_violations_inside']}/400 inside viol (U4_fp=0), recomb=2->3, "
        f"coset_dF4_varies={p1b['coset_shift_d_f4_varies_cases']}/5 (d_true={p1b['coset_shift_d_true_ff_varies_cases']}/5), "
        f"gap_dF4>dtrue={p1c['d_F4_gt_d_true']}/128 (max_dF4={p1c['max_d_F4']}, m3_n11_gt4={p1c['m3_n11_d_F4_gt_4_count']}/10), "
        f"n131_9_4_margin=+{p2['kn_lit_n131_margin_bits']:.2f}b, F_p_transfer=false, lean_theorems={thm_count}, sorry=0"
    ),
}))
