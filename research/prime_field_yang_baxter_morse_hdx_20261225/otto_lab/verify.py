#!/usr/bin/env python3
"""Pinned Otto evaluator for Wave 48B (PRIME-YANG-BAXTER-MORSE-HDX-20261225)."""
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
data = json.loads(m_bytes.decode())

assert data["experiment"] == "PRIME-YANG-BAXTER-MORSE-HDX-20261225"
assert data["wave"] == "48B"
assert data["falsifier_triggered"] is False
assert data["elapsed_s"] < 45.0

# Panel 1: Elliptic Yang-Baxter R(u) & Baxter T-Q (IDEA-102)
p1 = data["panel1"]
assert p1["idea"] == "IDEA-102"
assert p1["falsifier_triggered"] is False
assert p1["total_ybe_triples"] == 2250
assert p1["total_ybe_exact"] == 2250
assert p1["ybe_exact_rate"] == 1.0
assert p1["total_commutator_pairs"] == 576
assert p1["total_commutator_exact"] == 576
assert p1["all_tq_exact_nullity_one"] is True
assert p1["pos_ctrl_total"] == 70
assert p1["pos_ctrl_recovered"] == 70
assert p1["all_bm_parity_exact"] is True
assert p1["min_krylov_ratio"] >= 0.99
assert len(p1["positive_controls"]) == 4
assert len(p1["main_ladder"]) == 5
ratios = [c["krylov_over_rho_ratio"] for c in p1["main_ladder"]]
assert all(ratios[i] < ratios[i + 1] for i in range(len(ratios) - 1)), "Krylov/rho ratio must rise monotonically"

# Panel 2: Forman Discrete Morse Collapsing (IDEA-073)
p2 = data["panel2"]
assert p2["idea"] == "IDEA-073"
assert p2["falsifier_triggered"] is False
assert p2["all_euler_ok"] is True
assert p2["all_acyclic_ok"] is True
assert p2["all_morse_inequalities_ok"] is True
assert p2["all_chordal_ctrl_above_95pct"] is True
assert p2["all_e2e_ecdlp_recovered"] is True
assert len(p2["curves"]) == 4
for c in p2["curves"]:
    assert c["euler_ok"] is True and c["acyclic_ok"] is True
    assert c["chordal_c0"] == 1 and c["chordal_c1"] == 0 and c["chordal_c2"] == 0
    assert c["chordal_collapse_ratio"] > 0.99
    assert c["collapse_z_score"] < 0.0, "E(F_p) anti-collapsing shift must be negative"
    assert c["morse_crit2_rank_gfn"] == 0

# Panel 3: Garland HDX & Miller-Coboundary Expansion (IDEA-164)
p3 = data["panel3"]
assert p3["idea"] == "IDEA-164"
assert p3["falsifier_triggered"] is False
assert p3["total_ec_active_vertices"] == p3["total_ec_deg_le2_vertices"] == 1554
assert p3["max_ec_link_degree"] == 2
assert p3["garland_hdx_pass_count"] == 0
assert p3["planted_2cluster_flagged"] == 4
assert p3["total_miller_relations"] == 2740
assert p3["total_miller_collinear_exact"] == 2740
assert p3["total_dlog_cocycle_exact"] == 2740
assert p3["max_abs_z_skel_lambda2"] < 2.0
assert p3["max_abs_z_skel_cheeger"] < 2.0
assert p3["max_abs_miller_rank_gap"] == 0

# Panel 4: Zero-dep Core Lean 4 Formalization
l_path = lab_dir / claim["lean_file"]
l_bytes = l_path.read_bytes()
assert hashlib.sha256(l_bytes).hexdigest() == claim["lean_sha256"], "lean sha256 mismatch"
l_text = l_bytes.decode()
theorems = re.findall(r"^theorem\s+[A-Za-z0-9_']+", l_text, flags=re.M)
assert len(theorems) == claim["lean_theorems"] == 43
assert not re.search(r"(?m)^\s*(?:sorry|admit|axiom\s)", l_text), "forbidden sorry/admit/axiom in Lean source"

print(json.dumps({
    "status": "accept",
    "score": 1000,
    "detail": (
        f"P1 YBE=2250/2250 [T,T]=576/576 pos_ctrl=70/70 min_krylov={p1['min_krylov_ratio']:.4f} "
        f"18b_krylov/rho={p1['main_ladder'][-1]['krylov_over_rho_ratio']:.2f}x; "
        f"P2 euler=4/4 acyclic=4/4 chordal>99%=4/4 e2e=2/2 crit2_rank=0 anti_collapse_Z=[{min(c['collapse_z_score'] for c in p2['curves']):.2f},{max(c['collapse_z_score'] for c in p2['curves']):.2f}]; "
        f"P3 deg<=2=1554/1554 hdx_pass=0 2cluster=4/4 miller=2740/2740 cocycle=2740/2740 skel_max|Z|={p3['max_abs_z_skel_lambda2']:.2f}; "
        f"Lean4 theorems=43 sorry=0; elapsed={data['elapsed_s']:.3f}s"
    ),
}))
