#!/usr/bin/env python3
"""Otto V0-certificate checker for CONORMAL-WNU-TORSOR-DESCENT-20261223.

Verifies the committed results/measurements.json digest and checks every frozen
gate across Panel 1 (ECDLP-IDEA-159), Panel 2 (ECDLP-IDEA-158), and Panel 3
(ECDLP-IDEA-010).
"""
from __future__ import annotations

import hashlib
import json
import os
import sys


def main() -> int:
    payload = json.loads(sys.stdin.read())
    art = payload["artifact"]
    params = payload.get("params", {})

    meas_rel = params.get("measurements_rel", "../results/measurements.json")
    meas_path = os.path.normpath(os.path.join(os.getcwd(), meas_rel))
    if not os.path.isfile(meas_path):
        print(json.dumps({"status": "reject", "detail": f"missing {meas_rel}"}))
        return 0

    raw_bytes = open(meas_path, "rb").read()
    actual_sha = hashlib.sha256(raw_bytes).hexdigest()
    want_sha = art.get("measurements_sha256")
    if actual_sha != want_sha:
        print(json.dumps({
            "status": "reject",
            "detail": f"sha256 mismatch: expected {want_sha}, got {actual_sha}",
        }))
        return 0

    d = json.loads(raw_bytes.decode("utf-8"))
    p1 = d["panel1_idea159"]
    p2 = d["panel2_idea158"]
    p3 = d["panel3_idea010"]

    checks = [
        ("elapsed_under_40s", d["elapsed_s"] < 40.0),
        ("p1_curves_48", p1["ordinary_curves_tested"] == 48),
        ("p1_etale_57600", p1["total_etale_witnesses"] == 57600),
        ("p1_fit_unit_100pct", p1["fit_generic_unit_total"] == 57600),
        ("p1_semaev_unit_100pct", p1["semaev_generic_unit_total"] == 57600),
        ("p1_polar_net3_100pct", p1["polar_net3_unit_total"] == 57600),
        ("p1_deriv_id_0_mismatch", p1["semaev_deriv_identity_mismatches"] == 0),
        ("p1_ramified_collisions_100pct", p1["ramified_valuation_collisions"] == p1["total_ramified_pairs_tested"] == 28800),
        ("p1_planted_toric_4800", p1["planted_toric_recovered"] == p1["planted_toric_trials"] == 4800),
        ("p1_2tors_vanish", p1["two_torsion_vanishing_hits"] == p1["two_torsion_vanishing_checks"] > 0),
        ("p2_curves_48", p2["curves_tested"] == 48),
        ("p2_exh_0_coll", p2["exhaustive_window_collisions"] == 0 and p2["exhaustive_6atom_mismatches"] == 0),
        ("p2_sampled_24000", p2["sampled_orientation_exact"] == p2["sampled_orientation_trials"] == 24000),
        ("p2_add7_true_24000", p2["add7_true_accepted"] == p2["add7_true_trials"] == 24000),
        ("p2_add7_false_rej", p2["add7_false_sign_rejected"] == p2["add7_false_sign_trials"] > 0),
        ("p2_branch_del_3158496", p2["total_proper_subsets_failed"] == p2["total_proper_subsets_checked"] == 3158496),
        ("p2_planted_wnu_96", p2["total_planted_wnu_found"] == 96),
        ("p2_nondeg_wnu_0", p2["total_nondeg_kummer_wnu_survivors"] == 0),
        ("p3_solves_1240", p3["verified_cold_solves"] == p3["total_cold_solves"] == 1240),
        ("p3_false_certs_0", p3["false_certificates"] == 0),
        ("p3_corrupted_1000", p3["corrupted_negctrl_rejected"] == p3["corrupted_negctrl_tested"] == 1000),
        ("p3_orbit_cancel_1000", p3["orbit_sum_cancellation_confirmed"] == p3["orbit_sum_cancellation_tested"] == 1000),
        ("p3_d2_defect_ge_044", p3["mean_d2_coset_defect"] >= 0.44),
        ("p3_d7_defect_ge_080", p3["mean_d7_coset_defect"] >= 0.80),
        ("p3_r2_parity_1", abs(p3["regime2_exact_yield_parity"] - 1.0) < 1e-9),
        ("p3_20b_abl_gt_8x", p3["pooled_20b_ablated_over_rho_ops30"] > 8.0),
        ("p3_20b_d7_can_gt_25x", p3["d7_20b_canonical_over_rho_ops30"] > 25.0),
    ]
    failed = [name for name, ok in checks if not ok]
    if failed:
        print(json.dumps({"status": "reject", "detail": "failed gates: " + ", ".join(failed)}))
        return 0

    print(json.dumps({
        "status": "accept",
        "detail": (
            f"All {len(checks)} frozen gates passed for CONORMAL-WNU-TORSOR-DESCENT-20261223 "
            f"(sha256={actual_sha[:16]}, verdict=TRIPLE-OBSTRUCTION-CONFIRMED-GENERIC-STALK-KUMMER-WNU-TORSOR-BRANCH)"
        ),
    }))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
