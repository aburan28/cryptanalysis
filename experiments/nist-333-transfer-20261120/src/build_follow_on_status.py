#!/usr/bin/env python3
"""Aggregate the six owner obligations without promoting interface work."""

from __future__ import annotations

import json
import shutil
from pathlib import Path


ROOT = Path(__file__).parents[1]


def read(name):
    return json.loads((ROOT / "artifacts" / name).read_text())


def build_status():
    point_map = read("p224_point_map_status.json")
    prerequisites = read("p224_jacobian_prerequisites.json")
    p256 = read("p256_descent_status.json")
    frobenius = read("p224_frobenius_certificate.json")
    complexity = read("complexity_mechanism_status.json")
    retained_theta = read("p224_finite_field_theta.json")
    recovered_bitangents = read("p224_unlabelled_bitangents.json")
    return {
        "format": "nist-333-six-owner-obligations-v2",
        "standing": "producer audit; every item remains [pcc:unverified]",
        "items": {
            "1_p224_source_to_jacobian_map": {
                "status": "partial",
                "completed": [
                    "exact 64-coordinate source-to-quotient Kummer map",
                    "eleven-polynomial signed-root verifier and destination re-encoding boundary",
                    "theta producer now serializes its seven Aronhold lines on a future admitted rerun",
                    "hash-bound 28-line marking/descent receipt verifier and P-224 destination-bridge loader",
                    "exact P-256 control census showing two Aronhold completions of the first four anchors",
                    "all 28 unlabelled P-224 bitangents recovered exactly over F_(p^3) and directly reverified",
                ],
                "evidence": [
                    "artifacts/p224_point_map_status.json",
                    "src/signed_divisor_lift.py",
                    "src/finite_field_theta.py",
                    "src/marking_descent_receipt.py",
                    "src/bitangent_recovery.py",
                    "src/p224_bitangent_recovery.py",
                    "artifacts/p224_unlabelled_bitangents.json",
                ],
                "recovered_unlabelled_bitangent_count": recovered_bitangents[
                    "distinct_projective_line_count"
                ],
                "retained_p224_marking_available": "aronhold_lines" in retained_theta,
                "open": (
                    "the frozen theta artifact has no retained line coordinates and no P-224 marking receipt; "
                    "the recovered 28-line set is unlabelled and is not a theta marking; "
                    "the P-256 control shows the first four anchors do not uniquely select the final three; "
                    "source-image roots, signed effective divisors, Groebner solve, interpolation, and held-out "
                    "map checks are open"
                ),
            },
            "2_end_to_end_correspondence": {
                "status": "partial",
                "completed": [
                    "selected kernel has order 27 in the exact source construction",
                    "three generators collapse at Kummer level and a transverse control is distinguished",
                    "hash-bound actual-group-law dual verifier interface exists",
                ],
                "evidence": [
                    "artifacts/evidence.json",
                    "artifacts/p224_point_map_status.json",
                    "src/polarized_dual_verifier.py",
                ],
                "executable_signed_dual_composition_complete": point_map[
                    "polarized_dual_certificate"
                ]["executable_signed_dual_composition_complete"],
                "open": (
                    "global signed correspondence, exceptional charts, actual-group homomorphism fixtures, "
                    "exact kernel equality in that backend, and both multiplier-three compositions"
                ),
            },
            "3_practical_jacobian_arithmetic": {
                "status": "backend_handoff_implemented_not_executed",
                "completed": [
                    "two rational smooth contacts and [D3-3P1] encoding",
                    "exact accepted-quartic Sage Khuri-Makdisi handoff",
                    "receipt assertions for zero, addition, negation, scalar multiplication, addflip, and divisor round trip",
                ],
                "evidence": [
                    "artifacts/p224_jacobian_prerequisites.json",
                    "src/export_p224_sage_jacobian.py",
                    "handoff/p224_jacobian_km.sage",
                ],
                "rational_base_checks_pass": prerequisites["verification"]["all_checks_pass"],
                "sage_available_in_current_environment": shutil.which("sage") is not None,
                "open": "execute and bind the Sage receipt; connect map evaluation and pi-dagger retraction",
            },
            "4_p256_separate_reconstruction": {
                "status": "partial",
                "completed": [
                    "P-256-specific non-scalar-Frobenius theta reconstruction",
                    "all 28 labeled bitangents, projective cocycle, Hilbert-90 descent, and smooth F_p quartic",
                    "retained P-256 marking/descent replay through the portable receipt verifier",
                    "P-256 destination bridge/root/dual verifier implementations",
                ],
                "evidence": [
                    "artifacts/p256_finite_field_theta.json",
                    "artifacts/p256_full_bitangents.json",
                    "artifacts/p256_descent_status.json",
                    "src/marking_descent_receipt.py",
                    "src/destination_weil_bridge.py",
                    "src/signed_divisor_lift.py",
                    "src/polarized_dual_verifier.py",
                ],
                "all_local_descent_checks_pass": all(
                    p256["descent_diagnostic"]["local_python_checks"].values()
                ),
                "open": "checkpoint-admitted exact bridge run, source-image signed root, and P-256 correspondence backend",
            },
            "5_complexity_changing_mechanisms": {
                "status": "bounded_screen_complete_no_qualifying_mechanism",
                "completed": "primary-source exponent screen and executable full-stage exponent admission function",
                "evidence": [
                    "artifacts/complexity_mechanism_status.json",
                    "src/complexity_mechanism_status.py",
                ],
                "same_field_route_admitted": complexity["accepted_route"]["admitted"],
                "same_field_complete_exponent_in_p": complexity["accepted_route"][
                    "complete_exponent_in_p"
                ],
                "open": (
                    "no smaller-field subgroup-preserving transfer and no fixed-genus-three complete "
                    "relation algorithm below exponent 1/2 was identified"
                ),
                "nonclaim": complexity["nonclaim"],
            },
            "6_independent_quotient_certification": {
                "status": "verifier_ready_counts_missing",
                "completed": [
                    "exact expected (1-t*T+p*T^2)^3 polynomial",
                    "independent-count verifier reconstructing c1,c2,c3 by Newton identities and c4,c5,c6 by the functional equation",
                    "hash-bound degree-1/2/3 count certificate schema and mutation controls",
                ],
                "evidence": [
                    "artifacts/p224_frobenius_certificate.json",
                    "src/independent_frobenius_verifier.py",
                ],
                "full_independent_certification": frobenius["certification_status"][
                    "full_independent_certification"
                ],
                "open": "produce independent #C(F_p), #C(F_(p^2)), and #C(F_(p^3)) receipts",
            },
        },
        "summary": {
            "fully_closed_items": [],
            "interface_or_evidence_advanced_items": [1, 2, 3, 4, 5, 6],
            "weakest_open_obligation": (
                "signed P-224 source-to-Jacobian correspondence: retained destination marking, "
                "source-image root recovery, and an actual-group-law forward/transpose backend"
            ),
            "scientific_execution_blocker": (
                "the accepted P-224 theta artifact does not retain the labelled Aronhold marking or a "
                "theta-derived discriminator needed to bind the recovered 28-line set"
            ),
        },
    }


def main():
    result = build_status()
    output = ROOT / "artifacts" / "follow_on_status.json"
    output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(output)


if __name__ == "__main__":
    main()
