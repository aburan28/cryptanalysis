#!/usr/bin/env python3
"""Exact field-of-definition and completed local descent ledger."""

from __future__ import annotations

import argparse
import importlib.util
import json
import shutil
import sys
from pathlib import Path


ROOT = Path(__file__).parents[1]
SPEC = importlib.util.spec_from_file_location("nist_333", ROOT / "src" / "nist_333.py")
nist = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules["nist_333"] = nist
SPEC.loader.exec_module(nist)


def build_status():
    artifact = json.loads((ROOT / "artifacts" / "p256_finite_field_theta.json").read_text())
    aronhold = json.loads((ROOT / "artifacts" / "p256_aronhold_frobenius.json").read_text())
    full = json.loads((ROOT / "artifacts" / "p256_full_bitangents.json").read_text())
    prereq = json.loads((ROOT / "artifacts" / "p256_jacobian_prerequisites.json").read_text())
    bundle = nist.build_p256()
    field = bundle["basis_points"][0][0].ctx
    fp3 = field.base
    p = nist.CURVES["P-256"]["p"]

    coefficients = []
    for row in artifact["quartic"]:
        raw = row["coefficient"]
        a = fp3.e([int(value, 16) for value in raw["a"]])
        b = fp3.e([int(value, 16) for value in raw["b"]])
        coefficients.append(field.e(a, b))
    all_quadratic_components_zero = all(not value.b for value in coefficients)
    all_fixed_by_p3 = all(value ** (p**3) == value for value in coefficients)
    all_fixed_by_p = all(value**p == value for value in coefficients)
    return {
        "format": "nist-p256-descent-status-v2",
        "reconstruction": {
            "candidate_artifact": "artifacts/p256_finite_field_theta.json",
            "theta_pattern": {
                "odd_zero": artifact["odd_theta_zero_count"],
                "even_nonzero": artifact["even_theta_nonzero_count"],
                "violations": artifact["theta_pattern_violations"],
            },
            "quartic_term_count": artifact["quartic_term_count"],
            "aronhold_bitangent_checks": artifact["aronhold_bitangent_checks"],
            "candidate_constructed": True,
        },
        "exact_field_audit": {
            "ambient_torsion_field_degree": 6,
            "all_quadratic_extension_components_zero": all_quadratic_components_zero,
            "all_coefficients_fixed_by_p_cubed": all_fixed_by_p3,
            "all_coefficients_fixed_by_p": all_fixed_by_p,
            "minimal_field_conclusion": "the displayed candidate is over F_(p^3), not over F_p"
            if all_quadratic_components_zero and all_fixed_by_p3 and not all_fixed_by_p
            else "field audit did not establish the expected cubic-only state",
        },
        "descent_diagnostic": {
            "magma_input": "handoff/p256_descent_diagnostic.m",
            "local_exact_certificate": "artifacts/p256_full_bitangents.json",
            "local_magma_available": shutil.which("magma") is not None,
            "local_sage_available": shutil.which("sage") is not None,
            "local_python_checks": {
                "all_28_bitangents": full["distinct_projective_line_count"] == 28,
                "all_28_labels": full["all_28_theta_characteristics_assigned"],
                "all_28_correspondences": full["frobenius_descent"]["all_28_labeled_line_correspondences"],
                "quartic_pullback": full["frobenius_descent"]["quartic_pullback_proportional"],
                "projective_cocycle": full["frobenius_descent"]["projective_cocycle_scalar_identity"],
                "hilbert_90": full["frobenius_descent"]["hilbert_90_descent"]["hilbert_90_equation_verified"],
                "round_trip": full["frobenius_descent"]["hilbert_90_descent"]["exact_coordinate_round_trip_verified"],
                "smooth": full["frobenius_descent"]["hilbert_90_descent"]["projectively_smooth_over_algebraic_closure"],
            },
            "external_validation_completed": False,
        },
        "local_frobenius_bitangent_audit": {
            "artifact": "artifacts/p256_aronhold_frobenius.json",
            "all_odd_characteristics": aronhold["all_odd_characteristics_count"],
            "orbit_histogram": aronhold["full_odd_frobenius_orbit_histogram"],
            "rational_bitangents_predicted": aronhold["rational_bitangent_count_predicted"],
            "known_aronhold_lines_preserved": aronhold["images_remaining_in_selected_aronhold_system"],
            "seven_line_shortcut_available": aronhold["selected_aronhold_stable"],
            "seven_line_audit_consequence_at_that_stage": aronhold["descent_consequence"],
            "full_line_equations_now_constructed": 28,
        },
        "resolved_obstruction": {
            "previous_gap": "remaining 21 bitangents and Frobenius/Hilbert-90 descent",
            "resolution": "exact elimination, contact-conic labeling, and matrix Hilbert 90",
            "independent_external_validation_completed": False,
        },
        "jacobian_prerequisites": {"artifact":"artifacts/p256_jacobian_prerequisites.json","all_checks_pass":prereq["verification"]["all_checks_pass"],"canonical_divisor":prereq["jacobian_representation"]["rational_canonical_divisor"]},
        "remaining_transfer_obligation": "destination Weil basis, signed divisor lift, executable polarized dual",
        "status": "smooth P-256 quotient quartic over F_p constructed locally; independent replay and signed transfer remain open",
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    encoded = json.dumps(build_status(), indent=2, sort_keys=True) + "\n"
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(encoded)
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
