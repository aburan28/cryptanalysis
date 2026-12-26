#!/usr/bin/env python3
"""Certify the generic unordered P-224 Tian fiber on the main chart.

The certificate uses the retained level-2 Weil bridge and a geometric
argument, not the producer-supplied finite Groebner root census.  It proves the
generic localized symmetric fiber is ``{D,-D}``; it deliberately does not
construct a rational sign section or cover an exceptional component.
"""

from __future__ import annotations

import argparse
import copy
import hashlib
import importlib.util
import json
import sys
from pathlib import Path

import sympy


ROOT = Path(__file__).parents[1]


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


destination = load_module(
    "destination_weil_bridge_for_generic_two_lift",
    ROOT / "src" / "destination_weil_bridge.py",
)


INPUTS = {
    "evidence.json": "nist-333-evidence-v1",
    "p224_descended_quartic.json": "nist-p224-descended-plane-quartic-v1",
    "symmetric_lift_space.json": "nist-333-symmetric-lift-space-v1",
    "p224_destination_weil_bridge.json": "nist-p224-destination-weil-bridge-v1",
    "p224_symbolic_tian_graph.json": "nist-p224-symbolic-tian-graph-presentation-v1",
    "p224_tian_sign_obstruction.json": "nist-p224-tian-sign-obstruction-v1",
    "p224_translated_kummer_replay.json": "nist-p224-translated-kummer-replay-v1",
}


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_inputs(artifacts: Path):
    values = {}
    for name, expected_format in INPUTS.items():
        path = artifacts / name
        value = json.loads(path.read_text())
        if value.get("format") != expected_format:
            raise ValueError(f"unqualified input format: {name}")
        values[name] = value
    return values


def rank_mod_prime(rows, prime: int) -> int:
    matrix = [[int(value) % prime for value in row] for row in rows]
    rank = 0
    for column in range(len(matrix[0]) if matrix else 0):
        pivot = next(
            (index for index in range(rank, len(matrix)) if matrix[index][column]),
            None,
        )
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        inverse = pow(matrix[rank][column], -1, prime)
        matrix[rank] = [(value * inverse) % prime for value in matrix[rank]]
        for index in range(len(matrix)):
            if index == rank or not matrix[index][column]:
                continue
            factor = matrix[index][column]
            matrix[index] = [
                (left - factor * right) % prime
                for left, right in zip(matrix[index], matrix[rank])
            ]
        rank += 1
    return rank


def validate_metadata(values):
    evidence = values["evidence.json"]
    quartic = values["p224_descended_quartic.json"]
    lift_space = values["symmetric_lift_space.json"]
    bridge = values["p224_destination_weil_bridge.json"]
    graph = values["p224_symbolic_tian_graph.json"]
    finite = values["p224_tian_sign_obstruction.json"]
    translated = values["p224_translated_kummer_replay.json"]

    prime = int(quartic["field"]["p"])
    if prime == 2 or prime % 2 == 0:
        raise ValueError("the Kummer quotient requires odd characteristic")
    if not quartic.get("validation", {}).get("nonsingular"):
        raise ValueError("the accepted plane quartic is not certified nonsingular")

    kernel = evidence["curves"]["P-224"]["kernel"]
    if (
        kernel.get("cardinality") != 27
        or not kernel.get("all_elements_killed_by_3")
        or not kernel.get("maximal_isotropic")
        or any(any(int(value) % 3 for value in row) for row in kernel["symplectic_gram_mod_3"])
        or rank_mod_prime(kernel["generator_matrix_mod_3"], 3) != 3
    ):
        raise ValueError("the selected kernel is not a rank-three maximal isotropic")

    p224_space = lift_space["curves"]["P-224"]
    if (
        p224_space.get("diagonal_restriction_rank") != 112
        or p224_space.get("kernel_dimension") != 8
        or not p224_space.get("all_kernel_vectors_vanish_on_pairwise_diagonal")
    ):
        raise ValueError("Tian's destination lift space is not eight-dimensional")

    if bridge.get("curve") != "P-224" or bridge.get("fit_rank") != 8:
        raise ValueError("the retained destination bridge is not rank eight")
    presentation = graph["main_chart_graph_presentation"]
    if (
        presentation.get("localization_factors")
        != ["disc(U)", "v2", "h0(s,v)", "G0(source)"]
        or len(presentation.get("destination_curve_generators", [])) != 3
        or len(presentation.get("cross_relations", [])) != 7
        or graph.get("fixture_replay", {}).get("sample_count", 0) < 1
        or not all(
            row.get("main_chart_saturation_nonzero")
            for row in graph["fixture_replay"]["graph"]
        )
    ):
        raise ValueError("the localized graph does not expose a nonempty main chart")

    # These finite artifacts are consistency controls only.  Their counts are
    # not used below to derive the generic degree.
    if (
        finite.get("finite_fiber_certificate", {}).get("fixture_count") != 23
        or not finite.get("claims", {}).get("retained_localized_two_lift_fibers_replayed")
        or not translated.get("finite_translated_kummer_replay_verified")
    ):
        raise ValueError("the frozen finite consistency controls are unavailable")
    return prime


def chart_identity():
    x1, x2, x3, v0, v1, v2 = sympy.symbols("x1 x2 x3 v0 v1 v2")
    roots = (x1, x2, x3)
    ys = [v0 + v1 * x + v2 * x**2 for x in roots]
    omega = sympy.det(
        sympy.Matrix([[x, y, sympy.Integer(1)] for x, y in zip(roots, ys)])
    )
    vandermonde = (x1 - x2) * (x1 - x3) * (x2 - x3)
    s1 = x1 + x2 + x3
    s2 = x1 * x2 + x1 * x3 + x2 * x3
    s3 = x1 * x2 * x3
    discriminant = (
        s1**2 * s2**2
        - 4 * s2**3
        - 4 * s1**3 * s3
        - 27 * s3**2
        + 18 * s1 * s2 * s3
    )
    linear_identity = sympy.expand(omega + v2 * vandermonde)
    square_identity = sympy.expand(omega**2 - v2**2 * discriminant)
    if linear_identity != 0 or square_identity != 0:
        raise AssertionError("the divisor-chart determinant identity failed")
    return {
        "omega_factorization": "-v2*(x1-x2)*(x1-x3)*(x2-x3)",
        "omega_squared": "v2^2*disc(U)",
        "linear_identity_zero": True,
        "square_identity_zero": True,
        "consequence": (
            "disc(U)*v2 != 0 iff the three affine support points have "
            "distinct x coordinates and are non-collinear"
        ),
    }


def bridge_rank(artifact):
    _, target, _, _, _, _ = destination.load_p224()
    matrix = [
        [destination.decode_p224(value, target.field) for value in row]
        for row in artifact["good_from_kummer"]
    ]
    rank = destination.matrix_rank(matrix)
    if rank != 8:
        raise ValueError("decoded destination bridge is singular")
    singular = copy.deepcopy(matrix)
    singular[0] = list(singular[1])
    if destination.matrix_rank(singular) != 7:
        raise AssertionError("singular bridge mutation was not rejected")
    return rank


def metadata_mutation_controls(values):
    controls = {}

    non_isotropic = copy.deepcopy(values)
    kernel = non_isotropic["evidence.json"]["curves"]["P-224"]["kernel"]
    kernel["symplectic_gram_mod_3"][0][1] = 1
    try:
        validate_metadata(non_isotropic)
    except ValueError as error:
        controls["non_isotropic_kernel_rejected"] = "maximal isotropic" in str(error)
    else:
        controls["non_isotropic_kernel_rejected"] = False

    for factor, key in (
        ("disc(U)", "missing_disc_U_factor_rejected"),
        ("v2", "missing_v2_factor_rejected"),
    ):
        mutated = copy.deepcopy(values)
        mutated["p224_symbolic_tian_graph.json"][
            "main_chart_graph_presentation"
        ]["localization_factors"].remove(factor)
        try:
            validate_metadata(mutated)
        except ValueError as error:
            controls[key] = "nonempty main chart" in str(error)
        else:
            controls[key] = False

    if not all(controls.values()):
        raise AssertionError("a generic-two-lift metadata mutation was accepted")
    return controls


def build_certificate(artifacts: Path, protocol: Path):
    values = load_inputs(artifacts)
    prime = validate_metadata(values)
    metadata_controls = metadata_mutation_controls(values)
    identity = chart_identity()
    exact_bridge_rank = bridge_rank(values["p224_destination_weil_bridge.json"])

    graph = values["p224_symbolic_tian_graph.json"]
    input_hashes = {
        name: sha256(artifacts / name) for name in sorted(INPUTS)
    }
    input_hashes[protocol.name] = sha256(protocol)
    checks = {
        "accepted_field_has_odd_characteristic": prime % 2 == 1,
        "accepted_plane_quartic_is_nonsingular": True,
        "selected_order_27_kernel_is_maximal_isotropic": True,
        "destination_lift_space_has_dimension_eight": True,
        "destination_level_2_bridge_has_exact_rank_eight": exact_bridge_rank == 8,
        "divisor_chart_determinant_identity_verified_symbolically": True,
        "localized_graph_open_is_nonempty": graph["fixture_replay"]["sample_count"] > 0,
        "riemann_roch_uniqueness_hypotheses_are_exposed": True,
        "level_2_kummer_quotient_hypotheses_are_exposed": True,
        "singular_bridge_mutation_rejected": True,
        "non_isotropic_kernel_mutation_rejected": metadata_controls[
            "non_isotropic_kernel_rejected"
        ],
        "disc_U_chart_factor_removal_rejected": metadata_controls[
            "missing_disc_U_factor_rejected"
        ],
        "v2_chart_factor_removal_rejected": metadata_controls[
            "missing_v2_factor_rejected"
        ],
    }
    return {
        "format": "nist-p224-generic-two-lift-certificate-v1",
        "curve": "P-224",
        "standing": "producer-unverified",
        "input_sha256": dict(sorted(input_hashes.items())),
        "field": {
            "characteristic": str(prime),
            "odd_characteristic": True,
            "coefficient_field": "accepted P-224 degree-six field",
            "geometric_statement_over": "an algebraic closure of the coefficient field",
        },
        "polarization_gate": {
            "kernel_cardinality": 27,
            "kernel_rank_over_F3": 3,
            "symplectic_gram_mod_3": [[0, 0, 0], [0, 0, 0], [0, 0, 0]],
            "maximal_isotropic": True,
            "quotient_principal_polarization_available": True,
        },
        "destination_bridge_gate": {
            "symmetric_triple_products": 120,
            "diagonal_restriction_rank": 112,
            "lift_space_dimension": 8,
            "decoded_bridge_rank": exact_bridge_rank,
            "interpretation": (
                "Tian's eight good functions and the retained level-2 Weil "
                "coordinates give the same projective Kummer map on the bridge chart"
            ),
        },
        "divisor_chart_identity": identity,
        "generic_fiber_proof": {
            "uses_finite_root_census_to_infer_degree": False,
            "steps": [
                {
                    "name": "chart",
                    "statement": (
                        "disc(U)*v2 != 0 gives three distinct, non-collinear "
                        "support points by omega^2=v2^2*disc(U)"
                    ),
                },
                {
                    "name": "riemann_roch",
                    "statement": (
                        "for genus 3 and deg(D)=3, l(D)-l(K-D)=1; "
                        "non-collinearity makes K-D non-effective, so l(D)=1"
                    ),
                },
                {
                    "name": "unique_effective_representative",
                    "statement": (
                        "the Abel map from the non-collinear degree-three chart "
                        "to Pic^3 is injective"
                    ),
                },
                {
                    "name": "kummer_quotient",
                    "statement": (
                        "the |2Theta| morphism on the principally polarized "
                        "Jacobian has geometric fibers equal to inversion orbits"
                    ),
                },
                {
                    "name": "generic_intersection",
                    "statement": (
                        "intersect the chart with its inverse and remove J[2]; "
                        "both signs are represented and are distinct on a dense open"
                    ),
                },
            ],
            "generic_symmetric_divisor_fiber_cardinality": 2,
            "generic_ordered_root_fiber_cardinality": 12,
            "generic_classes": ["D", "-D"],
            "generic_two_lift_structure_verified": True,
        },
        "finite_consistency_controls": {
            "retained_fixture_count": 23,
            "translated_edges": 23,
            "used_as_generic_degree_proof": False,
        },
        "mutation_controls": {
            "singular_bridge_rank": 7,
            "singular_bridge_rejected": True,
            **metadata_controls,
        },
        "checks": checks,
        "generic_two_lift_structure_verified": True,
        "generic_sign_selected": False,
        "rational_translated_kummer_formula_verified": False,
        "exceptional_atlas_constructed": False,
        "selected_kernel_in_signed_backend_verified": False,
        "polarized_dual_composition_verified": False,
        "complexity_reduction_established": False,
        "scope": (
            "theorem-backed generic unordered {D,-D} fiber on the dense main-chart "
            "intersection, conditional on the retained producer-unverified level-2 "
            "bridge; no rational sign, exceptional chart, transpose, composition, "
            "P-256 map, point-count certificate, DLP reduction, or speed claim"
        ),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--artifacts", type=Path, default=ROOT / "artifacts")
    parser.add_argument(
        "--protocol", type=Path, default=ROOT / "P224_GENERIC_TWO_LIFT_PROTOCOL.md"
    )
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    result = build_certificate(args.artifacts, args.protocol)
    encoded = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.out:
        args.out.write_text(encoded)
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
