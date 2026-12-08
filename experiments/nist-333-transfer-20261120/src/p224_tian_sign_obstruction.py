#!/usr/bin/env python3
"""Certify the finite sign obstruction of the localized P-224 Tian graph.

The retained level-2 graph has two effective-divisor lifts for each of 23
source fixtures.  This module replays both lifts in permutation-invariant
coordinates, checks that the localized destination equations cut reduced
points there, and records a deterministic scalar that distinguishes the
already oriented finite pairs.

The output is deliberately narrower than a global degree-two or signed-map
claim.  It relies on the retained producer-side Groebner root census and does
not construct an odd rational section, an exceptional atlas, or a transpose.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import sys
import time
from dataclasses import dataclass
from pathlib import Path


ROOT = Path(__file__).parents[1]


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


symmetric = load_module(
    "p224_symmetric_divisor_groebner",
    ROOT / "src" / "p224_symmetric_divisor_groebner.py",
)
additive = load_module(
    "p224_additive_ladder", ROOT / "src" / "p224_additive_ladder.py"
)
ladder = load_module(
    "p224_symmetric_ladder", ROOT / "src" / "p224_symmetric_ladder.py"
)
lift = symmetric.lift
bridge = lift.bridge


COORDINATES = ("s1", "s2", "s3", "v0", "v1", "v2")


@dataclass(frozen=True)
class Family:
    name: str
    source_file: str
    source_format: str
    systems_file: str
    systems_format: str
    orientation_file: str
    orientation_format: str
    root_prefix: str
    root_format: str
    alternate_key: str


FAMILIES = (
    Family(
        "additive",
        "p224_additive_source_fixtures.json",
        "nist-p224-additive-source-fixtures-v1",
        "p224_additive_tian_systems.json",
        "nist-p224-additive-tian-systems-v1",
        "p224_additive_ladder.json",
        "nist-p224-additive-destination-ladder-v1",
        "p224_additive_root_",
        "nist-p224-additive-tian-roots-v1",
        "alternate_divisor_sha256",
    ),
    Family(
        "interpolation",
        "p224_interpolation_source_fixtures.json",
        "nist-p224-interpolation-source-fixtures-v1",
        "p224_interpolation_tian_systems.json",
        "nist-p224-interpolation-tian-systems-v1",
        "p224_interpolation_destination_orientation.json",
        "nist-p224-interpolation-destination-orientation-v1",
        "p224_interpolation_root_",
        "nist-p224-interpolation-tian-roots-v1",
        "alternate_divisor_sha256",
    ),
    Family(
        "weight_four_rational",
        "p224_weight_four_rational_source_fixtures.json",
        "nist-p224-weight-four-rational-source-fixtures-v1",
        "p224_weight_four_rational_tian_systems.json",
        "nist-p224-weight-four-rational-tian-systems-v1",
        "p224_weight_four_rational_destination_orientation.json",
        "nist-p224-weight-four-rational-destination-orientation-v1",
        "p224_weight_four_rational_root_",
        "nist-p224-weight-four-rational-tian-roots-v1",
        "new_alternate_divisor_sha256",
    ),
)


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def json_digest(value) -> str:
    payload = json.dumps(value, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(payload.encode()).hexdigest()


def load_json(path: Path, expected_format: str):
    value = json.loads(path.read_text())
    if (
        value.get("format") != expected_format
        or value.get("curve") != "P-224"
        or value.get("standing") != "producer-unverified"
    ):
        raise ValueError(f"unqualified P-224 artifact: {path}")
    return value


def rank(rows, width: int) -> int:
    matrix = [list(row) for row in rows]
    result = 0
    for column in range(width):
        pivot = next(
            (
                index
                for index in range(result, len(matrix))
                if matrix[index][column]
            ),
            None,
        )
        if pivot is None:
            continue
        matrix[result], matrix[pivot] = matrix[pivot], matrix[result]
        inverse = matrix[result][column].inverse()
        matrix[result] = [value * inverse for value in matrix[result]]
        for index in range(len(matrix)):
            if index == result or not matrix[index][column]:
                continue
            scale = matrix[index][column]
            matrix[index] = [
                left - scale * right
                for left, right in zip(matrix[index], matrix[result])
            ]
        result += 1
        if result == len(matrix):
            break
    return result


def value_and_gradient(polynomial, values, variable_count: int = 6):
    """Evaluate a sparse polynomial and its first derivatives in one pass."""
    field = polynomial.field
    powers = []
    for index, value in enumerate(values):
        maximum = max(
            (exponent[index] for exponent in polynomial.terms), default=0
        )
        row = [field.one]
        for _ in range(maximum):
            row.append(row[-1] * value)
        powers.append(row)

    result = field.zero
    gradient = [field.zero for _ in range(variable_count)]
    for exponent, coefficient in polynomial.terms.items():
        coefficient = field.e(coefficient)
        factors = [
            powers[index][power] for index, power in enumerate(exponent)
        ]
        prefix = [field.one]
        for factor in factors:
            prefix.append(prefix[-1] * factor)
        suffix = [field.one for _ in range(len(factors) + 1)]
        for index in range(len(factors) - 1, -1, -1):
            suffix[index] = factors[index] * suffix[index + 1]
        result += coefficient * prefix[-1]
        for variable in range(variable_count):
            multiplicity = exponent[variable]
            if not multiplicity:
                continue
            gradient[variable] += (
                coefficient
                * field.e(multiplicity)
                * prefix[variable]
                * powers[variable][multiplicity - 1]
                * suffix[variable + 1]
            )
    return result, gradient


def jacobian_rank(equations, values) -> int:
    if len(values) != 7:
        raise ValueError("the localized Tian root requires seven values")
    residuals = []
    rows = []
    for polynomial in equations[:10]:
        value, gradient = value_and_gradient(polynomial, values)
        residuals.append(value)
        rows.append(gradient)
    residuals.append(equations[10].evaluate(values))
    if any(residuals):
        first = next(index for index, value in enumerate(residuals) if value)
        raise ValueError(f"root fails equation {first}")
    return rank(rows, 6)


def field_linear_form(coefficients, coordinates):
    result = coordinates[0].field.zero
    for coefficient, coordinate in zip(coefficients, coordinates):
        result += coordinate * coefficient
    return result


def separator_candidates():
    for index in range(6):
        coefficients = [0] * 6
        coefficients[index] = 1
        yield {
            "kind": "coordinate_projection",
            "name": COORDINATES[index],
            "parameter": None,
            "coefficients": coefficients,
        }
    for parameter in range(1, 116):
        yield {
            "kind": "moment_curve",
            "name": f"L_{parameter}",
            "parameter": parameter,
            "coefficients": [parameter**power for power in range(6)],
        }


def choose_separator(pairs):
    for index, candidate in enumerate(separator_candidates()):
        differences = [
            field_linear_form(candidate["coefficients"], selected)
            - field_linear_form(candidate["coefficients"], inverse)
            for selected, inverse in pairs
        ]
        if all(differences):
            return index, candidate, differences
    raise AssertionError("the frozen separator search did not distinguish every pair")


def build_context(shared, fixture):
    encoded = fixture.get("source_argument")
    if fixture.get("source_argument_sha256") != json_digest(encoded):
        raise ValueError("source argument digest mismatch")
    argument = additive.decode_argument(encoded, shared["target"].field)
    source_kummer = lift.source_kummer(
        shared["engine"], shared["quotient"], shared["theta_null"], argument
    )
    source_image = bridge.apply_bridge(
        shared["matrix"], source_kummer, shared["target"].field
    )
    pivot, normalized, equations = shared["system"].equations(source_image)
    return {
        "source_kummer": source_kummer,
        "source_image": source_image,
        "pivot": pivot,
        "normalized": normalized,
        "ordered_equations": equations,
    }


def validate_root_census(root, fixture_name: str):
    if (
        root.get("fixture") != fixture_name
        or root.get("root_count") != 12
        or root.get("quotient_dimension") != 12
        or not all(root.get("checks", {}).values())
        or not root.get("checks", {}).get("two_six_permutation_orbits")
    ):
        raise ValueError(f"unqualified root census for {fixture_name}")
    orbits = root.get("divisor_orbits", [])
    if len(orbits) != 2:
        raise ValueError(f"{fixture_name} does not have two divisor orbits")
    indices = []
    for orbit in orbits:
        row = orbit.get("ordered_root_indices")
        if not isinstance(row, list) or len(row) != 6 or len(set(row)) != 6:
            raise ValueError(f"{fixture_name} malformed six-permutation orbit")
        indices.extend(row)
    if sorted(indices) != list(range(1, 13)):
        raise ValueError(f"{fixture_name} root indices do not partition 1..12")
    return orbits


def build_certificate(
    artifacts_dir: Path,
    symbolic_graph_path: Path,
    protocol_path: Path,
    progress=None,
):
    report = progress or (lambda _message: None)
    started = time.monotonic()
    bridge_path = artifacts_dir / "p224_destination_weil_bridge.json"
    additive_source_path = artifacts_dir / "p224_additive_source_fixtures.json"
    symbolic_graph = load_json(
        symbolic_graph_path, "nist-p224-symbolic-tian-graph-presentation-v1"
    )
    if (
        not all(symbolic_graph.get("checks", {}).values())
        or not symbolic_graph.get("factorized_main_chart_graph_presented")
        or symbolic_graph.get("symbolic_global_map_verified")
    ):
        raise ValueError("symbolic graph does not preserve the expected boundary")

    shared = additive.build_system_contexts(
        bridge_path, additive_source_path, context_names=()
    )
    target = shared["target"]
    field = target.field
    symmetric_system = symmetric.SymmetricDivisorSystem(
        target, shared["labels"], shared["functions"], shared["r2"]
    )
    theta = bridge.normalized_theta_constants(shared["engine"], shared["quotient"])
    even = bridge.EvenKummer(target, theta)
    report(f"initialized exact P-224 context in {time.monotonic() - started:.3f}s")

    input_hashes = {
        protocol_path.name: sha256(protocol_path),
        symbolic_graph_path.name: sha256(symbolic_graph_path),
        bridge_path.name: sha256(bridge_path),
    }
    fixtures = []
    coordinate_pairs = []
    pair_rows = []
    total_ordered_roots = 0

    for family in FAMILIES:
        source_path = artifacts_dir / family.source_file
        systems_path = artifacts_dir / family.systems_file
        orientation_path = artifacts_dir / family.orientation_file
        source = load_json(source_path, family.source_format)
        systems = load_json(systems_path, family.systems_format)
        orientation = load_json(orientation_path, family.orientation_format)
        input_hashes[source_path.name] = sha256(source_path)
        input_hashes[systems_path.name] = sha256(systems_path)
        input_hashes[orientation_path.name] = sha256(orientation_path)

        if not all(source.get("checks", {}).values()):
            raise ValueError(f"{family.name} source fixtures are not qualified")
        if (
            systems.get("bridge_sha256") != sha256(bridge_path)
            or systems.get(
                "fixtures_sha256"
                if family.name == "additive"
                else "source_fixtures_sha256"
            )
            != sha256(source_path)
        ):
            raise ValueError(f"{family.name} system input binding changed")
        if not all(orientation.get("checks", {}).values()):
            raise ValueError(f"{family.name} orientation is not qualified")

        source_rows = {
            row.get("name"): row for row in source.get("fixtures", [])
        }
        system_rows = {
            row.get("name"): row for row in systems.get("systems", [])
        }
        if (
            None in source_rows
            or None in system_rows
            or len(source_rows) != len(source.get("fixtures", []))
            or len(system_rows) != len(systems.get("systems", []))
            or set(source_rows) != set(system_rows)
        ):
            raise ValueError(f"{family.name} fixture/system set mismatch")

        oriented = orientation.get("orientation", {})
        selected = oriented.get("selected_divisor_sha256", {})
        alternate = oriented.get(family.alternate_key, {})
        if not set(system_rows).issubset(selected) or not set(
            system_rows
        ).issubset(alternate):
            raise ValueError(f"{family.name} orientation set mismatch")

        for name, system_row in system_rows.items():
            report(f"{family.name}/{name}: rebuilding source system")
            context = build_context(shared, source_rows[name])
            if (
                context["pivot"] != system_row.get("pivot")
                or lift.canonical_digest(context["ordered_equations"])
                != system_row.get("system_sha256")
                or bridge.encode(context["source_kummer"])
                != system_row.get("source_kummer")
                or bridge.encode(context["normalized"])
                != system_row.get("normalized_good_image")
            ):
                raise ValueError(f"{family.name}/{name} source system changed")

            pivot, normalized, equations = symmetric_system.equations(
                context["source_image"]
            )
            if pivot != context["pivot"] or bridge.encode(normalized) != bridge.encode(
                context["normalized"]
            ):
                raise AssertionError(f"{family.name}/{name} symmetric chart changed")

            root_path = artifacts_dir / f"{family.root_prefix}{name.lower()}.json"
            root = load_json(root_path, family.root_format)
            input_hashes[root_path.name] = sha256(root_path)
            if (
                root.get("systems_sha256") != sha256(systems_path)
                or root.get("system_sha256") != system_row.get("system_sha256")
                or root.get("source_argument_sha256")
                != source_rows[name].get("source_argument_sha256")
            ):
                raise ValueError(f"{family.name}/{name} root binding changed")
            orbits = validate_root_census(root, name)
            total_ordered_roots += root["root_count"]

            candidates = []
            decoded = {}
            for orbit in orbits:
                encoded_divisor = orbit.get("representative_divisor")
                divisor_digest = orbit.get("divisor_sha256")
                if json_digest(encoded_divisor) != divisor_digest:
                    raise ValueError(f"{family.name}/{name} divisor digest mismatch")
                divisor = ladder.decode_divisor(encoded_divisor, field)
                target.check(divisor, 3)
                coordinates = ladder.symmetric_coordinates(divisor, field)
                if ladder.divisor_from_symmetric(coordinates, field) != divisor:
                    raise AssertionError(f"{family.name}/{name} divisor round trip failed")
                report(
                    f"{family.name}/{name}/{divisor_digest[:12]}: "
                    "checking equations and rank"
                )

                zero_tau = list(coordinates) + [field.zero]
                discriminant = symmetric_system.discriminant.evaluate(zero_tau)
                v2 = coordinates[5]
                pivot_value = symmetric_system.h[pivot].evaluate(zero_tau)
                saturation = (
                    pivot_value * pivot_value * v2 * v2 * discriminant
                )
                if not discriminant or not v2 or not pivot_value or not saturation:
                    raise ValueError(f"{family.name}/{name} leaves the main chart")
                values = list(coordinates) + [saturation.inverse()]

                h_values = [
                    polynomial.evaluate(zero_tau) for polynomial in symmetric_system.h
                ]
                h_pivot, h_normalized = lift.normalize(h_values)
                if h_pivot != pivot or bridge.encode(h_normalized) != bridge.encode(
                    normalized
                ):
                    raise AssertionError(
                        f"{family.name}/{name} projective good image changed"
                    )
                local_rank = jacobian_rank(equations, values)
                if local_rank != 6:
                    raise ValueError(
                        f"{family.name}/{name} has destination Jacobian rank {local_rank}"
                    )
                report(
                    f"{family.name}/{name}/{divisor_digest[:12]}: "
                    f"rank={local_rank}; checking Kummer image"
                )
                destination_kummer = even.coordinates(even.values(divisor))
                if not bridge.projective_equal(
                    destination_kummer, context["source_kummer"]
                ):
                    raise AssertionError(
                        f"{family.name}/{name} destination Kummer image changed"
                    )
                _kummer_pivot, normalized_destination_kummer = lift.normalize(
                    destination_kummer
                )

                if divisor_digest == selected[name]:
                    orientation_label = "selected"
                elif divisor_digest == alternate[name]:
                    orientation_label = "inverse"
                else:
                    raise ValueError(
                        f"{family.name}/{name} root is absent from orientation receipt"
                    )
                if orientation_label in decoded:
                    raise ValueError(f"{family.name}/{name} duplicate orientation")
                decoded[orientation_label] = coordinates
                report(
                    f"{family.name}/{name}/{orientation_label}: accepted in "
                    f"{time.monotonic() - started:.3f}s cumulative"
                )
                candidates.append(
                    {
                        "divisor_sha256": divisor_digest,
                        "orientation": orientation_label,
                        "symmetric_coordinates_sha256": json_digest(
                            bridge.encode(coordinates)
                        ),
                        "chart_factor_product_sha256": json_digest(
                            bridge.encode(discriminant * v2 * pivot_value)
                        ),
                        "normalized_good_image_sha256": json_digest(
                            bridge.encode(h_normalized)
                        ),
                        "destination_kummer_sha256": json_digest(
                            bridge.encode(normalized_destination_kummer)
                        ),
                        "destination_jacobian_rank": local_rank,
                        "equation_count": len(equations),
                    }
                )

            if set(decoded) != {"selected", "inverse"}:
                raise ValueError(f"{family.name}/{name} lacks one oriented pair")
            if decoded["selected"] == decoded["inverse"]:
                raise ValueError(f"{family.name}/{name} pair collapsed")
            coordinate_pairs.append((decoded["selected"], decoded["inverse"]))
            pair_rows.append((len(fixtures), candidates))
            fixtures.append(
                {
                    "family": family.name,
                    "name": name,
                    "source_argument_sha256": source_rows[name][
                        "source_argument_sha256"
                    ],
                    "ordered_system_sha256": system_row["system_sha256"],
                    "root_artifact": root_path.name,
                    "root_artifact_sha256": sha256(root_path),
                    "reported_quotient_dimension": root["quotient_dimension"],
                    "ordered_root_count": root["root_count"],
                    "permutation_orbit_sizes": [
                        len(orbit["ordered_root_indices"]) for orbit in orbits
                    ],
                    "candidates": sorted(
                        candidates, key=lambda row: row["orientation"]
                    ),
                }
            )

    separator_index, separator, differences = choose_separator(coordinate_pairs)
    for fixture, candidates, difference in zip(fixtures, pair_rows, differences):
        _fixture_index, candidate_rows = candidates
        selected_coordinates, inverse_coordinates = coordinate_pairs[_fixture_index]
        selected_value = field_linear_form(
            separator["coefficients"], selected_coordinates
        )
        inverse_value = field_linear_form(
            separator["coefficients"], inverse_coordinates
        )
        if selected_value - inverse_value != difference or not difference:
            raise AssertionError("separator replay changed")
        candidate_by_orientation = {
            row["orientation"]: row for row in candidate_rows
        }
        candidate_by_orientation["selected"]["separator_value_sha256"] = (
            json_digest(bridge.encode(selected_value))
        )
        candidate_by_orientation["inverse"]["separator_value_sha256"] = (
            json_digest(bridge.encode(inverse_value))
        )
        fixture["centered_separator_difference_sha256"] = json_digest(
            bridge.encode(difference)
        )
        fixture["orientation_swap_difference_sha256"] = json_digest(
            bridge.encode(-difference)
        )
        fixture["orientation_swap_negates_difference"] = (
            -difference != difference and difference + (-difference) == field.zero
        )

    if not all(
        row["orientation_swap_negates_difference"] for row in fixtures
    ):
        raise AssertionError("orientation mutation did not negate every separator")

    result = {
        "format": "nist-p224-tian-sign-obstruction-v1",
        "curve": "P-224",
        "standing": "producer-unverified",
        "input_sha256": dict(sorted(input_hashes.items())),
        "localized_graph": {
            "source": symbolic_graph_path.name,
            "coordinate_model": {
                "coordinates": list(COORDINATES),
                "U": "X^3-s1*X^2+s2*X-s3",
                "V": "v0+v1*X+v2*X^2",
            },
            "equations": {
                "curve_remainders": 3,
                "projective_tian_relations": 7,
                "rabinowitsch_localization": 1,
            },
            "regular_when": "disc(U)*v2*h_pivot*G_pivot != 0",
        },
        "finite_fiber_certificate": {
            "fixture_count": len(fixtures),
            "ordered_root_count": total_ordered_roots,
            "signed_lift_count": 2 * len(fixtures),
            "all_reported_quotient_dimensions": sorted(
                {row["reported_quotient_dimension"] for row in fixtures}
            ),
            "all_permutation_orbit_sizes": sorted(
                {
                    size
                    for row in fixtures
                    for size in row["permutation_orbit_sizes"]
                }
            ),
            "destination_jacobian_rank": 6,
            "fixtures": fixtures,
        },
        "finite_orientation_separator": {
            "candidate_index": separator_index,
            **separator,
            "field": "accepted P-224 degree-six coefficient field",
            "separates_all_retained_pairs": True,
            "pair_count": len(fixtures),
            "orientation_swap_preserves_unordered_graph": True,
            "orientation_swap_negates_all_centered_values": True,
            "global_odd_section_constructed": False,
            "scope": "one scalar separates each retained finite pair; no rational global odd section is inferred",
        },
        "checks": {
            "all_input_hashes_bound": True,
            "all_root_artifacts_report_dimension_twelve": True,
            "all_276_ordered_roots_partition_into_two_six_permutation_orbits": True,
            "all_46_divisors_lie_on_the_accepted_quartic": True,
            "all_46_symmetric_lifts_satisfy_eleven_equations": True,
            "all_46_lifts_lie_on_the_current_localization": True,
            "all_46_good_images_reencode": True,
            "all_46_destination_kummer_images_reencode": True,
            "all_46_destination_jacobians_have_rank_six": True,
            "all_23_selected_inverse_pairs_are_distinct": True,
            "one_frozen_scalar_separator_distinguishes_all_23_pairs": True,
            "orientation_swap_mutation_negates_all_23_centered_values": True,
        },
        "claims": {
            "retained_localized_two_lift_fibers_replayed": True,
            "retained_localized_lifts_are_reduced": True,
            "finite_orientation_datum_identified": True,
            "groebner_root_census_independently_recomputed": False,
            "generic_degree_two_globally_verified": False,
            "expanded_groebner_saturation_computed": False,
            "global_odd_section_constructed": False,
            "generic_sign_selected": False,
            "exceptional_atlas_constructed": False,
            "symbolic_global_map_verified": False,
            "polarized_dual_composition_verified": False,
            "complexity_reduction_established": False,
        },
        "next_obligation": (
            "construct and verify a rational odd section compatible with the "
            "level-2 graph, or an equivalent signed group-law chart; then cover "
            "disc(U)*v2*h_pivot*G_pivot=0 before implementing the transpose"
        ),
        "scope": (
            "exact replay of 23 retained localized two-lift fibers, rank-six "
            "reducedness at all 46 lifts, and a finite orientation separator; "
            "the Groebner census remains producer-supplied and no generic sign, "
            "global map, exceptional atlas, transpose, DLP reduction, or speed "
            "claim is made"
        ),
    }
    if len(fixtures) != 23 or total_ordered_roots != 276:
        raise AssertionError("the retained 23-fixture batch is incomplete")
    if not all(result["checks"].values()):
        raise AssertionError("sign-obstruction certificate has a failed check")
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--artifacts",
        type=Path,
        default=ROOT / "artifacts",
    )
    parser.add_argument(
        "--symbolic-graph",
        type=Path,
        default=ROOT / "artifacts" / "p224_symbolic_tian_graph.json",
    )
    parser.add_argument(
        "--protocol",
        type=Path,
        default=ROOT / "TIAN_SIGN_OBSTRUCTION_PROTOCOL.md",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=ROOT / "artifacts" / "p224_tian_sign_obstruction.json",
    )
    parser.add_argument("--progress", action="store_true")
    args = parser.parse_args()
    result = build_certificate(
        args.artifacts,
        args.symbolic_graph,
        args.protocol,
        progress=(
            (lambda message: print(message, file=sys.stderr, flush=True))
            if args.progress
            else None
        ),
    )
    args.out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()

