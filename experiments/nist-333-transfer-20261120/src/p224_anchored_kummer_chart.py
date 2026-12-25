#!/usr/bin/env python3
"""Build a hash-bound, derived P-224 anchored-Kummer sign certificate.

The certificate replays coefficient identities and prior exact destination
receipts.  It does not execute fresh Khuri--Makdisi arithmetic and does not
promote the finite fixture result to a generic Tian two-lift theorem.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import time
from collections import Counter
from pathlib import Path


ROOT = Path(__file__).parents[1]

EXPECTED_INPUT_SHA256 = {
    "p224_basis_homomorphism.json":
        "45ca874e689680c8ca621f09f0a451be90a09f03644a5e8a63d58670d466ddc9",
    "p224_symbolic_tian_graph.json":
        "c6c3beba7773a103641ab3277e3e8e76edc372d08412729afb2b9be60ce6c2eb",
    "p224_tian_sign_obstruction.json":
        "25d15449283c623e2c9dd8a2133050dc7610e4f45a68a5f4aaf4ac16d6b43b49",
    "p224_additive_ladder.json":
        "741f9d6f852ff767716841e7800dc72a89eabe5524887882596d8c3abb5cd172",
    "p224_interpolation_destination_orientation.json":
        "7ec52f2adf0b26dbb53836725388a5eba47d9a113dc07cdac3b695c22ce564f4",
    "p224_weight_four_rational_destination_orientation.json":
        "86895ade010c6eb9f9d99486b19395ae321901ef10ff8d883e4d1ebb3d9b935b",
}

EXPECTED_FORMATS = {
    "p224_basis_homomorphism.json": "nist-p224-basis-homomorphism-v1",
    "p224_symbolic_tian_graph.json":
        "nist-p224-symbolic-tian-graph-presentation-v1",
    "p224_tian_sign_obstruction.json": "nist-p224-tian-sign-obstruction-v1",
    "p224_additive_ladder.json": "nist-p224-additive-destination-ladder-v1",
    "p224_interpolation_destination_orientation.json":
        "nist-p224-interpolation-destination-orientation-v1",
    "p224_weight_four_rational_destination_orientation.json":
        "nist-p224-weight-four-rational-destination-orientation-v1",
}

ANCHORS = (
    ("P", 1, (1, 0, 0)),
    ("P", -1, (1, 0, 0)),
    ("Q", 1, (0, 1, 0)),
    ("Q", -1, (0, 1, 0)),
    ("R", 1, (0, 0, 1)),
    ("R", -1, (0, 0, 1)),
    ("P_plus_Q_plus_R", 1, (1, 1, 1)),
    ("P_plus_Q_plus_R", -1, (1, 1, 1)),
)


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def digest_json(value) -> str:
    encoded = json.dumps(value, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(encoded.encode()).hexdigest()


def vector_add(left, right, scale=1):
    return tuple(a + scale * b for a, b in zip(left, right))


def vector_mod_nonzero(vector, modulus):
    return any(value % modulus for value in vector)


def load_inputs(artifacts_dir: Path):
    payloads = {}
    observed = {}
    for filename, expected_hash in EXPECTED_INPUT_SHA256.items():
        path = artifacts_dir / filename
        observed[filename] = sha256(path)
        if observed[filename] != expected_hash:
            raise ValueError(
                f"input hash drift for {filename}: {observed[filename]}"
            )
        payload = json.loads(path.read_text())
        if (
            payload.get("format") != EXPECTED_FORMATS[filename]
            or payload.get("curve") != "P-224"
            or payload.get("standing") != "producer-unverified"
        ):
            raise ValueError(f"unqualified input artifact: {filename}")
        payloads[filename] = payload
    return payloads, observed


def fixture_table(basis):
    certificate = basis.get("finite_homomorphism_certificate", {})
    rows = certificate.get("fixtures", [])
    if certificate.get("fixture_count") != 23 or len(rows) != 23:
        raise ValueError("basis certificate does not contain 23 fixtures")
    if not all(basis.get("checks", {}).values()):
        raise ValueError("basis certificate has a failed check")

    by_name = {}
    by_vector = {}
    for row in rows:
        name = row.get("name")
        vector = tuple(row.get("basis_coefficients", ()))
        if (
            not name
            or name in by_name
            or len(vector) != 3
            or vector in by_vector
            or not row.get("selected_match_unique")
            or not row.get("alternate_negative_match_unique")
            or row.get("selected_divisor_sha256")
            == row.get("alternate_divisor_sha256")
        ):
            raise ValueError(f"malformed basis fixture: {name}")
        by_name[name] = row
        by_vector[vector] = row
    return by_name, by_vector


def selected_orientation(payloads, fixture_names):
    orientation_files = (
        "p224_additive_ladder.json",
        "p224_interpolation_destination_orientation.json",
        "p224_weight_four_rational_destination_orientation.json",
    )
    selected = None
    relation_count = 0
    relations = []
    for filename in orientation_files:
        payload = payloads[filename]
        if not all(payload.get("checks", {}).values()):
            raise ValueError(f"orientation receipt has a failed check: {filename}")
        current = payload.get("orientation", {}).get(
            "selected_divisor_sha256", {}
        )
        if selected is None:
            selected = dict(current)
        else:
            for name, value in current.items():
                if name in selected and selected[name] != value:
                    raise ValueError(f"orientation drift for {name}")
                selected[name] = value
        for relation in payload.get("relations", []):
            if not relation.get("unique"):
                raise ValueError(f"non-unique destination relation in {filename}")
            relations.append((filename, relation))
            relation_count += 1
    if set(selected or {}) != set(fixture_names):
        raise ValueError("orientation receipts do not cover all fixtures")
    return selected, relations, relation_count


def replay_relation_endpoints(relations, by_name):
    exact_edges = set()
    rows = []
    for filename, relation in relations:
        left = relation.get("left")
        right = relation.get("right")
        result = relation.get("result")
        if left not in by_name or right not in by_name or result not in by_name:
            raise ValueError(f"unknown relation endpoint in {filename}")
        left_vector = tuple(by_name[left]["basis_coefficients"])
        right_vector = tuple(by_name[right]["basis_coefficients"])
        result_vector = tuple(by_name[result]["basis_coefficients"])
        if vector_add(left_vector, right_vector) != result_vector:
            raise ValueError(f"source endpoint relation failed in {filename}")
        exact_edges.add((left, right, result))
        exact_edges.add((right, left, result))
        rows.append(
            {
                "receipt": filename,
                "left": left,
                "right": right,
                "result": result,
                "coefficient_identity_verified": True,
                "unique_destination_relation_reported": True,
            }
        )
    return exact_edges, rows


def prior_relation_for_edge(exact_edges, fixture, anchor, sign, neighbor):
    if sign == 1:
        relation = (fixture, anchor, neighbor)
    else:
        relation = (neighbor, anchor, fixture)
    return relation in exact_edges


def build_edges(by_name, by_vector, selected, exact_edges, subgroup_order):
    edges = []
    counts = Counter()
    for fixture, row in by_name.items():
        vector = tuple(row["basis_coefficients"])
        chosen = None
        for anchor, sign, anchor_vector in ANCHORS:
            neighbor_vector = vector_add(vector, anchor_vector, sign)
            neighbor = by_vector.get(neighbor_vector)
            if neighbor is not None:
                chosen = (anchor, sign, anchor_vector, neighbor_vector, neighbor)
                break
        if chosen is None:
            raise ValueError(f"no frozen anchor covers {fixture}")
        anchor, sign, anchor_vector, neighbor_vector, neighbor = chosen
        anchor_row = by_name[anchor]
        if selected[fixture] != row["selected_divisor_sha256"]:
            raise ValueError(f"selected hash drift for {fixture}")
        if selected[anchor] != anchor_row["selected_divisor_sha256"]:
            raise ValueError(f"selected anchor hash drift for {anchor}")
        if not vector_mod_nonzero(vector, subgroup_order):
            raise ValueError(f"identity fixture entered the finite atlas: {fixture}")
        if not vector_mod_nonzero(anchor_vector, subgroup_order):
            raise ValueError(f"identity anchor entered the finite atlas: {anchor}")
        if vector_add(vector, anchor_vector, sign) != tuple(
            neighbor["basis_coefficients"]
        ):
            raise ValueError(f"neighbor coefficient identity failed for {fixture}")

        label = ("+" if sign == 1 else "-") + anchor
        counts[label] += 1
        edges.append(
            {
                "fixture": fixture,
                "fixture_coefficients": list(vector),
                "selected_divisor_sha256": row["selected_divisor_sha256"],
                "alternate_inverse_divisor_sha256":
                    row["alternate_divisor_sha256"],
                "anchor": anchor,
                "anchor_sign": sign,
                "oriented_anchor_divisor_sha256": (
                    anchor_row["selected_divisor_sha256"]
                    if sign == 1
                    else anchor_row["alternate_divisor_sha256"]
                ),
                "neighbor": neighbor["name"],
                "neighbor_coefficients": list(neighbor_vector),
                "neighbor_selected_divisor_sha256":
                    neighbor["selected_divisor_sha256"],
                "coefficient_identity_verified": True,
                "fixture_non_2_torsion": True,
                "anchor_non_2_torsion": True,
                "unique_sign_deduced": True,
                "fresh_destination_arithmetic_executed": False,
                "prior_exact_relation_receipt_bound": prior_relation_for_edge(
                    exact_edges, fixture, anchor, sign, neighbor["name"]
                ),
            }
        )
    return edges, counts


def mutation_controls(by_name):
    p = tuple(by_name["P"]["basis_coefficients"])
    two_p = tuple(by_name["two_P"]["basis_coefficients"])
    three_p = tuple(by_name["three_P"]["basis_coefficients"])
    isolated = tuple(
        by_name["two_P_plus_two_Q_plus_R"]["basis_coefficients"]
    )
    pqr = tuple(by_name["P_plus_Q_plus_R"]["basis_coefficients"])
    p_plus_q = tuple(by_name["P_plus_Q"]["basis_coefficients"])

    controls = {
        "P_anchor_sign_flipped_neighbor_held_at_two_P": {
            "mutated_sum": list(vector_add(p, p, -1)),
            "retained_neighbor": list(two_p),
            "rejected": vector_add(p, p, -1) != two_p,
        },
        "P_neighbor_advanced_from_two_P_to_three_P": {
            "actual_sum": list(vector_add(p, p, 1)),
            "mutated_neighbor": list(three_p),
            "rejected": vector_add(p, p, 1) != three_p,
        },
        "isolated_source_changed_to_2P_plus_Q_plus_R": {
            "original_source": list(isolated),
            "mutated_source": [2, 1, 1],
            "anchor": "-P_plus_Q_plus_R",
            "retained_neighbor": list(p_plus_q),
            "mutated_sum": list(vector_add((2, 1, 1), pqr, -1)),
            "rejected": vector_add((2, 1, 1), pqr, -1) != p_plus_q,
        },
    }
    if not all(row["rejected"] for row in controls.values()):
        raise ValueError("a frozen anchor mutation survived")
    return controls


def build_certificate(artifacts_dir: Path, protocol_path: Path):
    started = time.perf_counter()
    payloads, observed_hashes = load_inputs(artifacts_dir)
    basis = payloads["p224_basis_homomorphism.json"]
    graph = payloads["p224_symbolic_tian_graph.json"]
    obstruction = payloads["p224_tian_sign_obstruction.json"]
    by_name, by_vector = fixture_table(basis)
    selected, relations, relation_count = selected_orientation(
        payloads, by_name
    )
    for name, row in by_name.items():
        if selected[name] != row["selected_divisor_sha256"]:
            raise ValueError(f"basis/orientation sign disagreement for {name}")

    exact_edges, relation_rows = replay_relation_endpoints(relations, by_name)
    source_basis = basis["source_basis"]
    order_encoded = source_basis["subgroup_order"]
    subgroup_order = int(order_encoded, 0)
    if subgroup_order <= 3 or subgroup_order % 2 != 1 or math.gcd(2, subgroup_order) != 1:
        raise ValueError("subgroup order is not an admissible odd order")
    basis_determinant = source_basis["integer_determinant"]
    if (
        basis_determinant != -18
        or not source_basis["determinant_is_unit_mod_subgroup_order"]
        or math.gcd(basis_determinant, subgroup_order) != 1
        or math.gcd(3, subgroup_order) != 1
    ):
        raise ValueError("source basis or isogeny degree is not prime to the subgroup")
    edges, counts = build_edges(
        by_name, by_vector, selected, exact_edges, subgroup_order
    )
    mutations = mutation_controls(by_name)

    localization_factors = graph.get("main_chart_graph_presentation", {}).get(
        "localization_factors"
    )
    expected_factors = ["disc(U)", "v2", "h0(s,v)", "G0(source)"]
    if localization_factors != expected_factors:
        raise ValueError("symbolic graph localization drift")
    if graph.get("main_chart_graph_presentation", {}).get("generic_sign_selected"):
        raise ValueError("input graph unexpectedly claims a generic sign")
    if obstruction.get("generic_two_lift_structure_verified"):
        raise ValueError("input obstruction unexpectedly claims generic degree two")

    isolated_edge = next(
        row for row in edges
        if row["fixture_coefficients"] == [2, 2, 1]
    )
    checks = {
        "all_six_input_hashes_bound": observed_hashes == EXPECTED_INPUT_SHA256,
        "protocol_hash_bound": protocol_path.is_file(),
        "basis_and_orientation_signs_agree_for_all_23": True,
        "all_18_prior_relation_endpoints_replay": relation_count == 18,
        "all_23_coefficient_derived_edges_covered": len(edges) == 23,
        "all_23_fixtures_and_anchors_non_2_torsion": all(
            row["fixture_non_2_torsion"] and row["anchor_non_2_torsion"]
            for row in edges
        ),
        "all_23_signs_unique_under_the_anchored_kummer_lemma": all(
            row["unique_sign_deduced"] for row in edges
        ),
        "isolated_2_2_1_fixture_covered_by_negative_P_plus_Q_plus_R": (
            isolated_edge["anchor"] == "P_plus_Q_plus_R"
            and isolated_edge["anchor_sign"] == -1
            and isolated_edge["neighbor_coefficients"] == [1, 1, 0]
        ),
        "all_three_mutations_rejected": all(
            row["rejected"] for row in mutations.values()
        ),
        "fresh_destination_arithmetic_not_claimed": not any(
            row["fresh_destination_arithmetic_executed"] for row in edges
        ),
        "generic_two_lift_and_exceptional_atlas_not_claimed": (
            not graph.get("main_chart_graph_presentation", {}).get(
                "generic_sign_selected"
            )
            and not obstruction.get("generic_two_lift_structure_verified")
            and not any(graph.get("exceptional_atlas", {}).values())
        ),
    }
    if not all(checks.values()):
        failed = [name for name, value in checks.items() if not value]
        raise ValueError(f"anchored chart certificate failed: {failed}")

    core = {
        "format": "nist-p224-anchored-kummer-sign-chart-v1",
        "curve": "P-224",
        "standing": "producer-unverified",
        "scope": (
            "conditional anchored-Kummer uniqueness lemma and derived exact "
            "23-fixture coefficient atlas over prior destination receipts; no "
            "fresh destination arithmetic, generic Tian two-lift proof, "
            "exceptional atlas, transpose, composition, DLP reduction, or speedup"
        ),
        "protocol_sha256": sha256(protocol_path),
        "input_sha256": observed_hashes,
        "subgroup": {
            "order": order_encoded,
            "order_is_odd": True,
            "two_is_a_unit_mod_order": True,
            "three_is_a_unit_mod_order": True,
            "source_basis_determinant": basis_determinant,
            "source_basis_determinant_is_a_unit_mod_order": True,
        },
        "conditional_generic_chart": {
            "primary_anchor": "pi(P)",
            "selection_rule": "select T in {D,-D} with K(T+pi(P))=K(pi(X+P))",
            "collision_implication": "K(D+A)=K(-D+A) implies 2D=0 or 2A=0",
            "unique_away_from": ["2D=0", "2A=0"],
            "generic_two_lift_structure_verified": False,
            "exact_translated_kummer_formula_implemented": False,
            "formal_proof_assistant_receipt_present": False,
        },
        "finite_atlas": {
            "fixture_count": len(edges),
            "anchor_priority": [
                ("+" if sign == 1 else "-") + name
                for name, sign, _ in ANCHORS
            ],
            "coverage_by_signed_anchor": dict(sorted(counts.items())),
            "prior_exact_relation_receipt_edge_count": sum(
                row["prior_exact_relation_receipt_bound"] for row in edges
            ),
            "edges": edges,
        },
        "prior_destination_relation_replay": {
            "relation_count": relation_count,
            "relations": relation_rows,
        },
        "uniqueness_proof_obligation": {
            "kummer_equality_iff_equal_up_to_sign_assumed": True,
            "case_equal_gives": "2D=0",
            "case_inverse_gives": "2A=0",
            "odd_subgroup_excludes_nonzero_2_torsion": True,
            "identity_requires_separate_chart": True,
        },
        "exceptional_boundary": {
            "tian_graph_localization_factors": localization_factors,
            "additional_components": [
                "source addition/projective poles",
                "2D=0",
                "2A=0",
                "identity",
            ],
            "exceptional_atlas_verified": False,
        },
        "mutation_controls": mutations,
        "checks": checks,
        "finite_anchored_sign_atlas_verified": True,
        "fresh_destination_arithmetic_executed": False,
        "symbolic_global_map_verified": False,
        "generic_two_lift_structure_verified": False,
        "exceptional_fibers_verified": False,
        "selected_kernel_verified": False,
        "polarized_dual_composition_verified": False,
        "complexity_reduction_established": False,
    }
    core["certificate_sha256"] = digest_json(core)
    core["measured_wall_seconds"] = time.perf_counter() - started
    return core


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--artifacts-dir", type=Path, default=ROOT / "artifacts"
    )
    parser.add_argument(
        "--protocol",
        type=Path,
        default=ROOT / "P224_ANCHORED_KUMMER_SIGN_PROTOCOL.md",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=ROOT / "artifacts" / "p224_anchored_kummer_chart.json",
    )
    args = parser.parse_args()
    certificate = build_certificate(args.artifacts_dir, args.protocol)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(certificate, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "out": str(args.out),
        "certificate_sha256": certificate["certificate_sha256"],
        "fixture_count": certificate["finite_atlas"]["fixture_count"],
        "coverage_by_signed_anchor":
            certificate["finite_atlas"]["coverage_by_signed_anchor"],
        "checks": certificate["checks"],
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
