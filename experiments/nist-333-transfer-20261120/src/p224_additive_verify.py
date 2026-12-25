#!/usr/bin/env python3
"""Orient four exact P-224 Tian lifts with the destination group law.

The four source fixtures satisfy ``P + Q = P_plus_Q`` and ``2P = two_P``
coordinate by coordinate.  Each Tian solve recovers two effective divisor
orbits because the even-theta Kummer image forgets the sign.  This verifier
uses the retained sign convention for ``P`` and exact Khuri--Makdisi
arithmetic to select the unique signs compatible with both source identities.

This is a finite additive-ladder check.  It is not a global correspondence,
does not cover exceptional fibers, and does not construct the polarized
transpose or prove ``pi^dagger*pi = [3]``.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import sys
import time
from pathlib import Path


ROOT = Path(__file__).parents[1]
SPEC = importlib.util.spec_from_file_location(
    "p224_jacobian_km", ROOT / "src" / "p224_jacobian_km.py"
)
km = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
sys.modules["p224_jacobian_km"] = km
SPEC.loader.exec_module(km)


FIXTURE_ORDER = ("P", "Q", "P_plus_Q", "two_P")
FIXTURE_SLUGS = {"P": "p", "Q": "q", "P_plus_Q": "p_plus_q", "two_P": "two_p"}


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def json_digest(value) -> str:
    payload = json.dumps(value, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(payload.encode()).hexdigest()


def load_inputs(bridge_path, fixtures_path, systems_path, roots_dir, orientation_path):
    bridge_json = json.loads(bridge_path.read_text())
    fixtures = json.loads(fixtures_path.read_text())
    systems = json.loads(systems_path.read_text())
    orientation = json.loads(orientation_path.read_text())
    if bridge_json.get("format") != "nist-p224-destination-weil-bridge-v1":
        raise ValueError("unexpected P-224 bridge format")
    if fixtures.get("format") != "nist-p224-additive-source-fixtures-v1":
        raise ValueError("unexpected additive fixture format")
    if systems.get("format") != "nist-p224-additive-tian-systems-v1":
        raise ValueError("unexpected additive Tian-system format")
    if orientation.get("format") != "nist-p224-tian-signed-orientation-v1":
        raise ValueError("unexpected retained sign-orientation format")

    bridge_hash = sha256(bridge_path)
    fixtures_hash = sha256(fixtures_path)
    systems_hash = sha256(systems_path)
    if systems.get("bridge_sha256") != bridge_hash or systems.get("fixtures_sha256") != fixtures_hash:
        raise ValueError("additive systems are not bound to the bridge and fixtures")
    if (
        orientation.get("input_sha256", {}).get("p224_destination_weil_bridge.json")
        != bridge_hash
        or not orientation.get("signed_orientation_verified")
        or not all(orientation.get("checks", {}).values())
    ):
        raise ValueError("retained P sign convention is unqualified")

    fixture_rows = {row.get("name"): row for row in fixtures.get("fixtures", [])}
    system_rows = {row.get("name"): row for row in systems.get("systems", [])}
    if set(fixture_rows) != set(FIXTURE_ORDER) or set(system_rows) != set(FIXTURE_ORDER):
        raise ValueError("additive fixture/system names are incomplete")
    required_fixture_checks = {
        "all_coordinates_on_source_curve",
        "P_and_Q_independent_as_product_subgroup_vectors",
        "P_plus_Q_coordinate_identity",
        "two_P_coordinate_identity",
        "P_and_Q_in_declared_subgroup_product",
    }
    if not required_fixture_checks.issubset(
        {name for name, passed in fixtures.get("checks", {}).items() if passed}
    ):
        raise ValueError("source additive identities are unqualified")

    roots = {}
    for name in FIXTURE_ORDER:
        path = roots_dir / f"p224_additive_root_{FIXTURE_SLUGS[name]}.json"
        value = json.loads(path.read_text())
        if (
            value.get("format") != "nist-p224-additive-tian-roots-v1"
            or value.get("fixture") != name
            or value.get("standing") != "producer-unverified"
            or value.get("bridge_sha256") != bridge_hash
            or value.get("fixtures_sha256") != fixtures_hash
            or value.get("systems_sha256") != systems_hash
            or value.get("source_argument_sha256")
            != fixture_rows[name].get("source_argument_sha256")
            or value.get("system_sha256") != system_rows[name].get("system_sha256")
            or value.get("quotient_dimension") != 12
            or value.get("root_count") != 12
            or not all(value.get("checks", {}).values())
        ):
            raise ValueError(f"unqualified additive root artifact for {name}")
        roots[name] = {"path": path, "value": value}
    return bridge_json, fixtures, systems, orientation, roots


def build_certificate(
    bridge_path,
    fixtures_path,
    systems_path,
    roots_dir,
    orientation_path,
    progress=None,
):
    report = progress or (lambda _message: None)
    started = time.perf_counter()
    bridge_json, fixtures, _systems, orientation, roots = load_inputs(
        bridge_path, fixtures_path, systems_path, roots_dir, orientation_path
    )
    _, target, _, _, _, _ = km.bridge.load_p224()
    origin = km.decode_divisor(bridge_json["canonical_origin_divisor"], target.field)
    target.check(origin, 3)
    ring = km.PlaneQuarticRing(target.field, target.quartic)
    conic, residual = km.origin_conic_and_residual(target, origin)
    base_space = km.conic_base_space(ring, conic)

    candidates = {}
    candidate_metadata = {}
    for name in FIXTURE_ORDER:
        rows = roots[name]["value"].get("divisor_orbits", [])
        if len(rows) != 2:
            raise ValueError(f"{name} does not contain two divisor orbits")
        candidates[name] = {}
        candidate_metadata[name] = []
        for row in rows:
            encoded = row.get("representative_divisor")
            digest = row.get("divisor_sha256")
            indices = row.get("ordered_root_indices")
            if (
                not isinstance(encoded, dict)
                or json_digest(encoded) != digest
                or not isinstance(indices, list)
                or len(indices) != 6
                or len(set(indices)) != 6
            ):
                raise ValueError(f"malformed {name} divisor orbit")
            divisor = km.decode_divisor(encoded, target.field)
            target.check(divisor, 3)
            space = km.divisor_space(ring, divisor, residual)
            if len(space) != 14:
                raise ValueError(f"{name} divisor does not produce a rank-14 space")
            candidates[name][digest] = space
            candidate_metadata[name].append(
                {
                    "divisor_sha256": digest,
                    "matrix_sha256": km.matrix_digest(space),
                    "ordered_root_indices": indices,
                }
            )
        if len(candidates[name]) != 2:
            raise ValueError(f"{name} divisor candidates are not distinct")

    selected_p = orientation.get("selected_divisor_sha256")
    if selected_p not in candidates["P"]:
        raise ValueError("retained P sign is absent from the additive P lift")

    model_started = time.perf_counter()
    model = km.KhuriMakdisiLarge(ring, base_space)
    model_seconds = time.perf_counter() - model_started
    report(f"model initialized in {model_seconds:.6f}s")

    p_space = candidates["P"][selected_p]
    double_started = time.perf_counter()
    doubled = model.add(p_space, p_space)
    double_seconds = time.perf_counter() - double_started
    report(f"P doubled in {double_seconds:.6f}s")

    equality_seconds = 0.0

    def matches(point, choices):
        nonlocal equality_seconds
        result = []
        for digest, candidate in choices.items():
            check_started = time.perf_counter()
            equal = model.equal(point, candidate)
            equality_seconds += time.perf_counter() - check_started
            if equal:
                result.append(digest)
        return result

    two_p_matches = matches(doubled, candidates["two_P"])
    if len(two_p_matches) != 1:
        raise AssertionError(f"doubling selected P matched {len(two_p_matches)} two_P signs")
    selected_two_p = two_p_matches[0]
    report("selected the unique two_P sign")

    addition_seconds = {}
    additive_matches = []
    sum_digests = {}
    for q_digest, q_space in candidates["Q"].items():
        add_started = time.perf_counter()
        summed = model.add(p_space, q_space)
        addition_seconds[q_digest] = time.perf_counter() - add_started
        sum_digests[q_digest] = km.matrix_digest(summed)
        report(f"tested one Q sign in {addition_seconds[q_digest]:.6f}s")
        for sum_digest in matches(summed, candidates["P_plus_Q"]):
            additive_matches.append((q_digest, sum_digest))
    if len(additive_matches) != 1:
        raise AssertionError(
            f"P + signed Q produced {len(additive_matches)} compatible P_plus_Q sign pairs"
        )
    selected_q, selected_sum = additive_matches[0]
    report("selected the unique Q and P_plus_Q signs")

    selected = {
        "P": selected_p,
        "Q": selected_q,
        "P_plus_Q": selected_sum,
        "two_P": selected_two_p,
    }
    alternate = {
        name: next(digest for digest in candidates[name] if digest != selected[name])
        for name in FIXTURE_ORDER
    }
    elapsed = time.perf_counter() - started
    return {
        "format": "nist-p224-additive-destination-ladder-v1",
        "curve": "P-224",
        "standing": "producer-unverified",
        "input_sha256": {
            "p224_destination_weil_bridge.json": sha256(bridge_path),
            "p224_additive_source_fixtures.json": sha256(fixtures_path),
            "p224_additive_tian_systems.json": sha256(systems_path),
            "p224_signed_orientation.json": sha256(orientation_path),
            **{
                roots[name]["path"].name: sha256(roots[name]["path"])
                for name in FIXTURE_ORDER
            },
        },
        "source_fixture_checks": fixtures["checks"],
        "candidate_orbits": {
            name: sorted(candidate_metadata[name], key=lambda row: row["divisor_sha256"])
            for name in FIXTURE_ORDER
        },
        "orientation": {
            "selected_divisor_sha256": selected,
            "alternate_divisor_sha256": alternate,
            "P_sign_basis": "retained p224_signed_orientation.json convention",
            "Q_and_P_plus_Q_basis": "unique exact destination equality for P + Q",
            "two_P_basis": "unique exact destination equality for P + P",
            "tested_Q_sign_sum_matrix_sha256": sum_digests,
            "compatible_P_plus_Q_sign_pairs": [
                {"Q": q_digest, "P_plus_Q": sum_digest}
                for q_digest, sum_digest in additive_matches
            ],
        },
        "checks": {
            "source_P_plus_Q_coordinate_identity": True,
            "source_two_P_coordinate_identity": True,
            "all_four_root_artifacts_fully_verified": True,
            "all_eight_divisors_on_destination_quartic": True,
            "all_eight_large_model_spaces_rank_14": True,
            "P_sign_replays_retained_orientation": True,
            "double_P_matches_exactly_one_two_P_sign": len(two_p_matches) == 1,
            "P_plus_Q_matches_exactly_one_joint_sign_pair": len(additive_matches) == 1,
            "alternate_two_P_sign_rejected_by_doubling": alternate["two_P"] not in two_p_matches,
            "all_other_Q_or_P_plus_Q_sign_pairs_rejected": len(additive_matches) == 1,
        },
        "operation_wall_seconds": {
            "model_setup": model_seconds,
            "double_P": double_seconds,
            "add_P_to_each_Q_sign": addition_seconds,
            "class_equality_total": equality_seconds,
        },
        "measured_wall_seconds": elapsed,
        "additive_fixture_ladder_verified": True,
        "global_source_map_verified": False,
        "exceptional_fibers_verified": False,
        "polarized_dual_composition_verified": False,
        "complexity_reduction_established": False,
        "scope": (
            "exact destination-group signs and P+Q/2P relations for four generic "
            "coordinate-input fixtures; no global interpolation, exceptional/projective "
            "fiber coverage, transpose correspondence, pi-dagger*pi=[3], DLP reduction, "
            "or speedup"
        ),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--bridge", type=Path, default=ROOT / "artifacts" / "p224_destination_weil_bridge.json"
    )
    parser.add_argument(
        "--fixtures", type=Path, default=ROOT / "artifacts" / "p224_additive_source_fixtures.json"
    )
    parser.add_argument(
        "--systems", type=Path, default=ROOT / "artifacts" / "p224_additive_tian_systems.json"
    )
    parser.add_argument("--roots-dir", type=Path, default=ROOT / "artifacts")
    parser.add_argument(
        "--orientation", type=Path, default=ROOT / "artifacts" / "p224_signed_orientation.json"
    )
    parser.add_argument("--out", type=Path)
    parser.add_argument("--progress", action="store_true")
    args = parser.parse_args()
    result = build_certificate(
        args.bridge,
        args.fixtures,
        args.systems,
        args.roots_dir,
        args.orientation,
        (lambda message: print(message, flush=True)) if args.progress else None,
    )
    encoded = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.out:
        args.out.write_text(encoded)
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
