#!/usr/bin/env python3
"""Orient the frozen P-224 interpolation lifts by exact destination addition.

The retained additive ladder fixes signs for ``P``, ``Q``, ``P+Q`` and
``2P``.  The frozen topological relation graph then selects one of the two
Tian divisor orbits for each of the thirteen new fixtures.  No scalar recipe
is passed to the map: the scalar vectors only certify the source identities,
while sign selection is performed with exact Khuri--Makdisi group arithmetic
on the accepted plane quartic.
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


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


roots = load_module(
    "p224_interpolation_roots", ROOT / "src" / "p224_interpolation_roots.py"
)
km = load_module("p224_jacobian_km", ROOT / "src" / "p224_jacobian_km.py")
fixtures = roots.fixtures
additive = roots.additive


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def json_digest(value) -> str:
    payload = json.dumps(value, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(payload.encode()).hexdigest()


def load_json(path: Path, expected_format: str):
    value = json.loads(path.read_text())
    if value.get("format") != expected_format or value.get("curve") != "P-224":
        raise ValueError(f"unexpected artifact at {path}")
    return value


def build_certificate(
    bridge_path: Path,
    additive_fixtures_path: Path,
    additive_systems_path: Path,
    additive_ladder_path: Path,
    source_path: Path,
    systems_path: Path,
    protocol_path: Path,
    roots_dir: Path,
    progress=None,
):
    report = progress or (lambda _message: None)
    started = time.perf_counter()
    bridge_json = load_json(bridge_path, "nist-p224-destination-weil-bridge-v1")
    additive_fixtures = load_json(
        additive_fixtures_path, "nist-p224-additive-source-fixtures-v1"
    )
    additive_systems = load_json(
        additive_systems_path, "nist-p224-additive-tian-systems-v1"
    )
    ladder = load_json(
        additive_ladder_path, "nist-p224-additive-destination-ladder-v1"
    )
    source = load_json(source_path, "nist-p224-interpolation-source-fixtures-v1")
    systems = load_json(systems_path, "nist-p224-interpolation-tian-systems-v1")

    if (
        additive_systems.get("bridge_sha256") != sha256(bridge_path)
        or additive_systems.get("fixtures_sha256")
        != sha256(additive_fixtures_path)
        or ladder.get("input_sha256", {}).get("p224_additive_tian_systems.json")
        != sha256(additive_systems_path)
        or not ladder.get("additive_fixture_ladder_verified")
        or not all(ladder.get("checks", {}).values())
        or source.get("input_sha256", {}).get(
            "p224_additive_source_fixtures.json"
        )
        != sha256(additive_fixtures_path)
        or not all(source.get("checks", {}).values())
        or systems.get("source_fixtures_sha256") != sha256(source_path)
        or systems.get("protocol_sha256") != sha256(protocol_path)
    ):
        raise ValueError("unqualified interpolation-orientation inputs")
    if source.get("orientation_relations") != [
        {
            "left": left,
            "right": right,
            "result": result,
            "selects": list(selects),
            "acceptance": "exactly one compatible destination sign assignment",
        }
        for left, right, result, selects in fixtures.ORIENTATION_RELATIONS
    ]:
        raise ValueError("source orientation graph changed")

    _, target, _, _, _, _ = km.bridge.load_p224()
    origin = km.decode_divisor(bridge_json["canonical_origin_divisor"], target.field)
    target.check(origin, 3)
    ring = km.PlaneQuarticRing(target.field, target.quartic)
    conic, residual = km.origin_conic_and_residual(target, origin)
    base_space = km.conic_base_space(ring, conic)

    additive_selected = ladder.get("orientation", {}).get(
        "selected_divisor_sha256", {}
    )
    if set(additive_selected) != set(additive.FIXTURE_ORDER):
        raise ValueError("retained additive signs are incomplete")

    artifact_rows = {}
    input_hashes = {
        "p224_destination_weil_bridge.json": sha256(bridge_path),
        "p224_additive_source_fixtures.json": sha256(additive_fixtures_path),
        "p224_additive_tian_systems.json": sha256(additive_systems_path),
        "p224_additive_ladder.json": sha256(additive_ladder_path),
        "p224_interpolation_source_fixtures.json": sha256(source_path),
        "p224_interpolation_tian_systems.json": sha256(systems_path),
        "INTERPOLATION_FIXTURE_PROTOCOL.md": sha256(protocol_path),
    }
    for name in additive.FIXTURE_ORDER:
        slug = additive.FIXTURE_SLUGS[name]
        path = roots_dir / f"p224_additive_root_{slug}.json"
        value = load_json(path, "nist-p224-additive-tian-roots-v1")
        if (
            value.get("fixture") != name
            or value.get("systems_sha256") != sha256(additive_systems_path)
            or not all(value.get("checks", {}).values())
        ):
            raise ValueError(f"unqualified retained root artifact for {name}")
        artifact_rows[name] = value
        input_hashes[path.name] = sha256(path)
    for name in roots.FIXTURE_ORDER:
        path = roots_dir / f"p224_interpolation_root_{name.lower()}.json"
        value = load_json(path, "nist-p224-interpolation-tian-roots-v1")
        if (
            value.get("fixture") != name
            or value.get("systems_sha256") != sha256(systems_path)
            or value.get("source_fixtures_sha256") != sha256(source_path)
            or value.get("protocol_sha256") != sha256(protocol_path)
            or not all(value.get("checks", {}).values())
        ):
            raise ValueError(f"unqualified interpolation root artifact for {name}")
        artifact_rows[name] = value
        input_hashes[path.name] = sha256(path)

    candidates = {}
    candidate_metadata = {}
    for name, artifact in artifact_rows.items():
        rows = artifact.get("divisor_orbits", [])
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

    selected = dict(additive_selected)
    for name, digest in selected.items():
        if digest not in candidates[name]:
            raise ValueError(f"retained sign for {name} is absent from its roots")

    model_started = time.perf_counter()
    model = km.KhuriMakdisiLarge(ring, base_space)
    model_seconds = time.perf_counter() - model_started
    report(f"model initialized in {model_seconds:.6f}s")
    operation_rows = []
    relation_certificates = []
    addition_seconds = 0.0
    equality_seconds = 0.0

    def matches(point, choices):
        nonlocal equality_seconds
        result = []
        for digest, candidate in choices.items():
            check_started = time.perf_counter()
            equal = model.equal(point, candidate)
            elapsed = time.perf_counter() - check_started
            equality_seconds += elapsed
            operation_rows.append(
                {
                    "operation": "equal",
                    "candidate": digest,
                    "wall_seconds": elapsed,
                    "matched": equal,
                }
            )
            if equal:
                result.append(digest)
        return result

    for left, right, result, selects in fixtures.ORIENTATION_RELATIONS:
        if left not in selected:
            raise AssertionError(f"left source {left} is not oriented")
        compatible = []
        right_choices = (
            {selected[right]: candidates[right][selected[right]]}
            if right in selected
            else candidates[right]
        )
        for right_digest, right_space in right_choices.items():
            add_started = time.perf_counter()
            summed = model.add(candidates[left][selected[left]], right_space)
            elapsed = time.perf_counter() - add_started
            addition_seconds += elapsed
            operation_rows.append(
                {
                    "operation": "add",
                    "left": selected[left],
                    "right": right_digest,
                    "result_matrix_sha256": km.matrix_digest(summed),
                    "wall_seconds": elapsed,
                }
            )
            report(f"computed {left}+{right} candidate in {elapsed:.6f}s")
            for result_digest in matches(summed, candidates[result]):
                compatible.append((right_digest, result_digest))
        if len(compatible) != 1:
            raise AssertionError(
                f"{left}+{right} produced {len(compatible)} compatible sign pairs"
            )
        right_digest, result_digest = compatible[0]
        if right in selects:
            selected[right] = right_digest
        elif right_digest != selected[right]:
            raise AssertionError(f"{right} changed orientation")
        if result in selects:
            selected[result] = result_digest
        else:
            raise AssertionError(f"relation does not select its result {result}")
        relation_certificates.append(
            {
                "left": left,
                "right": right,
                "result": result,
                "selects": list(selects),
                "compatible_sign_pairs": [
                    {"right": right_digest, "result": result_digest}
                    for right_digest, result_digest in compatible
                ],
                "unique": True,
            }
        )
        report(f"selected signs for {','.join(selects)}")

    expected = set(additive.FIXTURE_ORDER) | set(roots.FIXTURE_ORDER)
    if set(selected) != expected:
        raise AssertionError("orientation graph did not select every fixture")
    alternate = {
        name: next(digest for digest in candidates[name] if digest != selected[name])
        for name in expected
    }
    elapsed = time.perf_counter() - started
    return {
        "format": "nist-p224-interpolation-destination-orientation-v1",
        "curve": "P-224",
        "standing": "producer-unverified",
        "input_sha256": input_hashes,
        "candidate_orbits": {
            name: sorted(rows, key=lambda row: row["divisor_sha256"])
            for name, rows in candidate_metadata.items()
        },
        "orientation": {
            "selected_divisor_sha256": selected,
            "alternate_divisor_sha256": alternate,
            "retained_sign_basis": "p224_additive_ladder.json",
            "new_sign_basis": "unique exact destination equality along the frozen topological relation graph",
        },
        "relations": relation_certificates,
        "checks": {
            "all_source_relations_preverified": True,
            "all_thirty_four_divisors_on_destination_quartic": True,
            "all_thirty_four_large_model_spaces_rank_14": True,
            "retained_four_signs_replayed": True,
            "every_relation_has_one_compatible_sign_assignment": True,
            "all_thirteen_new_signs_selected": True,
            "heldout_signs_selected_without_interpolation": True,
        },
        "operation_wall_seconds": {
            "model_setup": model_seconds,
            "addition_total": addition_seconds,
            "class_equality_total": equality_seconds,
        },
        "operations": operation_rows,
        "measured_wall_seconds": elapsed,
        "all_destination_signs_oriented": True,
        "global_source_map_verified": False,
        "exceptional_fibers_verified": False,
        "polarized_dual_composition_verified": False,
        "complexity_reduction_established": False,
        "scope": (
            "exact finite-fixture destination signs for thirteen training and four "
            "held-out inputs; no interpolated global map, exceptional/projective "
            "fiber coverage, transpose, pi-dagger*pi=[3], DLP reduction, or speedup"
        ),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--bridge",
        type=Path,
        default=ROOT / "artifacts" / "p224_destination_weil_bridge.json",
    )
    parser.add_argument(
        "--additive-fixtures",
        type=Path,
        default=ROOT / "artifacts" / "p224_additive_source_fixtures.json",
    )
    parser.add_argument(
        "--additive-systems",
        type=Path,
        default=ROOT / "artifacts" / "p224_additive_tian_systems.json",
    )
    parser.add_argument(
        "--additive-ladder",
        type=Path,
        default=ROOT / "artifacts" / "p224_additive_ladder.json",
    )
    parser.add_argument(
        "--source",
        type=Path,
        default=ROOT / "artifacts" / "p224_interpolation_source_fixtures.json",
    )
    parser.add_argument(
        "--systems",
        type=Path,
        default=ROOT / "artifacts" / "p224_interpolation_tian_systems.json",
    )
    parser.add_argument(
        "--protocol", type=Path, default=ROOT / "INTERPOLATION_FIXTURE_PROTOCOL.md"
    )
    parser.add_argument("--roots-dir", type=Path, default=ROOT / "artifacts")
    parser.add_argument("--out", type=Path)
    parser.add_argument("--progress", action="store_true")
    args = parser.parse_args()
    result = build_certificate(
        args.bridge,
        args.additive_fixtures,
        args.additive_systems,
        args.additive_ladder,
        args.source,
        args.systems,
        args.protocol,
        args.roots_dir,
        (lambda message: print(message, flush=True)) if args.progress else None,
    )
    encoded = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.out:
        args.out.write_text(encoded)
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
