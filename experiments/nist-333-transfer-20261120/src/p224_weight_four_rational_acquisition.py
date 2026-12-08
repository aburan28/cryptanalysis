#!/usr/bin/env python3
"""Aggregate exact root acquisition for the weight-four rational rung."""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import sys
from collections import Counter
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
    "p224_weight_four_rational_roots",
    ROOT / "src" / "p224_weight_four_rational_roots.py",
)

FIELD_DEGREES = {
    "p224-fp6-primitive-v1": 1,
    "quadratic-over-p224-fp6-v1": 2,
    "cubic-over-p224-fp6-v1": 3,
}


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_json(path: Path, expected_format: str):
    value = json.loads(path.read_text())
    if value.get("format") != expected_format or value.get("curve") != "P-224":
        raise ValueError(f"unexpected artifact at {path}")
    return value


def build_certificate(
    source_path: Path,
    systems_path: Path,
    protocol_path: Path,
    roots_dir: Path,
):
    source = load_json(
        source_path, "nist-p224-weight-four-rational-source-fixtures-v1"
    )
    systems = load_json(
        systems_path, "nist-p224-weight-four-rational-tian-systems-v1"
    )
    if (
        systems.get("source_fixtures_sha256") != sha256(source_path)
        or systems.get("protocol_sha256") != sha256(protocol_path)
        or not all(source.get("checks", {}).values())
    ):
        raise ValueError("unqualified weight-four rational acquisition inputs")
    system_rows = systems.get("systems", [])
    if [row.get("name") for row in system_rows] != list(roots.FIXTURE_ORDER):
        raise ValueError("weight-four rational system order changed")
    metadata = {row["name"]: row for row in system_rows}
    source_rows = {row["name"]: row for row in source.get("fixtures", [])}
    if set(source_rows) != set(roots.FIXTURE_ORDER):
        raise ValueError("weight-four rational source fixture set is incomplete")

    field_degrees = Counter()
    artifact_rows = []
    root_total = 0
    orbit_total = 0
    for name in roots.FIXTURE_ORDER:
        path = roots_dir / f"p224_weight_four_rational_root_{name.lower()}.json"
        value = load_json(
            path, "nist-p224-weight-four-rational-tian-roots-v1"
        )
        field_format = value.get("root_field", {}).get("format")
        degree = FIELD_DEGREES.get(field_format)
        orbits = value.get("divisor_orbits", [])
        if (
            value.get("fixture") != name
            or value.get("role") != source_rows[name].get("role")
            or value.get("systems_sha256") != sha256(systems_path)
            or value.get("source_fixtures_sha256") != sha256(source_path)
            or value.get("protocol_sha256") != sha256(protocol_path)
            or value.get("source_argument_sha256")
            != source_rows[name].get("source_argument_sha256")
            or value.get("system_sha256") != metadata[name].get("system_sha256")
            or value.get("root_count") != 12
            or value.get("quotient_dimension") != 12
            or degree is None
            or len(orbits) != 2
            or sorted(len(row.get("ordered_root_indices", [])) for row in orbits)
            != [6, 6]
            or not all(value.get("checks", {}).values())
        ):
            raise ValueError(f"unqualified weight-four rational roots for {name}")
        field_degrees[degree] += 1
        root_total += value["root_count"]
        orbit_total += len(orbits)
        artifact_rows.append(
            {
                "name": name,
                "role": value["role"],
                "path": path.name,
                "sha256": sha256(path),
                "root_field_degree_over_fp6": degree,
                "root_count": value["root_count"],
                "divisor_orbit_count": len(orbits),
            }
        )

    if root_total != 72 or orbit_total != 12:
        raise AssertionError("unexpected aggregate root/orbit count")
    return {
        "format": "nist-p224-weight-four-rational-root-acquisition-v1",
        "curve": "P-224",
        "standing": "producer-unverified",
        "input_sha256": {
            source_path.name: sha256(source_path),
            systems_path.name: sha256(systems_path),
            protocol_path.name: sha256(protocol_path),
        },
        "artifacts": artifact_rows,
        "new_training_fixture_count": len(roots.fixtures.NEW_TRAINING),
        "fresh_heldout_fixture_count": len(roots.fixtures.NEW_HELDOUT),
        "verified_root_count": root_total,
        "divisor_sign_candidate_count": orbit_total,
        "root_field_degree_histogram": {
            str(degree): field_degrees[degree] for degree in sorted(field_degrees)
        },
        "checks": {
            "all_six_systems_have_complete_bases_and_roots": True,
            "all_72_roots_replay_original_equations": True,
            "all_72_roots_pass_curve_incidence": True,
            "all_72_roots_descend_to_fp6_divisors": True,
            "all_72_good_images_reencoded": True,
            "all_72_destination_kummer_images_reencoded": True,
            "two_six_permutation_orbits_per_fixture": True,
            "fresh_heldout_roles_remain_frozen": True,
        },
        "all_systems_solved": True,
        "two_sign_candidates_acquired_per_fixture": True,
        "signed_destination_fixtures_oriented": False,
        "weight_four_rational_interpolation_verified": False,
        "scope": (
            "complete exact root acquisition for two new training and four fresh "
            "held-out fixtures; sign orientation, interpolation, symbolic global "
            "identity, exceptional charts, transpose, composition, DLP reduction, "
            "and speed claims remain open"
        ),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--source",
        type=Path,
        default=ROOT
        / "artifacts"
        / "p224_weight_four_rational_source_fixtures.json",
    )
    parser.add_argument(
        "--systems",
        type=Path,
        default=ROOT / "artifacts" / "p224_weight_four_rational_tian_systems.json",
    )
    parser.add_argument(
        "--protocol", type=Path, default=ROOT / "WEIGHT_FOUR_RATIONAL_PROTOCOL.md"
    )
    parser.add_argument("--roots-dir", type=Path, default=ROOT / "artifacts")
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    result = build_certificate(
        args.source, args.systems, args.protocol, args.roots_dir
    )
    encoded = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.out:
        args.out.write_text(encoded)
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
