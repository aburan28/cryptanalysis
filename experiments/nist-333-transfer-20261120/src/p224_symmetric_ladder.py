#!/usr/bin/env python3
"""Replay the P-224 signed ladder in permutation-invariant divisor coordinates.

The ordered Tian roots occur in six permutations for each of the two inverse
Jacobian classes.  Interpolation should not depend on that ordering.  This
module rewrites every retained additive-ladder divisor as

    U(X) = X^3 - s1 X^2 + s2 X - s3,
    V(X) = v0 + v1 X + v2 X^2,

and checks the exact symmetric Tian system.  It also records the three
nonzero factors of the present affine chart: ``disc(U)``, ``v2``, and the
chosen good-function pivot.  Their product defines the exceptional locus
that a global map still has to cover.

This is an invariant sample bridge, not an interpolation claim.  Four source
fixtures cannot determine a global rational map, and the polarized transpose
is not constructed here.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import sys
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
lift = symmetric.lift
bridge = lift.bridge


FIXTURE_ORDER = additive.FIXTURE_ORDER
FIXTURE_SLUGS = additive.FIXTURE_SLUGS


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def json_digest(value) -> str:
    payload = json.dumps(value, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(payload.encode()).hexdigest()


def decode_divisor(encoded, field):
    if not isinstance(encoded, dict) or set(encoded) != {"u", "v"}:
        raise ValueError("malformed encoded divisor")
    return bridge.Divisor(
        tuple(bridge.decode_p224(value, field) for value in encoded["u"]),
        tuple(bridge.decode_p224(value, field) for value in encoded["v"]),
    )


def symmetric_coordinates(divisor, field):
    """Return ``(s1,s2,s3,v0,v1,v2)`` and check the affine chart shape."""
    if len(divisor.u) != 4 or divisor.u[-1] != field.one:
        raise ValueError("symmetric divisor chart requires a monic cubic U")
    if len(divisor.v) > 3:
        raise ValueError("symmetric divisor chart requires deg(V) <= 2")
    v = list(divisor.v) + [field.zero] * (3 - len(divisor.v))
    return (-divisor.u[2], divisor.u[1], -divisor.u[0], *v)


def divisor_from_symmetric(coordinates, field):
    if len(coordinates) != 6:
        raise ValueError("six symmetric divisor coordinates required")
    s1, s2, s3, v0, v1, v2 = coordinates
    return bridge.Divisor((-s3, s2, -s1, field.one), (v0, v1, v2))


def load_json(path: Path, expected_format: str):
    value = json.loads(path.read_text())
    if value.get("format") != expected_format or value.get("curve") != "P-224":
        raise ValueError(f"unexpected artifact at {path}")
    return value


def build_certificate(
    bridge_path: Path,
    fixtures_path: Path,
    systems_path: Path,
    roots_dir: Path,
    ladder_path: Path,
):
    systems = load_json(systems_path, "nist-p224-additive-tian-systems-v1")
    ladder = load_json(ladder_path, "nist-p224-additive-destination-ladder-v1")
    shared = additive.build_system_contexts(bridge_path, fixtures_path)
    target = shared["target"]
    field = target.field
    system = symmetric.SymmetricDivisorSystem(
        target, shared["labels"], shared["functions"], shared["r2"]
    )

    if (
        systems.get("bridge_sha256") != sha256(bridge_path)
        or systems.get("fixtures_sha256") != sha256(fixtures_path)
        or ladder.get("input_sha256", {}).get("p224_additive_tian_systems.json")
        != sha256(systems_path)
        or not ladder.get("additive_fixture_ladder_verified")
        or not all(ladder.get("checks", {}).values())
    ):
        raise ValueError("unqualified additive ladder inputs")
    system_rows = {row.get("name"): row for row in systems.get("systems", [])}
    selected = ladder.get("orientation", {}).get("selected_divisor_sha256", {})
    alternate = ladder.get("orientation", {}).get("alternate_divisor_sha256", {})
    if set(system_rows) != set(FIXTURE_ORDER) or set(selected) != set(FIXTURE_ORDER):
        raise ValueError("additive ladder fixture set is incomplete")

    theta = bridge.normalized_theta_constants(shared["engine"], shared["quotient"])
    even = bridge.EvenKummer(target, theta)
    fixture_rows = []
    input_hashes = {
        "p224_destination_weil_bridge.json": sha256(bridge_path),
        "p224_additive_source_fixtures.json": sha256(fixtures_path),
        "p224_additive_tian_systems.json": sha256(systems_path),
        "p224_additive_ladder.json": sha256(ladder_path),
    }
    total_candidates = 0
    for name in FIXTURE_ORDER:
        context = shared["contexts"][name]
        pivot, normalized, equations = system.equations(context["source_image"])
        if pivot != system_rows[name].get("pivot"):
            raise ValueError(f"{name} symmetric and ordered pivots differ")
        root_path = roots_dir / f"p224_additive_root_{FIXTURE_SLUGS[name]}.json"
        roots = load_json(root_path, "nist-p224-additive-tian-roots-v1")
        input_hashes[root_path.name] = sha256(root_path)
        if (
            roots.get("fixture") != name
            or roots.get("systems_sha256") != sha256(systems_path)
            or roots.get("system_sha256") != system_rows[name].get("system_sha256")
            or not all(roots.get("checks", {}).values())
        ):
            raise ValueError(f"unqualified root artifact for {name}")
        candidates = []
        for orbit in roots.get("divisor_orbits", []):
            encoded = orbit.get("representative_divisor")
            digest = orbit.get("divisor_sha256")
            if json_digest(encoded) != digest:
                raise ValueError(f"{name} divisor digest mismatch")
            divisor = decode_divisor(encoded, field)
            target.check(divisor, 3)
            coordinates = symmetric_coordinates(divisor, field)
            roundtrip = divisor_from_symmetric(coordinates, field)
            if roundtrip != divisor:
                raise AssertionError(f"{name} symmetric divisor round trip failed")

            values_without_tau = list(coordinates) + [field.zero]
            discriminant = system.discriminant.evaluate(values_without_tau)
            v2 = coordinates[5]
            pivot_value = system.h[pivot].evaluate(values_without_tau)
            saturation = pivot_value * pivot_value * v2 * v2 * discriminant
            if not discriminant or not v2 or not pivot_value or not saturation:
                raise ValueError(f"{name} divisor lies outside the current symmetric chart")
            values = list(coordinates) + [saturation.inverse()]
            lift.require_exact_root(equations, values)

            destination_kummer = even.coordinates(even.values(divisor))
            if not bridge.projective_equal(
                destination_kummer, context["source_kummer"]
            ):
                raise AssertionError(f"{name} symmetric divisor changed its Kummer image")
            is_selected = digest == selected[name]
            if is_selected == (digest == alternate.get(name)):
                raise ValueError(f"{name} selected/alternate orientation is inconsistent")
            candidates.append(
                {
                    "divisor_sha256": digest,
                    "orientation": "selected" if is_selected else "inverse",
                    "symmetric_coordinates": bridge.encode(coordinates),
                    "symmetric_coordinates_sha256": json_digest(
                        bridge.encode(coordinates)
                    ),
                    "chart_factors": {
                        "discriminant_U": bridge.encode(discriminant),
                        "v2": bridge.encode(v2),
                        "good_pivot": bridge.encode(pivot_value),
                    },
                    "symmetric_system_sha256": lift.canonical_digest(equations),
                }
            )
        if len(candidates) != 2 or sum(
            row["orientation"] == "selected" for row in candidates
        ) != 1:
            raise ValueError(f"{name} does not have one selected and one inverse sample")
        total_candidates += len(candidates)
        fixture_rows.append(
            {
                "name": name,
                "source_argument_sha256": context["fixture"][
                    "source_argument_sha256"
                ],
                "source_image_pivot": pivot,
                "normalized_good_image_sha256": json_digest(
                    bridge.encode(normalized)
                ),
                "candidates": sorted(
                    candidates, key=lambda row: row["divisor_sha256"]
                ),
            }
        )

    return {
        "format": "nist-p224-symmetric-additive-ladder-v1",
        "curve": "P-224",
        "standing": "producer-unverified",
        "input_sha256": input_hashes,
        "coordinates": ["s1", "s2", "s3", "v0", "v1", "v2"],
        "divisor_model": {
            "U": "X^3-s1*X^2+s2*X-s3",
            "V": "v0+v1*X+v2*X^2",
            "point_ordering_quotiented": True,
        },
        "current_chart": {
            "regular_when": "disc(U)*v2*good_pivot != 0",
            "exceptional_components": [
                "disc(U)=0 (repeated affine x support)",
                "v2=0 (the three affine points are collinear)",
                "good_pivot=0 (the selected projective Tian chart vanishes)",
            ],
            "exceptional_components_covered": False,
        },
        "fixtures": fixture_rows,
        "checks": {
            "all_eight_divisors_roundtrip_through_symmetric_coordinates": True,
            "all_eight_symmetric_roots_satisfy_eleven_equations": True,
            "all_eight_chart_discriminants_nonzero": True,
            "all_eight_v2_coefficients_nonzero": True,
            "all_eight_good_pivots_nonzero": True,
            "all_eight_kummer_images_reencoded": True,
            "one_selected_and_one_inverse_sample_per_fixture": True,
        },
        "sample_count": total_candidates,
        "selected_sample_count": len(FIXTURE_ORDER),
        "permutation_invariant_samples_ready": True,
        "global_interpolation_verified": False,
        "exceptional_charts_verified": False,
        "polarized_dual_composition_verified": False,
        "scope": (
            "eight exact permutation-invariant divisor samples (four selected, four "
            "inverse) and the explicit boundary of the current affine chart; no global "
            "rational interpolation, exceptional-chart coverage, transpose, DLP "
            "reduction, or speed claim"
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
        "--fixtures",
        type=Path,
        default=ROOT / "artifacts" / "p224_additive_source_fixtures.json",
    )
    parser.add_argument(
        "--systems",
        type=Path,
        default=ROOT / "artifacts" / "p224_additive_tian_systems.json",
    )
    parser.add_argument("--roots-dir", type=Path, default=ROOT / "artifacts")
    parser.add_argument(
        "--ladder",
        type=Path,
        default=ROOT / "artifacts" / "p224_additive_ladder.json",
    )
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    result = build_certificate(
        args.bridge, args.fixtures, args.systems, args.roots_dir, args.ladder
    )
    encoded = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.out:
        args.out.write_text(encoded)
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
