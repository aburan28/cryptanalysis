#!/usr/bin/env python3
"""Verify the two exact P-224 Tian lift orbits are opposite Jacobian classes.

The root extractor produces twelve ordered triples in two six-permutation
orbits.  Kummer coordinates cannot distinguish the two corresponding divisor
classes.  This verifier loads one descended effective divisor from each orbit,
encodes both in the retained Khuri--Makdisi large model, and checks that the
second class equals the group inverse of the selected class.

This fixes the sign of the one retained source fixture by convention.  It does
not construct a global source map, its transpose, or ``pi^dagger*pi=[3]``.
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


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def json_digest(value):
    payload = json.dumps(value, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(payload.encode()).hexdigest()


def load_inputs(
    bridge_path, root_path, orbit_path, verification_path, jacobian_path
):
    bridge_json = json.loads(bridge_path.read_text())
    root_json = json.loads(root_path.read_text())
    orbit_json = json.loads(orbit_path.read_text())
    verification = json.loads(verification_path.read_text())
    jacobian = json.loads(jacobian_path.read_text())
    if bridge_json.get("format") != "nist-p224-destination-weil-bridge-v1":
        raise ValueError("unexpected P-224 bridge format")
    if root_json.get("format") != "nist-p224-tian-signed-root-v2":
        raise ValueError("unexpected P-224 signed-root format")
    if orbit_json.get("format") != "nist-p224-tian-signed-divisor-orbits-v1":
        raise ValueError("unexpected P-224 signed-orbit format")
    if (
        verification.get("format")
        != "nist-p224-tian-signed-root-verification-v1"
    ):
        raise ValueError("unexpected P-224 root-verification format")
    if jacobian.get("format") != "nist-p224-jacobian-khuri-makdisi-v1":
        raise ValueError("unexpected P-224 Jacobian format")
    bridge_hash = sha256(bridge_path)
    verification_hash = sha256(verification_path)
    if root_json.get("bridge_sha256") != bridge_hash:
        raise ValueError("signed-root bridge hash mismatch")
    if (
        orbit_json.get("bridge_sha256") != bridge_hash
        or orbit_json.get("signed_root_sha256") != sha256(root_path)
        or orbit_json.get("system_sha256") != root_json.get("system_sha256")
        or orbit_json.get("root_sha256") != root_json.get("root_sha256")
        or orbit_json.get("all_roots_sha256") != root_json.get("all_roots_sha256")
    ):
        raise ValueError("signed-orbit artifact binding mismatch")
    if verification.get("bridge_sha256") != bridge_hash:
        raise ValueError("root-verification bridge hash mismatch")
    if (
        jacobian.get("input_sha256", {}).get(
            "p224_destination_weil_bridge.json"
        )
        != bridge_hash
        or jacobian.get("input_sha256", {}).get(
            "p224_signed_root_verification.json"
        )
        != verification_hash
    ):
        raise ValueError("Jacobian fixture input hash mismatch")
    selected_index = root_json.get("selected_root_index")
    root_hashes = root_json.get("root_sha256", [])
    if (
        not isinstance(selected_index, int)
        or selected_index < 1
        or selected_index > len(root_hashes)
        or verification.get("root_sha256") != sha256(root_path)
    ):
        raise ValueError("selected root artifact hash mismatch")
    return bridge_json, root_json, orbit_json, verification, jacobian


def build_certificate(
    bridge_path,
    root_path,
    orbit_path,
    verification_path,
    jacobian_path,
    progress=None,
):
    report = progress or (lambda _message: None)
    start = time.perf_counter()
    bridge_json, root_json, orbit_json, verification, jacobian = load_inputs(
        bridge_path, root_path, orbit_path, verification_path, jacobian_path
    )
    context = km.build_context(bridge_path, verification_path)
    selected_digest = orbit_json.get("selected_divisor_sha256")
    if selected_digest != json_digest(verification["divisor"]):
        raise ValueError("selected divisor does not match the verified root")

    orbit_rows = orbit_json.get("divisor_orbits", [])
    if len(orbit_rows) != 2:
        raise ValueError("expected exactly two signed divisor orbits")
    decoded = {}
    spaces = {}
    orbit_metadata = []
    for orbit in orbit_rows:
        encoded_divisor = orbit.get("representative_divisor")
        digest = orbit.get("divisor_sha256")
        indices = orbit.get("ordered_root_indices")
        if (
            not isinstance(encoded_divisor, dict)
            or json_digest(encoded_divisor) != digest
            or not isinstance(indices, list)
            or len(indices) != 6
            or len(set(indices)) != 6
            or orbit.get("ordered_root_count") != 6
            or orbit.get("representative_root_index") != indices[0]
        ):
            raise ValueError("malformed signed divisor orbit")
        divisor = km.decode_divisor(encoded_divisor, context["target"].field)
        context["target"].check(divisor, 3)
        space = km.divisor_space(context["ring"], divisor, context["residual"])
        if len(space) != 14:
            raise ValueError("signed divisor does not produce a 14-space")
        decoded[digest] = divisor
        spaces[digest] = space
        orbit_metadata.append(
            {
                "divisor_sha256": digest,
                "ordered_root_indices": indices,
                "representative_root_index": indices[0],
                "matrix_sha256": km.matrix_digest(space),
            }
        )

    if selected_digest not in spaces:
        raise ValueError("selected signed divisor orbit is absent")
    other_digest = next(digest for digest in spaces if digest != selected_digest)
    if km.bridge.encode_divisor(decoded[selected_digest]) != verification["divisor"]:
        raise ValueError("selected orbit divisor changed during decoding")

    selected = spaces[selected_digest]
    other = spaces[other_digest]
    if km.matrix_digest(selected) != jacobian["matrix_sha256"]["point"]:
        raise ValueError("selected orbit disagrees with the retained Jacobian point")
    if not jacobian.get("group_law_checks", {}).get(
        "negation_distinguishes_generic_point"
    ):
        raise ValueError("retained Jacobian fixture does not distinguish the sign")

    mutated = km.bridge.Divisor(
        (decoded[other_digest].u[0] + context["target"].field.one,)
        + decoded[other_digest].u[1:],
        decoded[other_digest].v,
    )
    changed_divisor_rejected = False
    try:
        context["target"].check(mutated, 3)
    except AssertionError:
        changed_divisor_rejected = True
    if not changed_divisor_rejected:
        raise AssertionError("changed divisor coefficient was not rejected")

    model_start = time.perf_counter()
    model = km.KhuriMakdisiLarge(context["ring"], context["base_space"])
    model_seconds = time.perf_counter() - model_start
    report(f"model initialized in {model_seconds:.6f}s")
    negate_start = time.perf_counter()
    negative = model.negate(selected)
    negate_seconds = time.perf_counter() - negate_start
    report(f"selected orbit negated in {negate_seconds:.6f}s")
    if km.matrix_digest(negative) != jacobian["matrix_sha256"]["negative"]:
        raise AssertionError("selected-orbit negation does not replay the fixture")
    equality_start = time.perf_counter()
    inverse_relation = model.equal(negative, other)
    equality_seconds = time.perf_counter() - equality_start
    report(f"inverse class equality checked in {equality_seconds:.6f}s")
    if not inverse_relation:
        raise AssertionError("the second Tian orbit is not the selected class inverse")

    elapsed = time.perf_counter() - start
    return {
        "format": "nist-p224-tian-signed-orientation-v1",
        "curve": "P-224",
        "standing": "producer-unverified",
        "input_sha256": {
            "p224_destination_weil_bridge.json": sha256(bridge_path),
            "p224_signed_root.json": sha256(root_path),
            "p224_signed_divisor_orbits.json": sha256(orbit_path),
            "p224_signed_root_verification.json": sha256(verification_path),
            "p224_jacobian_km.json": sha256(jacobian_path),
        },
        "selected_divisor_sha256": selected_digest,
        "inverse_divisor_sha256": other_digest,
        "divisor_orbits": sorted(
            orbit_metadata, key=lambda row: row["divisor_sha256"]
        ),
        "checks": {
            "two_six_permutation_orbits": True,
            "selected_divisor_matches_verified_root": True,
            "both_divisors_on_quartic": True,
            "both_large_model_spaces_rank_14": True,
            "selected_point_replays_jacobian_fixture": True,
            "selected_negation_replays_jacobian_fixture": True,
            "changed_divisor_coefficient_rejected": changed_divisor_rejected,
            "orbits_are_destination_group_inverses": inverse_relation,
        },
        "sign_convention": {
            "positive": "selected root orbit represents pi(source_fixture)",
            "negative": "the other root orbit represents -pi(source_fixture)",
            "basis": "the selected-root choice fixes the otherwise global sign ambiguity",
            "global_source_map_verified": False,
        },
        "operation_wall_seconds": {
            "model_setup": model_seconds,
            "selected_negation": negate_seconds,
            "inverse_class_equality": equality_seconds,
        },
        "measured_wall_seconds": elapsed,
        "signed_orientation_verified": True,
        "polarized_dual_composition_verified": False,
        "scope": (
            "exact destination-group inverse relation and fixed sign convention for one "
            "generic P-224 source fixture; no global source map, exceptional-fiber "
            "coverage, transpose correspondence, pi-dagger*pi=[3], DLP, or speedup"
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
        "--root",
        type=Path,
        default=ROOT / "artifacts" / "p224_signed_root.json",
    )
    parser.add_argument(
        "--orbits",
        type=Path,
        default=ROOT / "artifacts" / "p224_signed_divisor_orbits.json",
    )
    parser.add_argument(
        "--root-verification",
        type=Path,
        default=ROOT / "artifacts" / "p224_signed_root_verification.json",
    )
    parser.add_argument(
        "--jacobian",
        type=Path,
        default=ROOT / "artifacts" / "p224_jacobian_km.json",
    )
    parser.add_argument("--out", type=Path)
    parser.add_argument("--progress", action="store_true")
    args = parser.parse_args()
    result = build_certificate(
        args.bridge,
        args.root,
        args.orbits,
        args.root_verification,
        args.jacobian,
        (lambda message: print(message, flush=True)) if args.progress else None,
    )
    encoded = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.out:
        args.out.write_text(encoded)
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
