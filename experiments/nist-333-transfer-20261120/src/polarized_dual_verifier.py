#!/usr/bin/env python3
"""Verify executable polarized-dual composition certificates.

The certificate supplies fixtures; a separately hash-bound backend supplies
the global correspondence, transpose, and actual group laws.  There is no
built-in NIST backend, so NIST input fails closed until that construction is
implemented.  See POLARIZED_DUAL_PROTOCOL.md.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
from pathlib import Path


FORMAT = "nist-polarized-dual-composition-v1"
SOURCE_CASES = {
    "zero",
    "negation",
    "doubling",
    "addition",
    "branch-support",
    "moved-representative",
}
DESTINATION_CASES = {
    "zero",
    "negation",
    "addition",
    "generic",
    "closed-point",
    "projective-boundary",
}
MUTATIONS = {
    "correspondence-coefficient",
    "source-support",
    "recovered-fiber-coordinate",
    "scalar-three",
}
CAPABILITIES = {
    "global_correspondence",
    "transpose_correspondence",
    "exceptional_charts",
    "denominator_saturation",
    "closed_point_trace",
    "projective_boundary",
    "actual_source_group_law",
    "actual_destination_group_law",
    "exact_kernel_proof",
}


def multiply(element, count, zero, add):
    result = zero
    addend = element
    while count:
        if count & 1:
            result = add(result, addend)
        addend = add(addend, addend)
        count >>= 1
    return result


def require_cases(fixtures, required, label):
    if len(fixtures) < len(required):
        raise ValueError(f"{label} has {len(fixtures)} fixtures, expected at least {len(required)}")
    categories = {fixture.get("category") for fixture in fixtures}
    missing = required - categories
    if missing:
        raise ValueError(f"{label} is missing fixture categories: {sorted(missing)}")


def pairwise_distinct(elements, equal):
    for index, left in enumerate(elements):
        for right in elements[index + 1 :]:
            if equal(left, right):
                return False
    return True


def contains(elements, candidate, equal):
    return any(equal(candidate, element) for element in elements)


def mutation_detected(name, backend, kernel, source_elements, destination_elements):
    source_zero = backend.source_zero()
    destination_zero = backend.destination_zero()
    if name == "scalar-three":
        for element in source_elements:
            composed = backend.transpose(backend.forward(element))
            doubled = multiply(element, 2, source_zero, backend.source_add)
            if not backend.source_equal(composed, doubled):
                return True
        for element in destination_elements:
            composed = backend.forward(backend.transpose(element))
            doubled = multiply(element, 2, destination_zero, backend.destination_add)
            if not backend.destination_equal(composed, doubled):
                return True
        return False

    mutated = backend.mutated_backend(name)
    if mutated is None:
        return False
    if any(
        not backend.destination_equal(mutated.forward(element), destination_zero)
        for element in kernel
    ):
        return True
    for element in source_elements:
        composed = mutated.transpose(mutated.forward(element))
        tripled = multiply(element, 3, source_zero, backend.source_add)
        if not backend.source_equal(composed, tripled):
            return True
    for element in destination_elements:
        composed = mutated.forward(mutated.transpose(element))
        tripled = multiply(element, 3, destination_zero, backend.destination_add)
        if not backend.destination_equal(composed, tripled):
            return True
    return False


def verify_certificate(payload, backend, backend_module_sha256):
    if payload.get("format") != FORMAT:
        raise ValueError("unsupported polarized-dual certificate format")
    if payload.get("curve") not in {"P-224", "P-256"}:
        raise ValueError("certificate must name P-224 or P-256")
    if payload.get("backend_module_sha256") != backend_module_sha256:
        raise ValueError("certificate is not bound to the supplied backend module")
    if payload.get("correspondence_sha256") != backend.correspondence_sha256():
        raise ValueError("certificate is not bound to this correspondence")
    if payload["curve"] != backend.curve():
        raise ValueError("backend curve does not match certificate")

    capabilities = backend.capabilities()
    missing = CAPABILITIES - {name for name, value in capabilities.items() if value is True}
    if missing:
        raise ValueError(f"backend lacks required capabilities: {sorted(missing)}")
    if capabilities.get("kummer_only") is not False:
        raise ValueError("Kummer-only backend cannot verify signed compositions")

    source_zero = backend.source_zero()
    destination_zero = backend.destination_zero()
    kernel_rows = payload.get("kernel", [])
    if len(kernel_rows) != 27:
        raise ValueError("kernel certificate must contain exactly 27 elements")
    kernel = [backend.decode_source(row) for row in kernel_rows]
    if not pairwise_distinct(kernel, backend.source_equal):
        raise ValueError("kernel certificate contains duplicate elements")
    if not contains(kernel, source_zero, backend.source_equal):
        raise ValueError("kernel certificate omits zero")
    for element in kernel:
        if not backend.destination_equal(backend.forward(element), destination_zero):
            raise ValueError("declared kernel element has nonzero forward image")
    for left in kernel:
        for right in kernel:
            if not contains(kernel, backend.source_add(left, right), backend.source_equal):
                raise ValueError("declared kernel is not closed under addition")
    if backend.verify_kernel_exact(kernel) is not True:
        raise ValueError("backend did not verify ker(pi)=Lambda exactly")

    source_fixtures = payload.get("source_fixtures", [])
    destination_fixtures = payload.get("destination_fixtures", [])
    require_cases(source_fixtures, SOURCE_CASES, "source composition")
    require_cases(destination_fixtures, DESTINATION_CASES, "destination composition")

    source_checks = 0
    source_elements = []
    for fixture in source_fixtures:
        element = backend.decode_source(fixture["element"])
        source_elements.append(element)
        composed = backend.transpose(backend.forward(element))
        tripled = multiply(element, 3, source_zero, backend.source_add)
        if not backend.source_equal(composed, tripled):
            label = fixture.get("name") or fixture.get("category") or "unnamed"
            raise ValueError(f"source composition failed at {label}")
        source_checks += 1

    destination_checks = 0
    destination_elements = []
    for fixture in destination_fixtures:
        element = backend.decode_destination(fixture["element"])
        destination_elements.append(element)
        composed = backend.forward(backend.transpose(element))
        tripled = multiply(element, 3, destination_zero, backend.destination_add)
        if not backend.destination_equal(composed, tripled):
            label = fixture.get("name") or fixture.get("category") or "unnamed"
            raise ValueError(f"destination composition failed at {label}")
        destination_checks += 1

    if all(backend.source_equal(element, source_zero) for element in source_elements) and all(
        backend.destination_equal(element, destination_zero) for element in destination_elements
    ):
        raise ValueError("composition fixtures are all zero")

    declared_mutations = set(payload.get("mutation_controls", []))
    missing_mutations = MUTATIONS - declared_mutations
    if missing_mutations:
        raise ValueError(f"certificate omits mutation controls: {sorted(missing_mutations)}")
    for mutation in sorted(MUTATIONS):
        if not mutation_detected(mutation, backend, kernel, source_elements, destination_elements):
            raise ValueError(f"backend accepted mutation: {mutation}")

    return {
        "format": "nist-polarized-dual-verification-v1",
        "standing": "producer-unverified",
        "curve": payload["curve"],
        "backend_module_sha256": backend_module_sha256,
        "correspondence_sha256": payload["correspondence_sha256"],
        "kernel_elements": len(kernel),
        "kernel_closed": True,
        "kernel_exact_backend_check": True,
        "source_composition_checks": source_checks,
        "destination_composition_checks": destination_checks,
        "mutation_rejections": sorted(MUTATIONS),
        "scope": (
            "both compositions checked on declared fixtures using hash-bound actual group-law "
            "and correspondence callbacks; finite fixtures do not prove universal termination"
        ),
    }


def load_backend(path, payload):
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    spec = importlib.util.spec_from_file_location("polarized_dual_backend", path)
    if spec is None or spec.loader is None:
        raise ValueError("cannot load polarized-dual backend")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    factory = getattr(module, "make_backend", None)
    if factory is None:
        raise ValueError("backend module must export make_backend(certificate)")
    return factory(payload), digest


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--certificate", type=Path, required=True)
    parser.add_argument("--backend-module", type=Path, required=True)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    payload = json.loads(args.certificate.read_text())
    backend, digest = load_backend(args.backend_module, payload)
    result = verify_certificate(payload, backend, digest)
    encoded = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.out:
        args.out.write_text(encoded)
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
