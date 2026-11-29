#!/usr/bin/env python3
"""Verify a genus-three L-polynomial from independent curve point counts.

For a smooth genus-three curve over F_p, counts over F_p, F_(p^2), and
F_(p^3) determine the first three Frobenius power sums.  Newton identities
determine c1,c2,c3, and the functional equation supplies c4,c5,c6.  This
verifier intentionally does not compute the counts and does not consume theta
or quotient-construction artifacts.
"""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path


ROOT = Path(__file__).parents[1]
EXPECTED_PATH = ROOT / "artifacts" / "p224_frobenius_certificate.json"


def exact_div(numerator: int, denominator: int, label: str) -> int:
    quotient, remainder = divmod(numerator, denominator)
    if remainder:
        raise ValueError(f"{label} is not integral")
    return quotient


def reconstruct_l_polynomial(p: int, counts: dict[int, int]) -> list[int]:
    """Return low-to-high coefficients from #C(F_(p^k)), k=1,2,3."""
    if p <= 1:
        raise ValueError("p must be greater than one")
    if set(counts) != {1, 2, 3}:
        raise ValueError("counts must contain exactly extension degrees 1, 2, 3")
    power_sums = {k: p**k + 1 - int(counts[k]) for k in (1, 2, 3)}
    s1, s2, s3 = (power_sums[k] for k in (1, 2, 3))
    c1 = -s1
    c2 = exact_div(-(s2 + c1 * s1), 2, "c2")
    c3 = exact_div(-(s3 + c1 * s2 + c2 * s1), 3, "c3")
    return [1, c1, c2, c3, p * c2, p * p * c1, p**3]


def counts_from_l_polynomial(p: int, coefficients: list[int]) -> dict[int, int]:
    """Recover the first three counts; useful for exact round-trip checks."""
    if len(coefficients) != 7 or coefficients[0] != 1:
        raise ValueError("expected seven low-to-high coefficients with c0=1")
    c1, c2, c3 = coefficients[1:4]
    s1 = -c1
    s2 = -(c1 * s1 + 2 * c2)
    s3 = -(c1 * s2 + c2 * s1 + 3 * c3)
    return {k: p**k + 1 - value for k, value in enumerate((s1, s2, s3), start=1)}


def parse_count_certificate(path: Path) -> tuple[dict, int, dict[int, int]]:
    certificate = json.loads(path.read_text())
    if certificate.get("format") != "genus3-independent-point-counts-v1":
        raise ValueError("unsupported count certificate format")
    if certificate.get("method") not in {"direct_curve_point_count", "schoof_pila_crt"}:
        raise ValueError("point-count method is absent or not on the independent allowlist")
    if certificate.get("genus") != 3:
        raise ValueError("certificate must declare genus three")
    p = int(certificate["field_prime"])
    rows = certificate.get("curve_point_counts", [])
    counts = {int(row["extension_degree"]): int(row["count"]) for row in rows}
    if len(rows) != 3 or set(counts) != {1, 2, 3}:
        raise ValueError("certificate must contain one count at each degree 1, 2, 3")
    required_bindings = ("curve_artifact_sha256", "counter_program_sha256", "raw_output_sha256")
    digest = re.compile(r"[0-9a-f]{64}")
    if any(not digest.fullmatch(str(certificate.get(name, ""))) for name in required_bindings):
        raise ValueError("count certificate is missing valid lowercase SHA-256 bindings")
    if any(value <= 0 for value in counts.values()):
        raise ValueError("curve point counts must be positive")
    return certificate, p, counts


def verify_certificate(path: Path, expected_path: Path = EXPECTED_PATH) -> dict:
    certificate, p, counts = parse_count_certificate(path)
    expected_artifact = json.loads(expected_path.read_text())
    expected_p = int(expected_artifact["elliptic_curve"]["p"])
    expected = [
        int(value)
        for value in expected_artifact["expected_jacobian"][
            "l_polynomial_coefficients_low_to_high"
        ]
    ]
    if p != expected_p:
        raise ValueError("count field does not match the fixed P-224 field")
    reconstructed = reconstruct_l_polynomial(p, counts)
    round_trip = counts_from_l_polynomial(p, reconstructed)
    coefficient_matches = [left == right for left, right in zip(reconstructed, expected)]
    functional_equation = {
        "c4_equals_p_c2": reconstructed[4] == p * reconstructed[2],
        "c5_equals_p_squared_c1": reconstructed[5] == p * p * reconstructed[1],
        "c6_equals_p_cubed": reconstructed[6] == p**3,
    }
    accepted = (
        all(coefficient_matches)
        and all(functional_equation.values())
        and round_trip == counts
    )
    return {
        "format": "nist-p224-independent-frobenius-verification-v1",
        "accepted": accepted,
        "independence_method": certificate["method"],
        "count_certificate": str(path),
        "field_prime": str(p),
        "input_counts": {str(k): str(v) for k, v in counts.items()},
        "reconstructed_l_polynomial_coefficients_low_to_high": [
            str(value) for value in reconstructed
        ],
        "expected_l_polynomial_coefficients_low_to_high": [str(value) for value in expected],
        "coefficient_matches": coefficient_matches,
        "functional_equation_checks": functional_equation,
        "count_round_trip": round_trip == counts,
        "bindings": {
            name: certificate[name]
            for name in ("curve_artifact_sha256", "counter_program_sha256", "raw_output_sha256")
        },
        "scope_boundary": "verifies supplied independent counts; it does not produce them",
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--counts", type=Path, required=True)
    parser.add_argument("--expected", type=Path, default=EXPECTED_PATH)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    result = verify_certificate(args.counts, args.expected)
    encoded = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(encoded)
    else:
        print(encoded, end="")
    if not result["accepted"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
