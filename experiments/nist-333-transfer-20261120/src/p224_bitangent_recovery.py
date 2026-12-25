#!/usr/bin/env python3
"""Checkpoint-gated recovery of the 28 unlabelled P-224 bitangents.

The default invocation performs only a cheap preflight: it loads the accepted
base-field quartic, constructs the cubic 2-division field, and checks the
already-retained rational bitangent.  ``--execute`` is the exact factorization
stage and may run only after ``scripts/checkpoint.sh gate`` succeeds.

Even a successful exact run would produce only the unlabelled bitangent set.
It would not choose between Aronhold completions or construct the signed point
map.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).parents[1]
REPOSITORY = ROOT.parents[1]

FT_SPEC = importlib.util.spec_from_file_location(
    "finite_field_theta", ROOT / "src" / "finite_field_theta.py"
)
ft = importlib.util.module_from_spec(FT_SPEC)
assert FT_SPEC.loader is not None
sys.modules["finite_field_theta"] = ft
FT_SPEC.loader.exec_module(ft)

RECOVERY_SPEC = importlib.util.spec_from_file_location(
    "bitangent_recovery", ROOT / "src" / "bitangent_recovery.py"
)
recovery = importlib.util.module_from_spec(RECOVERY_SPEC)
assert RECOVERY_SPEC.loader is not None
sys.modules["bitangent_recovery"] = recovery
RECOVERY_SPEC.loader.exec_module(recovery)


QUARTIC_PATH = ROOT / "artifacts" / "p224_descended_quartic.json"


def load_accepted_quartic():
    artifact = json.loads(QUARTIC_PATH.read_text())
    if artifact.get("format") != "nist-p224-descended-plane-quartic-v1":
        raise ValueError("unexpected P-224 quartic artifact format")
    curve = ft.nist.CURVES["P-224"]
    prime = int(artifact["field"]["p"])
    if prime != curve["p"]:
        raise ValueError("accepted quartic prime does not match P-224")
    field = ft.nist.FFContext(
        prime,
        [curve["b"], curve["a"], 0, 1],
    )
    quartic = {
        tuple(term["exponents_xyz"]): field.e(int(term["coefficient"]))
        for term in artifact["terms"]
    }
    if any(sum(monomial) != 4 for monomial in quartic):
        raise ValueError("accepted quartic is not homogeneous of degree four")
    return artifact, curve, field, quartic


def build_preflight():
    artifact, curve, field, quartic = load_accepted_quartic()
    generator = field.e([0, 1, 0])
    division_value = generator**3 + field.e(curve["a"]) * generator + field.e(
        curve["b"]
    )
    conjugates = [generator ** (curve["p"] ** exponent) for exponent in range(3)]
    cubic_frobenius_closes = generator**field.order == generator
    fixed_coefficients = all(
        coefficient ** curve["p"] == coefficient for coefficient in quartic.values()
    )
    rational_line = (field.one, field.zero, field.zero)
    rational_bitangent = ft.line_is_bitangent(quartic, rational_line, field)
    if division_value or len(set(conjugates)) != 3 or not cubic_frobenius_closes:
        raise AssertionError("P-224 cubic 2-division field preflight failed")
    if not fixed_coefficients or not rational_bitangent:
        raise AssertionError("retained P-224 quartic preflight failed")
    return {
        "format": "p224-bitangent-recovery-preflight-v1",
        "quartic_sha256": hashlib.sha256(QUARTIC_PATH.read_bytes()).hexdigest(),
        "quartic_term_count": len(quartic),
        "field_degree": field.degree,
        "field_order": str(field.order),
        "two_division_polynomial": "x^3 + a*x + b",
        "three_distinct_frobenius_conjugates": True,
        "cubic_frobenius_closes": True,
        "quartic_coefficients_fixed_by_frobenius": True,
        "retained_rational_bitangent_x_equals_zero": True,
        "target_factorization_executed": False,
    }


def require_checkpoint(repository=REPOSITORY):
    result = subprocess.run(
        ["bash", "scripts/checkpoint.sh", "gate"],
        cwd=repository,
        text=True,
        capture_output=True,
        check=False,
    )
    if result.returncode:
        diagnostic = (result.stderr or result.stdout).strip()
        raise RuntimeError(f"checkpoint gate failed; P-224 recovery not started: {diagnostic}")


def recover_p224_bitangents():
    require_checkpoint()
    artifact, curve, field, quartic = load_accepted_quartic()
    del artifact, curve
    lines, metadata = recovery.recover_all_bitangents(quartic, field)
    if len(lines) != 28:
        raise AssertionError(f"expected 28 P-224 bitangents, recovered {len(lines)}")
    ordered = sorted(lines, key=lambda line: tuple(value.coeffs for value in line))
    return {
        "format": "p224-unlabelled-bitangent-recovery-v1",
        "quartic_sha256": hashlib.sha256(QUARTIC_PATH.read_bytes()).hexdigest(),
        "field": "F_(p^3)",
        "method": (
            "exact binary-quartic square equations, Sylvester elimination, "
            "finite-field factorization, and direct restriction checks"
        ),
        **metadata,
        "all_28_lines_independently_verify_as_bitangents": True,
        "lines": [
            {"coefficients": [coefficient.as_json() for coefficient in line]}
            for line in ordered
        ],
        "scope": (
            "unlabelled line recovery only; Aronhold selection, theta labels, "
            "signed divisor map, dual composition, and DLP reduction remain open"
        ),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--execute",
        action="store_true",
        help="run the checkpoint-gated exact P-224 factorization",
    )
    parser.add_argument("--out", type=Path)
    arguments = parser.parse_args()
    try:
        result = recover_p224_bitangents() if arguments.execute else build_preflight()
    except RuntimeError as error:
        parser.exit(2, f"{error}\n")
    encoded = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if arguments.out:
        arguments.out.parent.mkdir(parents=True, exist_ok=True)
        arguments.out.write_text(encoded)
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
