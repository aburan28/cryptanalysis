#!/usr/bin/env python3
"""Fail-closed exponent accounting for proposed NIST transfer mechanisms."""

from __future__ import annotations

import argparse
import json
from pathlib import Path


ROOT = Path(__file__).parents[1]
DEFAULT_OUT = ROOT / "artifacts" / "complexity_mechanism_status.json"
RHO_EXPONENT_IN_P = 0.5


def assess_candidate(candidate: dict) -> dict:
    required = {
        "name",
        "mechanism_type",
        "base_field_exponent_in_p",
        "destination_solver_exponent_in_q",
        "construction_exponent_in_p",
        "transfer_exponent_in_p",
        "recovery_exponent_in_p",
        "subgroup_certificate",
        "algorithm_reference",
    }
    missing = sorted(required - set(candidate))
    if missing:
        return {
            "name": candidate.get("name", "unnamed"),
            "admitted": False,
            "reason": f"missing required fields: {', '.join(missing)}",
        }
    beta = float(candidate["base_field_exponent_in_p"])
    alpha = float(candidate["destination_solver_exponent_in_q"])
    stage_exponents = {
        "construction": float(candidate["construction_exponent_in_p"]),
        "transfer": float(candidate["transfer_exponent_in_p"]),
        "destination": alpha * beta,
        "recovery": float(candidate["recovery_exponent_in_p"]),
    }
    total = max(stage_exponents.values())
    reasons = []
    if candidate["mechanism_type"] not in {"smaller_base_field", "new_genus3_relations"}:
        reasons.append("mechanism does not change the accepted field-size or relation exponent")
    if beta <= 0 or alpha <= 0:
        reasons.append("field and solver exponents must be positive")
    if any(value < 0 for value in stage_exponents.values()):
        reasons.append("stage exponents must be nonnegative")
    if candidate["mechanism_type"] == "smaller_base_field" and beta >= 1:
        reasons.append("destination base field is not asymptotically smaller than F_p")
    if not candidate["subgroup_certificate"]:
        reasons.append("missing explicit NIST-subgroup preservation and recovery certificate")
    if not candidate["algorithm_reference"]:
        reasons.append("missing executable or published destination algorithm")
    if total >= RHO_EXPONENT_IN_P:
        reasons.append(f"complete exponent {total:g} is not below rho exponent 1/2")
    admitted = not reasons
    return {
        "name": candidate["name"],
        "mechanism_type": candidate["mechanism_type"],
        "stage_exponents_in_p": stage_exponents,
        "complete_exponent_in_p": total,
        "rho_exponent_in_p": RHO_EXPONENT_IN_P,
        "admitted": admitted,
        "reason": "passes exponent gate" if admitted else "; ".join(reasons),
    }


def build_status() -> dict:
    same_field = {
        "name": "accepted same-field P-224/P-256 plane-quartic route",
        "mechanism_type": "same_field_tian_diem",
        "base_field_exponent_in_p": 1.0,
        "destination_solver_exponent_in_q": 1.0,
        "construction_exponent_in_p": 0.0,
        "transfer_exponent_in_p": 0.0,
        "recovery_exponent_in_p": 0.0,
        "subgroup_certificate": "conditional prime-to-three preservation theorem",
        "algorithm_reference": "Diem 2005 plane-quartic heuristic soft-O(q)",
    }
    assessed = assess_candidate(same_field)
    return {
        "format": "nist-transfer-complexity-mechanism-status-v1",
        "standing": "modeled; no wall-time measurement and no speedup claim",
        "baseline": {
            "algorithm": "generic Pollard rho in the prime-order NIST subgroup",
            "exponent_in_p": RHO_EXPONENT_IN_P,
        },
        "accepted_route": assessed,
        "prime_field_observation": (
            "F_p for prime p has no proper subfield; a smaller-base-field route must "
            "construct a different object over F_q and an explicit subgroup-preserving "
            "correspondence, not merely redescribe the accepted F_p quartic"
        ),
        "literature_screen": [
            {
                "reference": "https://eprint.iacr.org/2005/119",
                "result": "heuristic soft-O(q) for non-hyperelliptic genus-three plane quartics",
                "disposition": "exponent 1 in p when q=p; rejected against rho",
            },
            {
                "reference": "https://eprint.iacr.org/2014/346",
                "result": "constant-factor/time-memory variants remain approximately q time",
                "disposition": "does not change the p exponent",
            },
            {
                "reference": "https://arxiv.org/abs/cs/0703032",
                "result": "L(1/3+epsilon) applies to growing-genus low-degree families",
                "disposition": "not a fixed-genus-three, q=p exponent below 1/2",
            },
            {
                "reference": "https://arxiv.org/abs/math/0606607",
                "result": "rigorous generic fixed-genus bound soft-O(q^(2-2/g))",
                "disposition": "g=3 gives exponent 4/3 in q, worse than Diem here",
            },
        ],
        "admissible_next_mechanisms": [
            {
                "type": "smaller_base_field",
                "acceptance": "complete max-stage exponent alpha*beta and transfer/recovery exponents all below 1/2, with explicit NIST-subgroup certificate",
            },
            {
                "type": "new_genus3_relations",
                "acceptance": "same-field complete relation/linear-algebra/descent exponent below 1/2, not a constant-factor Diem variant",
            },
        ],
        "search_result": "no qualifying exponent-changing mechanism identified in the bounded primary-source screen",
        "nonclaim": "absence from this bounded screen is not a proof that no such algorithm exists",
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--candidate", type=Path)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    if args.candidate:
        result = assess_candidate(json.loads(args.candidate.read_text()))
    else:
        result = build_status()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(args.out)


if __name__ == "__main__":
    main()
