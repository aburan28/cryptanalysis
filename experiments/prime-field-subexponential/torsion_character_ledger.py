#!/usr/bin/env python3
"""Embedding-degree and target-field asymptotic ledger for pairing routes."""

import json
from math import log, log2


FIXTURES = (
    {"field_prime": 29, "subgroup_order": 7, "role": "pairing-friendly witness"},
    {"field_prime": 11, "subgroup_order": 233, "role": "prime Jacobian"},
    {"field_prime": 31, "subgroup_order": 179, "role": "prime component"},
    {"field_prime": 53, "subgroup_order": 2719, "role": "prime Jacobian"},
    {"field_prime": 61, "subgroup_order": 2083, "role": "prime component"},
)
BIT_SIZES = (128, 256, 512, 1024, 2048, 4096)


def multiplicative_order(base, prime):
    if base % prime == 0:
        raise ValueError("base must be invertible modulo the subgroup prime")
    order = prime - 1
    candidate = 2
    factors = []
    remaining = order
    while candidate * candidate <= remaining:
        if remaining % candidate == 0:
            factors.append(candidate)
            while remaining % candidate == 0:
                remaining //= candidate
        candidate += 1
    if remaining > 1:
        factors.append(remaining)
    for factor in factors:
        while order % factor == 0 and pow(base, order // factor, prime) == 1:
            order //= factor
    return order


def nfs_proxy(bits, embedding_degree):
    log_p = bits * log(2)
    log_q = embedding_degree * log_p
    log_work = log_q ** (1 / 3) * log(log_q) ** (2 / 3)
    return {
        "embedding_degree": embedding_degree,
        "log_work_over_log_p": log_work / log_p,
        "log2_work_without_constant": log_work / log(2),
    }


def regimes(bits):
    log_bits = log(bits)
    return {
        "constant_1": 1,
        "log_p": bits,
        "boundary_log_p_squared_over_loglog_squared": max(1, round(bits * bits / (log_bits * log_bits))),
        "log_p_squared": bits * bits,
        "p_to_0.1": round(2 ** (bits / 10)),
    }


def main():
    fixtures = []
    for fixture in FIXTURES:
        degree = multiplicative_order(
            fixture["field_prime"], fixture["subgroup_order"]
        )
        fixtures.append({
            **fixture,
            "embedding_degree": degree,
            "degree_over_r_minus_1": degree / (fixture["subgroup_order"] - 1),
            "target_field_log2_size": degree * log2(fixture["field_prime"]),
        })
    ledger = {
        str(bits): {
            name: nfs_proxy(bits, degree)
            for name, degree in regimes(bits).items()
        }
        for bits in BIT_SIZES
    }
    print(json.dumps({
        "schema": "prime-field-torsion-character-ledger/v1",
        "fixtures": fixtures,
        "target_field_proxy": ledger,
        "proxy_formula": "log(work)=(log Q)^(1/3)*(log log Q)^(2/3), Q=p^k, constant omitted",
        "scope": [
            "The proxy records asymptotic scale only; it is not a finite-field DLP cost estimate.",
            "A nontrivial homomorphism from a prime-order r group to an auxiliary group requires r to divide the target order.",
            "A nontrivial pairing character therefore lands in mu_r and transfers, rather than coarsens, the DLP.",
            "No wall time is measured and no performance claim is made.",
        ],
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
