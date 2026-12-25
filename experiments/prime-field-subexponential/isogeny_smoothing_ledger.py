#!/usr/bin/env python3
"""Exponent ledger for searching isogenous models for smoother relations."""

import json
from math import ceil, log2, sqrt


BIT_SIZES = (128, 256, 512, 1024, 2048, 4096)
RELATION_EXPONENTS = (0.25, 0.5, 1.0)
BRANCHING = 15
EDGE_DEGREE = 4


def depth_row(bits, depth, beta):
    model_exponent = depth * log2(BRANCHING) / bits
    degree_exponent = depth * log2(EDGE_DEGREE) / bits
    return {
        "depth": depth,
        "model_count_log_p": model_exponent,
        "composite_isogeny_degree_log_p": degree_exponent,
        "relation_exponent_before": beta,
        "union_bound_relation_exponent_after": max(0.0, beta - model_exponent),
    }


def main():
    ledger = {}
    for bits in BIT_SIZES:
        subex_depth = ceil(sqrt(bits))
        ledger[str(bits)] = {
            str(beta): {
                "sqrt_log_p_depth": depth_row(bits, subex_depth, beta),
                "minimum_depth_to_cancel_beta": depth_row(
                    bits, ceil(beta * bits / log2(BRANCHING)), beta
                ),
            }
            for beta in RELATION_EXPONENTS
        }
    print(json.dumps({
        "schema": "prime-field-isogeny-smoothing-ledger/v1",
        "graph_model": {
            "description": "genus-two (2,2)-isogeny upper envelope",
            "branching": BRANCHING,
            "edge_degree": EDGE_DEGREE,
        },
        "formula": "Pr[success on one of M models] <= M*p^(-beta); M<=branching^depth",
        "ledger": ledger,
        "scope": [
            "The union bound requires no independence but assumes the per-model event is at most p^(-beta).",
            "A structurally exceptional model with a larger success rate must be proved separately and is not ruled out.",
            "Isogenous varieties retain their Frobenius polynomial, group order, and embedding-degree data.",
            "No wall time is measured and no performance claim is made.",
        ],
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
