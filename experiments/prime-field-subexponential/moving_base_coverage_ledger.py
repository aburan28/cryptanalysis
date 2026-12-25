#!/usr/bin/env python3
"""Covering-exponent ledger for families of adaptive factor bases."""

import json


GENERA = range(2, 8)


def genus_row(genus):
    balanced = genus / (genus + 1)
    probes = (0.0, 1 / (genus + 1), 0.5, balanced, 1.0)
    tradeoff = []
    for base_exponent in probes:
        family_exponent = max(0.0, genus * (1 - base_exponent))
        tradeoff.append({
            "base_size_log_p": base_exponent,
            "minimum_base_family_log_p": family_exponent,
            "maximum_resource_log_p": max(base_exponent, family_exponent),
            "naive_total_entries_log_p": base_exponent + family_exponent,
        })
    return {
        "genus": genus,
        "full_coverage_constraint": f"mu+{genus}*alpha>={genus}",
        "balanced_minimax_exponent": balanced,
        "universal_atom_log_table_exponent": 1.0,
        "target_specific_constant_base_family_exponent": float(genus),
        "subex_base_and_family_residual_failure_exponent": float(genus),
        "tradeoff": tradeoff,
    }


def main():
    print(json.dumps({
        "schema": "prime-field-moving-base-coverage-ledger/v1",
        "notation": {
            "alpha": "log_p of the number of atoms in one factor base",
            "mu": "log_p of the number of prelogged factor bases",
        },
        "formula": "M*binom(B,g) >= binom(p,g), hence mu+g*alpha>=g at exponent scale",
        "rows": [genus_row(genus) for genus in GENERA],
        "scope": [
            "The count covers split degree-g abscissa sets and suppresses fixed-genus constants and signs.",
            "It is a factor-base coverage bound, not a lower bound for every possible DLP algorithm.",
            "Sharing atoms among bases can reduce duplicate storage, but full target coverage still forces a union of Omega(p) abscissae.",
            "No wall time is measured and no performance claim is made.",
        ],
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
