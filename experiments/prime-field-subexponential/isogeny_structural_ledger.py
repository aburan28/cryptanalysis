#!/usr/bin/env python3
"""Decision ledger for structural mechanisms inside an isogeny class."""

import json


CASES = (
    {
        "name": "absolutely_simple_minimal_torsion_units",
        "absolutely_simple": True,
        "endomorphism_algebra_has_extra_roots_of_unity": False,
    },
    {
        "name": "absolutely_simple_extra_torsion_units",
        "absolutely_simple": True,
        "endomorphism_algebra_has_extra_roots_of_unity": True,
    },
    {
        "name": "geometrically_split_jacobian",
        "absolutely_simple": False,
        "endomorphism_algebra_has_extra_roots_of_unity": True,
    },
)


def classify(case):
    simple = case["absolutely_simple"]
    extra_units = case["endomorphism_algebra_has_extra_roots_of_unity"]
    return {
        **case,
        "lower_genus_abelian_quotient_possible": not simple,
        "lower_genus_curve_cover_possible": not simple,
        "extra_curve_symmetry_possible": extra_units,
        "embedding_degree_can_change_within_isogeny_class": False,
        "frobenius_polynomial_can_change_within_isogeny_class": False,
        "coordinate_dependent_smoothing_decided": False,
    }


def main():
    print(json.dumps({
        "schema": "prime-field-isogeny-structural-ledger/v1",
        "cases": [classify(case) for case in CASES],
        "implications": [
            "Absolute simplicity is invariant under isogeny over the algebraic closure.",
            "A nonconstant map to a positive lower-genus curve induces a forbidden lower-dimensional Jacobian factor when the source Jacobian is absolutely simple.",
            "The rational endomorphism algebra is invariant under isogeny, so isogeny navigation cannot create new roots of unity in it.",
            "The Frobenius polynomial, group order, and prime-subgroup embedding degree are isogeny invariants over the base field.",
        ],
        "scope": [
            "Extra roots of unity are necessary, not sufficient, for extra curve automorphisms.",
            "The ledger does not decide whether coordinate models in one simple isogeny class can have different relation-smoothness constants or exponents.",
            "No wall time is measured and no performance claim is made.",
        ],
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
