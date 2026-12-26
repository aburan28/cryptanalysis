#!/usr/bin/env python3
"""AND--OR bootstrap density and charged-exponent ledger."""

import json
from fractions import Fraction
from pathlib import Path


ARITIES = (2, 3, 4, 8, 16)
ALPHAS = (Fraction(0), Fraction(1, 4), Fraction(1, 2), Fraction(3, 4), Fraction(1))


def fraction_row(value):
    return {"exact": str(value), "float": float(value)}


def critical_delta(arity):
    return Fraction((arity - 1) ** (arity - 1), arity ** arity)


def exponent_row(arity, alpha):
    alternatives = (arity - 1) * (1 - alpha)
    global_edges = 1 + alternatives
    linear_algebra = 2 * alpha
    return {
        "alpha": fraction_row(alpha),
        "root_alternatives_exponent": fraction_row(alternatives),
        "global_edge_table_exponent": fraction_row(global_edges),
        "seed_linear_algebra_exponent": fraction_row(linear_algebra),
        "charged_total_exponent": fraction_row(max(global_edges, linear_algebra)),
    }


def arity_row(arity):
    optimal_alpha = Fraction(arity, arity + 1)
    optimal_exponent = Fraction(2 * arity, arity + 1)
    return {
        "arity": arity,
        "critical_delta": fraction_row(critical_delta(arity)),
        "sample_alpha_rows": [exponent_row(arity, alpha) for alpha in ALPHAS],
        "global_plus_linear_algebra_optimum": {
            "alpha": fraction_row(optimal_alpha),
            "total_exponent": fraction_row(optimal_exponent),
        },
        "subex_seed_alpha_zero": {
            "root_alternatives_exponent": arity - 1,
            "global_edge_table_exponent": arity,
        },
    }


def iterate_density(seed_fraction, alternatives, arity, limit=100000, tolerance=1e-14):
    value = seed_fraction
    for step in range(1, limit + 1):
        next_value = seed_fraction + (1 - seed_fraction) * (
            1 - (1 - value ** arity) ** alternatives
        )
        if abs(next_value - value) <= tolerance:
            return next_value, step
        value = next_value
    raise RuntimeError("density iteration did not converge")


def finite_calibration():
    source_path = Path(__file__).with_name("arity_four_height_control.json")
    source = json.loads(source_path.read_text())
    rows = []
    for fixture in source["fixtures"]:
        atom_count = fixture["affine_rational_points"]
        alternatives = fixture["accepted_split_relations"] / atom_count
        panels = []
        for panel in fixture["thresholds"]:
            seed_fraction = panel["child_points"] / atom_count
            predicted, iterations = iterate_density(seed_fraction, alternatives, 4)
            actual = panel["recursive_closure_targets"] / atom_count
            panels.append({
                "threshold": panel["threshold"],
                "seed_fraction": seed_fraction,
                "average_alternatives_per_target": alternatives,
                "scaled_density_d_b_cubed": alternatives * seed_fraction ** 3,
                "critical_delta_arity_four": float(critical_delta(4)),
                "predicted_least_fixed_point": predicted,
                "predicted_iterations": iterations,
                "actual_closure_fraction": actual,
                "absolute_error": abs(predicted - actual),
            })
        rows.append({
            "field_prime": fixture["field_prime"],
            "atom_count": atom_count,
            "panels": panels,
            "maximum_absolute_error": max(panel["absolute_error"] for panel in panels),
        })
    return {
        "source": "arity_four_height_control.json",
        "model": "independent uniformly mixed children with measured mean alternatives",
        "fixtures": rows,
    }


def genus_rows():
    rows = []
    for genus in range(2, 8):
        arity = genus + 2
        rows.append({
            "genus": genus,
            "comparison_arity": arity,
            "comparison_scope": "k=g+2 extrapolates the first nondegenerate genus-two pattern; it is not an existence theorem for every curve model",
            "optimal_alpha": fraction_row(Fraction(arity, arity + 1)),
            "charged_total_exponent": fraction_row(Fraction(2 * arity, arity + 1)),
        })
    return rows


def main():
    print(json.dumps({
        "schema": "prime-field-bootstrap-percolation/v1",
        "density_recursion": "x_next=b+(1-b)*(1-(1-x^k)^d)",
        "critical_scaling": "d=delta_k*b^(-(k-1)), delta_k=(k-1)^(k-1)/k^k",
        "arity_ledgers": [arity_row(arity) for arity in ARITIES],
        "genus_2_7_comparison": genus_rows(),
        "finite_calibration": finite_calibration(),
        "scope": [
            "Exponent identities and critical constants are exact within the independent-child model.",
            "Finite calibration uses measured mean relation counts but does not assume the curve hypergraph is independent.",
            "A compressed implicit relation family can evade explicit edge enumeration and is outside this model.",
            "No wall time is measured and no performance or faster-DLP claim is made.",
        ],
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
