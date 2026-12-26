#!/usr/bin/env python3
"""Run F5B on the frozen six-point signed-section panel."""

import json
import sys

from sympy import groebner
from sympy.polys import polyconfig
import sympy.polys.groebnertools as groebnertools

from polynomial_cornacchia_control import kernel_vector
from toy_jacobian import GenusTwo
import unique_thinning_elimination as control
import unique_thinning_m6 as panel


PROTOCOL = "unique_thinning_m6_f5b_protocol.md"


def marker(name):
    print(name, file=sys.stderr, flush=True)


def measured_f5b(equations, variables):
    metrics = {
        "s_polynomials": 0,
        "reductions": 0,
        "max_raw_s_degree": 0,
        "max_raw_s_terms": 0,
    }
    original_s = groebnertools.s_poly
    original_reduce = groebnertools.f5_reduce

    def tracked_s(critical_pair):
        result = original_s(critical_pair)
        terms = groebnertools.Polyn(result).terms()
        metrics["s_polynomials"] += 1
        metrics["max_raw_s_terms"] = max(metrics["max_raw_s_terms"], len(terms))
        metrics["max_raw_s_degree"] = max(
            metrics["max_raw_s_degree"],
            max((sum(monomial) for monomial, _ in terms), default=0),
        )
        return result

    def tracked_reduce(polynomial, basis):
        metrics["reductions"] += 1
        return original_reduce(polynomial, basis)

    groebnertools.s_poly = tracked_s
    groebnertools.f5_reduce = tracked_reduce
    try:
        with polyconfig.using(groebner="f5b"):
            basis = groebner(equations, *variables, modulus=panel.P, order="lex")
    finally:
        groebnertools.s_poly = original_s
        groebnertools.f5_reduce = original_reduce
    metrics.update({
        "input_equations": len(equations),
        "input_total_terms": sum(len(poly.terms()) for poly in equations),
        "input_max_total_degree": max(poly.total_degree() for poly in equations),
        "basis": [str(poly.as_expr()) for poly in basis.polys],
        "basis_total_terms": sum(len(poly.terms()) for poly in basis.polys),
    })
    return basis, metrics


def main():
    curve = GenusTwo(panel.P)
    points, planted, target, coordinates, counts = panel.select_panel(curve)
    marker("panel-selected")
    variables, coefficients, pool, signed = panel.system(curve, points, target)
    marker("equations-built")
    assignment = dict(zip(variables, coordinates, strict=True))
    if any(poly.eval(assignment) % panel.P for poly in signed):
        raise AssertionError("planted section does not satisfy signed equations")
    selector = tuple(int(poly.eval(assignment)) % panel.P for poly in coefficients) + (1,)
    expected = (1,)
    for index in planted:
        expected = curve.poly.mul(expected, (-points[index][0] % panel.P, 1))
    if selector != expected:
        raise AssertionError("planted selector does not match sampled roots")
    basis, metrics = measured_f5b(signed, variables)
    marker("f5b-basis-computed")
    if any(poly.eval(assignment) % panel.P for poly in basis.polys):
        raise AssertionError("F5B basis does not contain the planted solution")
    if counts[curve.neg(target)] != 1:
        raise AssertionError("signed target is not unique in sampled base")
    if control.point_sum(curve, planted, points) != curve.neg(target):
        raise AssertionError("Jacobian sum did not replay to the target")
    linear_basis = all(poly.total_degree() <= 1 for poly in basis.polys)
    linear_rank = None
    if linear_basis:
        rows = [
            [int(poly.coeff_monomial(variable)) % panel.P for variable in variables]
            for poly in basis.polys
        ]
        linear_rank = len(variables) - kernel_vector(rows, panel.P)[0] if rows else 0
    marker("planted-and-basis-replayed")
    print(json.dumps({
        "protocol": PROTOCOL,
        "method": "SymPy 1.14 F5B lex",
        "prime": panel.P,
        "length": panel.M,
        "pool_size": panel.K,
        "candidate_subsets": 462,
        "points": points,
        "pool_polynomial": pool,
        "planted_indices": planted,
        "planted_coordinates": coordinates,
        "negative_target": target,
        "f5b": metrics,
        "basis_linear_rank": linear_rank,
        "single_geometric_chart_point_certified": linear_rank == len(variables),
        "algorithm_claimed": False,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
