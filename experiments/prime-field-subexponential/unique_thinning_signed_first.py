#!/usr/bin/env python3
"""Run only the signed equations on the frozen denser toy panel."""

import json
import sys

import unique_thinning_elimination as control
from toy_jacobian import GenusTwo


PROTOCOL = "unique_thinning_signed_first_protocol.md"


def marker(name):
    print(name, file=sys.stderr, flush=True)


def main():
    control.K = 12
    curve = GenusTwo(control.P)
    points, planted, target, planted_coordinates, counts = control.select_panel(curve)
    marker("panel-selected")
    variables, coefficients, pool, unsigned, signed = control.system(curve, points, target)
    marker("equations-built")
    signed_basis, signed_metrics = control.measured_basis(signed, variables)
    marker("signed-basis-computed")
    signed_zeros = control.grid_zero_set(signed, variables)
    if signed_zeros != control.grid_zero_set(signed_basis.polys, variables):
        raise AssertionError("signed equations and basis differ on the field grid")
    if signed_zeros != [planted_coordinates]:
        raise AssertionError("signed zero set differs from the planted chart point")
    if counts[curve.neg(target)] != 1:
        raise AssertionError("target is not unique in the signed base")
    b, c = variables
    factor = tuple(int(poly.eval({b: planted_coordinates[0], c: planted_coordinates[1]})) % control.P
                   for poly in coefficients) + (1,)
    indices = tuple(i for i, (x, _) in enumerate(points)
                    if curve.poly.evaluate(factor, x) == 0)
    if indices != planted or control.point_sum(curve, indices, points) != curve.neg(target):
        raise AssertionError("signed algebra failed the Jacobian replay")
    marker("grid-and-jacobian-replayed")
    print(json.dumps({
        "protocol": PROTOCOL,
        "prime": control.P,
        "length": control.M,
        "pool_size": control.K,
        "points": points,
        "pool_polynomial": pool,
        "planted_indices": planted,
        "planted_coordinates": planted_coordinates,
        "negative_target": target,
        "unsigned_input_equations": len(unsigned),
        "signed": signed_metrics,
        "signed_field_zeros": signed_zeros,
        "algorithm_claimed": False,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
