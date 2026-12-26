#!/usr/bin/env python3
"""Frozen degree-two/three gate-circuit row-space control over F_31."""

from itertools import combinations_with_replacement
import hashlib
import json
from pathlib import Path
import sys

from toy_jacobian import GenusTwo


P = 31
M = 4
SUPPORT_CAP = 2_000_000
ROOT = Path(__file__).parent
PANEL = ROOT / "unique_thinning_elimination.json"
POSITIVE = ROOT / "unique_thinning_directional_single.json"
EMPTY = ROOT / "unique_thinning_directional_empty_single.json"
SHA = {
    PANEL: "6698551be8101f2546665d7b99d4ceaf4b0c5194a0554f4bc5ef0a64e13ab78f",
    POSITIVE: "229ecdce39994dae9b4bd4d85a3510441ccaa8c29893dd4865cd0a79463277eb",
    EMPTY: "f64f36b65a8aab23e1a5dc59da5eaee0e52458ba76de16646eed305940ee994a",
}


def marker(stage):
    print(stage, file=sys.stderr, flush=True)


def add_term(poly, monomial, value):
    new_value = (poly.get(monomial, 0) + value) % P
    if new_value:
        poly[monomial] = new_value
    else:
        poly.pop(monomial, None)


def add_scaled(left, right, scale):
    result = left.copy()
    for monomial, value in right.items():
        add_term(result, monomial, scale * value)
    return result


def multiply(left, right):
    result = {}
    for a, av in left.items():
        for b, bv in right.items():
            add_term(result, tuple(sorted(a + b)), av * bv)
    return result


def monomial_variable(index):
    return {(index,): 1}


def build_system(curve, points, target):
    u, v = target
    names = ["b", "c"]
    equations = []
    leaves = []
    forms = []
    for x, y in points:
        u_x = curve.poly.evaluate(u, x) % P
        v_x = curve.poly.evaluate(v, x) % P
        a = (y - v_x) % P
        d = (-u_x) % P
        e = (-u_x * x) % P
        slope = (a + d) % P
        assert slope != 0
        form = {}
        add_term(form, (), e)
        add_term(form, (0,), a)
        add_term(form, (1,), d)
        forms.append((e, a, d, slope))
        leaves.append(([form, {(): slope}], 1))

    nodes = leaves
    depth = 0
    while len(nodes) > 1:
        next_nodes = []
        for position in range(0, len(nodes), 2):
            if position + 1 == len(nodes):
                next_nodes.append(nodes[position])
                continue
            (left, left_size), (right, right_size) = nodes[position:position + 2]
            size = left_size + right_size
            coefficients = []
            for degree in range(min(size, M - 1) + 1):
                convolution = {}
                for j in range(len(left)):
                    k = degree - j
                    if 0 <= k < len(right):
                        convolution = add_scaled(
                            convolution, multiply(left[j], right[k]), 1
                        )
                gate_index = len(names)
                names.append(f"v_{depth}_{position // 2}_{degree}")
                gate = monomial_variable(gate_index)
                equations.append(add_scaled(gate, convolution, -1))
                coefficients.append(gate)
            next_nodes.append((coefficients, size))
        nodes = next_nodes
        depth += 1
    root_coefficients, root_size = nodes[0]
    assert root_size == len(points) and len(root_coefficients) == M
    equations.extend(root_coefficients)
    return names, equations, forms


def direct_coefficients(forms, b, c):
    coefficients = [1, 0, 0, 0]
    for e, a, d, slope in forms:
        ell = (e + a * b + d * c) % P
        coefficients = [
            (ell * coefficients[j] + (slope * coefficients[j - 1] if j else 0)) % P
            for j in range(M)
        ]
    return coefficients


def gate_values(names, equations, b, c):
    values = [b, c] + [0] * (len(names) - 2)
    for equation in equations[:-M]:
        gate_index = max(monomial[0] for monomial in equation if len(monomial) == 1
                         and monomial[0] >= 2 and equation[monomial] == 1)
        other = 0
        for monomial, coefficient in equation.items():
            if monomial == (gate_index,):
                continue
            term = coefficient
            for index in monomial:
                term = term * values[index] % P
            other = (other + term) % P
        values[gate_index] = (-other) % P
    return values


def evaluate(poly, values):
    total = 0
    for monomial, coefficient in poly.items():
        term = coefficient
        for index in monomial:
            term = term * values[index] % P
        total = (total + term) % P
    return total


def verify_grid(names, equations, forms, expected):
    zeros = []
    for b in range(1, P):
        for c in range(P):
            values = gate_values(names, equations, b, c)
            assert all(evaluate(poly, values) == 0 for poly in equations[:-M])
            root = [evaluate(poly, values) for poly in equations[-M:]]
            assert root == direct_coefficients(forms, b, c)
            if root == [0] * M:
                zeros.append((b, c))
    assert zeros == expected
    return zeros


def degree(poly):
    return max(map(len, poly))


def multiplied_row(poly, multiplier):
    return {tuple(sorted(monomial + multiplier)): value
            for monomial, value in poly.items()}


def leading(poly):
    return max(poly, key=lambda monomial: (len(monomial), monomial))


def macaulay(equations, variable_count, limit):
    basis = {}
    basis_total_nnz = 0
    max_input_nnz = 0
    max_basis_row_nnz = 0
    rows = 0
    unit = False
    censored = False
    for equation in equations:
        multiplier_limit = limit - degree(equation)
        if multiplier_limit < 0:
            continue
        for multiplier_degree in range(multiplier_limit + 1):
            for multiplier in combinations_with_replacement(
                range(variable_count), multiplier_degree
            ):
                row = multiplied_row(equation, multiplier)
                rows += 1
                max_input_nnz = max(max_input_nnz, len(row))
                while row:
                    pivot = leading(row)
                    if pivot not in basis:
                        inverse = pow(row[pivot], -1, P)
                        row = {monomial: value * inverse % P
                               for monomial, value in row.items()}
                        basis[pivot] = row
                        basis_total_nnz += len(row)
                        max_basis_row_nnz = max(max_basis_row_nnz, len(row))
                        if pivot == ():
                            unit = True
                        if basis_total_nnz > SUPPORT_CAP:
                            censored = True
                        break
                    factor = row[pivot]
                    row = add_scaled(row, basis[pivot], -factor)
                if censored:
                    break
            if censored:
                break
        if censored:
            break
    return {
        "degree": limit,
        "rows_processed": rows,
        "rank": len(basis),
        "max_input_row_nnz": max_input_nnz,
        "max_basis_row_nnz": max_basis_row_nnz,
        "basis_total_nnz": basis_total_nnz,
        "unit_in_span": unit,
        "censored": censored,
    }


def main():
    assert len(sys.argv) == 2 and sys.argv[1] in ("positive", "empty")
    arm = sys.argv[1]
    for path, digest in SHA.items():
        assert hashlib.sha256(path.read_bytes()).hexdigest() == digest
    panel = json.loads(PANEL.read_bytes())
    prior = json.loads((POSITIVE if arm == "positive" else EMPTY).read_bytes())
    assert prior["directions"] == [[1, 1]]
    assert (panel["prime"], panel["length"], len(panel["points"])) == (P, M, 9)
    points = [tuple(point) for point in panel["points"]]
    target = panel["negative_target"] if arm == "positive" else prior["target"]
    expected = [tuple(point) for point in prior["field_zeros"]]
    marker("frozen-inputs-loaded")

    names, equations, forms = build_system(GenusTwo(P), points, target)
    zeros = verify_grid(names, equations, forms, expected)
    marker("gate-system-and-grid-verified")
    results = []
    for limit in (2, 3):
        result = macaulay(equations, len(names), limit)
        results.append(result)
        marker(f"degree-{limit}-processed")
        if arm == "positive":
            assert not result["unit_in_span"]
        if result["censored"]:
            break

    print(json.dumps({
        "protocol": "unique_thinning_gate_degree_protocol.md",
        "arm": arm,
        "prime": P,
        "pool_size": len(points),
        "length": M,
        "direction": [1, 1],
        "input_sha256": {path.name: digest for path, digest in SHA.items()},
        "gate_variables": len(names) - 2,
        "variables": len(names),
        "equations": len(equations),
        "equation_max_degree": max(map(degree, equations)),
        "regular_grid_zeros": zeros,
        "support_cap": SUPPORT_CAP,
        "macaulay": results,
        "algorithm_claimed": False,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
