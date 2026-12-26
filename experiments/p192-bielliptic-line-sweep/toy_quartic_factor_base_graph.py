"""Exact small-field control for projected quartic large-prime recombination."""
from collections import defaultdict
import json

P = 103
R = 113
A = -3
B = 15


def rhs(x):
    return (x**3 + A * x + B) % P


def ec_add(left, right):
    if left is None:
        return right
    if right is None:
        return left
    x1, y1 = left
    x2, y2 = right
    if x1 == x2 and (y1 + y2) % P == 0:
        return None
    if left == right:
        slope = ((3 * x1 * x1 + A) * pow(2 * y1, -1, P)) % P
    else:
        slope = ((y2 - y1) * pow(x2 - x1, -1, P)) % P
    x3 = (slope * slope - x1 - x2) % P
    return x3, (slope * (x1 - x3) - y1) % P


def ec_mul(point, scalar):
    out = None
    while scalar:
        if scalar & 1:
            out = ec_add(out, point)
        point = ec_add(point, point)
        scalar >>= 1
    return out


def rank(rows):
    basis = {}
    for row in rows:
        current = {col: value % R for col, value in row.items() if value % R}
        while current:
            pivot = min(current)
            if pivot not in basis:
                inv = pow(current[pivot], -1, R)
                basis[pivot] = {col: value * inv % R for col, value in current.items()}
                break
            scale = current[pivot]
            for col, value in basis[pivot].items():
                next_value = (current.get(col, 0) - scale * value) % R
                if next_value:
                    current[col] = next_value
                else:
                    current.pop(col, None)
    return len(basis)


def recombine(rows, base):
    basis = {}
    closed = []
    for index, row in enumerate(rows):
        residual = {col: value for col, value in row.items() if col not in base}
        witness = {index: 1}
        while residual:
            pivot = min(residual)
            if pivot not in basis:
                inv = pow(residual[pivot], -1, R)
                basis[pivot] = (
                    {col: value * inv % R for col, value in residual.items()},
                    {col: value * inv % R for col, value in witness.items()},
                )
                break
            other, other_witness = basis[pivot]
            scale = residual[pivot]
            for col, value in other.items():
                v = (residual.get(col, 0) - scale * value) % R
                if v:
                    residual[col] = v
                else:
                    residual.pop(col, None)
            for col, value in other_witness.items():
                v = (witness.get(col, 0) - scale * value) % R
                if v:
                    witness[col] = v
                else:
                    witness.pop(col, None)
        else:
            full = defaultdict(int)
            for row_index, multiplier in witness.items():
                for col, value in rows[row_index].items():
                    full[col] = (full[col] + multiplier * value) % R
            full = {col: value for col, value in full.items() if value}
            assert set(full) <= base
            if full:
                closed.append(full)
    return len(basis), closed


def graph_residual_rank(rows, base):
    """Independent rank count for the unsigned two-residual incidence graph."""
    adjacency = defaultdict(list)
    direct = 0
    one_residual = 0
    two_residual = 0
    for row in rows:
        residual = [point for point in row if point not in base]
        assert len(residual) <= 2
        if not residual:
            direct += 1
            continue
        one_residual += int(len(residual) == 1)
        two_residual += int(len(residual) == 2)
        left = residual[0]
        right = residual[1] if len(residual) == 2 else None
        adjacency[left].append(right)
        adjacency[right].append(left)
    colored = {}
    predicted_rank = 0
    even_components = 0
    odd_components = 0
    grounded_components = 0
    for seed in adjacency:
        if seed in colored:
            continue
        colored[seed] = 0
        stack = [seed]
        vertices = []
        bipartite = True
        while stack:
            vertex = stack.pop()
            vertices.append(vertex)
            for neighbor in adjacency[vertex]:
                if neighbor not in colored:
                    colored[neighbor] = 1 - colored[vertex]
                    stack.append(neighbor)
                elif colored[neighbor] == colored[vertex]:
                    bipartite = False
        grounded = None in vertices
        residual_vertices = len(vertices) - int(grounded)
        predicted_rank += residual_vertices - int(bipartite and not grounded)
        grounded_components += int(grounded)
        even_components += int(bipartite and not grounded)
        odd_components += int(not bipartite and not grounded)
    return {
        "graph_residual_rank": predicted_rank,
        "graph_kernel": len(rows) - predicted_rank,
        "graph_direct_rows": direct,
        "graph_one_residual_rows": one_residual,
        "graph_two_residual_rows": two_residual,
        "graph_grounded_components": grounded_components,
        "graph_even_components": even_components,
        "graph_odd_components": odd_components,
    }


def solve_logs(rows, points, anchor):
    ordered = sorted(points)
    columns = {point: i for i, point in enumerate(ordered)}
    n = len(ordered)
    matrix = []
    for row in rows:
        equation = [0] * (n + 1)
        for point, coefficient in row.items():
            equation[columns[point]] = coefficient % R
        matrix.append(equation)
    anchor_equation = [0] * (n + 1)
    anchor_equation[columns[anchor]] = 1
    anchor_equation[-1] = 1
    matrix.append(anchor_equation)
    pivots = []
    for col in range(n):
        selected = next((i for i in range(len(pivots), len(matrix))
                         if matrix[i][col] % R), None)
        if selected is None:
            continue
        matrix[len(pivots)], matrix[selected] = matrix[selected], matrix[len(pivots)]
        pivot = matrix[len(pivots)]
        scale = pow(pivot[col], -1, R)
        pivot[:] = [value * scale % R for value in pivot]
        for i, other in enumerate(matrix):
            if i == len(pivots) or not other[col]:
                continue
            factor = other[col]
            other[:] = [(a - factor * b) % R for a, b in zip(other, pivot)]
        pivots.append(col)
    assert all(any(row[:n]) or row[-1] == 0 for row in matrix)
    if len(pivots) != n:
        return None
    answer = {ordered[col]: matrix[i][-1] for i, col in enumerate(pivots)}
    assert all(ec_mul(anchor, value) == point for point, value in answer.items())
    return answer


def main():
    ec_points = [(x, y) for x in range(P) for y in range(P) if y * y % P == rhs(x)]
    assert len(ec_points) + 1 == R
    quartic = [(x, v) for x in range(P) for v in range(P) if pow(v, 4, P) == rhs(x)]
    x_values = sorted({x for x, _ in quartic})
    image = {(x, v * v % P) for x, v in quartic}
    assert len(quartic) + 1 == R and len(image) == (R - 1) // 2
    for base_size in (8, 12, 16, 20, 24, 28, 36, 44):
        base_x = set(x_values[:base_size])
        base = {(x, v * v % P) for x, v in quartic if x in base_x}
        seeds = [(x, v) for x, v in quartic if x in base_x]
        lines = set()
        rows = []
        seen_rows = set()
        split = 0
        for i, (x1, v1) in enumerate(seeds):
            for x2, v2 in seeds[i + 1:]:
                if x1 == x2:
                    continue
                m = (v2 - v1) * pow(x2 - x1, -1, P) % P
                t = (v1 - m * x1) % P
                if (m, t) in lines:
                    continue
                lines.add((m, t))
                points = [(x, (m * x + t) ** 2 % P)
                          for x in range(P) if pow(m * x + t, 4, P) == rhs(x)]
                if len(points) != 4 or len(set(points)) != 4:
                    continue
                total = None
                for point in points:
                    total = ec_add(total, point)
                assert total is None
                split += 1
                signature = tuple(sorted(points))
                if signature not in seen_rows:
                    seen_rows.add(signature)
                    rows.append({point: 1 for point in points})
        residual_rank, closed = recombine(rows, base)
        graph = graph_residual_rank(rows, base)
        assert graph["graph_residual_rank"] == residual_rank
        direct_closed = sum(all(point in base for point in row) for row in rows)
        assert graph["graph_direct_rows"] == direct_closed
        closed_rank = rank(closed)
        full_rank = rank(rows)
        assert full_rank == residual_rank + closed_rank
        anchor = min(base)
        solved = solve_logs(rows, image, anchor)
        target = max(image - base)
        record = {
            "base": base_size, "base_points": len(base),
            "image_points": len(image), "anchor": anchor,
            "line_trials": len(lines), "split": split,
            "unique_rows": len(rows), "direct_closed": direct_closed,
            "residual_kernel": len(rows) - residual_rank,
            "recombined_closed": len(closed), "closed_rank": closed_rank,
            "full_rank": full_rank,
            "rank_gate": closed_rank + 1 >= len(base),
            "full_solve": solved is not None,
            "target": target,
            "target_log": None if solved is None else solved[target],
        }
        record.update(graph)
        if base_size == 12:
            assert record["direct_closed"] == 1
            assert record["recombined_closed"] == 14
            assert record["closed_rank"] == 11
            assert record["rank_gate"] and not record["full_solve"]
        if base_size == 20:
            assert record["closed_rank"] == 19
            assert record["full_solve"] and record["target_log"] == 20
        print(json.dumps(record, sort_keys=True))


if __name__ == "__main__":
    main()
