"""Independent integer replay of the positive genus branch budget.

Enumerates orbit lengths first, then solves for the tame inertia order.
This does not certify the geometric reductions that supply CASES.
"""

from fractions import Fraction

CASES = (
    (4, 3, 3, (1, 2, 4)),
    (5, 3, 1, (1, 2)),
    (6, 3, 1, (1, 2)),
    (6, 3, 7, (1, 2, 4, 8)),
    (7, 3, 1, (1, 2)),
    (7, 3, 3, (1, 2, 4)),
    (7, 3, 9, (1, 2)),
    (4, 9, 15, (1, 2, 4, 8, 16)),
)


def enumerate_rows():
    rows = set()
    for genus, wild_order, excess, multipliers in CASES:
        for multiplier in multipliers:
            # From e <= qm(2g-1) and (de-qm)L=e(2g-2),
            # L <= qm(2g-1)(2g-2).
            limit = wild_order * multiplier * (2 * genus - 1) * (2 * genus - 2)
            for orbit_length in range(5, limit + 1, 5):
                denominator = excess * orbit_length - (2 * genus - 2)
                if denominator <= 0:
                    continue
                inertia = Fraction(wild_order * multiplier * orbit_length, denominator)
                if inertia.denominator != 1 or inertia.numerator % 3 == 0:
                    continue
                group_order = wild_order * multiplier * orbit_length
                if group_order < 45 or group_order % 15 or group_order % inertia.numerator:
                    continue
                rows.add((genus, wild_order, excess, multiplier,
                          inertia.numerator, orbit_length, group_order))
    return rows


EXPECTED = {
    (4, 3, 3, 4, 5, 10, 120),
    (5, 3, 1, 1, 5, 20, 60),
    (5, 3, 1, 2, 10, 20, 120),
    (6, 3, 1, 1, 4, 40, 120),
    (6, 3, 1, 1, 5, 25, 75),
    (6, 3, 1, 2, 7, 70, 420),
    (6, 3, 1, 2, 8, 40, 240),
    (6, 3, 1, 2, 10, 25, 150),
    (6, 3, 7, 2, 1, 10, 60),
    (6, 3, 7, 4, 2, 10, 120),
    (6, 3, 7, 8, 4, 10, 240),
    (7, 3, 1, 1, 5, 30, 90),
    (7, 3, 1, 2, 10, 30, 180),
    (7, 3, 3, 4, 5, 20, 240),
    (7, 3, 3, 4, 20, 5, 60),
    (4, 9, 15, 8, 5, 10, 720),
    (4, 9, 15, 16, 10, 10, 1440),
}


if __name__ == "__main__":
    actual = enumerate_rows()
    assert actual == EXPECTED, (sorted(actual - EXPECTED), sorted(EXPECTED - actual))
    print(f"{len(actual)} single-tame-orbit rows match GAP input")
    print("One separate two-tame-orbit boundary row has order 60")
