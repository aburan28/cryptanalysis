#!/usr/bin/env python3
"""Exact, collision-free saved-carrier-bit versus fresh-target game check."""

import json
from fractions import Fraction


def selected_bit(target: int, sequence: tuple[int, ...]) -> int:
    for bit in sequence:
        if bit == target:
            return bit
    return sequence[-1]


def bit_law(target: int, cap: int) -> tuple[Fraction, Fraction]:
    counts = [0, 0]
    for mask in range(1 << cap):
        sequence = tuple((mask >> i) & 1 for i in range(cap))
        counts[selected_bit(target, sequence)] += 1
    return tuple(Fraction(count, 1 << cap) for count in counts)


def agreement(left: tuple[Fraction, Fraction], right: tuple[Fraction, Fraction]) -> Fraction:
    return sum((left[bit] * right[bit] for bit in (0, 1)), Fraction())


def fraction(value: Fraction) -> str:
    return str(value.numerator) + "/" + str(value.denominator)


def main() -> None:
    # Figure 8's saved index after output 1 is restored before output 3.
    carrier = (0, 1, 0)
    saved_index = 1
    second_target = carrier[saved_index]
    third_target = carrier[saved_index]  # Reset(1) restores saved_index.
    assert second_target == third_target

    rows = []
    for cap in (1, 2, 4, 8):
        laws = [bit_law(target, cap) for target in (0, 1)]
        saved = sum((agreement(law, law) for law in laws), Fraction()) / 2
        marginal = tuple((laws[0][bit] + laws[1][bit]) / 2 for bit in (0, 1))
        fresh = agreement(marginal, marginal)
        q = Fraction((1 << cap) - 1, 1 << cap)
        assert laws[0][0] == laws[1][1] == q
        assert saved == q * q + (1 - q) * (1 - q)
        assert fresh == Fraction(1, 2)
        rows.append({
            "cap": cap,
            "target_match_probability": fraction(q),
            "saved_state_agreement": fraction(saved),
            "fresh_target_agreement": fraction(fresh),
            "event_rate_gap": fraction(saved - fresh),
            "equal_prior_guessing_advantage": fraction((saved - fresh) / 2),
        })
    print(json.dumps({"model": "collision_free_saved_bit_fork", "rows": rows}, sort_keys=True))


if __name__ == "__main__":
    main()
