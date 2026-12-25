#!/usr/bin/env python3
"""Exact ideal rank-game TV, with a deterministic Monte Carlo cross-check."""

import json
import math
import random


BITS = 256
SAMPLES = 4096
Q_VALUES = (240, 248, 250, 256, 260, 280)
SEED = 20261225


def rank_law(q: int) -> dict[int, float]:
    law = {0: 1.0}
    for _ in range(q):
        next_law: dict[int, float] = {}
        for rank, probability in law.items():
            dependent = math.ldexp(1.0, rank - BITS)
            next_law[rank] = next_law.get(rank, 0.0) + probability * dependent
            if rank < BITS:
                next_law[rank + 1] = next_law.get(rank + 1, 0.0) + probability * (1.0 - dependent)
        law = next_law
    if abs(sum(law.values()) - 1.0) > 1e-12:
        raise AssertionError("rank law failed normalization")
    return law


def matrix_rank(q: int, rng: random.Random) -> int:
    basis: dict[int, int] = {}
    for _ in range(q):
        row = rng.getrandbits(BITS)
        while row:
            pivot = row.bit_length() - 1
            if pivot not in basis:
                basis[pivot] = row
                break
            row ^= basis[pivot]
    return len(basis)


def tv_at_rank(q: int, rank: int) -> float:
    return 1.0 - math.ldexp(1.0, rank - q)


def main() -> None:
    rng = random.Random(SEED)
    results = []
    for q in Q_VALUES:
        law = rank_law(q)
        exact_tv = sum(probability * tv_at_rank(q, rank)
                       for rank, probability in law.items())
        expected_candidates = sum(probability * math.ldexp(1.0, BITS - rank)
                                  for rank, probability in law.items())
        observed = [tv_at_rank(q, matrix_rank(q, rng)) for _ in range(SAMPLES)]
        mean = sum(observed) / SAMPLES
        variance = sum((value - mean) ** 2 for value in observed) / (SAMPLES - 1)
        stderr = math.sqrt(variance / SAMPLES)
        results.append({"q": q, "exact_tv": exact_tv,
                        "expected_candidates": expected_candidates,
                        "rank_deficiency_probability": sum(probability for rank, probability
                                                           in law.items() if rank < min(q, BITS)),
                        "simulated_tv": mean, "simulated_stderr": stderr})
    print(json.dumps({"schema": "bootstrap-ideal-rank-v1", "bits": BITS,
                      "samples_per_q": SAMPLES, "seed": SEED,
                      "results": results}, sort_keys=True))


if __name__ == "__main__":
    main()
