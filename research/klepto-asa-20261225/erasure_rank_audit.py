#!/usr/bin/env python3
"""Fixed-root, public-row GF(2) erasure audit for one synthetic transcript."""

import argparse
from decimal import Decimal, getcontext
import hashlib
import json
from pathlib import Path
import random


ROOT = "3fbe7992d9fb0060ae211dfa2463d3fd6ded800685bbd3f6e689c61a3129634a"
DOMAIN = b"erasure-rank-v1|"


def signature_rows(signature: dict) -> tuple[int, int]:
    r = bytes.fromhex(signature["r"])
    if len(r) != 32:
        raise ValueError("r must be 32 bytes")
    return tuple(
        int.from_bytes(hashlib.sha256(b"row-v1" + bytes([j]) + r).digest(), "big")
        for j in (0, 1)
    )


def rank_after_erasure(rows: list[tuple[int, int]], erased: set[int]) -> int:
    basis = [0] * 256
    rank = 0
    for index, pair in enumerate(rows):
        if index in erased:
            continue
        for vector in pair:
            while vector:
                pivot = (vector & -vector).bit_length() - 1
                if basis[pivot]:
                    vector ^= basis[pivot]
                else:
                    basis[pivot] = vector
                    rank += 1
                    break
        if rank == 256:
            return rank
    return rank


def reference_probability(erased_count: int) -> str:
    surviving_rows = 2 * (150 - erased_count)
    if surviving_rows < 256:
        return "0"
    getcontext().prec = 55
    probability = Decimal(1)
    for i in range(256):
        probability *= 1 - (Decimal(2) ** (i - surviving_rows))
    return str(probability)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=Path, required=True)
    args = parser.parse_args()
    raw = args.input.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == ROOT
    transcript = json.loads(raw)
    signatures = transcript["candidate"]["signatures"]
    assert len(signatures) == 150
    assert len({signature["r"] for signature in signatures}) == 150
    rows = [signature_rows(signature) for signature in signatures]
    assert rank_after_erasure(rows, set()) == 256

    exhaustive = []
    for erased_count in (1, 2):
        histogram: dict[int, int] = {}
        masks = ((i,) for i in range(150)) if erased_count == 1 else (
            (i, j) for i in range(150) for j in range(i + 1, 150)
        )
        for mask in masks:
            rank = rank_after_erasure(rows, set(mask))
            histogram[rank] = histogram.get(rank, 0) + 1
        exhaustive.append({"erased": erased_count, "rank_histogram": histogram})

    sampled = []
    for erased_count in (10, 20, 21, 22, 23):
        seed = hashlib.sha256(DOMAIN + bytes.fromhex(ROOT) + bytes([erased_count])).digest()
        rng = random.Random(int.from_bytes(seed, "big"))
        seen: set[tuple[int, ...]] = set()
        ranks = []
        for _ in range(2048):
            mask = tuple(sorted(rng.sample(range(150), erased_count)))
            seen.add(mask)
            ranks.append(rank_after_erasure(rows, set(mask)))
        sampled.append({
            "erased": erased_count,
            "trials": 2048,
            "distinct_masks": len(seen),
            "full_rank": sum(rank == 256 for rank in ranks),
            "min_rank": min(ranks),
            "max_rank": max(ranks),
            "iid_uniform_row_reference": reference_probability(erased_count),
        })
    print(json.dumps({"frozen_sha256": ROOT, "all_retained_rank": 256,
                      "exhaustive": exhaustive, "sampled": sampled}, sort_keys=True))


if __name__ == "__main__":
    main()
