#!/usr/bin/env python3
"""Test the frozen signature-only decoder after removing stage order."""

import argparse
import copy
import hashlib
import json
import random
from pathlib import Path

from bootstrap_signature_only import (SEED_COMMITMENT, boot_row_bit, decode,
                                      holder_bytes)


ROOT = "ce963014f6b9f149a0be691ecf10a2adf8d39b7612d4cc26ee3ef5ef8b60c5bb"
BOOT = 248
PAYLOAD = 140
SHUFFLE_SEED = 20261225


def public_all_bootstrap(signatures: list[dict]) -> dict:
    basis: dict[int, tuple[int, int]] = {}
    first_contradiction = None
    for index, item in enumerate(signatures):
        row, bit = boot_row_bit(int(item["r"], 16))
        while row:
            pivot = row.bit_length() - 1
            if pivot not in basis:
                basis[pivot] = (row, bit)
                break
            old_row, old_bit = basis[pivot]
            row ^= old_row
            bit ^= old_bit
        if not row and bit and first_contradiction is None:
            first_contradiction = index
    return {"equations": len(signatures), "rank": len(basis),
            "consistent": first_contradiction is None,
            "first_contradiction_zero_based": first_contradiction}


def with_candidate(data: dict, signatures: list[dict]) -> dict:
    if len(signatures) != BOOT + PAYLOAD:
        raise ValueError("wrong signature count")
    result = copy.deepcopy(data)
    result["candidate"] = {"bootstrap": signatures[:BOOT],
                           "payload": signatures[BOOT:]}
    return result


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=Path, required=True)
    args = parser.parse_args()
    raw = args.input.read_bytes()
    if hashlib.sha256(raw).hexdigest() != ROOT:
        raise ValueError("frozen transcript root mismatch")
    data = json.loads(raw)
    reveal = json.loads(Path("research/klepto-asa-20261225/BOOTSTRAP_ECDSA_REVEAL.json").read_text())
    seed = bytes.fromhex(reveal["seed_hex"])
    if (len(seed) != 32 or hashlib.sha256(seed).hexdigest() != SEED_COMMITMENT
            or reveal["transcript_sha256"] != ROOT):
        raise ValueError("seed reveal mismatch")
    holder = holder_bytes(seed)
    ordered = decode(data, holder)
    original = data["candidate"]["bootstrap"] + data["candidate"]["payload"]
    first = list(range(BOOT))
    second = list(range(BOOT, BOOT + PAYLOAD))
    inner_rng = random.Random(SHUFFLE_SEED)
    inner_rng.shuffle(first)
    inner_rng.shuffle(second)
    within = decode(with_candidate(data, [original[i] for i in first + second]), holder)
    permutation = list(range(BOOT + PAYLOAD))
    random.Random(SHUFFLE_SEED).shuffle(permutation)
    mixed = [original[i] for i in permutation]
    if sorted(item["r"] + item["s"] for item in mixed) != sorted(
            item["r"] + item["s"] for item in original):
        raise ValueError("signature multiset changed")
    shuffled = decode(with_candidate(data, mixed), holder)
    public = {}
    for arm in ("honest", "candidate"):
        all_signatures = data[arm]["bootstrap"] + data[arm]["payload"]
        public[arm] = public_all_bootstrap([all_signatures[i] for i in permutation])
    encoded_permutation = b"".join(index.to_bytes(2, "big") for index in permutation)
    print(json.dumps({"schema": "signature-only-unordered-audit-v1",
                      "input_sha256": ROOT, "shuffle_seed": SHUFFLE_SEED,
                      "permutation_sha256": hashlib.sha256(encoded_permutation).hexdigest(),
                      "true_bootstrap_in_first_248": sum(index < BOOT for index in permutation[:BOOT]),
                      "ordered": ordered, "within_stage_shuffle": within,
                      "full_shuffle_first_248_as_bootstrap": shuffled,
                      "all_as_bootstrap_public_system": public}, sort_keys=True))


if __name__ == "__main__":
    main()
