#!/usr/bin/env python3
"""Prepare/verify parity-check syndromes for the fixed augmented transcript."""

import argparse
import hashlib
import json
from pathlib import Path

from erasure_rank_audit import rank_after_erasure


ROOT = "3fbe7992d9fb0060ae211dfa2463d3fd6ded800685bbd3f6e689c61a3129634a"


def public_rows(path):
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != ROOT:
        raise ValueError("frozen transcript root mismatch")
    data = json.loads(raw)
    signatures = data["candidate"]["signatures"]
    if len(signatures) != 150 or len({s["r"] for s in signatures}) != 150:
        raise ValueError("candidate signature count or r uniqueness mismatch")
    pairs = []
    for signature in signatures:
        r = bytes.fromhex(signature["r"])
        if len(r) != 32:
            raise ValueError("invalid r length")
        pairs.append(tuple(int.from_bytes(hashlib.sha256(b"row-v1" + bytes([j]) + r).digest(), "big")
                           for j in (0, 1)))
    return pairs


def syndromes(pairs):
    rows = [r for pair in pairs for r in pair]
    basis = {}
    dependencies = []
    for index, original in enumerate(rows):
        vector = original
        combination = 1 << index
        while vector:
            pivot = vector.bit_length() - 1
            if pivot not in basis:
                basis[pivot] = (vector, combination)
                break
            old_vector, old_combination = basis[pivot]
            vector ^= old_vector
            combination ^= old_combination
        if not vector:
            dependencies.append(combination)
    if len(basis) != 256 or len(dependencies) != 44:
        raise ValueError("unexpected public-row rank")
    for combination in dependencies:
        check = 0
        for index, row in enumerate(rows):
            if (combination >> index) & 1:
                check ^= row
        if check:
            raise ValueError("invalid left-nullspace dependency")
    columns = [sum(((dep >> index) & 1) << j for j, dep in enumerate(dependencies))
               for index in range(300)]
    return [(columns[2 * i], columns[2 * i + 1]) for i in range(150)]


def serialized(values):
    return (ROOT + "\n" + "".join("{} {}\n".format(a, b) for a, b in values)).encode()


def main():
    parser = argparse.ArgumentParser()
    commands = parser.add_subparsers(dest="command", required=True)
    prepare = commands.add_parser("prepare")
    prepare.add_argument("--input", type=Path, required=True)
    prepare.add_argument("--out", type=Path, required=True)
    verify = commands.add_parser("verify")
    verify.add_argument("--input", type=Path, required=True)
    verify.add_argument("--syndromes", type=Path, required=True)
    verify.add_argument("--search-output", type=Path, required=True)
    args = parser.parse_args()
    pairs = public_rows(args.input)
    values = syndromes(pairs)
    output = serialized(values)
    digest = hashlib.sha256(output).hexdigest()
    if args.command == "prepare":
        args.out.write_bytes(output)
        print(json.dumps({"transcript_sha256": ROOT, "rank": 256,
                          "nullity": 44, "syndromes_sha256": digest}, sort_keys=True))
        return
    if args.syndromes.read_bytes() != output:
        raise ValueError("syndrome file does not replay")
    result = json.loads(args.search_output.read_bytes())
    if result["transcript_sha256"] != ROOT or result["syndrome_sha256"] != digest:
        raise ValueError("search output input identity mismatch")
    witness = result.get("witness")
    if witness is None:
        if result["lower_bound"] < 7:
            raise ValueError("unexpected no-witness lower bound")
        print(json.dumps({"verified_witness": False, "lower_bound": result["lower_bound"],
                          "syndromes_sha256": digest}, sort_keys=True))
        return
    if sorted(set(witness)) != witness or len(witness) != result["min_erased"]:
        raise ValueError("witness support malformed")
    if any(not 0 <= index < 150 for index in witness):
        raise ValueError("witness index out of range")
    rank = rank_after_erasure(pairs, set(witness))
    if rank >= 256:
        raise ValueError("witness does not reduce rank")
    print(json.dumps({"verified_witness": True, "min_erased": len(witness),
                      "survivor_rank": rank, "witness": witness,
                      "syndromes_sha256": digest}, sort_keys=True))


if __name__ == "__main__":
    main()
