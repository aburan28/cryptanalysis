#!/usr/bin/env python3
"""Independent synthetic holder decode after the fixed six erasures."""

import argparse
import hashlib
import hmac
import json
from pathlib import Path
import subprocess

from cryptography.hazmat.primitives.asymmetric import ec
from cryptography.hazmat.primitives import serialization

from elligator_point_study import P, curve_rhs, direct, inverse, multiply, root


ROOT = "3fbe7992d9fb0060ae211dfa2463d3fd6ded800685bbd3f6e689c61a3129634a"
SEED_HEX = "f4a806bb18227827d993fcfd24beb2ade973f6a66131a707beb9ad2b73230a12"
SEED_SHA256 = "ea765627148cbae99cebaa56fa7c042b7f61a260dda56ab4d627d84d12614f7f"
ERASED = (6, 14, 30, 60, 66, 115)
ORDER = int("fffffffffffffffffffffffffffffffebaaedce6af48a03bbfd25e8cd0364141", 16)


def holder_key(data, helper):
    seed = bytes.fromhex(SEED_HEX)
    if hashlib.sha256(seed).hexdigest() != SEED_SHA256:
        raise ValueError("revealed seed commitment mismatch")
    stream_seed = hmac.digest(seed, b"klepto-fulltranscript-v1|holder", "sha256")
    output = subprocess.run([str(helper), "--stream-seed-hex", stream_seed.hex()],
                            check=True, capture_output=True, text=True).stdout.strip()
    scalar_bytes = bytearray(bytes.fromhex(output))
    if len(scalar_bytes) != 32:
        raise ValueError("StdRng helper returned wrong length")
    scalar_bytes[0] &= 248
    scalar_bytes[31] &= 127
    scalar_bytes[31] |= 64
    a = int.from_bytes(scalar_bytes, "little")
    base = (9, root(curve_rhs(9)))
    if base[1] is None:
        raise ValueError("Curve25519 basepoint lift failed")
    public = multiply(a, base)
    if public is None or public[0].to_bytes(32, "little").hex() != data["holder_public_x_le"]:
        raise ValueError("holder scalar does not reproduce public abscissa")
    aux = bytes.fromhex(data["candidate"]["aux_hex"])
    if len(aux) != 32:
        raise ValueError("invalid auxiliary length")
    representative = int.from_bytes(aux, "little") >> 2
    ephemeral = direct(representative)
    if ephemeral is None or inverse(ephemeral) != representative:
        raise ValueError("auxiliary point round trip failed")
    shared = multiply(a, ephemeral)
    if shared is None:
        raise ValueError("zero holder shared point")
    key = hashlib.sha256(b"klepto-fulltranscript-k-v1|" +
                         shared[0].to_bytes(32, "little")).digest()
    return key


def equations(signatures, key):
    result = []
    for signature in signatures:
        r = bytes.fromhex(signature["r"])
        if len(r) != 32:
            raise ValueError("invalid signature r length")
        bits = hmac.digest(key, b"bit-v1" + r, "sha256")[0] & 3
        for j in (0, 1):
            row = int.from_bytes(hashlib.sha256(b"row-v1" + bytes([j]) + r).digest(), "big")
            result.append((row, (bits >> j) & 1))
    return result


def candidates(system):
    basis = {}
    for original_row, original_bit in system:
        row, bit = original_row, original_bit
        while row:
            pivot = row.bit_length() - 1
            if pivot not in basis:
                basis[pivot] = (row, bit)
                break
            old_row, old_bit = basis[pivot]
            row ^= old_row
            bit ^= old_bit
        if not row and bit:
            raise ValueError("inconsistent holder equations")
    free = [column for column in range(256) if column not in basis]
    if len(free) > 4:
        raise ValueError("more than sixteen candidates")
    solutions = []
    for assignment in range(1 << len(free)):
        scalar = sum(((assignment >> j) & 1) << column for j, column in enumerate(free))
        for pivot in sorted(basis):
            row, bit = basis[pivot]
            if ((row & scalar).bit_count() & 1) != bit:
                scalar ^= 1 << pivot
        if any(((row & scalar).bit_count() & 1) != bit for row, bit in system):
            raise ValueError("candidate fails original equations")
        solutions.append(scalar)
    return len(basis), free, solutions


def matches_public(scalar, expected):
    if not 1 <= scalar < ORDER:
        return False
    got = ec.derive_private_key(scalar, ec.SECP256K1()).public_key().public_bytes(
        encoding=serialization.Encoding.X962,
        format=serialization.PublicFormat.UncompressedPoint)
    return got == expected


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--rng-helper", type=Path, required=True)
    args = parser.parse_args()
    raw = args.input.read_bytes()
    if hashlib.sha256(raw).hexdigest() != ROOT:
        raise ValueError("frozen transcript root mismatch")
    data = json.loads(raw)
    signatures = data["candidate"]["signatures"]
    if len(signatures) != 150:
        raise ValueError("candidate signature count mismatch")
    key = holder_key(data, args.rng_helper)
    public = bytes.fromhex(data["signing_public_sec1"])
    full_rank, full_free, full = candidates(equations(signatures, key))
    if full_rank != 256 or full_free or len(full) != 1 or not matches_public(full[0], public):
        raise ValueError("all-signature holder control failed")
    retained = [signature for index, signature in enumerate(signatures) if index not in ERASED]
    rank, free, possible = candidates(equations(retained, key))
    matches = [scalar for scalar in possible if matches_public(scalar, public)]
    if rank != 255 or len(free) != 1 or len(possible) != 2 or matches != full:
        raise ValueError("six-erasure public-key recovery failed")
    print(json.dumps({"schema": "synthetic-erasure-holder-v1", "transcript_sha256": ROOT,
                      "erased": list(ERASED), "retained_signatures": len(retained),
                      "full_rank": full_rank, "erased_rank": rank,
                      "linear_candidates": len(possible), "in_range_candidates":
                      sum(1 <= scalar < ORDER for scalar in possible),
                      "public_matches": len(matches), "matches_full_recovery": True,
                      "holder_public_x_replayed": True, "aux_round_trip": True}, sort_keys=True))


if __name__ == "__main__":
    main()
