#!/usr/bin/env python3
"""Separate low-pivot verifier for the frozen dual-layer signature output."""

import argparse
import hashlib
import hmac
import json
from pathlib import Path
import random

from cryptography.exceptions import InvalidSignature
from cryptography.hazmat.primitives import hashes
from cryptography.hazmat.primitives.asymmetric import ec, utils, x25519
from cryptography.hazmat.primitives.serialization import Encoding, PublicFormat


ROOT = "994d5f66e48870f181be252cee4f38d3b290709b1ec34a8018aabbce3feb6e4f"
P = (1 << 255) - 19
A = 486662
RANGE = (P + 1) // 2
SQRT_M1 = pow(2, (P - 1) // 4, P)
ORDER = int("fffffffffffffffffffffffffffffffebaaedce6af48a03bbfd25e8cd0364141", 16)
MESSAGE_DIGEST = hashlib.sha256(b"bootstrap-signature-only-v1|fixed-message").digest()
KEY_DOMAIN = b"bootstrap-payload-key-v1|"


def rhs(x: int) -> int:
    return (x * x * x + A * x * x + x) % P


def square_root(value: int) -> int | None:
    value %= P
    candidate = pow(value, (P + 3) // 8, P)
    if candidate * candidate % P != value:
        candidate = candidate * SQRT_M1 % P
    if candidate * candidate % P != value:
        return None
    return candidate


def direct_x(representative: int) -> int:
    if not 0 <= representative < RANGE:
        raise ValueError("noncanonical Elligator representative")
    if representative == 0:
        return 0
    denominator = (1 + 2 * representative * representative) % P
    if denominator == 0:
        raise ValueError("Elligator denominator zero")
    w = (-A * pow(denominator, P - 2, P)) % P
    symbol = pow(rhs(w), (P - 1) // 2, P)
    if symbol not in (1, P - 1):
        raise ValueError("exceptional Elligator branch")
    branch = 1 if symbol == 1 else -1
    x = (branch * w - (1 - branch) * A * pow(2, P - 2, P)) % P
    if square_root(rhs(x)) is None:
        raise ValueError("Elligator point off curve")
    return x


def bit_parity(value: int) -> int:
    return value.bit_count() & 1


def bootstrap_equation(item: dict) -> tuple[int, int]:
    rb = bytes.fromhex(item["r"])
    row = int.from_bytes(hashlib.sha256(b"bootstrap-row-v1|" + rb).digest(), "big")
    bit = hashlib.sha256(b"bootstrap-bit-v1|" + rb).digest()[0] & 1
    return row, bit


def payload_equations(item: dict, key: bytes) -> list[tuple[int, int]]:
    rb = bytes.fromhex(item["r"])
    bits = hmac.digest(key, b"bootstrap-payload-bit-v1|" + rb, "sha256")[0] & 3
    return [(int.from_bytes(hashlib.sha256(b"bootstrap-payload-row-v1|" + bytes([j]) + rb).digest(), "big"),
             (bits >> j) & 1) for j in (0, 1)]


def solve_low_pivot(equations: list[tuple[int, int]], cap: int) -> tuple[int, list[int]] | None:
    basis: dict[int, tuple[int, int]] = {}
    for original_row, original_bit in equations:
        row, bit = original_row, original_bit
        while row:
            pivot = (row & -row).bit_length() - 1
            if pivot not in basis:
                basis[pivot] = (row, bit)
                break
            old_row, old_bit = basis[pivot]
            row ^= old_row
            bit ^= old_bit
        if row == 0 and bit:
            return None
    free = [column for column in range(256) if column not in basis]
    total = 1 << len(free)
    if total > cap:
        raise ValueError("solution cap exceeded")
    solutions = []
    for assignment in range(total):
        value = sum(((assignment >> j) & 1) << column for j, column in enumerate(free))
        for pivot in sorted(basis, reverse=True):
            row, bit = basis[pivot]
            if bit_parity(row & value) != bit:
                value ^= 1 << pivot
        if any(bit_parity(row & value) != bit for row, bit in equations):
            raise AssertionError("low-pivot solution failed equations")
        solutions.append(value)
    return len(basis), solutions


def public_match(scalar: int, expected: bytes) -> bool:
    if not 1 <= scalar < ORDER:
        return False
    got = ec.derive_private_key(scalar, ec.SECP256K1()).public_key().public_bytes(
        Encoding.X962, PublicFormat.UncompressedPoint)
    return got == expected


def verify_all(data: dict) -> int:
    if data["message_digest_hex"] != MESSAGE_DIGEST.hex():
        raise ValueError("wrong message")
    public = ec.EllipticCurvePublicKey.from_encoded_point(
        ec.SECP256K1(), bytes.fromhex(data["signing_public_sec1"]))
    count = 0
    for arm in ("honest", "candidate"):
        signatures = data[arm]["signatures"]
        if len(signatures) != 248:
            raise ValueError("wrong signature count")
        for item in signatures:
            r, s = int(item["r"], 16), int(item["s"], 16)
            if not (0 < r < ORDER and 0 < s <= ORDER // 2):
                raise ValueError("noncanonical ECDSA signature")
            try:
                public.verify(utils.encode_dss_signature(r, s), MESSAGE_DIGEST,
                              ec.ECDSA(utils.Prehashed(hashes.SHA256())))
            except InvalidSignature as error:
                raise ValueError("ECDSA verification failed") from error
            count += 1
    return count


def decode(signatures: list[dict], holder: bytes, public: bytes) -> tuple[dict, set[int]]:
    system = solve_low_pivot([bootstrap_equation(item) for item in signatures], 4096)
    if system is None:
        return {"bootstrap_consistent": False, "recovered_public_key": False}, set()
    rank, encodings = system
    private = x25519.X25519PrivateKey.from_private_bytes(holder)
    valid_points = 0
    keys_tried = 0
    payload_consistent = 0
    matching_encodings = 0
    recovered = set()
    for encoding in encodings:
        representative = encoding >> 2
        if representative >= RANGE:
            continue
        x = direct_x(representative)
        valid_points += 1
        try:
            shared = private.exchange(x25519.X25519PublicKey.from_public_bytes(
                x.to_bytes(32, "little")))
        except ValueError:
            continue
        keys_tried += 1
        key = hashlib.sha256(KEY_DOMAIN + shared).digest()
        equations = [equation for item in signatures for equation in payload_equations(item, key)]
        payload = solve_low_pivot(equations, 16)
        if payload is None:
            continue
        payload_consistent += 1
        _, scalars = payload
        matches = [scalar for scalar in scalars if public_match(scalar, public)]
        if matches:
            matching_encodings += 1
            recovered.update(matches)
    return {"bootstrap_consistent": True, "bootstrap_rank": rank,
            "packed_candidates": len(encodings), "valid_points": valid_points,
            "holder_keys_tried": keys_tried,
            "payload_consistent_keys": payload_consistent,
            "matching_encodings": matching_encodings,
            "distinct_recovered_signing_keys": len(recovered),
            "recovered_public_key": len(recovered) == 1}, recovered


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--holder-secret-file", type=Path, required=True)
    parser.add_argument("--wrong-holder-file", type=Path, required=True)
    args = parser.parse_args()
    raw = args.input.read_bytes()
    if len(raw) != 71854 or hashlib.sha256(raw).hexdigest() != ROOT:
        raise ValueError("frozen transcript mismatch")
    data = json.loads(raw)
    signature_checks = verify_all(data)
    holder = bytes.fromhex(args.holder_secret_file.read_text().strip())
    wrong = bytes.fromhex(args.wrong_holder_file.read_text().strip())
    if len(holder) != 32 or len(wrong) != 32 or holder == wrong:
        raise ValueError("invalid holder controls")
    if (x25519.X25519PrivateKey.from_private_bytes(holder).public_key().public_bytes_raw().hex()
            != data["holder_public_x_le"]):
        raise ValueError("holder public mismatch")
    public = bytes.fromhex(data["signing_public_sec1"])
    candidate = data["candidate"]["signatures"]
    shuffled = list(candidate)
    random.Random(20261225).shuffle(shuffled)
    original_result, original_keys = decode(candidate, holder, public)
    shuffled_result, shuffled_keys = decode(shuffled, holder, public)
    honest_result, _ = decode(data["honest"]["signatures"], holder, public)
    wrong_result, _ = decode(candidate, wrong, public)
    print(json.dumps({"schema": "dual-layer-separate-verifier-v1",
                      "input_sha256": ROOT, "verified_signatures": signature_checks,
                      "candidate": original_result, "candidate_shuffled": shuffled_result,
                      "honest": honest_result, "wrong_holder": wrong_result,
                      "candidate_key_sets_equal_after_shuffle": original_keys == shuffled_keys},
                     sort_keys=True))


if __name__ == "__main__":
    main()
