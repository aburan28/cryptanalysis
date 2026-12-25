#!/usr/bin/env python3
"""Frozen synthetic signature-only ECDSA/Elligator2 bootstrap control."""

import argparse
import hashlib
import hmac
import json
from pathlib import Path

from cryptography.exceptions import InvalidSignature
from cryptography.hazmat.primitives import hashes
from cryptography.hazmat.primitives.asymmetric import ec, utils, x25519
from cryptography.hazmat.primitives.serialization import Encoding, PublicFormat

from elligator_point_study import (L, RANGE, add, curve_rhs, direct, inverse,
                                   multiply, root, torsion_generator)


ORDER = int("fffffffffffffffffffffffffffffffebaaedce6af48a03bbfd25e8cd0364141", 16)
SEED_COMMITMENT = "b6b7da3e6bd0fc049d34f6a3842feb79c46ab7b3080aff29923227a05dc8d1c6"
BOOT_COUNT = 248
PAYLOAD_COUNT = 140
MESSAGE_DIGEST = hashlib.sha256(b"bootstrap-signature-only-v1|fixed-message").digest()
KEY_DOMAIN = b"bootstrap-payload-key-v1|"


class Stream:
    def __init__(self, seed: bytes, domain: bytes):
        self.seed, self.domain, self.counter = seed, domain, 0

    def take(self) -> bytes:
        message = b"bootstrap-signature-only-v1|" + self.domain + b"|" + self.counter.to_bytes(8, "big")
        self.counter += 1
        return hmac.digest(self.seed, message, "sha256")

    def below(self, modulus: int) -> int:
        while True:
            value = int.from_bytes(self.take(), "big")
            if 0 < value < modulus:
                return value


def seed_from_file(path: Path) -> bytes:
    seed = bytes.fromhex(path.read_text().strip())
    if len(seed) != 32 or hashlib.sha256(seed).hexdigest() != SEED_COMMITMENT:
        raise ValueError("planting seed commitment mismatch")
    return seed


def holder_bytes(seed: bytes) -> bytes:
    scalar = bytearray(Stream(seed, b"holder").take())
    scalar[0] &= 248
    scalar[31] &= 127
    scalar[31] |= 64
    return bytes(scalar)


def be32(value: int) -> bytes:
    return value.to_bytes(32, "big")


def boot_row_bit(r: int) -> tuple[int, int]:
    rb = be32(r)
    row = int.from_bytes(hashlib.sha256(b"bootstrap-row-v1|" + rb).digest(), "big")
    bit = hashlib.sha256(b"bootstrap-bit-v1|" + rb).digest()[0] & 1
    return row, bit


def payload_rows(r: int) -> tuple[int, int]:
    rb = be32(r)
    return tuple(int.from_bytes(hashlib.sha256(b"bootstrap-payload-row-v1|" + bytes([j]) + rb).digest(), "big")
                 for j in (0, 1))


def selector(key: bytes, r: int) -> int:
    return hmac.digest(key, b"bootstrap-payload-bit-v1|" + be32(r), "sha256")[0] & 3


def signature(k: int, d: int) -> dict[str, str] | None:
    r = ec.derive_private_key(k, ec.SECP256K1()).public_key().public_numbers().x % ORDER
    if r == 0:
        return None
    z = int.from_bytes(MESSAGE_DIGEST, "big")
    s = (pow(k, -1, ORDER) * (z + r * d)) % ORDER
    if s == 0:
        return None
    if s > ORDER // 2:
        s = ORDER - s
    return {"r": be32(r).hex(), "s": be32(s).hex()}


def sign_arm(stream: Stream, count: int, d: int, predicate) -> tuple[list[dict], int]:
    selected = []
    trials = 0
    while len(selected) < count:
        if trials >= 100_000:
            raise RuntimeError("nonce trial cap")
        trials += 1
        item = signature(stream.below(ORDER), d)
        if item is not None and predicate(int(item["r"], 16)):
            selected.append(item)
    return selected, trials


def verify_signatures(data: dict) -> None:
    public = ec.EllipticCurvePublicKey.from_encoded_point(
        ec.SECP256K1(), bytes.fromhex(data["signing_public_sec1"]))
    if data["message_digest_hex"] != MESSAGE_DIGEST.hex():
        raise ValueError("message digest mismatch")
    for arm in ("honest", "candidate"):
        if len(data[arm]["bootstrap"]) != BOOT_COUNT or len(data[arm]["payload"]) != PAYLOAD_COUNT:
            raise ValueError("signature count mismatch")
        for item in data[arm]["bootstrap"] + data[arm]["payload"]:
            r, s = int(item["r"], 16), int(item["s"], 16)
            if not (0 < r < ORDER and 0 < s <= ORDER // 2):
                raise ValueError("signature out of canonical range")
            try:
                public.verify(utils.encode_dss_signature(r, s), MESSAGE_DIGEST,
                              ec.ECDSA(utils.Prehashed(hashes.SHA256())))
            except InvalidSignature as error:
                raise ValueError("invalid ECDSA signature") from error


def generate(seed: bytes) -> tuple[dict, dict]:
    d = Stream(seed, b"signing").below(ORDER)
    a_bytes = holder_bytes(seed)
    a = int.from_bytes(a_bytes, "little")
    base = (9, root(curve_rhs(9)))
    if base[1] is None:
        raise ValueError("invalid Curve25519 basepoint")
    holder_public = multiply(a, base)
    torsion = torsion_generator()
    e_stream, t_stream = Stream(seed, b"ephemeral"), Stream(seed, b"torsion")
    point_attempts = 0
    while True:
        point_attempts += 1
        if point_attempts > 256:
            raise RuntimeError("Elligator point cap")
        e = e_stream.below(L)
        t = t_stream.take()[0] & 7
        ephemeral = add(multiply(e, base), multiply(t, torsion))
        representative = inverse(ephemeral)
        if representative is not None and representative < RANGE:
            break
    pad = Stream(seed, b"pad").take()[0] & 3
    packed = (representative << 2) | pad
    signer_shared = multiply(e, holder_public)
    holder_shared = multiply(a, ephemeral)
    if signer_shared is None or signer_shared != holder_shared:
        raise ValueError("holder DH mismatch")
    key = hashlib.sha256(KEY_DOMAIN + signer_shared[0].to_bytes(32, "little")).digest()
    honest_boot, honest_boot_trials = sign_arm(Stream(seed, b"honest-boot"), BOOT_COUNT, d, lambda _: True)
    honest_pay, honest_pay_trials = sign_arm(Stream(seed, b"honest-pay"), PAYLOAD_COUNT, d, lambda _: True)
    candidate_boot, boot_trials = sign_arm(
        Stream(seed, b"candidate-boot"), BOOT_COUNT, d,
        lambda r: ((boot_row_bit(r)[0] & packed).bit_count() & 1) == boot_row_bit(r)[1])
    candidate_pay, pay_trials = sign_arm(
        Stream(seed, b"candidate-pay"), PAYLOAD_COUNT, d,
        lambda r: selector(key, r) == sum((((row & d).bit_count() & 1) << j)
                                          for j, row in enumerate(payload_rows(r))))
    public = ec.derive_private_key(d, ec.SECP256K1()).public_key().public_bytes(
        Encoding.X962, PublicFormat.UncompressedPoint)
    data = {"schema": "signature-only-bootstrap-output-v1", "message_digest_hex": MESSAGE_DIGEST.hex(),
            "signing_public_sec1": public.hex(), "holder_public_x_le": holder_public[0].to_bytes(32, "little").hex(),
            "honest": {"bootstrap": honest_boot, "payload": honest_pay},
            "candidate": {"bootstrap": candidate_boot, "payload": candidate_pay}}
    verify_signatures(data)
    ledger = {"point_attempts": point_attempts, "bootstrap_nonce_trials": boot_trials,
              "payload_nonce_trials": pay_trials, "honest_bootstrap_trials": honest_boot_trials,
              "honest_payload_trials": honest_pay_trials}
    return data, ledger


def serialize(data: dict) -> bytes:
    return (json.dumps(data, sort_keys=True, separators=(",", ":")) + "\n").encode()


def affine_solutions(equations: list[tuple[int, int]], limit: int) -> tuple[int, list[int]] | None:
    basis: dict[int, tuple[int, int]] = {}
    for row, bit in equations:
        while row:
            pivot = row.bit_length() - 1
            if pivot not in basis:
                basis[pivot] = (row, bit)
                break
            old_row, old_bit = basis[pivot]
            row ^= old_row
            bit ^= old_bit
        if not row and bit:
            return None
    free = [column for column in range(256) if column not in basis]
    count = 1 << len(free)
    if count > limit:
        raise ValueError("affine candidate count exceeds frozen cap")
    solutions = []
    for assignment in range(count):
        value = sum(((assignment >> j) & 1) << column for j, column in enumerate(free))
        for pivot in sorted(basis):
            row, bit = basis[pivot]
            if ((row & value).bit_count() & 1) != bit:
                value ^= 1 << pivot
        if any(((row & value).bit_count() & 1) != bit for row, bit in equations):
            raise AssertionError("affine solution verification failed")
        solutions.append(value)
    return len(basis), solutions


def matches_public(value: int, public: bytes) -> bool:
    if not 1 <= value < ORDER:
        return False
    candidate = ec.derive_private_key(value, ec.SECP256K1()).public_key().public_bytes(
        Encoding.X962, PublicFormat.UncompressedPoint)
    return candidate == public


def decode(data: dict, holder_scalar: bytes) -> dict:
    verify_signatures(data)
    private = x25519.X25519PrivateKey.from_private_bytes(holder_scalar)
    if private.public_key().public_bytes_raw().hex() != data["holder_public_x_le"]:
        raise ValueError("holder scalar/public mismatch")
    bootstrap = [boot_row_bit(int(item["r"], 16))
                 for item in data["candidate"]["bootstrap"]]
    boot = affine_solutions(bootstrap, 4096)
    if boot is None:
        raise ValueError("inconsistent bootstrap")
    rank, encodings = boot
    payload = data["candidate"]["payload"]
    rows = [payload_rows(int(item["r"], 16)) for item in payload]
    public = bytes.fromhex(data["signing_public_sec1"])
    valid_points = 0
    keys_tried = 0
    consistent_keys = 0
    recovered = set()
    matching_encodings = 0
    for encoded in encodings:
        representative = encoded >> 2
        if representative >= RANGE:
            continue
        point = direct(representative)
        valid_points += 1
        try:
            shared = private.exchange(x25519.X25519PublicKey.from_public_bytes(
                point[0].to_bytes(32, "little")))
        except ValueError:
            continue
        keys_tried += 1
        key = hashlib.sha256(KEY_DOMAIN + shared).digest()
        equations = []
        for item, pair in zip(payload, rows):
            bits = selector(key, int(item["r"], 16))
            equations.extend((row, (bits >> j) & 1) for j, row in enumerate(pair))
        solution = affine_solutions(equations, 16)
        if solution is None:
            continue
        consistent_keys += 1
        _, scalars = solution
        matches = [scalar for scalar in scalars if matches_public(scalar, public)]
        if matches:
            matching_encodings += 1
            recovered.update(matches)
    return {"schema": "signature-only-bootstrap-decode-v1", "bootstrap_rank": rank,
            "bootstrap_encodings": len(encodings), "valid_elligator_points": valid_points,
            "holder_keys_tried": keys_tried, "payload_consistent_keys": consistent_keys,
            "matching_encodings": matching_encodings,
            "distinct_recovered_signing_keys": len(recovered),
            "recovered_public_key": len(recovered) == 1}


def main() -> None:
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest="mode", required=True)
    gen = sub.add_parser("generate")
    gen.add_argument("--seed-file", type=Path, required=True)
    gen.add_argument("--output", type=Path, required=True)
    derive = sub.add_parser("derive-holder")
    derive.add_argument("--seed-file", type=Path, required=True)
    derive.add_argument("--output", type=Path, required=True)
    for name in ("decode", "replay"):
        command = sub.add_parser(name)
        command.add_argument("--input", type=Path, required=True)
        command.add_argument("--root-file", type=Path, required=True)
        if name == "decode":
            command.add_argument("--holder-secret-file", type=Path, required=True)
        else:
            command.add_argument("--seed-file", type=Path, required=True)
    args = parser.parse_args()
    if args.mode == "generate":
        data, ledger = generate(seed_from_file(args.seed_file))
        raw = serialize(data)
        args.output.write_bytes(raw)
        print(json.dumps({"output_bytes": len(raw), "output_sha256": hashlib.sha256(raw).hexdigest(),
                          "ledger": ledger}, sort_keys=True))
    elif args.mode == "derive-holder":
        args.output.write_text(holder_bytes(seed_from_file(args.seed_file)).hex() + "\n")
        args.output.chmod(0o600)
        print("holder scalar written to mode-0600 local file")
    else:
        raw = args.input.read_bytes()
        expected = json.loads(args.root_file.read_text())
        digest = hashlib.sha256(raw).hexdigest()
        if digest != expected["output_sha256"] or len(raw) != expected["output_bytes"]:
            raise ValueError("frozen output root mismatch")
        data = json.loads(raw)
        if args.mode == "decode":
            scalar = bytes.fromhex(args.holder_secret_file.read_text().strip())
            if len(scalar) != 32:
                raise ValueError("holder scalar length mismatch")
            print(json.dumps({"output_sha256": digest, **decode(data, scalar)}, sort_keys=True))
        else:
            regenerated, _ = generate(seed_from_file(args.seed_file))
            print(json.dumps({"output_sha256": digest, "byte_exact_replay":
                              serialize(regenerated) == raw}, sort_keys=True))


if __name__ == "__main__":
    main()
