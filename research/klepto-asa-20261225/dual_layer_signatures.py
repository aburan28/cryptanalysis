#!/usr/bin/env python3
"""Synthetic unordered dual-layer ECDSA/Elligator2 holder control."""

import argparse
import hashlib
import json
from pathlib import Path
import random

from cryptography.exceptions import InvalidSignature
from cryptography.hazmat.primitives import hashes
from cryptography.hazmat.primitives.asymmetric import ec, utils, x25519
from cryptography.hazmat.primitives.serialization import Encoding, PublicFormat

from bootstrap_signature_only import (KEY_DOMAIN, MESSAGE_DIGEST, ORDER,
                                      Stream, affine_solutions,
                                      boot_row_bit, matches_public,
                                      payload_rows, selector, signature)
from elligator_point_study import (L, RANGE, add, curve_rhs, direct, inverse,
                                   multiply, root, torsion_generator)


COMMITMENT = "238f62cae0dc9fb3a8ba989343fda232d69dd63084b5db55275198cd50d37129"
COUNT = 248
ROOT_FILE_SCHEMA = "dual-layer-root-v1"


def read_seed(path: Path) -> bytes:
    seed = bytes.fromhex(path.read_text().strip())
    if len(seed) != 32 or hashlib.sha256(seed).hexdigest() != COMMITMENT:
        raise ValueError("planting commitment mismatch")
    return seed


def clamp(stream: Stream) -> bytes:
    scalar = bytearray(stream.take())
    scalar[0] &= 248
    scalar[31] &= 127
    scalar[31] |= 64
    return bytes(scalar)


def scalar_files(seed: bytes) -> tuple[bytes, bytes]:
    holder = clamp(Stream(seed, b"dual-holder"))
    wrong = clamp(Stream(seed, b"dual-wrong-holder"))
    if wrong == holder:
        raise ValueError("holder controls collided")
    return holder, wrong


def points_and_key(seed: bytes) -> tuple[int, bytes, tuple[int, int], int]:
    holder, _ = scalar_files(seed)
    a = int.from_bytes(holder, "little")
    base = (9, root(curve_rhs(9)))
    if base[1] is None:
        raise ValueError("invalid Curve25519 basepoint")
    holder_public = multiply(a, base)
    torsion = torsion_generator()
    e_stream, t_stream = Stream(seed, b"dual-ephemeral"), Stream(seed, b"dual-torsion")
    for attempts in range(1, 257):
        e = e_stream.below(L)
        t = t_stream.take()[0] & 7
        ephemeral = add(multiply(e, base), multiply(t, torsion))
        representative = inverse(ephemeral)
        if representative is not None and representative < RANGE:
            break
    else:
        raise RuntimeError("Elligator point cap")
    pad = Stream(seed, b"dual-pad").take()[0] & 3
    packed = (representative << 2) | pad
    signer_shared = multiply(e, holder_public)
    holder_shared = multiply(a, ephemeral)
    if signer_shared is None or signer_shared != holder_shared:
        raise ValueError("holder DH mismatch")
    key = hashlib.sha256(KEY_DOMAIN + signer_shared[0].to_bytes(32, "little")).digest()
    return packed, key, holder_public, attempts


def selected(r: int, packed: int, key: bytes, d: int) -> bool:
    row, bit = boot_row_bit(r)
    if ((row & packed).bit_count() & 1) != bit:
        return False
    target = sum((((payload_row & d).bit_count() & 1) << j)
                 for j, payload_row in enumerate(payload_rows(r)))
    return selector(key, r) == target


def sign_many(stream: Stream, d: int, predicate) -> tuple[list[dict], int]:
    outputs = []
    trials = 0
    while len(outputs) < COUNT:
        if trials >= 100_000:
            raise RuntimeError("nonce candidate cap")
        trials += 1
        item = signature(stream.below(ORDER), d)
        if item is not None and predicate(int(item["r"], 16)):
            outputs.append(item)
    return outputs, trials


def verify(data: dict) -> None:
    if data["message_digest_hex"] != MESSAGE_DIGEST.hex():
        raise ValueError("message digest mismatch")
    public = ec.EllipticCurvePublicKey.from_encoded_point(
        ec.SECP256K1(), bytes.fromhex(data["signing_public_sec1"]))
    for arm in ("honest", "candidate"):
        signatures = data[arm]["signatures"]
        if len(signatures) != COUNT:
            raise ValueError("signature count mismatch")
        if len({item["r"] for item in signatures}) != COUNT:
            raise ValueError("duplicate signature r")
        for item in signatures:
            r, s = int(item["r"], 16), int(item["s"], 16)
            if not (0 < r < ORDER and 0 < s <= ORDER // 2):
                raise ValueError("signature out of canonical range")
            try:
                public.verify(utils.encode_dss_signature(r, s), MESSAGE_DIGEST,
                              ec.ECDSA(utils.Prehashed(hashes.SHA256())))
            except InvalidSignature as error:
                raise ValueError("invalid ECDSA signature") from error


def generate(seed: bytes) -> tuple[dict, dict]:
    d = Stream(seed, b"dual-signing").below(ORDER)
    packed, key, holder_public, point_attempts = points_and_key(seed)
    honest, honest_trials = sign_many(Stream(seed, b"dual-honest-nonce"), d, lambda _: True)
    candidate, candidate_trials = sign_many(
        Stream(seed, b"dual-candidate-nonce"), d,
        lambda r: selected(r, packed, key, d))
    public = ec.derive_private_key(d, ec.SECP256K1()).public_key().public_bytes(
        Encoding.X962, PublicFormat.UncompressedPoint)
    data = {"schema": "dual-layer-signature-output-v1",
            "message_digest_hex": MESSAGE_DIGEST.hex(),
            "signing_public_sec1": public.hex(),
            "holder_public_x_le": holder_public[0].to_bytes(32, "little").hex(),
            "honest": {"signatures": honest}, "candidate": {"signatures": candidate}}
    verify(data)
    return data, {"point_attempts": point_attempts,
                  "candidate_nonce_trials": candidate_trials,
                  "honest_nonce_trials": honest_trials}


def encoded(data: dict) -> bytes:
    return (json.dumps(data, sort_keys=True, separators=(",", ":")) + "\n").encode()


def holder_decode(signatures: list[dict], holder: bytes, public: bytes) -> dict:
    bootstrap = [boot_row_bit(int(item["r"], 16)) for item in signatures]
    system = affine_solutions(bootstrap, 4096)
    if system is None:
        raise ValueError("inconsistent bootstrap")
    rank, candidates = system
    rows = [payload_rows(int(item["r"], 16)) for item in signatures]
    private = x25519.X25519PrivateKey.from_private_bytes(holder)
    points = 0
    keys = 0
    consistent = 0
    matching_encodings = 0
    recovered = set()
    for packed in candidates:
        representative = packed >> 2
        if representative >= RANGE:
            continue
        point = direct(representative)
        points += 1
        try:
            shared = private.exchange(x25519.X25519PublicKey.from_public_bytes(
                point[0].to_bytes(32, "little")))
        except ValueError:
            continue
        keys += 1
        key = hashlib.sha256(KEY_DOMAIN + shared).digest()
        equations = []
        for item, pair in zip(signatures, rows):
            bits = selector(key, int(item["r"], 16))
            equations.extend((row, (bits >> j) & 1) for j, row in enumerate(pair))
        payload = affine_solutions(equations, 16)
        if payload is None:
            continue
        consistent += 1
        _, scalars = payload
        matches = [scalar for scalar in scalars if matches_public(scalar, public)]
        if matches:
            matching_encodings += 1
            recovered.update(matches)
    return {"bootstrap_rank": rank, "packed_candidates": len(candidates),
            "valid_points": points, "holder_keys_tried": keys,
            "payload_consistent_keys": consistent,
            "matching_encodings": matching_encodings,
            "distinct_recovered_signing_keys": len(recovered),
            "recovered_public_key": len(recovered) == 1}


def checked_input(path: Path, root_file: Path) -> tuple[dict, str]:
    raw = path.read_bytes()
    root_record = json.loads(root_file.read_text())
    digest = hashlib.sha256(raw).hexdigest()
    if (root_record["schema"] != ROOT_FILE_SCHEMA
            or digest != root_record["output_sha256"]
            or len(raw) != root_record["output_bytes"]):
        raise ValueError("frozen output root mismatch")
    data = json.loads(raw)
    verify(data)
    return data, digest


def main() -> None:
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest="mode", required=True)
    gen = sub.add_parser("generate")
    gen.add_argument("--seed-file", type=Path, required=True)
    gen.add_argument("--output", type=Path, required=True)
    derive = sub.add_parser("derive-holder")
    derive.add_argument("--seed-file", type=Path, required=True)
    derive.add_argument("--holder-output", type=Path, required=True)
    derive.add_argument("--wrong-output", type=Path, required=True)
    for name in ("decode", "replay"):
        command = sub.add_parser(name)
        command.add_argument("--input", type=Path, required=True)
        command.add_argument("--root-file", type=Path, required=True)
        if name == "decode":
            command.add_argument("--holder-secret-file", type=Path, required=True)
            command.add_argument("--wrong-holder-file", type=Path, required=True)
        else:
            command.add_argument("--seed-file", type=Path, required=True)
    args = parser.parse_args()
    if args.mode == "generate":
        data, ledger = generate(read_seed(args.seed_file))
        raw = encoded(data)
        args.output.write_bytes(raw)
        print(json.dumps({"output_sha256": hashlib.sha256(raw).hexdigest(),
                          "output_bytes": len(raw), "ledger": ledger}, sort_keys=True))
    elif args.mode == "derive-holder":
        holder, wrong = scalar_files(read_seed(args.seed_file))
        for path, secret in ((args.holder_output, holder), (args.wrong_output, wrong)):
            path.write_text(secret.hex() + "\n")
            path.chmod(0o600)
        print("holder controls written to mode-0600 local files")
    elif args.mode == "decode":
        data, digest = checked_input(args.input, args.root_file)
        holder = bytes.fromhex(args.holder_secret_file.read_text().strip())
        wrong = bytes.fromhex(args.wrong_holder_file.read_text().strip())
        if len(holder) != 32 or len(wrong) != 32 or holder == wrong:
            raise ValueError("invalid holder control scalars")
        if (x25519.X25519PrivateKey.from_private_bytes(holder).public_key().public_bytes_raw().hex()
                != data["holder_public_x_le"]):
            raise ValueError("holder public mismatch")
        public = bytes.fromhex(data["signing_public_sec1"])
        original = data["candidate"]["signatures"]
        shuffled = list(original)
        random.Random(20261225).shuffle(shuffled)
        print(json.dumps({"schema": "dual-layer-decode-v1", "output_sha256": digest,
                          "candidate": holder_decode(original, holder, public),
                          "candidate_shuffled": holder_decode(shuffled, holder, public),
                          "honest": holder_decode(data["honest"]["signatures"], holder, public),
                          "wrong_holder": holder_decode(original, wrong, public)}, sort_keys=True))
    else:
        _, digest = checked_input(args.input, args.root_file)
        regenerated, _ = generate(read_seed(args.seed_file))
        print(json.dumps({"schema": "dual-layer-replay-v1", "output_sha256": digest,
                          "byte_exact_replay": encoded(regenerated) == args.input.read_bytes()}, sort_keys=True))


if __name__ == "__main__":
    main()
