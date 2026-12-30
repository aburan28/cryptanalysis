#!/usr/bin/env python3
"""Coordinate-only target generator and independent scalar verifier."""

import argparse
import hashlib
import json
from pathlib import Path
import re
from typing import Optional


SOURCE = Path(__file__).resolve().parents[2] / "suite/src/cryptanalysis/klepto_asa/secp1024_tuple.rs"
SOURCE_SHA256 = "a6c6ed92da7b5e70e2a990c7cd3a817965724d72c8c7bc6fae234db0aca5cc14"
DOMAIN = b"paper-secp1024-b7-coordinate-target-v1|"
Point = Optional[tuple[int, int]]


def load_tuple() -> tuple[int, int, Point]:
    source = SOURCE.read_bytes()
    assert hashlib.sha256(source).hexdigest() == SOURCE_SHA256
    text = source.decode()
    values = {}
    for name in ("P_HEX", "N_HEX", "GX_HEX", "GY_HEX"):
        match = re.search(r'const ' + name + r': &str = "([0-9a-f]+)";', text)
        assert match is not None
        values[name] = int(match.group(1), 16)
    p, n = values["P_HEX"], values["N_HEX"]
    g = (values["GX_HEX"], values["GY_HEX"])
    assert p == 2**1024 - 2**32 - 729761 and p % 4 == 3
    assert 0 <= g[0] < p and 0 <= g[1] < p
    assert (g[1] * g[1] - g[0] ** 3 - 7) % p == 0
    assert multiply(n, g, p) is None
    return p, n, g


def add(left: Point, right: Point, p: int) -> Point:
    if left is None:
        return right
    if right is None:
        return left
    x1, y1 = left
    x2, y2 = right
    if x1 == x2 and (y1 + y2) % p == 0:
        return None
    if x1 == x2:
        slope = (3 * x1 * x1) * pow(2 * y1, -1, p) % p
    else:
        slope = (y2 - y1) * pow((x2 - x1) % p, -1, p) % p
    x3 = (slope * slope - x1 - x2) % p
    return x3, (slope * (x1 - x3) - y1) % p


def multiply(scalar: int, point: Point, p: int) -> Point:
    result = None
    base = point
    while scalar:
        if scalar & 1:
            result = add(result, base, p)
        base = add(base, base, p)
        scalar >>= 1
    return result


def target_from_seed(seed: bytes, p: int) -> tuple[int, int, int]:
    assert len(seed) == 32
    for counter in range(10000):
        digest = hashlib.shake_256(DOMAIN + bytes.fromhex(SOURCE_SHA256) + seed
                                     + counter.to_bytes(8, "big")).digest(128)
        x = int.from_bytes(digest, "big")
        if x >= p:
            continue
        rhs = (pow(x, 3, p) + 7) % p
        y = pow(rhs, (p + 1) // 4, p)
        if y * y % p != rhs:
            continue
        return x, min(y, p - y), counter
    raise RuntimeError("target draw cap reached")


def challenge(seed: bytes, p: int) -> dict:
    x, y, counter = target_from_seed(seed, p)
    assert multiply(load_tuple()[1], (x, y), p) is None
    return {
        "schema": "paper-secp1024-b7-coordinate-target-v1",
        "tuple_source_sha256": SOURCE_SHA256,
        "public_seed_hex": seed.hex(),
        "counter": counter,
        "target_x_hex": f"{x:0256x}",
        "target_law": "SHAKE256 rejection on field abscissa and curve membership; canonical ordinate withheld",
    }


def canonical_json(value: dict) -> bytes:
    return (json.dumps(value, sort_keys=True, separators=(",", ":")) + "\n").encode()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("selftest")
    generate = commands.add_parser("generate")
    generate.add_argument("--public-seed-hex", required=True)
    generate.add_argument("--out", type=Path, required=True)
    verify = commands.add_parser("verify")
    verify.add_argument("--challenge", type=Path, required=True)
    verify.add_argument("--answer-hex", required=True)
    args = parser.parse_args()
    p, n, g = load_tuple()
    if args.command == "selftest":
        control = multiply(17, g, p)
        assert control is not None
        assert multiply(n - 17, g, p) == (control[0], (-control[1]) % p)
        assert multiply(18, g, p)[0] != control[0]
        print(json.dumps({"tuple_source_sha256": SOURCE_SHA256,
                          "generator_order_check": True, "known_scalar_control": True,
                          "sign_pair_control": True}, sort_keys=True))
    elif args.command == "generate":
        seed = bytes.fromhex(args.public_seed_hex)
        if len(seed) != 32:
            raise ValueError("public seed must be 32 bytes")
        output = canonical_json(challenge(seed, p))
        args.out.write_bytes(output)
        print(hashlib.sha256(output).hexdigest())
    else:
        raw = args.challenge.read_bytes()
        record = json.loads(raw)
        seed = bytes.fromhex(record["public_seed_hex"])
        if raw != canonical_json(challenge(seed, p)):
            raise ValueError("challenge is not canonical or does not replay")
        answer = int(args.answer_hex, 16)
        if not 1 <= answer < n:
            raise ValueError("answer scalar out of range")
        point = multiply(answer, g, p)
        accepted = point is not None and point[0] == int(record["target_x_hex"], 16)
        print(json.dumps({"challenge_sha256": hashlib.sha256(raw).hexdigest(),
                          "accepted": accepted}, sort_keys=True))


if __name__ == "__main__":
    main()
