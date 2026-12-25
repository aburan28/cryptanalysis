#!/usr/bin/env python3
"""Synthetic-only Elligator2 point, torsion and X25519 DH controls."""

from __future__ import annotations

import argparse
import hashlib
import hmac
import json
from pathlib import Path

import numpy as np
from cryptography.hazmat.primitives.asymmetric import x25519
from scipy.stats import chi2_contingency, ks_2samp


HERE = Path(__file__).resolve().parent
P = (1 << 255) - 19
A = 486662
Z = 2
HALF = (P - 1) // 2
RANGE = HALF + 1
L = (1 << 252) + 27742317777372353535851937790883648493
SQRT_M1 = pow(2, (P - 1) // 4, P)
SEED_COMMITMENT = "11548341546de3c27cf8d1aeb50c63db6a9fdbc2caa0480230ce419a161db059"
DIRECT_VECTORS_SHA256 = "72f62921dda03063b6af551430da7252685f05f1e2f59030910b048e0d627c81"
INVERSE_VECTORS_SHA256 = "ee7d3177437a528b0faefa72d94bf29a2ff5e9e6d1e8da6ef86e54eeaccc63f4"
N = 512
Point = tuple[int, int] | None


class Stream:
    def __init__(self, seed: bytes, domain: str):
        self.seed = seed
        self.domain = domain.encode()
        self.counter = 0
        self.buffer = b""

    def take(self, size: int) -> bytes:
        while len(self.buffer) < size:
            label = b"elligator-point-v1|" + self.domain + b"\0" + self.counter.to_bytes(8, "big")
            self.buffer += hmac.digest(self.seed, label, "sha256")
            self.counter += 1
        result, self.buffer = self.buffer[:size], self.buffer[size:]
        return result

    def representative(self) -> int:
        while True:
            candidate = int.from_bytes(self.take(32), "big") & ((1 << 254) - 1)
            if candidate < RANGE:
                return candidate

    def bit(self) -> int:
        return self.take(1)[0] & 1

    def two_bits(self) -> int:
        return self.take(1)[0] & 3


def inv(value: int) -> int:
    value %= P
    if value == 0:
        raise ZeroDivisionError("field inversion of zero")
    return pow(value, P - 2, P)


def curve_rhs(u: int) -> int:
    return (u * u * u + A * u * u + u) % P


def root(value: int) -> int | None:
    value %= P
    candidate = pow(value, (P + 3) // 8, P)
    if candidate * candidate % P != value:
        candidate = candidate * SQRT_M1 % P
    if candidate * candidate % P != value:
        return None
    return min(candidate, (-candidate) % P)


def direct(rep: int) -> Point:
    if not 0 <= rep < RANGE:
        raise ValueError("noncanonical representative")
    if rep == 0:
        return 0, 0
    w = (-A * inv(1 + Z * rep * rep)) % P
    legendre = pow(curve_rhs(w), (P - 1) // 2, P)
    if legendre not in (1, P - 1):
        raise ValueError("unexpected Legendre-zero exceptional case")
    e = 1 if legendre == 1 else -1
    u = (e * w - (1 - e) * A * inv(2)) % P
    positive_y = root(curve_rhs(u))
    if positive_y is None:
        raise AssertionError("direct map produced an off-curve abscissa")
    point = u, (-e * positive_y) % P
    assert curve_rhs(point[0]) == point[1] * point[1] % P
    return point


def inverse(point: Point) -> int | None:
    if point is None:
        return None
    u, v = point
    if not (0 <= u < P and 0 <= v < P) or v * v % P != curve_rhs(u):
        return None
    if (u, v) == (0, 0):
        return 0
    if u == (-A) % P or v == 0:
        return None
    if v <= HALF:
        square = -u * inv(Z * (u + A)) % P
    else:
        square = -(u + A) * inv(Z * u) % P
    rep = root(square)
    if rep is None or rep >= RANGE:
        return None
    if direct(rep) != point:
        return None
    return rep


def add(first: Point, second: Point) -> Point:
    if first is None:
        return second
    if second is None:
        return first
    u1, v1 = first
    u2, v2 = second
    if u1 == u2 and (v1 + v2) % P == 0:
        return None
    if first == second:
        slope = (3 * u1 * u1 + 2 * A * u1 + 1) * inv(2 * v1) % P
    else:
        slope = (v2 - v1) * inv(u2 - u1) % P
    u3 = (slope * slope - A - u1 - u2) % P
    v3 = (slope * (u1 - u3) - v1) % P
    return u3, v3


def multiply(scalar: int, point: Point) -> Point:
    result = None
    while scalar:
        if scalar & 1:
            result = add(result, point)
        point = add(point, point)
        scalar >>= 1
    return result


def torsion_generator() -> Point:
    for u in range(1, 100):
        y = root(curve_rhs(u))
        if y is None:
            continue
        torsion = multiply(L, (u, y))
        if torsion is not None and multiply(8, torsion) is None and multiply(4, torsion) is not None:
            return torsion
    raise AssertionError("failed to locate deterministic 8-torsion")


def point_from_x25519(pub: x25519.X25519PublicKey, sign: int) -> Point:
    u = int.from_bytes(pub.public_bytes_raw(), "little")
    y = root(curve_rhs(u))
    if y is None:
        raise AssertionError("X25519 public abscissa is off curve")
    return u, (-y) % P if sign else y


def vector_blocks(path: Path, digest: str) -> list[list[str]]:
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError("external vector digest mismatch")
    return [[line.removesuffix(":") for line in block.splitlines()]
            for block in data.decode().strip().split("\n\n")]


def check_vectors(direct_path: Path, inverse_path: Path) -> dict:
    direct_count = 0
    for rep_s, u_s, v_s in vector_blocks(direct_path, DIRECT_VECTORS_SHA256):
        rep = int.from_bytes(bytes.fromhex(rep_s), "little")
        expected = (int.from_bytes(bytes.fromhex(u_s), "little"),
                    int.from_bytes(bytes.fromhex(v_s), "little"))
        assert direct(rep) == expected
        assert inverse(expected) == rep
        direct_count += 1
    inverse_count = 0
    for u_s, sign_s, success_s, rep_s in vector_blocks(inverse_path, INVERSE_VECTORS_SHA256):
        u = int.from_bytes(bytes.fromhex(u_s), "little")
        y = root(curve_rhs(u)) if u < P else None
        point = None if y is None else (u, (-y) % P if sign_s == "01" else y)
        got = inverse(point)
        expected = None if success_s == "ff" else int.from_bytes(bytes.fromhex(rep_s), "little")
        assert got == expected
        inverse_count += 1
    return {"direct": direct_count, "inverse": inverse_count}


def padded_stat(reference: list[int], sample: list[int]) -> dict:
    first = np.bincount([v >> 254 for v in reference], minlength=4)
    second = np.bincount([v >> 254 for v in sample], minlength=4)
    _, chi_p, _, _ = chi2_contingency(np.stack((first, second)))
    ks = ks_2samp([v / (1 << 256) for v in reference], [v / (1 << 256) for v in sample], method="asymp")
    return {"reference_counts": first.tolist(), "sample_counts": second.tolist(),
            "histogram_tv": float(0.5 * np.abs(first / N - second / N).sum()),
            "chi_square_p": float(chi_p), "ks_d": float(ks.statistic), "ks_p": float(ks.pvalue)}


def run(seed: bytes, direct_vectors: Path, inverse_vectors: Path) -> dict:
    if len(seed) != 32 or hashlib.sha256(seed).hexdigest() != SEED_COMMITMENT:
        raise ValueError("seed does not match frozen commitment")
    vector_counts = check_vectors(direct_vectors, inverse_vectors)
    torsion = torsion_generator()
    multiples = [multiply(j, torsion) for j in range(8)]
    assert len(set(multiples)) == 8
    assert all(multiply(8, point) is None for point in multiples)
    master = x25519.X25519PrivateKey.from_private_bytes(Stream(seed, "master").take(32))
    reference_stream = Stream(seed, "uniform256")
    reference = [int.from_bytes(reference_stream.take(32), "big") for _ in range(N)]
    arms = {}
    for mode in ("uniform", "raw_x25519", "torsion_mixed_x25519"):
        key_stream = Stream(seed, mode + "/key")
        rep_stream = Stream(seed, mode + "/rep")
        sign_stream = Stream(seed, mode + "/sign")
        torsion_stream = Stream(seed, mode + "/torsion")
        pad_stream = Stream(seed, mode + "/pad")
        values: list[int] = []
        subgroup_count = 0
        torsion_counts = [0] * 8
        attempts = 0
        dh_checks = 0
        while len(values) < N:
            attempts += 1
            if mode == "uniform":
                point = direct(rep_stream.representative())
                rep = inverse(point)
                j = 0
            else:
                ephemeral = x25519.X25519PrivateKey.from_private_bytes(key_stream.take(32))
                point = point_from_x25519(ephemeral.public_key(), sign_stream.bit())
                j = torsion_stream.take(1)[0] & 7 if mode == "torsion_mixed_x25519" else 0
                point = add(point, multiples[j])
                rep = inverse(point)
            if rep is None:
                continue
            assert direct(rep) == point
            assert point is not None and point[1] * point[1] % P == curve_rhs(point[0])
            if mode == "torsion_mixed_x25519":
                mixed = x25519.X25519PublicKey.from_public_bytes(point[0].to_bytes(32, "little"))
                assert master.exchange(mixed) == ephemeral.exchange(master.public_key())
                dh_checks += 1
            subgroup_count += multiply(L, point) is None
            torsion_counts[j] += 1
            values.append(4 * rep + pad_stream.two_bits())
        arms[mode] = {"candidate_count": attempts, "subgroup_pass_count": subgroup_count,
                      "torsion_index_counts": torsion_counts, "dh_checks": dh_checks,
                      "padded_hex": [f"{value:064x}" for value in values],
                      "diagnostic": padded_stat(reference, values)}
    return {"schema": "synthetic-elligator-point-study-v1", "seed_sha256": SEED_COMMITMENT,
            "protocol_sha256": hashlib.sha256((HERE / "ELLIGATOR_PROTOCOL.md").read_bytes()).hexdigest(),
            "vector_checks": vector_counts, "torsion_generator_xy": [f"{v:064x}" for v in torsion],
            "reference_uniform_hex": [f"{value:064x}" for value in reference], "arms": arms}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed-file", type=Path, required=True)
    parser.add_argument("--direct-vectors", type=Path, required=True)
    parser.add_argument("--inverse-vectors", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    result = run(args.seed_file.read_bytes(), args.direct_vectors, args.inverse_vectors)
    data = (json.dumps(result, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n").encode()
    args.out.write_bytes(data)
    print(hashlib.sha256(data).hexdigest())


if __name__ == "__main__":
    main()
