#!/usr/bin/env python3
"""Synthetic-only parameterized ECDSA and abstract byte-channel diagnostic."""

from __future__ import annotations

import argparse
import hashlib
import hmac
import json
from pathlib import Path

import numpy as np
from cryptography.hazmat.primitives import hashes
from cryptography.hazmat.primitives.asymmetric import ec, utils, x25519
from scipy.stats import chi2_contingency, ks_2samp


HERE = Path(__file__).resolve().parent
ORDER = int("FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141", 16)
P25519 = (1 << 255) - 19
REPRESENTATIVES = (P25519 + 1) // 2
MESSAGE = b"synthetic parameterized ECDSA ASA diagnostic v1"
COMMITMENT = "b3c5b00f72461dd91013de66ddcc6e6d593ae46488741c829cd8cd498096ef89"
N_SIGNATURES = 1024
N_BYTES = 4096


class Stream:
    def __init__(self, seed: bytes, domain: str):
        self.seed = seed
        self.domain = domain.encode()
        self.count = 0
        self.buffer = b""

    def take(self, size: int) -> bytes:
        while len(self.buffer) < size:
            label = b"challenger-v1|" + self.domain + b"\0" + self.count.to_bytes(8, "big")
            self.buffer += hmac.digest(self.seed, label, "sha256")
            self.count += 1
        result, self.buffer = self.buffer[:size], self.buffer[size:]
        return result

    def scalar(self) -> int:
        while True:
            candidate = int.from_bytes(self.take(32), "big")
            if 1 <= candidate < ORDER:
                return candidate

    def representative(self) -> int:
        while True:
            candidate = int.from_bytes(self.take(32), "big") & ((1 << 254) - 1)
            if candidate < REPRESENTATIVES:
                return candidate


def nonce_r(k: int) -> int:
    return ec.derive_private_key(k, ec.SECP256K1()).public_key().public_numbers().x % ORDER


def selector_bits(key: bytes, r: int, b: int, signing_scalar: int) -> int:
    raw = r.to_bytes(32, "big")
    hidden = hmac.digest(key, b"hidden-challenger-v1" + raw, "sha256")[0] & ((1 << b) - 1)
    parity = 0
    for j in range(b):
        row = int.from_bytes(hashlib.sha256(b"row-challenger-v1" + bytes([j]) + raw).digest(), "big")
        parity |= ((row & signing_scalar).bit_count() & 1) << j
    return hidden ^ parity


def sample_signatures(seed: bytes, domain: str, b: int | None, key: bytes, public,
                      signing_scalar: int) -> dict:
    stream = Stream(seed, domain)
    digest = int.from_bytes(hashlib.sha256(MESSAGE).digest(), "big")
    accepted: list[int] = []
    attempts = 0
    while len(accepted) < N_SIGNATURES:
        k = stream.scalar()
        attempts += 1
        r = nonce_r(k)
        if r == 0 or (b is not None and selector_bits(key, r, b, signing_scalar) != 0):
            continue
        s = (pow(k, -1, ORDER) * (digest + r * signing_scalar)) % ORDER
        if s == 0:
            continue
        s = min(s, ORDER - s)
        public.verify(utils.encode_dss_signature(r, s), MESSAGE, ec.ECDSA(hashes.SHA256()))
        accepted.append(r)
    return {"candidate_count": attempts, "r_hex": [f"{v:064x}" for v in accepted],
            "library_verified_signatures": len(accepted)}


def compare(first: list[int], second: list[int], modulus: int, bins: int) -> dict:
    first_counts = np.bincount([value % bins for value in first], minlength=bins)
    second_counts = np.bincount([value % bins for value in second], minlength=bins)
    _, chi_p, _, _ = chi2_contingency(np.stack((first_counts, second_counts)))
    ks = ks_2samp([value / modulus for value in first],
                   [value / modulus for value in second], method="asymp")
    return {"first_counts": first_counts.tolist(), "second_counts": second_counts.tolist(),
            "empirical_histogram_tv": float(0.5 * np.abs(first_counts / len(first) - second_counts / len(second)).sum()),
            "chi_square_p": float(chi_p), "ks_d": float(ks.statistic), "ks_p": float(ks.pvalue)}


def compare_top_two(first: list[int], second: list[int]) -> dict:
    counts0 = np.bincount([v >> 254 for v in first], minlength=4)
    counts1 = np.bincount([v >> 254 for v in second], minlength=4)
    _, chi_p, _, _ = chi2_contingency(np.stack((counts0, counts1)))
    ks = ks_2samp([v / (1 << 256) for v in first],
                   [v / (1 << 256) for v in second], method="asymp")
    return {"first_counts": counts0.tolist(), "second_counts": counts1.tolist(),
            "empirical_histogram_tv": float(0.5 * np.abs(counts0 / len(first) - counts1 / len(second)).sum()),
            "chi_square_p": float(chi_p), "ks_d": float(ks.statistic), "ks_p": float(ks.pvalue)}


def batch_length(b: int) -> int:
    failure = 1.0
    length = 0
    while N_SIGNATURES * failure > 2 ** -40:
        length += 1
        failure *= 1 - 2 ** -b
    return length


def holm(p_values: list[float]) -> list[float]:
    result = [0.0] * len(p_values)
    previous = 0.0
    for i, index in enumerate(sorted(range(len(p_values)), key=lambda j: p_values[j])):
        previous = min(1.0, max(previous, (len(p_values) - i) * p_values[index]))
        result[index] = previous
    return result


def run(seed: bytes) -> dict:
    if len(seed) != 32 or hashlib.sha256(seed).hexdigest() != COMMITMENT:
        raise ValueError("seed does not match precommitted SHA-256")
    signing_scalar = Stream(seed, "signing").scalar()
    public = ec.derive_private_key(signing_scalar, ec.SECP256K1()).public_key()
    master = x25519.X25519PrivateKey.from_private_bytes(Stream(seed, "master").take(32))
    ephemeral = x25519.X25519PrivateKey.from_private_bytes(Stream(seed, "ephemeral").take(32))
    key = master.exchange(ephemeral.public_key())
    assert key == ephemeral.exchange(master.public_key())

    honest = sample_signatures(seed, "honest", None, key, public, signing_scalar)
    honest_r = [int(v, 16) for v in honest["r_hex"]]
    arms = []
    p_values = []
    for b in (1, 2, 4):
        arm = sample_signatures(seed, f"selected/{b}", b, key, public, signing_scalar)
        stats = compare(honest_r, [int(v, 16) for v in arm["r_hex"]], ORDER, 32)
        p_values.extend((stats["chi_square_p"], stats["ks_p"]))
        fixed = batch_length(b)
        arms.append({"b": b, **arm, "diagnostic": stats,
                     "ideal_timing_tv": 1 - 2 ** -b, "fixed_batch_length": fixed,
                     "fixed_batch_scalar_multiplications": N_SIGNATURES * fixed,
                     "hnp_lattice_margin": "not_applicable_no_known_nonce_interval_or_bits"})
    adjusted = holm(p_values)
    for i, arm in enumerate(arms):
        arm["diagnostic"]["holm_chi_square_p"] = adjusted[2 * i]
        arm["diagnostic"]["holm_ks_p"] = adjusted[2 * i + 1]

    uniform_stream = Stream(seed, "uniform/bytes")
    raw_stream = Stream(seed, "raw/representatives")
    flat_stream = Stream(seed, "flat/representatives")
    pad_stream = Stream(seed, "flat/padding")
    uniform = [int.from_bytes(uniform_stream.take(32), "big") for _ in range(N_BYTES)]
    raw = [raw_stream.representative() for _ in range(N_BYTES)]
    flat = [4 * flat_stream.representative() + (pad_stream.take(1)[0] & 3) for _ in range(N_BYTES)]
    return {"schema": "synthetic-parameterized-challenger-v1", "seed_sha256": COMMITMENT,
            "protocol_sha256": hashlib.sha256((HERE / "CHALLENGER_PROTOCOL.md").read_bytes()).hexdigest(),
            "signatures_per_arm": N_SIGNATURES, "honest": honest, "selected": arms,
            "byte_channel": {"samples_per_arm": N_BYTES, "uniform_hex": [f"{v:064x}" for v in uniform],
                             "raw_hex": [f"{v:064x}" for v in raw],
                             "flat_hex": [f"{v:064x}" for v in flat],
                             "raw_vs_uniform": compare_top_two(uniform, raw),
                             "flat_vs_uniform": compare_top_two(uniform, flat),
                             "exact_raw_tv": "3/4+9/2^256", "exact_flat_tv": "36/2^256",
                             "model_note": "abstract byte-channel, not an Elligator2 point transport"}}


def canonical_json(value: dict) -> bytes:
    return (json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n").encode()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed-file", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    data = canonical_json(run(args.seed_file.read_bytes()))
    args.out.write_bytes(data)
    print(hashlib.sha256(data).hexdigest())


if __name__ == "__main__":
    main()
