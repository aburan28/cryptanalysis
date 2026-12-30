#!/usr/bin/env python3
"""Synthetic-only ECDSA ASA controls; never accepts external keys or signatures."""

from __future__ import annotations

import argparse
import hashlib
import hmac
import json
import math
from pathlib import Path

import numpy as np
from cryptography.hazmat.primitives import hashes
from cryptography.hazmat.primitives.asymmetric import ec, utils, x25519
from scipy.stats import chi2_contingency, ks_2samp


HERE = Path(__file__).resolve().parent
MESSAGE = b"synthetic identical-message ECDSA ASA control v1"
ORDER = {
    "secp256k1": int("FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141", 16),
    "P-256": int("FFFFFFFF00000000FFFFFFFFFFFFFFFFBCE6FAADA7179E84F3B9CAC2FC632551", 16),
}
CURVE = {"secp256k1": ec.SECP256K1(), "P-256": ec.SECP256R1()}


class Stream:
    def __init__(self, seed: bytes, domain: str):
        self.seed = seed
        self.domain = domain.encode("utf-8")
        self.counter = 0
        self.buffer = b""

    def take(self, size: int) -> bytes:
        while len(self.buffer) < size:
            label = b"klepto-asa-v1|" + self.domain + b"\0" + self.counter.to_bytes(8, "big")
            self.buffer += hmac.digest(self.seed, label, "sha256")
            self.counter += 1
        value, self.buffer = self.buffer[:size], self.buffer[size:]
        return value

    def scalar(self, order: int) -> int:
        while True:
            candidate = int.from_bytes(self.take(32), "big")
            if 1 <= candidate < order:
                return candidate


def rows_for_r(r: int) -> tuple[int, int]:
    rb = r.to_bytes(32, "big")
    return tuple(
        int.from_bytes(hashlib.sha256(b"row-v1" + bytes([j]) + rb).digest(), "big")
        for j in range(2)
    )


def hidden_bits(key: bytes, r: int) -> int:
    return hmac.digest(key, b"bit-v1" + r.to_bytes(32, "big"), "sha256")[0] & 3


def parity_pair(rows: tuple[int, int], d: int) -> int:
    return ((rows[0] & d).bit_count() & 1) | (((rows[1] & d).bit_count() & 1) << 1)


def solve_gf2(equations: list[tuple[int, int]]) -> tuple[int, int | None]:
    basis: dict[int, int] = {}
    rhs: dict[int, int] = {}
    for row, bit in equations:
        value = row
        while value:
            pivot = value.bit_length() - 1
            if pivot not in basis:
                basis[pivot], rhs[pivot] = value, bit
                break
            value ^= basis[pivot]
            bit ^= rhs[pivot]
        if value == 0 and bit:
            return len(basis), None
    if len(basis) != 256:
        return len(basis), None
    result = 0
    for pivot in sorted(basis):
        result |= (rhs[pivot] ^ ((basis[pivot] & result).bit_count() & 1)) << pivot
    return len(basis), result


def decode(signatures: list[dict[str, str]], key: bytes) -> tuple[int, int | None]:
    equations: list[tuple[int, int]] = []
    for signature in signatures:
        r = int(signature["r"], 16)
        rows = rows_for_r(r)
        bits = hidden_bits(key, r)
        equations.extend((row, (bits >> j) & 1) for j, row in enumerate(rows))
    return solve_gf2(equations)


def same_public(curve_name: str, candidate: int | None, expected: ec.EllipticCurvePublicKey) -> bool:
    if candidate is None or not 1 <= candidate < ORDER[curve_name]:
        return False
    got = ec.derive_private_key(candidate, CURVE[curve_name]).public_key().public_numbers()
    wanted = expected.public_numbers()
    return (got.x, got.y) == (wanted.x, wanted.y)


def setup(seed: bytes, curve_name: str):
    d = Stream(seed, f"signing/{curve_name}").scalar(ORDER[curve_name])
    public_key = ec.derive_private_key(d, CURVE[curve_name]).public_key()
    master = x25519.X25519PrivateKey.from_private_bytes(Stream(seed, f"master/{curve_name}").take(32))
    ephemeral = x25519.X25519PrivateKey.from_private_bytes(Stream(seed, f"ephemeral/{curve_name}").take(32))
    wrong = x25519.X25519PrivateKey.from_private_bytes(Stream(seed, f"wrong/{curve_name}").take(32))
    key = ephemeral.exchange(master.public_key())
    assert key == master.exchange(ephemeral.public_key())
    return d, public_key, master, ephemeral, wrong, key


def nonce_r(k: int, curve_name: str) -> int:
    return ec.derive_private_key(k, CURVE[curve_name]).public_key().public_numbers().x % ORDER[curve_name]


def component(seed: bytes, curve_name: str) -> dict:
    d, public_key, master, ephemeral, wrong, key = setup(seed, curve_name)
    order = ORDER[curve_name]
    z = int.from_bytes(hashlib.sha256(MESSAGE).digest(), "big")
    stream = Stream(seed, f"nonce/component/{curve_name}")
    signatures: list[dict[str, str]] = []
    attempts = 0
    while len(signatures) < 150:
        attempts += 1
        k = stream.scalar(order)
        r = nonce_r(k, curve_name)
        if r == 0 or hidden_bits(key, r) != parity_pair(rows_for_r(r), d):
            continue
        s = (pow(k, -1, order) * (z + r * d)) % order
        if s == 0:
            continue
        s = min(s, order - s)
        public_key.verify(utils.encode_dss_signature(r, s), MESSAGE, ec.ECDSA(hashes.SHA256()))
        signatures.append({"r": f"{r:064x}", "s": f"{s:064x}"})
    rank, recovered = decode(list(reversed(signatures)), master.exchange(ephemeral.public_key()))
    loss_rank, loss_recovered = decode(list(reversed(signatures[10:])), key)
    wrong_rank, wrong_recovered = decode(signatures, wrong.exchange(ephemeral.public_key()))
    numbers = public_key.public_numbers()
    return {
        "curve": curve_name,
        "public_key_xy": [f"{numbers.x:064x}", f"{numbers.y:064x}"],
        "master_public": master.public_key().public_bytes_raw().hex(),
        "ephemeral_public": ephemeral.public_key().public_bytes_raw().hex(),
        "message_hex": MESSAGE.hex(),
        "signatures": signatures,
        "valid_signature_count": len(signatures),
        "nonce_candidate_count": attempts,
        "rank": rank,
        "recovered_public_key": same_public(curve_name, recovered, public_key),
        "loss10_rank": loss_rank,
        "loss10_recovered_public_key": same_public(curve_name, loss_recovered, public_key),
        "wrong_master_rank": wrong_rank,
        "wrong_master_recovered_public_key": same_public(curve_name, wrong_recovered, public_key),
    }


def reset_bound() -> dict:
    q, remaining, forks = 256, 116, 512
    log2_false_positive = math.log2(math.comb(q, remaining)) + forks * math.log2(remaining / q)
    return {
        "bucket_count": q,
        "remaining_targets_after_first": remaining,
        "forks": forks,
        "fixed_schedule_pair_match_probability": 1.0,
        "honest_pair_match_probability_ideal": 1 / q,
        "urn_distinct_upper_bound": remaining,
        "honest_false_positive_log2_upper_bound_ideal": log2_false_positive,
    }


def distribution(seed: bytes) -> dict:
    curve_name = "secp256k1"
    d, _, _, _, _, key = setup(seed, curve_name)
    stream = Stream(seed, "nonce/distribution/secp256k1")
    honest: list[int] = []
    selected: list[int] = []
    attempts = 0
    while len(selected) < 4000:
        attempts += 1
        r = nonce_r(stream.scalar(ORDER[curve_name]), curve_name)
        if r == 0:
            continue
        if len(honest) < 4000:
            honest.append(r)
        if hidden_bits(key, r) == parity_pair(rows_for_r(r), d):
            selected.append(r)
    first = np.bincount([r % 32 for r in honest], minlength=32)
    second = np.bincount([r % 32 for r in selected], minlength=32)
    _, chi_p, _, _ = chi2_contingency(np.stack((first, second)))
    ks = ks_2samp([r / ORDER[curve_name] for r in honest], [r / ORDER[curve_name] for r in selected], method="asymp")
    return {
        "curve": curve_name,
        "samples_per_arm": 4000,
        "candidate_count_to_selected_threshold": attempts,
        "honest_r_hex": [f"{r:064x}" for r in honest],
        "selected_r_hex": [f"{r:064x}" for r in selected],
        "honest_mod32_counts": first.tolist(),
        "selected_mod32_counts": second.tolist(),
        "empirical_histogram_tv": float(0.5 * np.abs(first / 4000 - second / 4000).sum()),
        "chi_square_p": float(chi_p),
        "ks_d": float(ks.statistic),
        "ks_p": float(ks.pvalue),
    }


def run(seed: bytes) -> dict:
    manifest = json.loads((HERE / "MANIFEST.json").read_text())
    if len(seed) != 32 or hashlib.sha256(seed).hexdigest() != manifest["secret_seed_sha256"]:
        raise ValueError("withheld seed does not match frozen commitment")
    result = {
        "schema": "synthetic-asa-output-v1",
        "study_id": manifest["study_id"],
        "manifest_sha256": hashlib.sha256((HERE / "MANIFEST.json").read_bytes()).hexdigest(),
        "reset": reset_bound(),
        "components": [component(seed, name) for name in manifest["curve_arms"]],
        "distribution": distribution(seed),
    }
    return result


def canonical_json(value: dict) -> bytes:
    return (json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n").encode()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed-file", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    result = run(args.seed_file.read_bytes())
    data = canonical_json(result)
    args.out.write_bytes(data)
    print(hashlib.sha256(data).hexdigest())


if __name__ == "__main__":
    main()
