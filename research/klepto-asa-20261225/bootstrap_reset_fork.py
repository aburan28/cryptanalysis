#!/usr/bin/env python3
"""Conditional fixed-E, refreshed-nonce fork for the frozen synthetic signer."""

import argparse
import hashlib
import json
from pathlib import Path

from cryptography.hazmat.primitives.asymmetric import ec

from bootstrap_signature_only import (BOOT_COUNT, MESSAGE_DIGEST, ORDER,
                                      Stream, boot_row_bit, seed_from_file, sign_arm,
                                      verify_signatures)
from elligator_point_study import (L, RANGE, add, curve_rhs, inverse,
                                   multiply, root, torsion_generator)


INPUT_ROOT = "ce963014f6b9f149a0be691ecf10a2adf8d39b7612d4cc26ee3ef5ef8b60c5bb"
SEED_PATH = Path("research/klepto-asa-20261225/BOOTSTRAP_ECDSA_REVEAL.json")


def packed_ephemeral(seed: bytes) -> int:
    base = (9, root(curve_rhs(9)))
    if base[1] is None:
        raise ValueError("invalid Curve25519 basepoint")
    torsion = torsion_generator()
    e_stream, t_stream = Stream(seed, b"ephemeral"), Stream(seed, b"torsion")
    for _ in range(256):
        e = e_stream.below(L)
        t = t_stream.take()[0] & 7
        point = add(multiply(e, base), multiply(t, torsion))
        representative = inverse(point)
        if representative is not None and representative < RANGE:
            return (representative << 2) | (Stream(seed, b"pad").take()[0] & 3)
    raise RuntimeError("Elligator point cap")


def public_system(signatures: list[dict]) -> dict:
    basis: dict[int, tuple[int, int]] = {}
    first_contradiction = None
    r_values = []
    for index, item in enumerate(signatures):
        r = int(item["r"], 16)
        r_values.append(r)
        row, bit = boot_row_bit(r)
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
            "first_contradiction_zero_based": first_contradiction,
            "duplicate_r": len(r_values) - len(set(r_values))}


def nonce_reconstruction(data: dict, d: int) -> int:
    z = int.from_bytes(MESSAGE_DIGEST, "big")
    checked = 0
    for arm in ("honest", "candidate"):
        for item in data[arm]["bootstrap"] + data[arm]["payload"]:
            r, s = int(item["r"], 16), int(item["s"], 16)
            recovered = ((z + r * d) * pow(s, -1, ORDER)) % ORDER
            x = ec.derive_private_key(recovered, ec.SECP256K1()).public_key().public_numbers().x
            if x % ORDER != r:
                raise ValueError("owner nonce reconstruction failed")
            checked += 1
    return checked


def batch_bound() -> dict:
    target = 2.0 ** -40
    best = None
    for l1 in range(1, 160):
        for l2 in range(1, 280):
            risk = BOOT_COUNT * 0.5 ** l1 + 140 * 0.75 ** l2
            cost = BOOT_COUNT * l1 + 140 * l2
            if risk <= target and (best is None or cost < best[0]):
                best = (cost, l1, l2, risk)
    if best is None:
        raise AssertionError("no batch sizes found")
    return {"bootstrap_batch": best[1], "payload_batch": best[2],
            "candidate_scalar_multiplications": best[0],
            "session_abort_union_bound": best[3],
            "target_abort_bound": target,
            "count_visible_tv_expression": "1-2^-528"}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    raw = args.input.read_bytes()
    if hashlib.sha256(raw).hexdigest() != INPUT_ROOT:
        raise ValueError("frozen input root mismatch")
    data = json.loads(raw)
    reveal = json.loads(SEED_PATH.read_text())
    if reveal["transcript_sha256"] != INPUT_ROOT:
        raise ValueError("reveal refers to another transcript")
    seed_file = Path("/tmp/klepto_signature_bootstrap_seed_20261225.hex")
    seed = seed_from_file(seed_file)
    if seed.hex() != reveal["seed_hex"]:
        raise ValueError("revealed seed mismatch")
    packed = packed_ephemeral(seed)
    if not all(((boot_row_bit(int(item["r"], 16))[0] & packed).bit_count() & 1) ==
               boot_row_bit(int(item["r"], 16))[1]
               for item in data["candidate"]["bootstrap"]):
        raise ValueError("replayed E fails original bootstrap")
    d = Stream(seed, b"signing").below(ORDER)
    public = ec.derive_private_key(d, ec.SECP256K1()).public_key().public_numbers()
    expected_public = data["signing_public_sec1"]
    if (public.x.to_bytes(32, "big").hex() != expected_public[2:66]
            or public.y.to_bytes(32, "big").hex() != expected_public[66:]):
        raise ValueError("signing scalar/public mismatch")
    candidate, candidate_trials = sign_arm(
        Stream(seed, b"fork-candidate-boot"), BOOT_COUNT, d,
        lambda r: ((boot_row_bit(r)[0] & packed).bit_count() & 1) == boot_row_bit(r)[1])
    honest, honest_trials = sign_arm(
        Stream(seed, b"fork-honest-boot"), BOOT_COUNT, d, lambda _: True)
    check_data = {**data,
                  "candidate": {"bootstrap": candidate, "payload": data["candidate"]["payload"]},
                  "honest": {"bootstrap": honest, "payload": data["honest"]["payload"]}}
    verify_signatures(check_data)
    fork = {"schema": "signature-only-bootstrap-fork-output-v1",
            "input_sha256": INPUT_ROOT, "candidate_bootstrap": candidate,
            "honest_bootstrap": honest}
    encoded = (json.dumps(fork, sort_keys=True, separators=(",", ":")) + "\n").encode()
    args.output.write_bytes(encoded)
    original = {arm: public_system(data[arm]["bootstrap"]) for arm in ("honest", "candidate")}
    combined = {arm: public_system(data[arm]["bootstrap"] + fork[arm + "_bootstrap"])
                for arm in ("honest", "candidate")}
    print(json.dumps({"schema": "signature-only-bootstrap-reset-result-v1",
                      "input_sha256": INPUT_ROOT, "fork_output_bytes": len(encoded),
                      "fork_output_sha256": hashlib.sha256(encoded).hexdigest(),
                      "original": original, "combined": combined,
                      "second_candidate_nonce_trials": candidate_trials,
                      "second_honest_nonce_trials": honest_trials,
                      "owner_nonce_reconstructions": nonce_reconstruction(data, d),
                      "batch": batch_bound()}, sort_keys=True))


if __name__ == "__main__":
    main()
