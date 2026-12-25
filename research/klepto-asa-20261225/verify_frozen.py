#!/usr/bin/env python3
"""Regenerate the frozen synthetic transcript and cross-check it independently."""

import hashlib
import hmac
import json
import math
from pathlib import Path

import numpy as np
from cryptography.hazmat.primitives import hashes
from cryptography.hazmat.primitives.asymmetric import ec, utils, x25519
from scipy.stats import chi2_contingency, ks_2samp


BASE = Path(__file__).resolve().parent
ORDERS = {
    "secp256k1": int("FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141", 16),
    "P-256": int("FFFFFFFF00000000FFFFFFFFFFFFFFFFBCE6FAADA7179E84F3B9CAC2FC632551", 16),
}
CURVES = {"secp256k1": ec.SECP256K1(), "P-256": ec.SECP256R1()}


def derived_bytes(seed: bytes, label: str) -> bytes:
    data = b"klepto-asa-v1|" + label.encode() + b"\0" + (0).to_bytes(8, "big")
    return hmac.new(seed, data, hashlib.sha256).digest()


def equations(signatures, key):
    for sig in signatures:
        rbytes = bytes.fromhex(sig["r"])
        bits = hmac.new(key, b"bit-v1" + rbytes, hashlib.sha256).digest()[0] & 3
        for j in range(2):
            row = int.from_bytes(hashlib.sha256(b"row-v1" + bytes([j]) + rbytes).digest(), "big")
            yield row, (bits >> j) & 1


def independent_elimination(rows):
    """Low-pivot elimination, distinct from the study's high-pivot solver."""
    pivots = {}
    values = {}
    for row, bit in rows:
        while row:
            pivot = (row & -row).bit_length() - 1
            if pivot not in pivots:
                pivots[pivot], values[pivot] = row, bit
                break
            row ^= pivots[pivot]
            bit ^= values[pivot]
        if row == 0 and bit:
            return len(pivots), None
    if len(pivots) != 256:
        return len(pivots), None
    answer = 0
    for pivot in sorted(pivots, reverse=True):
        residual = values[pivot] ^ ((pivots[pivot] & answer).bit_count() & 1)
        answer |= residual << pivot
    return len(pivots), answer


def matches_public(name, value, public):
    if value is None or not 1 <= value < ORDERS[name]:
        return False
    actual = ec.derive_private_key(value, CURVES[name]).public_key().public_numbers()
    expected = public.public_numbers()
    return (actual.x, actual.y) == (expected.x, expected.y)


def main():
    manifest_bytes = (BASE / "MANIFEST.json").read_bytes()
    manifest = json.loads(manifest_bytes)
    reveal = json.loads((BASE / "REVEAL.json").read_text())
    seed = bytes.fromhex(reveal["seed_hex"])
    assert len(seed) == 32 and hashlib.sha256(seed).hexdigest() == manifest["secret_seed_sha256"]
    from study import Stream, canonical_json, hidden_bits, nonce_r, parity_pair, rows_for_r, run

    data = canonical_json(run(seed))
    local_output = BASE / "RESULT_FROZEN.json"
    if local_output.exists():
        assert local_output.read_bytes() == data
    digest = hashlib.sha256(data).hexdigest()
    assert digest == (BASE / "OUTPUT_ROOT.txt").read_text().split()[0]
    assert digest == reveal["output_sha256"]
    report = json.loads(data)
    assert report["manifest_sha256"] == hashlib.sha256(manifest_bytes).hexdigest()
    assert report["reset"]["honest_false_positive_log2_upper_bound_ideal"] == (
        math.log2(math.comb(256, 116)) + 512 * math.log2(116 / 256)
    )

    checked = 0
    controls = []
    nonce_controls = []
    for arm in report["components"]:
        name = arm["curve"]
        x, y = (int(v, 16) for v in arm["public_key_xy"])
        public = ec.EllipticCurvePublicNumbers(x, y, CURVES[name]).public_key()
        message = bytes.fromhex(arm["message_hex"])
        for sig in arm["signatures"]:
            r, s = int(sig["r"], 16), int(sig["s"], 16)
            assert 1 <= r < ORDERS[name] and 1 <= s <= ORDERS[name] // 2
            public.verify(utils.encode_dss_signature(r, s), message, ec.ECDSA(hashes.SHA256()))
            checked += 1
        master = x25519.X25519PrivateKey.from_private_bytes(derived_bytes(seed, f"master/{name}"))
        wrong = x25519.X25519PrivateKey.from_private_bytes(derived_bytes(seed, f"wrong/{name}"))
        ephemeral = x25519.X25519PublicKey.from_public_bytes(bytes.fromhex(arm["ephemeral_public"]))
        assert master.public_key().public_bytes_raw().hex() == arm["master_public"]
        key = master.exchange(ephemeral)
        rank, answer = independent_elimination(equations(list(reversed(arm["signatures"])), key))
        lost_rank, lost_answer = independent_elimination(equations(list(reversed(arm["signatures"][10:])), key))
        _, wrong_answer = independent_elimination(equations(arm["signatures"], wrong.exchange(ephemeral)))
        assert rank == lost_rank == 256
        assert matches_public(name, answer, public) and matches_public(name, lost_answer, public)
        assert not matches_public(name, wrong_answer, public)
        controls.append(name)

        # Post-reveal correctness replay: compare the sampled nonce with the
        # nonce reconstructed by an owner who knows the recovered signing key.
        order = ORDERS[name]
        z = int.from_bytes(hashlib.sha256(message).digest(), "big")
        stream = Stream(seed, f"nonce/component/{name}")
        holder_point = ec.derive_private_key(3, CURVES[name]).public_key()
        attempts = same_sign = negated = 0
        for sig in arm["signatures"]:
            while True:
                attempts += 1
                assert attempts <= arm["nonce_candidate_count"]
                k = stream.scalar(order)
                r = nonce_r(k, name)
                if r == 0 or hidden_bits(key, r) != parity_pair(rows_for_r(r), answer):
                    continue
                raw_s = (pow(k, -1, order) * (z + r * answer)) % order
                if raw_s == 0:
                    continue
                s = min(raw_s, order - raw_s)
                assert (r, s) == (int(sig["r"], 16), int(sig["s"], 16))
                k_hat = ((z + r * answer) * pow(s, -1, order)) % order
                assert k_hat in (k, order - k)
                assert nonce_r(k_hat, name) == r
                owner_dh = ec.derive_private_key(k_hat, CURVES[name]).exchange(ec.ECDH(), holder_point)
                signer_dh = ec.derive_private_key(k, CURVES[name]).exchange(ec.ECDH(), holder_point)
                assert owner_dh == signer_dh
                same_sign += k_hat == k
                negated += k_hat == order - k
                break
        assert attempts == arm["nonce_candidate_count"]
        nonce_controls.append({"curve": name, "same_sign": same_sign, "negated": negated,
                               "dh_x_matches": same_sign + negated})

    dist = report["distribution"]
    first = [int(v, 16) for v in dist["honest_r_hex"]]
    second = [int(v, 16) for v in dist["selected_r_hex"]]
    assert len(first) == len(second) == 4000
    counts0 = np.bincount([v % 32 for v in first], minlength=32)
    counts1 = np.bincount([v % 32 for v in second], minlength=32)
    assert counts0.tolist() == dist["honest_mod32_counts"]
    assert counts1.tolist() == dist["selected_mod32_counts"]
    _, chi_p, _, _ = chi2_contingency(np.stack((counts0, counts1)))
    ks = ks_2samp([v / ORDERS["secp256k1"] for v in first], [v / ORDERS["secp256k1"] for v in second], method="asymp")
    assert abs(chi_p - dist["chi_square_p"]) < 1e-14
    assert abs(ks.pvalue - dist["ks_p"]) < 1e-14
    print(json.dumps({"synthetic_signature_library_checks": checked, "independent_low_pivot_controls": controls,
                      "nonce_transparency_controls": nonce_controls, "frozen_sha256": digest}, sort_keys=True))


if __name__ == "__main__":
    main()
