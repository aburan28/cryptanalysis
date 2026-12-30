#!/usr/bin/env python3
"""Replay the frozen Elligator point sample and cross-check with a Montgomery ladder."""

import argparse
import hashlib
import json
from pathlib import Path

from elligator_point_study import L, N, P, SEED_COMMITMENT, direct, run


BASE = Path(__file__).resolve().parent
A24 = 121665


def ladder_is_identity(scalar: int, u: int) -> bool:
    """Independent x-only scalar multiplication, following the RFC 7748 ladder."""
    x1 = u
    x2, z2 = 1, 0
    x3, z3 = u, 1
    swap = 0
    for t in range(scalar.bit_length() - 1, -1, -1):
        bit = (scalar >> t) & 1
        swap ^= bit
        if swap:
            x2, x3 = x3, x2
            z2, z3 = z3, z2
        swap = bit
        a = (x2 + z2) % P
        aa = a * a % P
        b = (x2 - z2) % P
        bb = b * b % P
        e = (aa - bb) % P
        c = (x3 + z3) % P
        d = (x3 - z3) % P
        da = d * a % P
        cb = c * b % P
        x3 = (da + cb) ** 2 % P
        z3 = x1 * ((da - cb) ** 2) % P
        x2 = aa * bb % P
        z2 = e * (aa + A24 * e) % P
    if swap:
        x2, x3 = x3, x2
        z2, z3 = z3, z2
    return z2 == 0


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--direct-vectors", type=Path, required=True)
    parser.add_argument("--inverse-vectors", type=Path, required=True)
    args = parser.parse_args()
    reveal = json.loads((BASE / "ELLIGATOR_REVEAL.json").read_text())
    seed = bytes.fromhex(reveal["seed_hex"])
    assert len(seed) == 32 and hashlib.sha256(seed).hexdigest() == SEED_COMMITMENT
    report = run(seed, args.direct_vectors, args.inverse_vectors)
    data = (json.dumps(report, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n").encode()
    digest = hashlib.sha256(data).hexdigest()
    assert digest == reveal["output_sha256"] == (BASE / "ELLIGATOR_OUTPUT_ROOT.txt").read_text().split()[0]
    assert report["vector_checks"] == {"direct": 257, "inverse": 545}
    counts = {}
    for name, arm in report["arms"].items():
        values = [int(value, 16) for value in arm["padded_hex"]]
        assert len(values) == N
        subgroup = 0
        for value in values:
            point = direct(value // 4)
            assert point is not None
            subgroup += ladder_is_identity(L, point[0])
        assert subgroup == arm["subgroup_pass_count"]
        counts[name] = subgroup
    assert report["arms"]["torsion_mixed_x25519"]["dh_checks"] == N
    print(json.dumps({"frozen_sha256": digest, "ladder_subgroup_counts": counts,
                      "mixed_x25519_dh_checks": N}, sort_keys=True))


if __name__ == "__main__":
    main()
