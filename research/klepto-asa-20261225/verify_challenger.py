#!/usr/bin/env python3
"""Replay the revealed synthetic challenger and check the frozen output root."""

import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.stats import chi2_contingency, ks_2samp

from challenger_bench import COMMITMENT, N_BYTES, N_SIGNATURES, ORDER, REPRESENTATIVES, canonical_json, run


BASE = Path(__file__).resolve().parent


def check_pair(first: list[int], second: list[int], modulus: int, bins: int, stored: dict) -> None:
    if bins == 4:
        count0 = np.bincount([value >> 254 for value in first], minlength=4)
        count1 = np.bincount([value >> 254 for value in second], minlength=4)
    else:
        count0 = np.bincount([value % bins for value in first], minlength=bins)
        count1 = np.bincount([value % bins for value in second], minlength=bins)
    _, chi_p, _, _ = chi2_contingency(np.stack((count0, count1)))
    ks = ks_2samp([v / modulus for v in first], [v / modulus for v in second], method="asymp")
    assert count0.tolist() == stored["first_counts"]
    assert count1.tolist() == stored["second_counts"]
    assert abs(chi_p - stored["chi_square_p"]) < 1e-14
    assert abs(ks.statistic - stored["ks_d"]) < 1e-14
    assert abs(ks.pvalue - stored["ks_p"]) < 1e-14
    tv = 0.5 * np.abs(count0 / len(first) - count1 / len(second)).sum()
    assert abs(tv - stored["empirical_histogram_tv"]) < 1e-14


def main() -> None:
    reveal = json.loads((BASE / "CHALLENGER_REVEAL.json").read_text())
    seed = bytes.fromhex(reveal["seed_hex"])
    assert len(seed) == 32 and hashlib.sha256(seed).hexdigest() == COMMITMENT
    output = canonical_json(run(seed))
    digest = hashlib.sha256(output).hexdigest()
    assert digest == reveal["output_sha256"] == (BASE / "CHALLENGER_OUTPUT_ROOT.txt").read_text().split()[0]
    report = json.loads(output)
    assert report["protocol_sha256"] == hashlib.sha256((BASE / "CHALLENGER_PROTOCOL.md").read_bytes()).hexdigest()
    assert report["signatures_per_arm"] == N_SIGNATURES
    honest = [int(value, 16) for value in report["honest"]["r_hex"]]
    assert len(honest) == N_SIGNATURES
    checks = report["honest"]["library_verified_signatures"]
    for arm in report["selected"]:
        values = [int(value, 16) for value in arm["r_hex"]]
        assert len(values) == N_SIGNATURES
        check_pair(honest, values, ORDER, 32, arm["diagnostic"])
        checks += arm["library_verified_signatures"]
    channel = report["byte_channel"]
    uniform = [int(value, 16) for value in channel["uniform_hex"]]
    raw = [int(value, 16) for value in channel["raw_hex"]]
    flat = [int(value, 16) for value in channel["flat_hex"]]
    assert len(uniform) == len(raw) == len(flat) == N_BYTES
    assert all(0 <= value < REPRESENTATIVES for value in raw)
    assert all(0 <= value < 4 * REPRESENTATIVES for value in flat)
    check_pair(uniform, raw, 1 << 256, 4, channel["raw_vs_uniform"])
    check_pair(uniform, flat, 1 << 256, 4, channel["flat_vs_uniform"])
    print(json.dumps({"synthetic_signature_library_checks": checks, "frozen_sha256": digest,
                      "arms": [arm["b"] for arm in report["selected"]]}, sort_keys=True))


if __name__ == "__main__":
    main()
