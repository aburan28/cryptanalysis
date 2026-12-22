#!/usr/bin/env python3
"""Freeze corrected field-sized affine-hash streams; no curve arithmetic."""

import argparse
import hashlib
import secrets
from pathlib import Path

FIELDS = (2027, 8087, 32003, 131111)
H_BY_FIELD = {2027: 4057, 8087: 16183, 32003: 64007, 131111: 262231}
REPLICATES = 8
SLOTS = 6


def draw(master: bytes, domain: str, index: int, modulus: int) -> int:
    limit = (1 << 64) // modulus * modulus
    counter = 0
    while True:
        message = (master + b"\x00" + domain.encode("ascii") + b"\x00"
                   + index.to_bytes(8, "big") + counter.to_bytes(8, "big"))
        value = int.from_bytes(hashlib.sha256(message).digest()[:8], "big")
        if value < limit:
            return value % modulus
        counter += 1


def manifest(master: bytes) -> str:
    lines = [
        "schema m6-hashed-btn-seeds-v2",
        f"master_sha256 {master.hex()}",
        "hash_prime_rule first_FactorDB_P_in_[2p+1,4p)_per_field",
        "sha256_stream master||00||ascii(domain)||00||u64be(index)||u64be(rejection_counter)",
        "sha256_extract first_8_bytes_big_endian_rejection_modulus",
        "curve_prng splitmix64_2014_wrapping_u64",
        "replicates 8",
        "slots 6",
    ]
    for p in FIELDS:
        h = H_BY_FIELD[p]
        seeds = [draw(master, f"{domain}/{p}", 0, 1 << 64)
                 for domain in ("curve", "target", "generator")]
        lines.append(f"field {p} {h} " + " ".join(map(str, seeds)))
        for rep in range(REPLICATES):
            source = draw(master, f"source/{p}/{rep}", 0, 1 << 64)
            params = []
            for slot in range(SLOTS):
                alpha = 1 + draw(master, f"alpha/{p}/{rep}/{slot}", 0, h - 1)
                beta = draw(master, f"beta/{p}/{rep}/{slot}", 0, h)
                params.extend((alpha, beta))
            lines.append(f"rep {p} {rep} {source} " + " ".join(map(str, params)))
    return "\n".join(lines) + "\n"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--master-hex", help="Replay an existing public master")
    ap.add_argument("--out", type=Path, default=Path(__file__).with_name("SEED_MANIFEST_v2.txt"))
    args = ap.parse_args()
    master = bytes.fromhex(args.master_hex) if args.master_hex else secrets.token_bytes(32)
    if len(master) != 32:
        ap.error("master must be 32 bytes")
    args.out.write_text(manifest(master))
    print(args.out)


if __name__ == "__main__":
    main()
