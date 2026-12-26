#!/usr/bin/env python3
"""Check whether a GC word permits a specified 32-bit modular difference."""

import argparse
import json
from pathlib import Path

MASKS = {"?": 15, "-": 9, "x": 6, "0": 1, "1": 8, "u": 4, "n": 2}
DELTA = 0x27F42515


def compatible(symbols, delta):
    """Exact carry-state DP for y = x + delta (mod 2^32)."""
    assert len(symbols) == 32
    carries = {0}
    for bit, symbol in enumerate(reversed(symbols)):
        allowed = MASKS.get(symbol)
        if allowed is None:
            allowed = int(symbol, 16)
        next_carries = set()
        d = (delta >> bit) & 1
        for carry in carries:
            for x in (0, 1):
                total = x + d + carry
                y = total & 1
                if allowed & (1 << (x + 2 * y)):
                    next_carries.add(total >> 1)
        if not next_carries:
            return False, bit
        carries = next_carries
    return True, None


def rows(characteristic):
    result = {}
    for line in characteristic.splitlines():
        tokens = line.split()
        if tokens and tokens[0].lstrip("-").isdigit() and int(tokens[0]) >= 0:
            result[int(tokens[0])] = tokens[1:4]
    return result


def test_compatible():
    assert compatible("-" * 32, 0) == (True, None)
    assert compatible("-" * 32, DELTA) == (False, 0)
    assert compatible("?" * 31 + "x", DELTA)[0]
    assert compatible("?" * 32, -DELTA & 0xFFFFFFFF)[0]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("jsonl", type=Path)
    parser.add_argument("--label", default="target_14")
    args = parser.parse_args()
    test_compatible()
    selected = [json.loads(line) for line in args.jsonl.read_text().splitlines()
                if json.loads(line)["label"] == args.label]
    assert len(selected) == 1
    fields = rows(selected[0]["final_characteristic"])
    targets = [("W4", fields[4][2], DELTA),
               ("W12", fields[12][2], -DELTA & 0xFFFFFFFF),
               ("W13", fields[13][2], -DELTA & 0xFFFFFFFF),
               ("A5", fields[5][0], DELTA),
               ("E9", fields[9][1], DELTA)]
    print(json.dumps({name: {"compatible": ok, "first_refuted_bit": bit}
                      for name, symbols, diff in targets
                      for ok, bit in [compatible(symbols, diff)]}, sort_keys=True))


if __name__ == "__main__":
    main()
