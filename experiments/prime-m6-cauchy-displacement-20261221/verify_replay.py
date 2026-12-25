#!/usr/bin/env python3
"""Check the frozen initial/corrected transcript relation, without rerunning the producer."""
from hashlib import sha256
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PIN = {
    "raw.txt": "f11402eb5b929dc38d79d79a56b2f007dd5209959fbb0e80b9100be5e7e267ed",
    "raw-corrected.txt": "cfddff51102a0b109e80df1eb004c0199c38deb5d5698fb450e259d91d9d8b7f",
}
NEW = {"collision_infty", "collision_double", "collision_hzero", "collision_false"}


def rows(name):
    data = (ROOT / name).read_bytes()
    assert sha256(data).hexdigest() == PIN[name], name
    out = []
    for line in data.decode().splitlines():
        parts = line.split()
        out.append((parts[0], dict(part.split("=", 1) for part in parts[1:])))
    return out


def main():
    before = rows("raw.txt")
    after = rows("raw-corrected.txt")
    assert len(before) == len(after) == 201
    targets = summaries = curves = 0
    for (a_kind, a), (b_kind, b) in zip(before, after):
        assert a_kind == b_kind
        assert a == {key: value for key, value in b.items() if key not in NEW}
        if a_kind == "target":
            targets += 1
            assert int(b["rank_n"]) == 4
            assert int(b["rank_h"]) == int(b["B"])
        elif a_kind == "summary":
            summaries += 1
            assert int(b["rank_n_min"]) == int(b["rank_n_max"]) == 4
            assert int(b["rank_h_min"]) == int(b["rank_h_max"]) == int(b["B"])
            assert int(b["hzeros"]) >= int(b["true_hits"])
            assert int(b["collision_hzero"]) >= int(b["collision_false"])
            assert float(b["candidate_B_hits_proxy_ms"]) > float(b["direct_B_hits_proxy_ms"])
        elif a_kind == "curve":
            curves += 1
        else:
            raise AssertionError(a_kind)
    assert (targets, summaries, curves) == (192, 6, 3)
    print("replay: 201/201 old rows equal; 192 target ranks and six cost comparisons pass")


if __name__ == "__main__":
    main()
