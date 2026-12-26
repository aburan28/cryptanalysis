#!/usr/bin/env python3
"""The four rows whose bound changed, old bound against new bound, both on
the after binary (workspace goal item 29). Usage: bound_band.py
<oldbound dir> <after dir>. The index calculus in additions (products /
c_J), plus the native work outside them (linear algebra mulmods mod N and
the order phase's mulmods modulo its CRT primes) priced at 0, 0.1 and 1 GAE
each (AGENTS.md §5a); the two bounds are ranked only where the order holds
across that band. Local checks, not benchmark records. [pcc:unverified]"""
import json
import sys
from pathlib import Path

PAIRS = [("g10-f11-b3", "g10-f11"), ("g24-f3-b7", "g24-f3"),
         ("g20-f7-b3", "g20-f7"), ("g24-f5-b4", "g24-f5")]


def cost(r):
    fo = r["field_ops"]
    adds = fo["index_calculus"]["mul"] / fo["c_j"]["add_mul"]
    native = (r["linear_algebra"]["stats"]["mulmods"]
              + r["index_calculus"]["order_phase_mulmods"])
    return adds, native, [adds + c * native for c in (0.0, 0.1, 1.0)]


def main():
    old_dir, new_dir = Path(sys.argv[1]), Path(sys.argv[2])
    print("| curve | B old → new | IC in additions | native mulmods "
          "| new / old at 0 / 0.1 / 1 GAE per mulmod | order holds across band "
          "| seconds_total old → new | same instance at the old bound |")
    print("|:--|:--|:--|:--|:--|:--|:--|:--|")
    for old_name, new_name in PAIRS:
        o = json.loads((old_dir / f"{old_name}.json").read_text())
        n = json.loads((new_dir / f"{new_name}.json").read_text())
        before = json.loads((new_dir.parent / "out-before" / f"{new_name}.json").read_text())
        same = all(o[s][k] == before[s][k] for s, k in
                   (("instance", "planted_k"), ("group", "order"), ("index_calculus", "recovered")))
        ao, no, co = cost(o)
        an, nn, cn = cost(n)
        ratios = [b / a for a, b in zip(co, cn)]
        if all(x < 1 for x in ratios):
            holds = "yes: new bound cheaper"
        elif all(x > 1 for x in ratios):
            holds = "yes: old bound cheaper"
        else:
            holds = "no: not ranked"
        print(f"| `{new_name}` | {o['plan']['bound']} → {n['plan']['bound']} "
              f"| {ao:,.0f} → {an:,.0f} | {no:,} → {nn:,} "
              f"| {' / '.join(f'{x:.2f}' for x in ratios)} | {holds} "
              f"| {o['seconds_total']:.1f} → {n['seconds_total']:.1f} "
              f"| {'yes' if same else 'NO'} |".replace(",", " "))


if __name__ == "__main__":
    main()
