#!/usr/bin/env python3
"""Index calculus against rho on the AGENTS.md §5a band (workspace goal item
29). Usage: band_table.py <band dir>. The additions are products / c_J on
each curve. The native work outside them is the linear algebra's
multiplications mod N and the order phase's multiplications modulo its
CRT primes, priced at 0, 0.1 and 1 GAE each; rho has none counted. Two
arms are ranked only where the order holds across the band. Local checks,
not benchmark records. [pcc:unverified]"""
import json
import sys
from pathlib import Path


def main():
    d = Path(sys.argv[1])
    print("| run | N bits | IC in additions | LA mulmods | order-phase mulmods "
          "| IC at 0 / 0.1 / 1 GAE per mulmod | rho in additions "
          "| IC / rho at 0 / 0.1 / 1 | order holds across band |")
    print("|:--|--:|--:|--:|--:|:--|--:|:--|:--|")
    for line in (d / "summary.tsv").read_text().splitlines():
        name, code, *_ = line.split("\t")
        r = json.loads((d / f"{name}.json").read_text())
        ic, rho, fo = r["index_calculus"], r["rho"], r["field_ops"]
        k, n = int(r["instance"]["planted_k"]), int(r["group"]["n"])
        ok = (code == "0" and r["status"] == "complete" and ic["matches_planted"]
              and rho and rho["verified"] and int(rho["recovered"]) == k % n)
        la = ((r.get("linear_algebra") or {}).get("stats") or {}).get("mulmods") or 0
        op = ic.get("order_phase_mulmods") or 0
        ica, rhoa = fo["index_calculus_in_additions"], fo["rho_in_additions"]
        ics = [ica + c * (la + op) for c in (0.0, 0.1, 1.0)]
        ratios = [x / rhoa for x in ics]
        if all(x > 1 for x in ratios):
            holds = "yes: IC above rho"
        elif all(x < 1 for x in ratios):
            holds = "yes: IC below rho"
        else:
            holds = "no: not ranked"
        print(f"| `{name}`{'' if ok else ' (FAILED)'} | {r['group']['n_bits']} | {ica:,.0f} "
              f"| {la:,} | {op:,} | {' / '.join(f'{x:,.0f}' for x in ics)} "
              f"| {rhoa:,.0f} | {' / '.join(f'{x:.2f}' for x in ratios)} | {holds} |"
              .replace(",", " "))


if __name__ == "__main__":
    main()
