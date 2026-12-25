#!/usr/bin/env python3
"""Before/after table of the relation-lattice order phase (workspace goal
item 29). Usage: table.py <before dir> <after dir>. Reads each arm's
summary.tsv and <name>.json; prints Markdown. Local checks, not benchmark
records. [pcc:unverified]"""
import json
import sys
from pathlib import Path


def load(d):
    rows = {}
    for line in (Path(d) / "summary.tsv").read_text().splitlines():
        name, code, secs, *_ = line.split("\t")
        rep = json.loads((Path(d) / f"{name}.json").read_text())
        rows[name] = (int(code), float(secs), rep)
    return rows


def bound(r):
    # A Pohlig-Hellman report has no plan of its own ("—"); its places
    # column shows the factor base its sub-runs reused.
    b = (r.get("plan") or {}).get("bound")
    return "—" if b is None else b


def fmt(x):
    return f"{x:,}".replace(",", " ")


def main():
    before, after = load(sys.argv[1]), load(sys.argv[2])
    print("| run | B | places | order phase s | order phase group ops "
          "| IC + order phase group ops | IC products | seconds_total "
          "| after: relations / minors / checks s | after: mulmods "
          "| checks + by negation | same instance |")
    print("|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|")
    for name, (code_a, _, a) in after.items():
        code_b, _, b = before[name]
        opb, opa = b["group"]["order_phase"], a["group"]["order_phase"]
        icb, ica = b["index_calculus"], a["index_calculus"]
        ok = all(
            x["status"] == "complete" and x["index_calculus"]["matches_planted"]
            for x in (a, b)
        ) and code_a == code_b == 0
        parts = opa["seconds_by_part"]
        same = (
            a["instance"]["planted_k"] == b["instance"]["planted_k"]
            and a["group"]["order"] == b["group"]["order"]
            and a["group"]["n"] == b["group"]["n"]
        )
        new_fb = bound(a) != bound(b) or opa["columns"] != opb["columns"]
        prod_b = b["field_ops"]["index_calculus"]["mul"]
        prod_a = a["field_ops"]["index_calculus"]["mul"]
        print(
            f"| `{name}`{'' if ok else ' (FAILED)'} | {bound(b)} → {bound(a)} "
            f"| {opb['columns']} → {opa['columns']} "
            f"| {opb['seconds']:.1f} → {opa['seconds']:.1f} "
            f"| {fmt(opb['group_ops'])} → {fmt(opa['group_ops'])} "
            f"| {fmt(icb['group_ops'])} → {fmt(ica['group_ops'])} "
            f"| {prod_b / 1e9:.2f}·10⁹ → {prod_a / 1e9:.2f}·10⁹ "
            f"| {b['seconds_total']:.1f} → {a['seconds_total']:.1f} "
            f"| {parts['relations']:.2f} / {parts['minors']:.2f} / {parts['annihilation_checks']:.2f} "
            f"| {opa['mulmods']['total'] / 1e6:.1f}·10⁶ "
            f"| {opa['annihilation_checks']} + {opa['annihilation_by_negation']} "
            f"| {'yes' if same else 'no (new bound)' if new_fb else 'NO'} |"
        )
    tot_b = sum(r[2]["seconds_total"] for r in before.values())
    tot_a = sum(r[2]["seconds_total"] for r in after.values())
    print()
    print(f"Sum of seconds_total over the {len(after)} runs: {tot_b:.1f} → {tot_a:.1f}.")


if __name__ == "__main__":
    main()
