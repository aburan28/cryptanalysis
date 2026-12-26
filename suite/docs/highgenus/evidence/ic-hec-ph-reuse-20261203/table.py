#!/usr/bin/env python3
"""Before/after table of relation reuse in Pohlig-Hellman sub-runs.

Usage: table.py <before dir> <after dir>  (outputs of run.sh)

Per run: exit codes, the recovered logarithm against the planted one, the
index-calculus sub-runs (factor base, relations reused and new, group
operations, seconds), and the index calculus's group operations with the
order phase on both sides: before, the method total plus
group.order_phase.group_ops (the order phase was outside the method);
after, the method total, which charges the order phase when a sub-run
used its relations (index_calculus.order_phase_group_ops).
"""
import json
import sys
from pathlib import Path


def load(d, name):
    p = Path(d) / f"{name}.json"
    try:
        return json.loads(p.read_text())
    except Exception:
        return None


def codes(d):
    out = {}
    for line in (Path(d) / "summary.tsv").read_text().splitlines():
        f = line.split("\t")
        out[f[0]] = int(f[1])
    return out


def subs(r):
    return [s for s in (r.get("pohlig_hellman") or {}).get("subproblems", [])
            if s["solver"] == "index_calculus"]


def ic_with_order(r):
    ic = r.get("index_calculus") or {}
    ops = ic.get("group_ops") or 0
    op = ((r.get("group") or {}).get("order_phase") or {}).get("group_ops")
    charged = ic.get("order_phase_group_ops")
    if op is None:
        return ops, None
    if charged is None:  # before: the order phase was outside the method
        return ops + op, op
    return ops - charged + op, op  # after: the factor base's share aside


def recovered(r):
    ic = r.get("index_calculus") or {}
    k = ic.get("recovered")
    planted = (r.get("instance") or {}).get("planted_k")
    if k is None:
        return "none"
    if planted is None:
        return f"{k} (no planted k)"
    return "= planted" if ic.get("matches_planted") else f"{k} != planted {planted}"


def main():
    before, after = sys.argv[1], sys.argv[2]
    cb, ca = codes(before), codes(after)
    print("| run | exit (before / after) | recovered (before / after) | N factors > threshold | sub-runs (FB places; rows reused + new; group ops; s) before | after | index calculus + order phase, group ops (before → after) | seconds_total (before → after) |")
    print("|:--|:--|:--|:--|:--|:--|:--|:--|")
    for name in cb:
        b, a = load(before, name), load(after, name)
        if b is None or a is None:
            print(f"| `{name}` | {cb.get(name)} / {ca.get(name)} | — | — | — | — | — | — |")
            continue
        sb, sa = subs(b), subs(a)

        def fmt(ss):
            out = []
            for s in ss:
                d = s["sub_run"]
                reused = d.get("reused_relations") or 0
                new = (d.get("relations") or 0) - reused
                out.append(f"q {s['q_bits']} bits: {d['factor_base']}; {reused} + {new}; {d['group_ops']}; {d['seconds']:.1f}")
            return "<br>".join(out) or "—"
        icb, opb = ic_with_order(b)
        ica, opa = ic_with_order(a)
        same_op = "" if opb == opa else f" (order phase {opb} vs {opa})"
        print(f"| `{name}` | {cb[name]} / {ca[name]} | {recovered(b)} / {recovered(a)} | {len(sb)} | {fmt(sb)} | {fmt(sa)} | {icb} → {ica}{same_op} | {b['seconds_total']:.1f} → {a['seconds_total']:.1f} |")


main()
