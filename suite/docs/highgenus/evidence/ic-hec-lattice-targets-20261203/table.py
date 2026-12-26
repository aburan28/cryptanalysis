#!/usr/bin/env python3
"""Markdown table of run.sh's output: each `<name>-planted` run (planted k,
N, the order from the relation lattice) against the runs that took its
targets as --d1/--d2.

Usage: table.py <out dir>   (reads summary.tsv and <name>.json)
"""
import json
import sys
from pathlib import Path

out = Path(sys.argv[1])
rows = {}
order = []
for line in (out / "summary.tsv").read_text().splitlines():
    name, code, secs, args = line.split("\t", 3)
    rows[name] = (int(code), float(secs), args, json.loads((out / f"{name}.json").read_text()))
    order.append(name)


def planted_of(name):
    if name.startswith("g2-f211-full"):
        return "g2-f211-full-planted"
    if name.startswith("g2-f211"):
        return "g2-f211-planted"
    if name.startswith("pq-f103"):
        return "pq-f103-planted"
    return name.rsplit("-", 1)[0] + "-planted"


def short(src):
    if not src:
        return "—"
    for key, label in [("relation lattice", "lattice"), ("L-polynomial", "counted"),
                       ("baby-step", "bsgs")]:
        if src.startswith(key):
            return label
    return src[:20]


print("| run | curve | command | order source | h | N | planted k | recovered | via | exit | s | match |")
print("|:--|:--|:--|:--|--:|--:|--:|--:|:--|--:|--:|:--|")
for name in order:
    code, secs, args, r = rows[name]
    pl = rows[planted_of(name)][3]
    k = (pl.get("instance") or {}).get("planted_k")
    shape = r.get("shape") or {}
    curve = f"{shape.get('model', '?')} g={shape.get('genus', '?')} {shape.get('field', '?')}"
    cmd = args.split()[0]
    grp = r.get("group") or {}
    src = grp.get("order_source", r.get("order_source"))
    h = grp.get("order", r.get("order")) or "—"
    n = grp.get("n", (r.get("instance") or {}).get("n")) or "—"
    if cmd == "instance":
        got, via = "—", "—"
    else:
        sol = r.get("index_calculus") or r.get("rho") or {}
        got = sol.get("recovered", "—")
        via = ("pohlig-hellman" if sol.get("via") == "pohlig-hellman"
               else "rho" if r.get("index_calculus") is None else "index calculus")
    if code != 0:
        match = f"error: {r.get('message', '?')}"
    elif name.endswith("-planted") or cmd == "instance":
        match = f"status {r.get('status')}"
    elif got == k:
        match = "yes"
    else:
        match = f"no (verified {(r.get('index_calculus') or r.get('rho') or {}).get('verified')})"
    print(f"| `{name}` | {curve} | {cmd} | {short(src)} | {h} | {n} | {k if name == planted_of(name) or cmd != 'instance' else '—'} | {got} | {via} | {code} | {secs:.1f} | {match} |")
