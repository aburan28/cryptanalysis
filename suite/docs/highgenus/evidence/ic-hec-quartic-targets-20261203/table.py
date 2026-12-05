#!/usr/bin/env python3
"""Markdown table of run.sh's output: each `<name>-instance` (planted k,
base point, the targets' degrees) against the runs that took its targets.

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


def instance_of(name):
    if name.startswith("f103-custom") or name.startswith("f103-other"):
        return "f103-custom-instance"
    if name.startswith("f103-given"):
        return "f103-given-instance"
    return name.rsplit("-", 1)[0] + "-instance"


def seed_of(args):
    a = args.split()
    return a[a.index("--seed") + 1] if "--seed" in a else "default"


print("| run | field | seed | base point | deg u (d1, d2) | planted k (instance) | recovered | N | exit | s | match |")
print("|:--|:--|:--|:--|:--|--:|--:|--:|--:|--:|:--|")
for name in order:
    if name.endswith("-instance"):
        continue
    code, secs, args, r = rows[name]
    inst = rows[instance_of(name)][3]
    ii = inst.get("instance") or {}
    deg = lambda d: len(((ii.get(d) or {}).get("mumford") or {}).get("u", [None])) - 1
    k = ii.get("planted_k")
    ic = r.get("index_calculus") or {}
    got = ic.get("recovered")
    shape = r.get("shape") or {}
    bp = (shape.get("base_point") or {}).get("arg", "—")
    given = "--base-point" in args
    n = (r.get("group") or {}).get("n", "—")
    if code != 0:
        match = f"error: {r.get('message', '?')}"
    elif k is not None and got == k:
        match = "yes"
    else:
        match = f"no (verified {ic.get('verified')})"
    print(
        f"| `{name}` | {shape.get('field', '?')} | {seed_of(args)} | "
        f"`{bp}`{' (given)' if given else ''} | {deg('d1')}, {deg('d2')} | {k} | {got} | {n} | "
        f"{code} | {secs:.1f} | {match} |"
    )
