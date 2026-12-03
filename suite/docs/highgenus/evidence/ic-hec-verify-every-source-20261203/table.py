#!/usr/bin/env python3
"""Markdown table of run.sh's output: per curve, the planted k from
`instance` (or the planted lattice run), the solve that took the targets
back, and the two `verify` checks.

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

off = rows.get("jacobi-g2-off-curve")
if off:
    code, secs, args, r = off
    print(f"Regression `jacobi-g2-off-curve` (`{args}`): exit {code}, "
          f"message `{r.get('message', r.get('status'))}`.\n")

print("| curve | source | field | N bits | planted k | solve | recovered | exit | s | verify k | verify k+1 |")
print("|:--|:--|:--|--:|--:|:--|--:|--:|--:|:--|:--|")
curves = []
for name in order:
    for suffix in ("-instance", "-planted"):
        if name.endswith(suffix):
            curves.append((name[: -len(suffix)], name))
for base, inst_name in curves:
    code, secs, args, inst = rows[inst_name]
    shape = inst.get("shape") or {}
    i = inst.get("instance") or {}
    k = i.get("planted_k")
    nbits = i.get("n_bits", (inst.get("group") or {}).get("n_bits"))
    solve = next((n for n in order if n.startswith(base + "-") and n.split("-")[-1] in ("run", "rho")), None)
    if solve:
        scode, ssecs, sargs, s = rows[solve]
        r = s.get("index_calculus") or s.get("rho") or {}
        got = r.get("recovered", f"error: {s.get('message', '?')}")
        how = solve[len(base) + 1:]
    else:
        scode, ssecs, got, how = code, secs, (inst.get("index_calculus") or {}).get("recovered"), "run (planted)"

    def ver(n):
        if n not in rows:
            return "—"
        c, _, _, v = rows[n]
        return f"{'holds' if v.get('verified') else 'fails'} (exit {c})"

    print(f"| `{base}` | {shape.get('source', '?')} | {shape.get('field', '?')[:24]} | {nbits} | {k} | {how} | "
          f"{got} | {scode} | {ssecs:.1f} | {ver(base + '-verify')} | {ver(base + '-verify-k+1')} |")
