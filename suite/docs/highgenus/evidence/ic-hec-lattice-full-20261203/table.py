#!/usr/bin/env python3
"""Markdown table of run.sh's output: per curve, the full-order run (h, N
and its factorization, planted k, how it was solved, group operations of
the solve and of the lattice phase), the supplied run's recovered k, and
the two verify checks.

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


def solve(v):
    for key in ("index_calculus", "rho"):
        s = v.get(key) or {}
        if s.get("recovered") is not None:
            return key, s
    return None, {}


print("| curve | model g / field | h | N | N factored | planted k | solved by | method group ops | lattice-phase group ops | s | supplied run: recovered | verify k | verify k+1 |")
print("|:--|:--|--:|--:|:--|--:|:--|--:|--:|--:|:--|:--|:--|")
for name in order:
    if not name.endswith("-full"):
        continue
    base = name[: -len("-full")]
    code, secs, args, v = rows[name]
    sh, g = v.get("shape") or {}, v.get("group") or {}
    key, s = solve(v)
    fac = " · ".join(f"{f['q']}^{f['e']}" if f["e"] > 1 else f"{f['q']}" for f in g.get("factorization") or []) or "prime"
    via = f"{key} ({s.get('via', 'direct')})" if key else f"error: {v.get('message')}"
    ophase = (g.get("order_phase") or {}).get("group_ops", "—")
    sup = rows.get(base + "-supplied")
    if sup:
        _, ssecs, _, w = sup
        sk, ss = solve(w)
        same = ss.get("recovered") == (v.get("instance") or {}).get("planted_k")
        got = f"{ss.get('recovered')} ({'= planted' if same else 'differs'}, {ssecs:.1f} s)"
    else:
        got = "—"

    def ver(n):
        if n not in rows:
            return "—"
        c, _, _, r = rows[n]
        return f"{'holds' if r.get('verified') else 'fails'} (exit {c})"

    print(f"| `{base}` | {sh.get('model')} g={sh.get('genus')} / {sh.get('field')} | {g.get('order')} | {g.get('n')} | {fac} | "
          f"{(v.get('instance') or {}).get('planted_k')} | {via} | {s.get('group_ops', '—')} | {ophase} | {secs:.1f} | {got} | "
          f"{ver(base + '-verify')} | {ver(base + '-verify-k+1')} |")

print()
for name in ("g2-f211-full-rho", "g2-f211-full-instance"):
    if name in rows:
        code, secs, args, v = rows[name]
        key, s = solve(v)
        what = f"{key} recovered {s.get('recovered')} ({s.get('via', 'direct')}), matches planted {s.get('matches_planted')}" if key else f"status {v.get('status')}: {v.get('note')}"
        print(f"- `{name}` (`{args}`): exit {code}, {what}.")
