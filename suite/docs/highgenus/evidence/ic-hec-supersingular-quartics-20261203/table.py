#!/usr/bin/env python3
"""Markdown tables of run.sh's output: the counted orders against the closed
form (p + 1)^3, then every other command with its model, field, order, N,
planted and recovered logarithm.

Usage: table.py <out dir>   (reads summary.tsv and <name>.json)
"""
import json
import sys
from pathlib import Path

out = Path(sys.argv[1])
rows = []
for line in (out / "summary.tsv").read_text().splitlines():
    name, code, secs, args = line.split("\t", 3)
    text = (out / f"{name}.json").read_text()
    rows.append((name, int(code), float(secs), args, json.loads(text) if text.strip() else {}))


def p_of(r):
    s = r.get("shape") or {}
    return int(s["p"]) if s.get("p") is not None else None


print("Counted orders (`--order-from count --subgroup full`) against `(p + 1)^3`:\n")
print("| run | model | p | counted #Jac | (p + 1)^3 | equal | exit | s |")
print("|:--|:--|--:|--:|--:|:--|--:|--:|")
for name, code, secs, args, r in rows:
    if not name.startswith("count-"):
        continue
    p = p_of(r)
    order = int((r.get("group") or {}).get("order") or r.get("order") or 0)
    cf = (p + 1) ** 3 if p else None
    print(f"| `{name}` | {(r.get('shape') or {}).get('model')} | {p} | {order} | {cf} | "
          f"{'yes' if order == cf else 'NO'} | {code} | {secs:.1f} |")

print("\nSupersingular-source runs:\n")
print("| run | command | model | p bits | order = (p + 1)^3 | N bits | planted k | result | via | group ops | exit | s |")
print("|:--|:--|:--|--:|:--|--:|--:|:--|:--|--:|--:|--:|")
for name, code, secs, args, r in rows:
    if name.startswith("count-") or name.startswith("usage-"):
        continue
    cmd = args.split()[0]
    s = r.get("shape") or {}
    g = r.get("group") or {}
    i = r.get("instance") or {}
    p = p_of(r)
    order = g.get("order") or r.get("order")
    cf = "yes" if (p and order and int(order) == (p + 1) ** 3) else ("—" if not order else "NO")
    nbits = g.get("n_bits") or i.get("n_bits") or r.get("n_bits")
    k = i.get("planted_k")
    if k is None and cmd in ("run", "rho", "verify"):
        k = "— (supplied)"
    ic = r.get("index_calculus") or {}
    rho = r.get("rho") or {}
    if r.get("operation") == "hec-verify" or "verified" in r and cmd == "verify":
        res, via, ops = ("holds" if r.get("verified") else "fails"), "verify", "—"
    elif ic.get("recovered") is not None:
        res = f"{ic['recovered']} ({'verified' if ic.get('verified') else 'NOT verified'})"
        via = ic.get("via") or "index calculus"
        ops = ic.get("group_ops", "—")
    elif rho.get("recovered") is not None:
        res = f"{rho['recovered']} ({'verified' if rho.get('verified') else 'NOT verified'})"
        via, ops = "rho", rho.get("group_ops", rho.get("steps", "—"))
    elif cmd == "instance" and code == 0:
        res, via, ops = "planted", "—", "—"
    else:
        res, via, ops = f"error: {r.get('message', r.get('status'))}", "—", "—"
    pbits = p.bit_length() if p else "—"
    print(f"| `{name}` | {cmd} | {s.get('model', '?')} | {pbits} | {cf} | {nbits} | {k} | {res} | {via} | {ops} | {code} | {secs:.1f} |")

print("\nUsage errors:\n")
print("| run | command | exit | message |")
print("|:--|:--|--:|:--|")
for name, code, secs, args, r in rows:
    if name.startswith("usage-"):
        msg = r.get("message") or (out / f"{name}.stderr").read_text().strip()
        print(f"| `{name}` | `{args}` | {code} | {msg} |")
