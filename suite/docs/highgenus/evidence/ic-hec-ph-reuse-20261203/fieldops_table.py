#!/usr/bin/env python3
"""Field operations of Pohlig-Hellman reports (item 28).

Usage: fieldops_table.py <dir>  (run.sh then fieldops.sh outputs)

Checks per report: each method's products are the sum of its digits'
field_ops_here (plus field_ops.order_phase for the index calculus on a
relation-lattice curve whose sub-runs used it); each digit covers its
sub-run's own count; total covers both methods. Then the index calculus
and rho in additions (products / c_J), and, where both ran, the
linear algebra (multiplications mod q, not in the additions) priced at
0, 0.1 and 1 GAE per multiplication (the section 5a band).
"""
import json
import sys
from pathlib import Path


def fmt(x):
    return f"{x:,.0f}".replace(",", " ")


d = Path(sys.argv[1])
rows, bands = [], []
for p in sorted(d.glob("*.json")):
    r = json.loads(p.read_text())
    f = r.get("field_ops")
    ph = r.get("pohlig_hellman")
    if not f or not ph:
        continue
    subs = ph["subproblems"]
    ok = True
    for m in ("index_calculus", "rho"):
        if f.get(m) is None:
            continue
        s = sum(x["field_ops_here"]["mul"] for x in subs if x["for"] == m)
        if m == "index_calculus" and r[m].get("order_phase_group_ops"):
            s += f["order_phase"]["mul"]
        ok &= s == f[m]["mul"]
    for x in subs:
        sub = (x.get("sub_run") or {}).get("field_ops") or {}
        if sub:
            ok &= x["field_ops_here"]["mul"] >= sub["mul"]
    ok &= f["total"]["mul"] >= sum((f.get(m) or {}).get("mul", 0) for m in ("index_calculus", "rho"))
    order = (f.get("order_phase") or {}).get("mul")
    ic = r["index_calculus"]
    rows.append(
        f"| `{p.stem}` | {r['group']['n_bits']} | {fmt(f['c_j']['add_mul'])} | "
        f"{fmt(f['index_calculus']['mul'])} | {fmt(order) if order is not None else '—'} | "
        f"{fmt(f['index_calculus_in_additions'])} | {fmt(ic['linear_algebra_mulmods'])} | "
        f"{fmt(f['rho_in_additions']) if f.get('rho_in_additions') else '—'} | {'yes' if ok else 'NO'} |"
    )
    if f.get("rho_in_additions"):
        ica, la, rho = f["index_calculus_in_additions"], ic["linear_algebra_mulmods"], f["rho_in_additions"]
        priced = [ica + w * la for w in (0, 0.1, 1)]
        ratios = [x / rho for x in priced]
        below = [x < 1 for x in ratios]
        holds = "yes: IC below rho" if all(below) else ("yes: IC above rho" if not any(below) else "no")
        bands.append(
            f"| `{p.stem}` | {r['group']['n_bits']} | {fmt(ica)} | {fmt(la)} | "
            + " / ".join(fmt(x) for x in priced)
            + f" | {fmt(rho)} | " + " / ".join(f"{x:.2f}" for x in ratios) + f" | {holds} |"
        )
print("| run | N bits | c_J (products per addition) | IC products | of which order phase | IC in additions | LA mulmods | rho in additions | counts add up |")
print("|:--|--:|--:|--:|--:|--:|--:|--:|:--|")
print("\n".join(rows))
print()
print("| run | N bits | IC in additions | LA mulmods | IC at 0 / 0.1 / 1 GAE per mulmod | rho in additions | IC / rho at 0 / 0.1 / 1 | order holds across band |")
print("|:--|--:|--:|--:|:--|--:|:--|:--|")
print("\n".join(bands))
