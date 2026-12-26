#!/usr/bin/env python3
"""Pohlig-Hellman reports: per subproblem, the solver, group_ops_here and
the sub-run's own group_ops; then the method totals and group_ops_total.

Usage: ph_table.py <report.json> [<report.json> ...]
"""
import json
import sys

print("| report | method | q bits | solver | group_ops_here | sub-run group_ops |")
print("|:--|:--|--:|:--|--:|--:|")
totals = []
for path in sys.argv[1:]:
    v = json.load(open(path))
    for s in v["pohlig_hellman"]["subproblems"]:
        sub = (s.get("sub_run") or {}).get("group_ops", "—")
        print(f"| `{path}` | {s['for']} | {s['q_bits']} | {s['solver']} | {s['group_ops_here']} | {sub} |")
    totals.append((path, v["index_calculus"]["group_ops"], v["rho"]["group_ops"], v["group_ops_total"],
                   v["index_calculus"]["verified"], v["rho"]["verified"]))
print()
print("| report | index_calculus.group_ops | rho.group_ops | group_ops_total | verified (IC, rho) |")
print("|:--|--:|--:|--:|:--|")
for t in totals:
    print(f"| `{t[0]}` | {t[1]} | {t[2]} | {t[3]} | {t[4]}, {t[5]} |")
