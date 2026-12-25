#!/usr/bin/env python3
"""c_J against the walk: products per group operation of rho's walk
(rho.field_ops.mul / rho.group_ops, the same on both binaries) and the
c_J of each binary (products per addition and per doubling).

Usage: walk_table.py <before dir> <after dir>
"""
import json
import sys
from pathlib import Path

b, a = Path(sys.argv[1]), Path(sys.argv[2])
print("| curve | walk products / op | c_J add before | c_J add after | c_J double before | c_J double after | same walk |")
print("|:--|--:|--:|--:|--:|--:|:--|")
for line in (b / "summary.tsv").read_text().splitlines():
    name = line.split("\t")[0]
    vb = json.loads((b / f"{name}.json").read_text())
    va = json.loads((a / f"{name}.json").read_text())
    rb, ra = vb["rho"], va["rho"]
    per = rb["field_ops"]["mul"] / rb["group_ops"]
    same = (rb["recovered"], rb["group_ops"], rb["field_ops"]["mul"]) == (ra["recovered"], ra["group_ops"], ra["field_ops"]["mul"])
    cb, ca = vb["field_ops"]["c_j"], va["field_ops"]["c_j"]

    def rel(x):
        return f"{x:.0f} ({100 * (x - per) / per:+.0f}%)"

    print(f"| `{name}` | {per:.0f} | {rel(cb['add_mul'])} | {rel(ca['add_mul'])} | {cb['double_mul']:.0f} | {ca['double_mul']:.0f} | {'yes' if same else 'NO'} |")
