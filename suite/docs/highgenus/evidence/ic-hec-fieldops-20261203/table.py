#!/usr/bin/env python3
"""Markdown tables of run.sh's output directory: field operations per run,
the sweep rows in additions-equivalent, and the supplied-target round trips.

Usage: table.py <out dir>   (reads summary.tsv and <name>.json)
"""
import json
import sys
from pathlib import Path


def fmt(x, digits=0):
    if x is None:
        return "—"
    if isinstance(x, float):
        return f"{x:,.{digits}f}".replace(",", " ")
    return f"{x:,}".replace(",", " ")


out = Path(sys.argv[1])
runs, sweeps, targets = [], [], {}
for line in (out / "summary.tsv").read_text().splitlines():
    name, code, secs, args = line.split("\t", 3)
    r = json.loads((out / f"{name}.json").read_text())
    op = r.get("operation")
    if name.startswith("target-"):
        targets[name] = (code, r)
    elif op == "hec-sweep":
        sweeps.append((name, r))
    elif op in ("hec-run", "hec-rho"):
        runs.append((name, r))

print("### Field operations per run\n")
print(
    "| run | curve | status | c_J products / inversions per addition "
    "| IC group ops | IC F_q products | IC in additions | rho group ops "
    "| rho F_q products | rho in additions |"
)
print("|:--|:--|:--|--:|--:|--:|--:|--:|--:|--:|")
for name, r in runs:
    s = r.get("shape", {})
    f = r.get("field_ops") or {}
    cj = f.get("c_j") or {}
    rho = r.get("rho") or {}
    print(
        "| `{}` | {} g={} {} | {} | {} / {} | {} | {} | {} | {} | {} | {} |".format(
            name,
            s.get("model", "?"),
            s.get("genus", "?"),
            s.get("field", "?"),
            r.get("status", "?"),
            fmt(cj.get("add_mul"), 1),
            fmt(cj.get("add_inv"), 1),
            fmt((r.get("index_calculus") or {}).get("group_ops")),
            fmt((f.get("index_calculus") or {}).get("mul")),
            fmt(f.get("index_calculus_in_additions")),
            fmt(rho.get("group_ops")),
            fmt((rho.get("field_ops") or {}).get("mul")),
            fmt(f.get("rho_in_additions")),
        )
    )

for name, r in sweeps:
    print(f"\n### Sweep `{name}`\n")
    print(
        "| model | g | field | source | N bits | c_J | IC group ops | IC in additions "
        "| rho group ops | rho in additions |"
    )
    print("|:--|--:|:--|:--|--:|--:|--:|--:|--:|--:|")
    for row in r["rows"]:
        print(
            "| {} | {} | {} | {} | {} | {} | {} | {} | {} | {} |".format(
                row["model"],
                row["genus"],
                row.get("field", "—"),
                row.get("source", "—"),
                row.get("n_bits", "—"),
                fmt(row.get("c_j_add_mul"), 1),
                fmt(row.get("ic_group_ops")),
                fmt(row.get("ic_in_additions")),
                fmt(row.get("rho_group_ops")),
                fmt(row.get("rho_in_additions")),
            )
        )

if targets:
    print("\n### Supplied targets (item 20)\n")
    print("| curve | N | planted k (instance) | recovered (run, no k) | exit | match |")
    print("|:--|--:|--:|--:|--:|:--|")
    for name in sorted(n for n in targets if n.endswith("-instance")):
        base = name[: -len("-instance")]
        _, inst = targets[name]
        code, run = targets.get(base + "-run", ("—", {}))
        k = (inst.get("instance") or {}).get("planted_k")
        got = (run.get("index_calculus") or {}).get("recovered")
        print(
            "| {} | {} | {} | {} | {} | {} |".format(
                base[len("target-") :],
                (inst.get("instance") or {}).get("n"),
                k,
                got,
                code,
                "yes" if k is not None and k == got else "no",
            )
        )
