#!/usr/bin/env python3
"""Before/after table of run.sh's two arms: c_J (products per addition and
doubling, inversions per addition), the calibration's seconds, the run's
seconds, and whether everything the method computes agrees (recovered
logarithm, group operations and field products of the index calculus and
rho). For Pohlig-Hellman runs, group_ops_total too.

Usage: table.py <before dir> <after dir>
"""
import json
import sys
from pathlib import Path

before, after = Path(sys.argv[1]), Path(sys.argv[2])


def load(d):
    rows = {}
    for line in (d / "summary.tsv").read_text().splitlines():
        name, code, secs, args = line.split("\t", 3)
        rows[name] = (int(code), float(secs), args, json.loads((d / f"{name}.json").read_text()))
    return rows


B, A = load(before), load(after)


def method(v):
    out = {}
    for key in ("index_calculus", "rho"):
        s = v.get(key) or {}
        if s:
            out[key] = (s.get("recovered"), s.get("verified"), s.get("group_ops"),
                        (s.get("field_ops") or {}).get("mul"))
    fo = v.get("field_ops") or {}
    for ph in ("factor_base", "relations", "replay"):
        if fo.get(ph):
            out["fo_" + ph] = fo[ph].get("mul")
    return out


def cj(v):
    c = (v.get("field_ops") or {}).get("c_j") or {}
    return c


print("| run | c_J add (before → after) | c_J double | add inv | calibration s | run s | method agrees | group_ops_total |")
print("|:--|:--|:--|:--|:--|:--|:--|:--|")
for name in B:
    cb, sb, args, vb = B[name]
    ca, sa, _, va = A[name]
    jb, ja = cj(vb), cj(va)

    def pair(k, fmt="{:.0f}"):
        x, y = jb.get(k), ja.get(k)
        if x is None or y is None:
            return "—"
        if x == y:
            return fmt.format(x) + " (same)"
        return f"{fmt.format(x)} → {fmt.format(y)} ({100 * (y - x) / x:+.1f}%)"

    secs = f"{jb.get('seconds', 0):.2f} → {ja.get('seconds', 0):.2f}" if jb else "—"
    run_s = f"{vb.get('seconds_total', 0):.2f} → {va.get('seconds_total', 0):.2f}"
    agree = "yes" if method(vb) == method(va) and cb == ca else f"NO ({method(vb)} vs {method(va)})"
    gt = "—"
    if vb.get("group_ops_total") is not None or va.get("group_ops_total") is not None:
        gt = f"{vb.get('group_ops_total')} → {va.get('group_ops_total')}"
    print(f"| `{name}` | {pair('add_mul')} | {pair('double_mul')} | {pair('add_inv', '{:.1f}')} | {secs} | {run_s} | {agree} | {gt} |")
