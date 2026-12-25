#!/usr/bin/env python3
"""The BSGS gate study (gate.sh) as a table: for each random curve, what
`--order-from bsgs` found (unique order, ambiguous, skipped by the product
cap, or no search), the interval width over q^g, and whether `auto` skipped
the search (the gate or the product cap) or ran it. [pcc:unverified]
Usage: gate_table.py <gate out dir> [<later out dir> ...]; a cell in a later
directory replaces the same cell in an earlier one. Writes table.json and
table.md next to the script."""
import json, re, sys, os, collections
outs = sys.argv[1:]
ok = re.compile(r"order by BSGS: counts over F_\{q\^d\}, d <= (\d+); interval width (\d+); (\d+) class\(es\); (\d+) group operations.*?; ([0-9.]+)s\]")
# The study binary's note has no "counts over" part; the final one has.
amb = re.compile(r"BSGS order not unique \((.*?)\);(?: counts over F_\{q\^d\}, d <= (\d+);)? interval width (\d+); (\d+) group operations counted by the engine; ([0-9.]+)s")
skip = re.compile(r"BSGS skipped: counts over F_\{q\^d\}, d <= (\d+), leave an interval predicted (\d+) wide, above 2\*q\^g")
cap = re.compile(r"BSGS skipped: counts over F_\{q\^d\}, d <= (\d+), leave an interval predicted (\d+) wide; its (\d+) group operations at c_J = (\d+) products each are ([0-9.e+]+) field products, above 2\^31")
rows = []
times = {}
where = {}
for out in outs:
    seen = {}
    for line in open(os.path.join(out, "summary.tsv")):
        model, g, p, s, of, tag, code, sec = line.rstrip("\n").split("\t")
        seen.setdefault(tag, {})[of] = (int(code), float(sec))
    for tag, arms in seen.items():
        # A later directory replaces an arm it has; one that has only the
        # `auto` arm (the rerun) keeps the earlier `bsgs` arm.
        if len(arms) == 2 or (tag, "bsgs") in times:
            for of, t in arms.items():
                times[(tag, of)] = t
                where[(tag, of)] = out
tags = sorted({t for t, _ in where})
for tag in tags:
    model, g, p, s = re.match(r"(.*)-g(\d+)-p(\d+)-s(\d+)$", tag).groups()
    g, p = int(g), int(p)
    def load(of):
        try:
            return json.load(open(os.path.join(where[(tag, of)], f"{tag}-{of}.json")))
        except Exception:
            return None
    vb, va = load("bsgs"), load("auto")
    # A refused curve (a group with no prime subgroup of 8 bits, say).
    err_b = vb.get("message") if vb and "shape" not in vb else None
    err_a = va.get("message") if va and "shape" not in va else None
    if err_b: vb = None
    if err_a: va = None
    cb, sb = times.get((tag, "bsgs"), (None, None))
    ca, sa = times.get((tag, "auto"), (None, None))
    db = vb["shape"]["curve"] if vb else ""
    da = va["shape"]["curve"] if va else ""
    if vb and (m := ok.search(db)):
        bsgs, width = "unique", int(m.group(2))
    elif vb and (m := amb.search(db)):
        bsgs, width = "ambiguous", int(m.group(3))
    elif vb and (m := cap.search(db)):
        bsgs, width = "skipped (product cap)", None
    elif err_b:
        bsgs, width = "refused: " + err_b.split(" in a class")[0].split(":")[0], None
    elif vb is None:
        bsgs, width = f"exit {cb}", None
    else:
        bsgs, width = "not run", None
    src_a = va.get("order_source") if va else None
    if va and skip.search(da):
        auto = "skipped (gate)"
    elif va and cap.search(da):
        auto = "skipped (product cap)"
    elif va and src_a and src_a.startswith("L-polynomial"):
        auto = "counted"
    elif va and src_a and src_a.startswith("baby-step"):
        auto = "BSGS unique"
    elif va and amb.search(da):
        auto = "BSGS ambiguous"
    elif err_a:
        auto = "refused: " + err_a.split(" in a class")[0].split(":")[0]
    elif va is None:
        auto = f"exit {ca}"
    else:
        auto = "lattice (no BSGS)"
    qg = p ** g
    rows.append(dict(model=model, g=g, p=p, seed=int(s), part_bsgs=where[(tag, "bsgs")],
                     part_auto=where[(tag, "auto")], bsgs=bsgs, width=width,
                     ratio=(width / qg if width else None), auto=auto,
                     sec_bsgs=sb, sec_auto=sa))
here = os.path.dirname(os.path.abspath(__file__))
json.dump(rows, open(os.path.join(here, "table.json"), "w"), indent=1)
md = open(os.path.join(here, "table.md"), "w")
print_ = print
def print(*a, **k):
    print_(*a, **k)
    print_(*a, **k, file=md)
# Summary: outcome of the forced search against the gate's decision.
c = collections.Counter((r["bsgs"], r["auto"]) for r in rows)
print("| `--order-from bsgs` | `auto` | curves |")
print("|:--|:--|--:|")
for (b, a), n in sorted(c.items()):
    if b.startswith("refused: usage"):
        b = a = "refused: not a genus of the model"
    print(f"| {b} | {a} | {n} |")
lost = [r for r in rows if r["bsgs"] == "unique" and r["auto"] == "skipped (gate)"]
print(f"\nunique orders the gate skips: {len(lost)}")
top = sorted((r for r in rows if r["bsgs"] == "unique" and r["ratio"]), key=lambda r: -r["ratio"])[:5]
print("largest width/q^g with a unique order:")
for r in top:
    print("  ", {k: r[k] for k in ["model", "g", "p", "seed", "width", "ratio", "auto"]})
for r in lost:
    print("  ", r)
u = [r["ratio"] for r in rows if r["bsgs"] == "unique" and r["ratio"] is not None]
a = [r["ratio"] for r in rows if r["bsgs"] == "ambiguous" and r["ratio"] is not None]
if u: print(f"width/q^g of unique orders: max {max(u):.3g}, median {sorted(u)[len(u)//2]:.3g} ({len(u)})")
if a: print(f"width/q^g of ambiguous searches: min {min(a):.3g}, median {sorted(a)[len(a)//2]:.3g} ({len(a)})")
amb_rows = [r for r in rows if r["bsgs"] == "ambiguous"]
saved = sum((r["sec_bsgs"] or 0) - (r["sec_auto"] or 0) for r in rows if r["auto"] == "skipped (gate)" and r["bsgs"] == "ambiguous")
print(f"seconds of ambiguous searches the gate skips (bsgs - auto inspect wall): {saved:.1f}")
kept = [r for r in amb_rows if r["auto"] == "BSGS ambiguous"]
print(f"ambiguous searches auto still runs: {len(kept)}, slowest:")
for r in sorted(kept, key=lambda r: -(r["sec_auto"] or 0))[:10]:
    print("  ", {k: r[k] for k in ["model", "g", "p", "seed", "ratio", "sec_auto", "part_auto"]})
