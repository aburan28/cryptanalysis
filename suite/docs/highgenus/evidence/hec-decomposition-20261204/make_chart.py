#!/usr/bin/env python3
"""Hand-written SVG: median counted F_q products and wall seconds vs nb for the
walk baseline, Arm 1, Arm 2 and matched rho (model and measured reference).
Reads the frozen runner's raw JSON (pass 1) and summary.json. Presentation only."""
import os, csv, json, math, statistics as st, sys
AB, OUT = sys.argv[1], sys.argv[2]
S = json.load(open(f"{AB}/summary.json"))
chosen = {int(k): v for k, v in S["arm2_chosen"].items()}
runs = {}
for r in csv.DictReader(open(f"{AB}/measured/runs.tsv"), delimiter="\t"):
    if r["pass"] == "1" and r["exit"] == "0":
        runs[(int(r["nb"]), int(r["seed"]), r["arm"])] = json.load(open(r["json"] if os.path.exists(r["json"]) else f"{AB}/measured/" + os.path.basename(r["json"])))
NBS = sorted({k[0] for k in runs}); SEEDS = sorted({k[1] for k in runs})
def ic(d):
    la = d["linear_algebra"]; fo = d["field_ops"]["index_calculus"]
    return la["stats"]["mulmods"] + fo["mul"], d["factor_base"]["seconds"] + d["relations"]["seconds"] + la["seconds"]
def series(arm_of):
    return {nb: (st.median(ic(runs[(nb, s, arm_of(nb))])[0] for s in SEEDS),
                 st.median(ic(runs[(nb, s, arm_of(nb))])[1] for s in SEEDS)) for nb in NBS}
walk = series(lambda nb: "walk"); arm1 = series(lambda nb: "arm1"); arm2 = series(lambda nb: chosen[nb])
rm = {}; rx = {}
for nb in NBS:
    R = [runs[(nb, s, "rho")]["rho"] for s in SEEDS]
    C = [runs[(nb, s, "rho")]["field_ops"]["c_j"]["add_mul"] for s in SEEDS]
    rm[nb] = (st.median(r["prediction"]["expected_group_ops"] * c for r, c in zip(R, C)), st.median(r["prediction"]["predicted_seconds"] for r in R))
    rx[nb] = (st.median(r["field_ops"]["mul"] for r in R), st.median(r["seconds"] for r in R))
SER = [("Enge-Gaudry walk (baseline)", walk, "#4c78a8", "", "o"),
       ("Arm 1 plain decomposition", arm1, "#9d9d9d", "", "s"),
       ("Arm 2 reduced base + 2 large primes", arm2, "#e45756", "", "D"),
       ("rho, model (sqrt(piN/2)/sqrt2 x c_J)", rm, "#222222", "6 4", "none"),
       ("rho, measured reference walk", rx, "#222222", "2 3", "none")]
W, H = 900, 470; PW, PH = 360, 290; PL, PT, GAP = 70, 70, 90
def esc(s): return s.replace("&", "&amp;").replace("<", "&lt;")
def panel(x0, idx, title, lo, hi, unit):
    o = [f'<text x="{x0+PW/2}" y="{PT-26}" text-anchor="middle" font-size="14" font-weight="600" fill="#222">{esc(title)}</text>']
    ab = PT + PH
    lg = lambda v: (math.log10(max(v, 10 ** lo)) - lo) / (hi - lo)
    for e in range(lo, hi + 1):
        y = ab - (e - lo) / (hi - lo) * PH
        o.append(f'<line x1="{x0}" y1="{y:.1f}" x2="{x0+PW}" y2="{y:.1f}" stroke="#eee"/>')
        o.append(f'<text x="{x0-6}" y="{y+4:.1f}" text-anchor="end" font-size="10" fill="#666">1e{e}</text>')
    o.append(f'<line x1="{x0}" y1="{ab}" x2="{x0+PW}" y2="{ab}" stroke="#888"/><line x1="{x0}" y1="{PT}" x2="{x0}" y2="{ab}" stroke="#888"/>')
    xs = {nb: x0 + 20 + (nb - NBS[0]) / (NBS[-1] - NBS[0]) * (PW - 40) for nb in NBS}
    for nb in NBS:
        o.append(f'<text x="{xs[nb]:.1f}" y="{ab+16}" text-anchor="middle" font-size="11" fill="#333">{nb}</text>')
    o.append(f'<text x="{x0+PW/2}" y="{ab+34}" text-anchor="middle" font-size="11" fill="#555">group-order bits lower bound nb</text>')
    for name, ser, col, dash, mk in SER:
        pts = [(xs[nb], ab - lg(ser[nb][idx]) * PH) for nb in NBS]
        o.append(f'<polyline fill="none" stroke="{col}" stroke-width="2" {"stroke-dasharray=%s" % chr(34)+dash+chr(34) if dash else ""} points="{" ".join(f"{x:.1f},{y:.1f}" for x, y in pts)}"/>')
        if mk != "none":
            for x, y in pts:
                o.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="{col}"/>')
    o.append(f'<text x="{x0-52}" y="{PT+PH/2}" transform="rotate(-90 {x0-52} {PT+PH/2})" text-anchor="middle" font-size="11" fill="#555">{unit}</text>')
    return "\n".join(o)
svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" font-family="Helvetica,Arial,sans-serif">',
       f'<rect width="{W}" height="{H}" fill="#ffffff"/>',
       f'<text x="{W/2}" y="24" text-anchor="middle" font-size="16" font-weight="700" fill="#111">Genus-3 point decomposition vs the walk baseline and rho (median of 3 seeds)</text>',
       panel(PL, 0, "Counted F_q products (LA mulmods + IC mul)", 7, 11, "counted products"),
       panel(PL + PW + GAP, 1, "Wall seconds (FB + relations + LA)", -1, 3, "seconds")]
ly = H - 52
for i, (name, ser, col, dash, mk) in enumerate(SER):
    lx = PL + (i % 3) * 270; yy = ly + (i // 3) * 18
    svg.append(f'<line x1="{lx}" y1="{yy-4}" x2="{lx+26}" y2="{yy-4}" stroke="{col}" stroke-width="2" {"stroke-dasharray=%s" % chr(34)+dash+chr(34) if dash else ""}/>')
    svg.append(f'<text x="{lx+32}" y="{yy}" font-size="11" fill="#333">{esc(name)}</text>')
svg.append(f'<text x="{W-14}" y="{H-8}" text-anchor="end" font-size="10" fill="#999">[pcc:unverified] jacobi y^2=x^7+a, single thread, every run verified</text>')
svg.append("</svg>")
open(OUT, "w").write("\n".join(svg)); print("wrote", OUT)
