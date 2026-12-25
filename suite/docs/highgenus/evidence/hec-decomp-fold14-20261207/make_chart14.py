#!/usr/bin/env python3
"""Hand-written SVG from summary.json: median counted F_q products and wall seconds against nb for the walk, the ±
fold (order 2) and the order-14 fold (headline and fixed alpha 0.75), the two rho models, and the measured walks
where they ran. Presentation only. Usage: make_chart14.py summary.json OUT.svg"""
import json, math, sys

S = json.load(open(sys.argv[1]))
OUT = sys.argv[2]
NBS = S["nbs"]
HEAD = {int(k): v for k, v in S["headline"].items()}


def pick(nb, name, key):
    e = S["per_nb"][str(nb)]["arms"].get(name or "", {})
    return e.get(key) if e.get("status") == "ok" else None


def series(fn):
    return {nb: fn(nb) for nb in NBS if fn(nb) is not None}


def model(key_total, key_wall):
    return lambda nb, k: S["per_nb"][str(nb)][key_total if k == "total_median" else key_wall]


SER = [
    ("Enge-Gaudry walk (baseline)", "#4c78a8", "", lambda nb, k: pick(nb, "walk", k)),
    ("± fold (order 2), pilot headline", "#e45756", "", lambda nb, k: pick(nb, HEAD[nb]["arm2f"], k)),
    ("order-14 fold, pilot headline", "#1b7837", "", lambda nb, k: pick(nb, HEAD[nb]["arm2f14"], k)),
    ("order-14 fold, fixed alpha 0.75", "#7fbf7b", "3 2", lambda nb, k: pick(nb, "arm2f14_a0.75_L2", k)),
    ("rho model, negation map (rhop)", "#222222", "6 4", model("rhop_total_median", "rhop_wall_median")),
    ("rho model, 14 classes (rhopa)", "#8c564b", "6 4", model("rhopa_total_median", "rhopa_wall_median")),
    ("rho, measured negation-map walk (nb <= 48)", "#222222", "2 3", model("rho_measured_mul_median", "rho_measured_seconds_median")),
    ("rho, measured 14-class walk", "#8c564b", "2 3", model("rhoa_measured_mul_median", "rhoa_measured_seconds_median")),
]
W, H = 960, 520
PW, PH = 390, 300
PL, PT, GAP = 70, 70, 90


def esc(s):
    return s.replace("&", "&amp;").replace("<", "&lt;")


def panel(x0, key, title, unit):
    data = [(n, c, d, series(lambda nb, f=f: f(nb, key))) for n, c, d, f in SER]
    vals = [v for _, _, _, s in data for v in s.values() if v]
    lo, hi = math.floor(math.log10(min(vals))), math.ceil(math.log10(max(vals)))
    hi = max(hi, lo + 1)
    ab = PT + PH
    o = [f'<text x="{x0+PW/2}" y="{PT-26}" text-anchor="middle" font-size="14" font-weight="600" fill="#222">{esc(title)}</text>']
    lg = lambda v: (math.log10(max(v, 10 ** lo)) - lo) / (hi - lo)
    for e in range(lo, hi + 1):
        y = ab - (e - lo) / (hi - lo) * PH
        o.append(f'<line x1="{x0}" y1="{y:.1f}" x2="{x0+PW}" y2="{y:.1f}" stroke="#eee"/>')
        o.append(f'<text x="{x0-6}" y="{y+4:.1f}" text-anchor="end" font-size="10" fill="#666">1e{e}</text>')
    o.append(f'<line x1="{x0}" y1="{ab}" x2="{x0+PW}" y2="{ab}" stroke="#888"/><line x1="{x0}" y1="{PT}" x2="{x0}" y2="{ab}" stroke="#888"/>')
    span = max(NBS[-1] - NBS[0], 1)
    xs = {nb: x0 + 20 + (nb - NBS[0]) / span * (PW - 40) for nb in NBS}
    for nb in NBS:
        o.append(f'<text x="{xs[nb]:.1f}" y="{ab+16}" text-anchor="middle" font-size="11" fill="#333">{nb}</text>')
    o.append(f'<text x="{x0+PW/2}" y="{ab+34}" text-anchor="middle" font-size="11" fill="#555">group-order bits, nominal nb</text>')
    for name, col, dash, ser in data:
        pts = [(xs[nb], ab - lg(v) * PH) for nb, v in sorted(ser.items()) if v]
        if len(pts) > 1:
            da = f' stroke-dasharray="{dash}"' if dash else ""
            o.append(f'<polyline fill="none" stroke="{col}" stroke-width="2"{da} points="{" ".join(f"{x:.1f},{y:.1f}" for x, y in pts)}"/>')
        if not dash:
            for x, y in pts:
                o.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="{col}"/>')
    o.append(f'<text x="{x0-52}" y="{PT+PH/2}" transform="rotate(-90 {x0-52} {PT+PH/2})" text-anchor="middle" font-size="11" fill="#555">{unit}</text>')
    return "\n".join(o)


svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" font-family="Helvetica,Arial,sans-serif">',
       f'<rect width="{W}" height="{H}" fill="#ffffff"/>',
       f'<text x="{W/2}" y="24" text-anchor="middle" font-size="16" font-weight="700" fill="#111">Order-14 fold of genus-3 point decomposition vs the ± fold, the walk and rho (median of {max(len(v) for v in S["seeds_by_nb"].values())} seeds per size)</text>',
       panel(PL, "total_median", "Counted F_q products (LA mulmods + IC mul)", "counted products"),
       panel(PL + PW + GAP, "wall_median", "Wall seconds, single thread (FB + relations + LA)", "seconds")]
ly = PT + PH + 66
for i, (name, col, dash, _) in enumerate(SER):
    lx = PL + (i % 3) * 300
    yy = ly + (i // 3) * 18
    da = f' stroke-dasharray="{dash}"' if dash else ""
    svg.append(f'<line x1="{lx}" y1="{yy-4}" x2="{lx+26}" y2="{yy-4}" stroke="{col}" stroke-width="2"{da}/>')
    svg.append(f'<text x="{lx+32}" y="{yy}" font-size="11" fill="#333">{esc(name)}</text>')
svg.append(f'<text x="{W-14}" y="{H-8}" text-anchor="end" font-size="10" fill="#999">[pcc:unverified] jacobi y^2=x^7+a only; everything single thread (RAYON_NUM_THREADS=1); every run verified; rho model wall is a 64-addition timing (noisy)</text>')
svg.append("</svg>")
open(OUT, "w").write("\n".join(svg))
print("wrote", OUT)
