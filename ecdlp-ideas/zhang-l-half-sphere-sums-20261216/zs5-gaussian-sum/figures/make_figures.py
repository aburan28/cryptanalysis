#!/usr/bin/env python3
"""Plot glue only: reads results.jsonl and the fit printed by
`zhang_gaussian_sum fit`; no mathematics is computed here beyond log2."""
import json, math, sys
rows = [json.loads(l) for l in open("results.jsonl")]
A = [r for r in rows if r["kind"] == "A"]
W, H, L, R, T, B = 640, 420, 70, 20, 30, 55
ymin, ymax, xmin, xmax = 0, 40, 0.5, 4.5
X = lambda s: L + (s - xmin) / (xmax - xmin) * (W - L - R)
Y = lambda v: H - B - (v - ymin) / (ymax - ymin) * (H - T - B)
o = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" font-family="DejaVu Sans" font-size="11">',
     f'<rect width="{W}" height="{H}" fill="white"/>']
for v in range(0, 41, 10):
    o.append(f'<line x1="{L}" x2="{W-R}" y1="{Y(v)}" y2="{Y(v)}" stroke="#ddd"/><text x="{L-8}" y="{Y(v)+4}" text-anchor="end">{v}</text>')
for s in range(1, 5):
    o.append(f'<text x="{X(s)}" y="{H-B+18}" text-anchor="middle">{s}</text>')
o.append(f'<text x="{(L+W-R)/2}" y="{H-12}" text-anchor="middle">lattice dimension s (variables of the Gaussian sum)</text>')
o.append(f'<text transform="translate(16,{(T+H-B)/2}) rotate(-90)" text-anchor="middle">log2 (ring operations per recursion level)</text>')
# incumbent (s+1)^(s+1) shifted to s=1 value of the fit intercept is NOT drawn; plotted raw
inc = " ".join(f"{X(s/10)},{Y((s/10+1)*math.log2(s/10+1))}" for s in range(10, 41))
o.append(f'<polyline points="{inc}" fill="none" stroke="#888" stroke-dasharray="5,3"/>')
o.append(f'<text x="{X(3.1)}" y="{Y(8)+16}" fill="#666">(s+1)^(s+1) bits</text>')
a, c = 11.325, 6.177
o.append(f'<line x1="{X(0.8)}" y1="{Y(a+c*0.8)}" x2="{X(4.2)}" y2="{Y(a+c*4.2)}" stroke="#c33"/>')
o.append(f'<text x="{X(0.9)}" y="{Y(a+c*0.9)-22}" fill="#c33">fit 11.33 + 6.18 s</text>')
for r in A:
    o.append(f'<circle cx="{X(r["s"])}" cy="{Y(math.log2(r["ring_ops_per_level"]))}" r="3.5" fill="#235" fill-opacity="0.7"/>')
o.append("</svg>")
open("figures/zs5-ring-ops-per-level.svg", "w").write("\n".join(o))
