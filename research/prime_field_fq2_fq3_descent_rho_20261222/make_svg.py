#!/usr/bin/env python3
"""Generate REPORT.svg from results.json (plotting glue only, zero math/measurement)."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
data = json.loads((ROOT / "results.json").read_text())

W, H = 760, 310
PANELS = [
    ("Arm 1: F_{q^2} (q = 31..331)", data["arm1_fq2"], [
        ("weil_fpm", "Weil (2,2)", "#0f766e", "slope 0.58"),
        ("native_s3_fpm", "Native S3", "#b45309", "slope 0.75"),
        ("rho_fpm", "Cycle-free rho", "#1d4ed8", "slope 0.21"),
    ], 50),
    ("Arm 2: F_{q^3} (q = 11..47)", data["arm2_fq3"], [
        ("ciani_total_fpm", "Ciani fast route", "#0f766e", "slope 0.69"),
        ("native_s3_fpm", "Native S3", "#b45309", "slope 0.93"),
        ("rho_fpm", "Cycle-free rho", "#1d4ed8", "slope 0.21"),
    ], 410),
]

import math

svg = [
    f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
    '<rect width="760" height="310" fill="#ffffff"/>',
    '<text x="380" y="22" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="13" font-weight="bold" fill="#0f172a">FQ2-FQ3-DESCENT-VS-RHO-20261222: Cold F_q Multiplications (log2) vs Subgroup Bits [pcc:unverified]</text>',
]

pw, ph = 310, 200
ptop = 56
xmin, xmax = 7.5, 15.8
ymin, ymax = 12.5, 24.0

def sx(x, px0):
    return px0 + (x - xmin) / (xmax - xmin) * pw

def sy(y):
    return ptop + (1.0 - (y - ymin) / (ymax - ymin)) * ph

for title, arm, series, px0 in PANELS:
    svg.append(f'<rect x="{px0}" y="{ptop}" width="{pw}" height="{ph}" fill="#f8fafc" stroke="#cbd5e1" stroke-width="1"/>')
    svg.append(f'<text x="{px0 + pw/2:.1f}" y="{ptop - 10}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="10.5" font-weight="bold" fill="#1e293b">{title}</text>')
    # Grid lines
    for yv in [14, 16, 18, 20, 22]:
        yy = sy(yv)
        svg.append(f'<line x1="{px0}" y1="{yy:.1f}" x2="{px0+pw}" y2="{yy:.1f}" stroke="#e2e8f0" stroke-width="0.7"/>')
        svg.append(f'<text x="{px0 - 6}" y="{yy + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="8.5" fill="#475569">2^{yv}</text>')
    for xv in [8, 10, 12, 14]:
        xx = sx(xv, px0)
        svg.append(f'<line x1="{xx:.1f}" y1="{ptop}" x2="{xx:.1f}" y2="{ptop+ph}" stroke="#e2e8f0" stroke-width="0.7"/>')
        svg.append(f'<text x="{xx:.1f}" y="{ptop + ph + 13}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8.5" fill="#475569">{xv}</text>')
    svg.append(f'<text x="{px0 + pw/2:.1f}" y="{ptop + ph + 28}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8.8" fill="#334155">log2(r) bits</text>')

    meds = sorted(arm["medians"], key=lambda m: m["r_bits"])
    for li, (key, label, color, note) in enumerate(series):
        pts = [(sx(m["r_bits"], px0), sy(math.log2(m[key]))) for m in meds]
        path_d = " ".join(f'{"M" if i == 0 else "L"} {x:.1f} {y:.1f}' for i, (x, y) in enumerate(pts))
        svg.append(f'<path d="{path_d}" fill="none" stroke="{color}" stroke-width="2"/>')
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="{color}"/>')
        ly = ptop + ph + 44
        lx = px0 + li * 104
        svg.append(f'<line x1="{lx}" y1="{ly}" x2="{lx+14}" y2="{ly}" stroke="{color}" stroke-width="2"/>')
        svg.append(f'<text x="{lx+18}" y="{ly+3}" font-family="DejaVu Sans, sans-serif" font-size="7.6" fill="#1e293b">{label}</text>')

svg.append('</svg>')
(ROOT / "REPORT.svg").write_text("\n".join(svg) + "\n")
print("Wrote REPORT.svg")
