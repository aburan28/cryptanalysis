#!/usr/bin/env python3
"""Render REPORT.svg and REPORT.pdf (< 64 KiB each) from results.json."""
import json
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent
res = json.loads((ROOT / "results.json").read_text())

census = res["census"]
union = {r["q"]: r for r in res["n3_union"]}

def get_row(n, q, fam):
    for r in census:
        if r["n"] == n and r["q"] == q and r["family"] == fam:
            return r
    raise KeyError((n, q, fam))

qs = [2, 3, 5, 7]
n2_frac = [get_row(2, q, "hyperelliptic")["matched_target_fraction"] * 100 for q in qs]
n3_hyp = [get_row(3, q, "hyperelliptic")["matched_target_fraction"] * 100 for q in qs]
n3_qtc = [get_row(3, q, "plane_quartic")["matched_target_fraction"] * 100 for q in qs]
n3_uni = [union[q]["fraction"] * 100 for q in qs]

W, H = 760, 420
ML, MR, MT, MB = 64, 30, 62, 68
PW, PH = W - ML - MR, H - MT - MB

def y_pos(pct):
    return MT + PH * (1.0 - pct / 100.0)

lines = [
    f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
    '<rect width="100%" height="100%" fill="#ffffff"/>',
    f'<text x="{W/2:.1f}" y="28" text-anchor="middle" font-family="DejaVu Sans, Arial, sans-serif" font-size="16" font-weight="bold" fill="#1a1a1a">Weil-Restriction L-Polynomial Realization by Smooth Genus-n Jacobians</text>',
    f'<text x="{W/2:.1f}" y="47" text-anchor="middle" font-family="DejaVu Sans, Arial, sans-serif" font-size="11" fill="#555555">Ordinary non-subfield Res(E) classes matched over F_q (WEIL-RESTRICTION-JACOBIAN-CLASS-20261222, [pcc:unverified])</text>',
]

# Gridlines and y-axis labels
for pct in [0, 20, 40, 60, 80, 100]:
    y = y_pos(pct)
    lines.append(f'<line x1="{ML}" y1="{y:.1f}" x2="{ML+PW}" y2="{y:.1f}" stroke="#e2e6ea" stroke-width="1"/>')
    lines.append(f'<text x="{ML-10}" y="{y+4:.1f}" text-anchor="end" font-family="DejaVu Sans, Arial, sans-serif" font-size="11" fill="#444444">{pct}%</text>')

# 10% falsifier line
y10 = y_pos(10)
lines.append(f'<line x1="{ML}" y1="{y10:.1f}" x2="{ML+PW}" y2="{y10:.1f}" stroke="#c62828" stroke-width="1.5" stroke-dasharray="6,4"/>')
lines.append(f'<text x="{ML+PW-4}" y="{y10-5:.1f}" text-anchor="end" font-family="DejaVu Sans, Arial, sans-serif" font-size="10" font-weight="bold" fill="#c62828">10% falsifier threshold</text>')

# Axes
lines.append(f'<line x1="{ML}" y1="{MT}" x2="{ML}" y2="{MT+PH}" stroke="#333333" stroke-width="1.2"/>')
lines.append(f'<line x1="{ML}" y1="{MT+PH}" x2="{ML+PW}" y2="{MT+PH}" stroke="#333333" stroke-width="1.2"/>')

series = [
    ("n=2 hyp (ctrl)", n2_frac, "#78909c"),
    ("n=3 hyp", n3_hyp, "#f57c00"),
    ("n=3 quartic", n3_qtc, "#1976d2"),
    ("n=3 union", n3_uni, "#2e7d32"),
]

group_w = PW / len(qs)
bar_w = 24
gap = 6
total_bw = len(series) * bar_w + (len(series) - 1) * gap

for gi, q in enumerate(qs):
    gx = ML + gi * group_w + (group_w - total_bw) / 2
    for si, (_label, vals, color) in enumerate(series):
        v = vals[gi]
        bx = gx + si * (bar_w + gap)
        by = y_pos(v)
        bh = MT + PH - by
        lines.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bar_w}" height="{bh:.1f}" fill="{color}" rx="2"/>')
        lines.append(f'<text x="{bx+bar_w/2:.1f}" y="{by-4:.1f}" text-anchor="middle" font-family="DejaVu Sans, Arial, sans-serif" font-size="9" fill="#222222">{v:.0f}%</text>')
    label = f"q = {q}" + (" (exh)" if q in (2, 3) else " (mix)" if q == 5 else " (smp)")
    cx = ML + (gi + 0.5) * group_w
    lines.append(f'<text x="{cx:.1f}" y="{MT+PH+20}" text-anchor="middle" font-family="DejaVu Sans, Arial, sans-serif" font-size="12" font-weight="bold" fill="#222222">{label}</text>')

# Legend
lx = ML + 40
ly = H - 22
for idx, (label, _vals, color) in enumerate(series):
    x = lx + idx * 155
    lines.append(f'<rect x="{x}" y="{ly-10}" width="12" height="12" fill="{color}" rx="2"/>')
    lines.append(f'<text x="{x+18}" y="{ly}" font-family="DejaVu Sans, Arial, sans-serif" font-size="11" fill="#333333">{label}</text>')

lines.append('</svg>')
svg_path = ROOT / "REPORT.svg"
svg_path.write_text("\n".join(lines) + "\n")

pdf_path = ROOT / "REPORT.pdf"
subprocess.run(["rsvg-convert", "-f", "pdf", "-o", str(pdf_path), str(svg_path)], check=True)
print(f"Wrote {svg_path} ({svg_path.stat().st_size} bytes)")
print(f"Wrote {pdf_path} ({pdf_path.stat().st_size} bytes)")
