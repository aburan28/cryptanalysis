#!/usr/bin/env python3
"""Render REPORT.svg and REPORT.pdf (< 64 KiB each) from results.json."""
import json
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent
res = json.loads((ROOT / "results.json").read_text())

rows = {r["q"]: r for r in res["quartic_audit"] if r["q"] in (3, 5, 7)}
qs = [3, 5, 7]

odd_pct = [rows[q]["odd_nontriv_fraction"] * 100.0 for q in qs]
even_pct = [rows[q]["even_nontriv_fraction"] * 100.0 for q in qs]
odd_v4 = [100.0 * rows[q]["odd_v4_fq3"] / max(1, rows[q]["audited_odd"]) for q in qs]
even_v4 = [100.0 * rows[q]["even_v4_fq3"] / max(1, rows[q]["audited_even"]) for q in qs]

W, H = 760, 420
ML, MR, MT, MB = 64, 30, 62, 72
PW, PH = W - ML - MR, H - MT - MB
YMAX = 35.0

def y_pos(pct):
    return MT + PH * (1.0 - min(pct, YMAX) / YMAX)

lines = [
    f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
    '<rect width="100%" height="100%" fill="#ffffff"/>',
    f'<text x="{W/2:.1f}" y="28" text-anchor="middle" font-family="DejaVu Sans, Arial, sans-serif" font-size="15.5" font-weight="bold" fill="#1a1a1a">Non-Trivial F_q / F_{{q^3}} Automorphisms on Matched Smooth Plane Quartics</text>',
    f'<text x="{W/2:.1f}" y="47" text-anchor="middle" font-family="DejaVu Sans, Arial, sans-serif" font-size="11" fill="#555555">QUARTIC-ISOGENY-BRIDGE-N3-20261222 — Odd-t_E vs Even-t_E parity split ([pcc:unverified])</text>',
]

for pct in [0, 5, 10, 15, 20, 25, 30, 35]:
    y = y_pos(pct)
    lines.append(f'<line x1="{ML}" y1="{y:.1f}" x2="{ML+PW}" y2="{y:.1f}" stroke="#e2e6ea" stroke-width="1"/>')
    lines.append(f'<text x="{ML-10}" y="{y+4:.1f}" text-anchor="end" font-family="DejaVu Sans, Arial, sans-serif" font-size="11" fill="#444444">{pct}%</text>')

# 20% falsifier line
y20 = y_pos(20.0)
lines.append(f'<line x1="{ML}" y1="{y20:.1f}" x2="{ML+PW}" y2="{y20:.1f}" stroke="#c62828" stroke-width="1.6" stroke-dasharray="6,4"/>')
lines.append(f'<text x="{ML+PW-4}" y="{y20-6:.1f}" text-anchor="end" font-family="DejaVu Sans, Arial, sans-serif" font-size="10.5" font-weight="bold" fill="#c62828">20% pre-registered falsifier threshold (odd-t_E)</text>')

lines.append(f'<line x1="{ML}" y1="{MT}" x2="{ML}" y2="{MT+PH}" stroke="#333333" stroke-width="1.2"/>')
lines.append(f'<line x1="{ML}" y1="{MT+PH}" x2="{ML+PW}" y2="{MT+PH}" stroke="#333333" stroke-width="1.2"/>')

series = [
    ("odd-t_E any Aut/Inv", odd_pct, "#c62828"),
    ("odd-t_E V_4 (F_{q^3})", odd_v4, "#ef9a9a"),
    ("even-t_E any Aut/Inv", even_pct, "#1565c0"),
    ("even-t_E V_4 (F_{q^3})", even_v4, "#64b5f6"),
]

group_w = PW / len(qs)
bar_w = 34
gap = 8
total_bw = len(series) * bar_w + (len(series) - 1) * gap

for gi, q in enumerate(qs):
    gx = ML + gi * group_w + (group_w - total_bw) / 2
    for si, (_label, vals, color) in enumerate(series):
        v = vals[gi]
        bx = gx + si * (bar_w + gap)
        by = y_pos(v)
        bh = MT + PH - by
        lines.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bar_w}" height="{max(bh, 0.5):.1f}" fill="{color}" rx="2"/>')
        lines.append(f'<text x="{bx+bar_w/2:.1f}" y="{by-5:.1f}" text-anchor="middle" font-family="DejaVu Sans, Arial, sans-serif" font-size="9.5" fill="#222222">{v:.1f}%</text>')
    cx = ML + (gi + 0.5) * group_w
    lines.append(f'<text x="{cx:.1f}" y="{MT+PH+20}" text-anchor="middle" font-family="DejaVu Sans, Arial, sans-serif" font-size="12" font-weight="bold" fill="#222222">q = {q}</text>')
    lines.append(f'<text x="{cx:.1f}" y="{MT+PH+34}" text-anchor="middle" font-family="DejaVu Sans, Arial, sans-serif" font-size="9.5" fill="#666666">n_odd={rows[q]["audited_odd"]}, n_even={rows[q]["audited_even"]}</text>')

lx = ML + 35
ly = H - 18
for idx, (label, _vals, color) in enumerate(series):
    x = lx + idx * 165
    lines.append(f'<rect x="{x}" y="{ly-10}" width="12" height="12" fill="{color}" rx="2"/>')
    lines.append(f'<text x="{x+18}" y="{ly}" font-family="DejaVu Sans, Arial, sans-serif" font-size="10.5" fill="#333333">{label}</text>')

lines.append('</svg>')
svg_path = ROOT / "REPORT.svg"
svg_path.write_text("\n".join(lines) + "\n")

pdf_path = ROOT / "REPORT.pdf"
subprocess.run(["rsvg-convert", "-f", "pdf", "-o", str(pdf_path), str(svg_path)], check=True)
print(f"Wrote {svg_path} ({svg_path.stat().st_size} bytes)")
print(f"Wrote {pdf_path} ({pdf_path.stat().st_size} bytes)")
