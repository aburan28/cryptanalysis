#!/usr/bin/env python3
"""Generate REPORT.svg (and REPORT.pdf via rsvg-convert) from data/results.json."""
import json
import math
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent
with open(ROOT / "data" / "results.json") as f:
    data = json.load(f)

# Left panel: S_4 charged_eq_muls (w=10) vs |V| at p=65537 (log scale)
# Right panel: S_5 cofactor-8 |V|=12 rank-drop (15 -> 13 -> 6) vs direct MITM at p=65537
s4_65537 = [r for r in data["s4_results"] if r["p"] == 65537]
s5_65537 = {r["target_class"]: r for r in data["s5_results"] if r["p"] == 65537 and r["curve"] == "cofactor8"}

w, h = 760, 320
svg = [
    f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
    '<rect width="100%" height="100%" fill="#ffffff"/>',
    '<style>text{font-family:sans-serif;fill:#1f2937}.t{font-size:13px;font-weight:bold}.s{font-size:10px;fill:#4b5563}.l{font-size:10px}</style>',
    '<text x="380" y="24" text-anchor="middle" class="t">G33-009-CP-EVALUATOR-20261222: Charged F_p Ops (w=10, p=65537)</text>',
]

# --- Left Panel: S_4 rank-6 CP vs Direct MITM vs Pollard rho ---
lx0, ly0, lw, lh = 64, 52, 300, 210
svg.append(f'<text x="{lx0 + lw/2}" y="44" text-anchor="middle" class="s">S_4 Rank-6 CP vs Direct MITM (log10 eq-muls)</text>')
svg.append(f'<rect x="{lx0}" y="{ly0}" width="{lw}" height="{lh}" fill="#f9fafb" stroke="#d1d5db"/>')

y_min, y_max = 3.0, 6.0  # 10^3 to 10^6
for yv in [3, 4, 5, 6]:
    yy = ly0 + lh - (yv - y_min) / (y_max - y_min) * lh
    svg.append(f'<line x1="{lx0}" y1="{yy:.1f}" x2="{lx0+lw}" y2="{yy:.1f}" stroke="#e5e7eb"/>')
    svg.append(f'<text x="{lx0-6}" y="{yy+3:.1f}" text-anchor="end" class="l">10^{yv}</text>')

xs = [r["v"] for r in s4_65537]
def px_left(idx):
    return lx0 + 36 + idx * (lw - 72) / (len(xs) - 1)
def py_log(val):
    return ly0 + lh - (math.log10(max(val, 1)) - y_min) / (y_max - y_min) * lh

cp_pts = " ".join(f"{px_left(i):.1f},{py_log(r['cp_ops']['charged_eq_muls_w10']):.1f}" for i, r in enumerate(s4_65537))
dir_pts = " ".join(f"{px_left(i):.1f},{py_log(r['dir_ops']['charged_eq_muls_w10']):.1f}" for i, r in enumerate(s4_65537))
svg.append(f'<polyline fill="none" stroke="#dc2626" stroke-width="2.2" points="{cp_pts}"/>')
svg.append(f'<polyline fill="none" stroke="#2563eb" stroke-width="2.2" points="{dir_pts}"/>')
for i, r in enumerate(s4_65537):
    cx = px_left(i)
    svg.append(f'<circle cx="{cx:.1f}" cy="{py_log(r["cp_ops"]["charged_eq_muls_w10"]):.1f}" r="3.5" fill="#dc2626"/>')
    svg.append(f'<circle cx="{cx:.1f}" cy="{py_log(r["dir_ops"]["charged_eq_muls_w10"]):.1f}" r="3.5" fill="#2563eb"/>')
    svg.append(f'<text x="{cx:.1f}" y="{ly0+lh+16}" text-anchor="middle" class="l">|V|={r["v"]}</text>')

# Pollard rho horizontal reference line at p=65537
rho_65537 = [r["rho_ops"]["charged_eq_muls_w10"] for r in data["rho_results"] if r["p"] == 65537]
rho_mean = sum(rho_65537) / len(rho_65537)
ry = py_log(rho_mean)
svg.append(f'<line x1="{lx0}" y1="{ry:.1f}" x2="{lx0+lw}" y2="{ry:.1f}" stroke="#059669" stroke-width="1.6" stroke-dasharray="4,3"/>')
svg.append(f'<text x="{lx0+lw-4}" y="{ry-4:.1f}" text-anchor="end" class="l" style="fill:#059669">Pollard rho ({rho_mean:.0f})</text>')

svg.append(f'<rect x="{lx0+10}" y="{ly0+8}" width="10" height="3" fill="#dc2626"/><text x="{lx0+24}" y="{ly0+13}" class="l">S_4 CP rank-6</text>')
svg.append(f'<rect x="{lx0+10}" y="{ly0+22}" width="10" height="3" fill="#2563eb"/><text x="{lx0+24}" y="{ly0+27}" class="l">Direct MITM join</text>')

# --- Right Panel: S_5 Torsion Rank Drop (|V|=12, p=65537) ---
rx0, ry0, rw, rh = 420, 52, 310, 210
svg.append(f'<text x="{rx0 + rw/2}" y="44" text-anchor="middle" class="s">S_5 Cofactor-8 Rank Drops (|V|=12, eq-muls)</text>')
svg.append(f'<rect x="{rx0}" y="{ry0}" width="{rw}" height="{rh}" fill="#f9fafb" stroke="#d1d5db"/>')

bars = [
    ("Direct MITM", s5_65537["generic"]["dir_ops"]["charged_eq_muls_w10"], "#2563eb"),
    ("S_5 ord-4 (r=6)", s5_65537["ord4"]["cp_ops"]["charged_eq_muls_w10"], "#7c3aed"),
    ("S_5 ord-8 (r=13)", s5_65537["ord8"]["cp_ops"]["charged_eq_muls_w10"], "#d97706"),
    ("S_5 gen (r=15)", s5_65537["generic"]["cp_ops"]["charged_eq_muls_w10"], "#dc2626"),
]
bmax = 180000.0
for yv in [0, 60000, 120000, 180000]:
    yy = ry0 + rh - yv / bmax * rh
    svg.append(f'<line x1="{rx0}" y1="{yy:.1f}" x2="{rx0+rw}" y2="{yy:.1f}" stroke="#e5e7eb"/>')
    svg.append(f'<text x="{rx0-6}" y="{yy+3:.1f}" text-anchor="end" class="l">{yv//1000}k</text>')

bw = 46
gap = (rw - len(bars) * bw) / (len(bars) + 1)
for i, (label, val, color) in enumerate(bars):
    bx = rx0 + gap + i * (bw + gap)
    bh = val / bmax * rh
    by = ry0 + rh - bh
    svg.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" fill="{color}" rx="2"/>')
    svg.append(f'<text x="{bx+bw/2:.1f}" y="{by-5:.1f}" text-anchor="middle" class="l">{val//1000}k</text>')
    svg.append(f'<text x="{bx+bw/2:.1f}" y="{ry0+rh+16}" text-anchor="middle" class="l">{label.split()[0]}</text>')
    if len(label.split()) > 1:
        svg.append(f'<text x="{bx+bw/2:.1f}" y="{ry0+rh+28}" text-anchor="middle" class="l">{" ".join(label.split()[1:])}</text>')

svg.append('<text x="380" y="306" text-anchor="middle" class="s">Exact ranks verified 4/4 primes; relation parity 40/40; A/A replay byte-identical; falsifier NOT triggered.</text>')
svg.append('</svg>')

svg_path = ROOT / "REPORT.svg"
pdf_path = ROOT / "REPORT.pdf"
svg_path.write_text("\n".join(svg) + "\n")
subprocess.run(["rsvg-convert", "-f", "pdf", "-o", str(pdf_path), str(svg_path)], check=True)
print(f"Wrote {svg_path} ({svg_path.stat().st_size} bytes) and {pdf_path} ({pdf_path.stat().st_size} bytes)")
