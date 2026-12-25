#!/usr/bin/env python3
"""Generate compact REPORT.svg (< 64 KiB) from results/measurements.json."""
import json
import math
from pathlib import Path

EXP = Path(__file__).resolve().parent
DATA = json.loads((EXP / "results/measurements.json").read_text())

rows = sorted(DATA["primes"], key=lambda p: p["r_bits"])
series = [
    ("ciani_full_only", "#2563eb", "ciani_full_only (cold)", "", lambda p: p["cold_means"]["ciani_full_only_fpm"]),
    ("ciani_1lp_2core", "#0891b2", "ciani_1lp_2core (cold)", "5,3", lambda p: p["cold_means"]["ciani_1lp_2core_fpm"]),
    ("ciani_2lp_gain_2core", "#16a34a", "ciani_2lp_gain_2core (cold)", "", lambda p: p["cold_means"]["ciani_2lp_gain_2core_fpm"]),
    ("ciani_2lp_amort_k50", "#d97706", "2lp amortized K=50", "4,2", lambda p: p["amortized"]["ciani_2lp_gain_2core"]["amort_k50_fpm"]),
    ("cyclefree_pollard_rho", "#9333ea", "rho20 median", "", lambda p: p["cyclefree_pollard_rho"]["median_fpm"]),
]

W, H = 760, 420
ML, MR, MT, MB = 78, 32, 58, 62
PW, PH = W - ML - MR, H - MT - MB

xmin = min(p["r_bits"] for p in rows) - 0.35
xmax = max(p["r_bits"] for p in rows) + 0.35
all_y = [math.log2(fn(p)) for p in rows for _, _, _, _, fn in series]
ymin = math.floor(min(all_y)) - 0.5
ymax = math.ceil(max(all_y)) + 0.5

def sx(x):
    return ML + (x - xmin) / (xmax - xmin) * PW

def sy(y):
    return MT + PH - (y - ymin) / (ymax - ymin) * PH

lines = [
    f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
    '<rect width="100%" height="100%" fill="#ffffff"/>',
    '<text x="380" y="28" text-anchor="middle" font-family="sans-serif" font-size="15" font-weight="bold" fill="#111827">CIANI-2LP-Q251-SCALE-20261222: Cold &amp; Amortized FPM vs log2(r)</text>',
    '<text x="380" y="46" text-anchor="middle" font-family="sans-serif" font-size="11" fill="#4b5563">Strictly ordinary F_{q^3} (q=67..251, j!=0,1728), |B U L|&lt;0.45 sqrt(r), n=20 rho baseline [pcc:unverified]</text>',
]

for ytick in range(int(ymin) + 1, int(ymax) + 1, 2):
    yp = sy(ytick)
    lines.append(f'<line x1="{ML}" y1="{yp:.1f}" x2="{W-MR}" y2="{yp:.1f}" stroke="#e5e7eb" stroke-width="1"/>')
    lines.append(f'<text x="{ML-8}" y="{yp+4:.1f}" text-anchor="end" font-family="sans-serif" font-size="10" fill="#374151">{ytick}</text>')

for p in rows:
    xp = sx(p["r_bits"])
    lines.append(f'<line x1="{xp:.1f}" y1="{MT}" x2="{xp:.1f}" y2="{H-MB}" stroke="#f3f4f6" stroke-width="1"/>')
    lines.append(f'<text x="{xp:.1f}" y="{H-MB+16}" text-anchor="middle" font-family="sans-serif" font-size="9" fill="#374151">{p["r_bits"]:.1f}b</text>')
    lines.append(f'<text x="{xp:.1f}" y="{H-MB+28}" text-anchor="middle" font-family="sans-serif" font-size="8.5" fill="#6b7280">q={p["q"]}</text>')

lines.append(f'<rect x="{ML}" y="{MT}" width="{PW}" height="{PH}" fill="none" stroke="#9ca3af" stroke-width="1"/>')
lines.append(f'<text x="{ML+PW/2}" y="{H-14}" text-anchor="middle" font-family="sans-serif" font-size="11" fill="#111827">Subgroup size log2(r)</text>')
lines.append(f'<text x="20" y="{MT+PH/2}" text-anchor="middle" transform="rotate(-90 20 {MT+PH/2})" font-family="sans-serif" font-size="11" fill="#111827">log2(FPM per solve)</text>')

for idx, (key, color, label, dash_val, fn) in enumerate(series):
    dash = f' stroke-dasharray="{dash_val}"' if dash_val else ""
    pts = " ".join(f"{sx(p['r_bits']):.1f},{sy(math.log2(fn(p))):.1f}" for p in rows)
    lines.append(f'<polyline fill="none" stroke="{color}" stroke-width="2"{dash} points="{pts}"/>')
    for p in rows:
        lines.append(f'<circle cx="{sx(p["r_bits"]):.1f}" cy="{sy(math.log2(fn(p))):.1f}" r="3.0" fill="{color}"/>')
    lx = ML + 12 + (idx % 3) * 218
    ly = MT + 18 + (idx // 3) * 16
    lines.append(f'<line x1="{lx}" y1="{ly-3}" x2="{lx+18}" y2="{ly-3}" stroke="{color}" stroke-width="2"{dash}/>')
    if key in DATA["ols_fits"] and key != "cyclefree_pollard_rho":
        slope = DATA["ols_fits"][key]["slope"]
        lbl = f"{label} (s={slope:.2f})"
    else:
        lbl = label
    lines.append(f'<text x="{lx+23}" y="{ly}" font-family="sans-serif" font-size="9.5" fill="#111827">{lbl}</text>')

lines.append('</svg>')
out = EXP / "REPORT.svg"
out.write_text("\n".join(lines) + "\n")
print(f"Wrote {out} ({out.stat().st_size} bytes)")
