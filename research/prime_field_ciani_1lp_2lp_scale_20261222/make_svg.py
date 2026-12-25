#!/usr/bin/env python3
"""Generate compact REPORT.svg (< 64 KiB) from results/measurements.json."""
import json
import math
from pathlib import Path

EXP = Path(__file__).resolve().parent
DATA = json.loads((EXP / "results/measurements.json").read_text())

primes = sorted({c["q"] for c in DATA["cells"]})
series = {
    "native_s3": ("#dc2626", "native_s3"),
    "ciani_full_only": ("#2563eb", "ciani_full_only"),
    "ciani_1lp_2core": ("#0891b2", "ciani_1lp_2core"),
    "ciani_2lp_gain_2core": ("#16a34a", "ciani_2lp_gain_2core"),
    "cyclefree_pollard_rho": ("#9333ea", "cyclefree_pollard_rho"),
}

rows = []
for q in primes:
    cs = [c for c in DATA["cells"] if c["q"] == q]
    r_bits = cs[0]["r_bits"]
    vals = {
        k: sum(c[k]["total_fpm"] for c in cs) / len(cs)
        for k in series
    }
    rows.append((q, r_bits, vals))

W, H = 760, 420
ML, MR, MT, MB = 78, 32, 58, 62
PW, PH = W - ML - MR, H - MT - MB

xmin = min(r[1] for r in rows) - 0.4
xmax = max(r[1] for r in rows) + 0.4
all_y = [math.log2(v) for r in rows for v in r[2].values()]
ymin = math.floor(min(all_y)) - 0.5
ymax = math.ceil(max(all_y)) + 0.5

def sx(x):
    return ML + (x - xmin) / (xmax - xmin) * PW

def sy(y):
    return MT + PH - (y - ymin) / (ymax - ymin) * PH

lines = [
    f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
    '<rect width="100%" height="100%" fill="#ffffff"/>',
    '<text x="380" y="28" text-anchor="middle" font-family="sans-serif" font-size="15" font-weight="bold" fill="#111827">CIANI-1LP-2LP-SCALE-20261222: Mean Cold FPM vs log2(r)</text>',
    '<text x="380" y="46" text-anchor="middle" font-family="sans-serif" font-size="11" fill="#4b5563">Strictly ordinary F_{q^3} curves (j != 0, 1728), |B U L| &lt; 0.45 sqrt(r), Stream A + A\' [pcc:unverified]</text>',
]

for ytick in range(int(ymin) + 1, int(ymax) + 1, 2):
    yp = sy(ytick)
    lines.append(f'<line x1="{ML}" y1="{yp:.1f}" x2="{W-MR}" y2="{yp:.1f}" stroke="#e5e7eb" stroke-width="1"/>')
    lines.append(f'<text x="{ML-8}" y="{yp+4:.1f}" text-anchor="end" font-family="sans-serif" font-size="10" fill="#374151">{ytick}</text>')

for q, rb, _ in rows:
    xp = sx(rb)
    lines.append(f'<line x1="{xp:.1f}" y1="{MT}" x2="{xp:.1f}" y2="{H-MB}" stroke="#f3f4f6" stroke-width="1"/>')
    lines.append(f'<text x="{xp:.1f}" y="{H-MB+16}" text-anchor="middle" font-family="sans-serif" font-size="10" fill="#374151">{rb:.1f}b</text>')
    lines.append(f'<text x="{xp:.1f}" y="{H-MB+29}" text-anchor="middle" font-family="sans-serif" font-size="9" fill="#6b7280">q={q}</text>')

lines.append(f'<rect x="{ML}" y="{MT}" width="{PW}" height="{PH}" fill="none" stroke="#9ca3af" stroke-width="1"/>')
lines.append(f'<text x="{ML+PW/2}" y="{H-14}" text-anchor="middle" font-family="sans-serif" font-size="11" fill="#111827">Subgroup size log2(r)</text>')
lines.append(f'<text x="20" y="{MT+PH/2}" text-anchor="middle" transform="rotate(-90 20 {MT+PH/2})" font-family="sans-serif" font-size="11" fill="#111827">log2(mean total FPM)</text>')

for idx, (k, (color, label)) in enumerate(series.items()):
    dash = ' stroke-dasharray="5,3"' if k == "ciani_1lp_2core" else ""
    pts = " ".join(f"{sx(rb):.1f},{sy(math.log2(vals[k])):.1f}" for _, rb, vals in rows)
    lines.append(f'<polyline fill="none" stroke="{color}" stroke-width="2"{dash} points="{pts}"/>')
    for _, rb, vals in rows:
        lines.append(f'<circle cx="{sx(rb):.1f}" cy="{sy(math.log2(vals[k])):.1f}" r="3.2" fill="{color}"/>')
    lx = ML + 12 + (idx % 3) * 205
    ly = MT + 18 + (idx // 3) * 16
    lines.append(f'<line x1="{lx}" y1="{ly-3}" x2="{lx+18}" y2="{ly-3}" stroke="{color}" stroke-width="2"{dash}/>')
    slope = DATA["ols_fits"][k]["slope"]
    lines.append(f'<text x="{lx+24}" y="{ly}" font-family="sans-serif" font-size="10" fill="#111827">{label} (s={slope:.2f})</text>')

lines.append('</svg>')
out = EXP / "REPORT.svg"
out.write_text("\n".join(lines) + "\n")
print(f"Wrote {out} ({out.stat().st_size} bytes)")
