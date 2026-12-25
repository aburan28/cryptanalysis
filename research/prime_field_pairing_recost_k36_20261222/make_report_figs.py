#!/usr/bin/env python3
"""Generate crisp, compact REPORT.svg and REPORT.pdf (< 64 KiB) from raw/results.json."""
import json
import math
import pathlib
import subprocess

ROOT = pathlib.Path(__file__).resolve().parent
DATA = json.loads((ROOT / "raw" / "results.json").read_text())

W, H = 960, 420
lines = [
    f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
    '<rect width="100%" height="100%" fill="#0f172a"/>',
    '<text x="24" y="30" fill="#f8fafc" font-family="DejaVu Sans,sans-serif" font-size="16" font-weight="bold">PAIRING-RECOST-K36-20261222: Small-k Tate Transfer vs Pollard Rho &amp; exTNFS Target-Field Audit</text>',
    '<text x="24" y="48" fill="#94a3b8" font-family="DejaVu Sans,sans-serif" font-size="11">All metrics [pcc:unverified] | F1 (toy r &gt;= 10^4 IC fails to beat rho): TRIGGERED | F2 (L_Q[1/3, (48/9)^(1/3)] &lt; 80 bits): NOT TRIGGERED</text>',
]

# Panel A: Left (x=48..450, y=90..355) — Log10 F_p mul-eq cost for k=3,4,6
ax0, ax1, ay0, ay1 = 68, 445, 95, 345
lines.append('<text x="68" y="80" fill="#e2e8f0" font-family="DejaVu Sans,sans-serif" font-size="13" font-weight="bold">A. Empirical Cost at r &gt;= 10^4 (log10 F_p mul-eq)</text>')
lines.append(f'<rect x="{ax0}" y="{ay0}" width="{ax1-ax0}" height="{ay1-ay0}" fill="#1e293b" stroke="#334155"/>')

ymin, ymax = 3.0, 8.0
def map_ay(logv):
    return ay1 - (logv - ymin) / (ymax - ymin) * (ay1 - ay0)

for g in range(3, 9):
    yy = map_ay(g)
    lines.append(f'<line x1="{ax0}" y1="{yy:.1f}" x2="{ax1}" y2="{yy:.1f}" stroke="#334155" stroke-dasharray="3,3"/>')
    lines.append(f'<text x="{ax0-6}" y="{yy+4:.1f}" fill="#94a3b8" font-family="DejaVu Sans,sans-serif" font-size="10" text-anchor="end">10^{g}</text>')

curves = DATA["curves"]
group_w = (ax1 - ax0) / len(curves)
bar_w = 24
for i, c in enumerate(curves):
    cx = ax0 + group_w * (i + 0.5)
    vals = [
        (c["two_pairing_mul_eq"], "#38bdf8", "2x Tate"),
        (c["rho_mean_mul_eq"], "#22c55e", "Rho mean"),
        (c["tate_ic"]["total_mul_eq"], "#f97316", "Tate IC (LB)"),
    ]
    for j, (v, col, _) in enumerate(vals):
        bx = cx + (j - 1.5) * (bar_w + 4) + 2
        lv = max(ymin, min(ymax, math.log10(v)))
        by = map_ay(lv)
        bh = ay1 - by
        lines.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bar_w}" height="{bh:.1f}" fill="{col}" rx="2"/>')
        lbl = f"{c['tate_ic']['ratio_to_rho_mean']:.0f}x" if j == 2 else ""
        if lbl:
            lines.append(f'<text x="{bx+bar_w/2:.1f}" y="{by-5:.1f}" fill="#fdba74" font-family="DejaVu Sans,sans-serif" font-size="10" text-anchor="middle">{lbl}</text>')
    lines.append(f'<text x="{cx:.1f}" y="{ay1+16}" fill="#e2e8f0" font-family="DejaVu Sans,sans-serif" font-size="11" text-anchor="middle">k={c["k"]} (r={c["r"]})</text>')

# Legend A
lines.append('<rect x="80" y="378" width="12" height="10" fill="#38bdf8" rx="2"/><text x="96" y="387" fill="#cbd5e1" font-family="DejaVu Sans,sans-serif" font-size="10">2x Tate (Miller+FE)</text>')
lines.append('<rect x="208" y="378" width="12" height="10" fill="#22c55e" rx="2"/><text x="224" y="387" fill="#cbd5e1" font-family="DejaVu Sans,sans-serif" font-size="10">Pollard Rho (mean)</text>')
lines.append('<rect x="330" y="378" width="12" height="10" fill="#f97316" rx="2"/><text x="346" y="387" fill="#cbd5e1" font-family="DejaVu Sans,sans-serif" font-size="10">Tate IC (25k-trial LB)</text>')

# Panel B: Right (x=505..936, y=95..345) — exTNFS L_Q[1/3] vs Pollard rho bits
bx0, bx1, by0, by1 = 505, 936, 95, 345
lines.append('<text x="505" y="80" fill="#e2e8f0" font-family="DejaVu Sans,sans-serif" font-size="13" font-weight="bold">B. exTNFS/STNFS Leading-Term Bits vs sqrt(r) Rho</text>')
lines.append(f'<rect x="{bx0}" y="{by0}" width="{bx1-bx0}" height="{by1-by0}" fill="#1e293b" stroke="#334155"/>')

bmin, bmax = 50.0, 200.0
def map_by(val):
    return by1 - (val - bmin) / (bmax - bmin) * (by1 - by0)

for g in [60, 80, 100, 120, 140, 160, 180]:
    yy = map_by(g)
    col = "#ef4444" if g == 80 else "#334155"
    sw = "1.5" if g == 80 else "1"
    lines.append(f'<line x1="{bx0}" y1="{yy:.1f}" x2="{bx1}" y2="{yy:.1f}" stroke="{col}" stroke-width="{sw}" stroke-dasharray="3,3"/>')
    tcol = "#fca5a5" if g == 80 else "#94a3b8"
    lines.append(f'<text x="{bx0-6}" y="{yy+4:.1f}" fill="{tcol}" font-family="DejaVu Sans,sans-serif" font-size="10" text-anchor="end">{g}</text>')

audit = DATA["extnfs_audit"]
gw = (bx1 - bx0) / len(audit)
bw = 11
for i, row in enumerate(audit):
    cx = bx0 + gw * (i + 0.5)
    # Rho bar
    rh = map_by(min(bmax, row["rho_bits"]))
    lines.append(f'<rect x="{cx-1.6*bw:.1f}" y="{rh:.1f}" width="{bw}" height="{by1-rh:.1f}" fill="#22c55e" rx="1.5"/>')
    if row["l_stnfs_48_9"] is not None:
        l48 = map_by(min(bmax, row["l_stnfs_48_9"]))
        l32 = map_by(min(bmax, row["l_kb_32_9"]))
        lines.append(f'<rect x="{cx-0.4*bw:.1f}" y="{l48:.1f}" width="{bw}" height="{by1-l48:.1f}" fill="#38bdf8" rx="1.5"/>')
        lines.append(f'<rect x="{cx+0.8*bw:.1f}" y="{l32:.1f}" width="{bw}" height="{by1-l32:.1f}" fill="#a855f7" rx="1.5"/>')
    else:
        lines.append(f'<text x="{cx+0.7*bw:.1f}" y="{map_by(188):.1f}" fill="#94a3b8" font-family="DejaVu Sans,sans-serif" font-size="8" text-anchor="middle">k~r</text>')
    short = row["name"].replace("BLS12-", "B12-").replace("MNT", "M")
    lines.append(f'<text x="{cx:.1f}" y="{by1+16}" fill="#e2e8f0" font-family="DejaVu Sans,sans-serif" font-size="9" text-anchor="middle">{short}</text>')

lines.append('<rect x="515" y="378" width="12" height="10" fill="#22c55e" rx="2"/><text x="531" y="387" fill="#cbd5e1" font-family="DejaVu Sans,sans-serif" font-size="10">sqrt(r) Rho</text>')
lines.append('<rect x="610" y="378" width="12" height="10" fill="#38bdf8" rx="2"/><text x="626" y="387" fill="#cbd5e1" font-family="DejaVu Sans,sans-serif" font-size="10">L(48/9)</text>')
lines.append('<rect x="684" y="378" width="12" height="10" fill="#a855f7" rx="2"/><text x="700" y="387" fill="#cbd5e1" font-family="DejaVu Sans,sans-serif" font-size="10">L(32/9) KB</text>')
lines.append('<line x1="780" y1="383" x2="800" y2="383" stroke="#ef4444" stroke-width="1.5" stroke-dasharray="3,3"/><text x="805" y="387" fill="#fca5a5" font-family="DejaVu Sans,sans-serif" font-size="10">80-bit falsifier</text>')
lines.append('</svg>')

svg_path = ROOT / "REPORT.svg"
pdf_path = ROOT / "REPORT.pdf"
svg_path.write_text("\n".join(lines) + "\n")
subprocess.run(["rsvg-convert", "-f", "pdf", "-o", str(pdf_path), str(svg_path)], check=True)
print(f"REPORT.svg: {svg_path.stat().st_size} bytes, REPORT.pdf: {pdf_path.stat().st_size} bytes")
