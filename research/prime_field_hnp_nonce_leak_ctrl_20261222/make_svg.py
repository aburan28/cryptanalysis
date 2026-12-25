#!/usr/bin/env python3
"""Generate compact REPORT.svg (< 16 KiB) from results/measurements.json."""
from __future__ import annotations

import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA = json.loads((ROOT / "results" / "measurements.json").read_text())

W, H = 760, 290
LEAKS = [0, 1, 2, 3, 4, 6, 8]


def agg_rate(curve: str, leak: int) -> float:
    rows = [r for r in DATA["hnp_cells"] if r["curve"] == curve and r["leak_bits"] == leak]
    return sum(r["recovered"] for r in rows) / sum(r["trials"] for r in rows)


def agg_ns(curve: str, leak: int) -> float:
    rows = [r for r in DATA["hnp_cells"] if r["curve"] == curve and r["leak_bits"] == leak]
    return sum(r["mean_ns"] * r["trials"] for r in rows) / sum(r["trials"] for r in rows)


def agg_rho_ns(curve: str) -> float:
    rows = [r for r in DATA["rho_baselines"] if r["curve"] == curve]
    return sum(r["mean_ns"] * r["trials"] for r in rows) / sum(r["trials"] for r in rows)


def main() -> None:
    lines: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        '<text x="380" y="22" text-anchor="middle" font-family="DejaVu Sans,sans-serif" font-size="13" font-weight="bold" fill="#0f172a">HNP-NONCE-LEAK-CONTROL-20261222: Recovery Rate &amp; Wall Cost vs Blind Rho [pcc:unverified]</text>',
    ]

    # Left panel: recovery rate vs l
    lx0, ly0, lw, lh = 52, 48, 300, 190
    lines.append(f'<rect x="{lx0}" y="{ly0}" width="{lw}" height="{lh}" fill="#f8fafc" stroke="#cbd5e1"/>')
    lines.append(f'<text x="{lx0 + lw/2:.1f}" y="{ly0 - 8}" text-anchor="middle" font-family="DejaVu Sans,sans-serif" font-size="10" font-weight="bold" fill="#123d68">A. Exact Scalar Recovery [d]G == Q (%)</text>')
    for pct in (0, 25, 50, 75, 100):
        y = ly0 + lh - (pct / 100.0) * lh
        lines.append(f'<line x1="{lx0}" y1="{y:.1f}" x2="{lx0+lw}" y2="{y:.1f}" stroke="#e2e8f0" stroke-width="1"/>')
        lines.append(f'<text x="{lx0 - 6}" y="{y + 3:.1f}" text-anchor="end" font-family="DejaVu Sans,sans-serif" font-size="8" fill="#475569">{pct}%</text>')
    # 90% threshold line
    y90 = ly0 + lh - 0.90 * lh
    lines.append(f'<line x1="{lx0}" y1="{y90:.1f}" x2="{lx0+lw}" y2="{y90:.1f}" stroke="#dc2626" stroke-dasharray="4,3" stroke-width="1"/>')
    lines.append(f'<text x="{lx0 + lw - 2}" y="{y90 - 3:.1f}" text-anchor="end" font-family="DejaVu Sans,sans-serif" font-size="7" fill="#dc2626">90% gate</text>')

    def lx(l_val: int) -> float:
        return lx0 + 18 + (l_val / 8.0) * (lw - 36)

    for l_val in LEAKS:
        x = lx(l_val)
        lines.append(f'<text x="{x:.1f}" y="{ly0 + lh + 13}" text-anchor="middle" font-family="DejaVu Sans,sans-serif" font-size="8" fill="#475569">{l_val}</text>')
    lines.append(f'<text x="{lx0 + lw/2:.1f}" y="{ly0 + lh + 28}" text-anchor="middle" font-family="DejaVu Sans,sans-serif" font-size="9" fill="#334155">Leaked MSB nonce bits (l)</text>')

    for curve, color in (("toy32", "#0284c7"), ("toy48", "#d97706")):
        pts = [(lx(lv), ly0 + lh - agg_rate(curve, lv) * lh) for lv in LEAKS]
        poly = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        lines.append(f'<polyline fill="none" stroke="{color}" stroke-width="2" points="{poly}"/>')
        for x, y in pts:
            lines.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="{color}"/>')

    lines.append(f'<line x1="{lx0 + 16}" y1="{ly0 + 18}" x2="{lx0 + 34}" y2="{ly0 + 18}" stroke="#0284c7" stroke-width="2"/>')
    lines.append(f'<text x="{lx0 + 38}" y="{ly0 + 21}" font-family="DejaVu Sans,sans-serif" font-size="8" fill="#0f172a">toy32 (n=4.29e9)</text>')
    lines.append(f'<line x1="{lx0 + 16}" y1="{ly0 + 31}" x2="{lx0 + 34}" y2="{ly0 + 31}" stroke="#d97706" stroke-width="2"/>')
    lines.append(f'<text x="{lx0 + 38}" y="{ly0 + 34}" font-family="DejaVu Sans,sans-serif" font-size="8" fill="#0f172a">toy48 (n=2.81e14)</text>')

    # Right panel: log10 wall ns/solve
    rx0, ry0, rw, rh = 420, 48, 310, 190
    lines.append(f'<rect x="{rx0}" y="{ry0}" width="{rw}" height="{rh}" fill="#f8fafc" stroke="#cbd5e1"/>')
    lines.append(f'<text x="{rx0 + rw/2:.1f}" y="{ry0 - 8}" text-anchor="middle" font-family="DejaVu Sans,sans-serif" font-size="10" font-weight="bold" fill="#123d68">B. Mean Solve Time (log10 ns/solve)</text>')
    lo_exp, hi_exp = 4.5, 10.0

    def ry(ns: float) -> float:
        e = max(lo_exp, min(hi_exp, math.log10(max(ns, 1.0))))
        return ry0 + rh - ((e - lo_exp) / (hi_exp - lo_exp)) * rh

    for exp in (5, 6, 7, 8, 9, 10):
        y = ry(10.0 ** exp)
        lines.append(f'<line x1="{rx0}" y1="{y:.1f}" x2="{rx0+rw}" y2="{y:.1f}" stroke="#e2e8f0" stroke-width="1"/>')
        lines.append(f'<text x="{rx0 - 6}" y="{y + 3:.1f}" text-anchor="end" font-family="DejaVu Sans,sans-serif" font-size="8" fill="#475569">1e{exp}</text>')

    def rx(l_val: int) -> float:
        return rx0 + 18 + (l_val / 8.0) * (rw - 36)

    for l_val in LEAKS:
        x = rx(l_val)
        lines.append(f'<text x="{x:.1f}" y="{ry0 + rh + 13}" text-anchor="middle" font-family="DejaVu Sans,sans-serif" font-size="8" fill="#475569">{l_val}</text>')
    lines.append(f'<text x="{rx0 + rw/2:.1f}" y="{ry0 + rh + 28}" text-anchor="middle" font-family="DejaVu Sans,sans-serif" font-size="9" fill="#334155">Leaked MSB nonce bits (l)</text>')

    for curve, color, label in (("toy32", "#0284c7", "rho32"), ("toy48", "#d97706", "rho48")):
        r_ns = agg_rho_ns(curve)
        y_rho = ry(r_ns)
        lines.append(f'<line x1="{rx0}" y1="{y_rho:.1f}" x2="{rx0+rw}" y2="{y_rho:.1f}" stroke="{color}" stroke-dasharray="5,3" stroke-width="1.2"/>')
        lines.append(f'<text x="{rx0 + rw - 4}" y="{y_rho - 3:.1f}" text-anchor="end" font-family="DejaVu Sans,sans-serif" font-size="7" fill="{color}">{label}: {r_ns/1e6:.1f} ms</text>')
        pts = [(rx(lv), ry(agg_ns(curve, lv))) for lv in LEAKS]
        poly = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        lines.append(f'<polyline fill="none" stroke="{color}" stroke-width="2" points="{poly}"/>')
        for x, y in pts:
            lines.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="{color}"/>')

    lines.append("</svg>\n")
    out = ROOT / "REPORT.svg"
    out.write_text("\n".join(lines))
    print(f"Wrote {out} ({out.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
