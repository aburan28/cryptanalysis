#!/usr/bin/env python3
"""Render REPORT.svg (< 64 KiB) from results/measurements.json.

Visualizes (left) log10(mean ops30) vs log2(r) across q in {127..1327} for
humbert_0lp, humbert_1lp_2core, humbert_2lp_gttd, humbert_0lp_full, and
cyclefree_pollard_rho, and (right) IC / rho ops30 ratio + balanced 2LP cycle counts.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA = json.loads((ROOT / "results" / "measurements.json").read_text(encoding="utf-8"))
OUT = ROOT / "REPORT.svg"


def main() -> None:
    pms = DATA["prime_means"]
    ols_all = DATA["ols_all_7_primes"]

    w, h = 920, 440
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect width="100%" height="100%" fill="#f8fafc"/>',
        '<text x="460" y="26" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="14.5" font-weight="bold" fill="#0f172a">'
        "HUMBERT-G5-2LP-GTTD-20261222 — Genus-5 Humbert GTTD 2LP vs 0LP, 1LP &amp; Pollard rho over F_{q^4} [pcc:unverified]</text>",
    ]

    # Left panel: log10(ops30) vs log2(r)
    lx0, ly0, lw, lh = 65, 58, 375, 295
    svg.append(f'<rect x="{lx0}" y="{ly0}" width="{lw}" height="{lh}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>')
    svg.append(
        f'<text x="{lx0 + lw / 2}" y="{ly0 - 10}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="11" font-weight="bold" fill="#1e3a8a">'
        "Panel A: Cold Mean ops30 vs Subgroup Bit-Length log2(r)</text>"
    )

    xs = [pm["r_bits"] for pm in pms]
    xmin, xmax = min(xs) - 0.6, max(xs) + 0.6
    series = [
        ("humbert_0lp", "mean_0lp_ops30", "#dc2626", "0LP (GTTD B)"),
        ("humbert_1lp_2core", "mean_1lp_ops30", "#d97706", "1LP 2-core"),
        ("humbert_2lp_gttd", "mean_2lp_ops30", "#059669", "2LP GTTD"),
        ("humbert_0lp_full", "mean_0lp_full_ops30", "#7c3aed", "0LP full iota"),
        ("cyclefree_pollard_rho", "mean_rho_ops30", "#1d4ed8", "Pollard rho"),
    ]
    all_y = [math.log10(pm[key]) for _, key, _, _ in series for pm in pms]
    ymin = math.floor(min(all_y) * 2) / 2.0 - 0.15
    ymax = math.ceil(max(all_y) * 2) / 2.0 + 0.15

    def px_l(x: float) -> float:
        return lx0 + (x - xmin) / (xmax - xmin) * lw

    def py_l(y: float) -> float:
        return ly0 + lh - (y - ymin) / (ymax - ymin) * lh

    for ytick in range(int(math.ceil(ymin)), int(math.floor(ymax)) + 1):
        yp = py_l(float(ytick))
        svg.append(f'<line x1="{lx0}" y1="{yp:.1f}" x2="{lx0 + lw}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.8"/>')
        svg.append(
            f'<text x="{lx0 - 6}" y="{yp + 3.5:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="9" fill="#475569">10^{ytick}</text>'
        )

    for pm in pms:
        xp = px_l(pm["r_bits"])
        svg.append(f'<line x1="{xp:.1f}" y1="{ly0}" x2="{xp:.1f}" y2="{ly0 + lh}" stroke="#f1f5f9" stroke-width="0.8"/>')
        svg.append(
            f'<text x="{xp:.1f}" y="{ly0 + lh + 14}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8.2" fill="#334155">q={pm["q"]}</text>'
        )
        svg.append(
            f'<text x="{xp:.1f}" y="{ly0 + lh + 25}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.6" fill="#64748b">{pm["r_bits"]:.1f}b</text>'
        )

    for s_id, key, color, _label in series:
        pts = [(px_l(pm["r_bits"]), py_l(math.log10(pm[key]))) for pm in pms]
        d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        dash = ' stroke-dasharray="5,3"' if s_id == "cyclefree_pollard_rho" else ""
        svg.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="2.1"{dash}/>')
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="{color}"/>')

    # Right panel: IC / rho ratio (log10 scale) across q + balanced 2LP cycles labels
    rx0, ry0, rw, rh = 505, 58, 380, 295
    svg.append(f'<rect x="{rx0}" y="{ry0}" width="{rw}" height="{rh}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>')
    svg.append(
        f'<text x="{rx0 + rw / 2}" y="{ry0 - 10}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="11" font-weight="bold" fill="#1e3a8a">'
        "Panel B: IC / Pollard rho ops30 Ratio &amp; Balanced 2LP Cycles</text>"
    )

    r_series = [
        ("ratio_0lp_over_rho", "#dc2626", "0LP / rho"),
        ("ratio_1lp_over_rho", "#d97706", "1LP / rho"),
        ("ratio_2lp_over_rho", "#059669", "2LP / rho"),
        ("ratio_0lp_full_over_rho", "#7c3aed", "0LP-full / rho"),
    ]
    ry_vals = [math.log10(pm[k]) for k, _, _ in r_series for pm in pms]
    rymin = min(-0.6, math.floor(min(ry_vals) * 2) / 2.0 - 0.15)
    rymax = max(2.2, math.ceil(max(ry_vals) * 2) / 2.0 + 0.15)

    def px_r(x: float) -> float:
        return rx0 + (x - xmin) / (xmax - xmin) * rw

    def py_r(y: float) -> float:
        return ry0 + rh - (y - rymin) / (rymax - rymin) * rh

    for val, lbl in [(0.25, "0.25x"), (0.5, "0.5x"), (1.0, "1.0x (parity)"), (2.0, "2x"), (5.0, "5x"), (10.0, "10x"), (50.0, "50x"), (100.0, "100x")]:
        lv = math.log10(val)
        if rymin <= lv <= rymax:
            yp = py_r(lv)
            col = "#0f172a" if val == 1.0 else "#e2e8f0"
            sw = "1.4" if val == 1.0 else "0.8"
            dash = ' stroke-dasharray="4,3"' if val == 1.0 else ""
            svg.append(f'<line x1="{rx0}" y1="{yp:.1f}" x2="{rx0 + rw}" y2="{yp:.1f}" stroke="{col}" stroke-width="{sw}"{dash}/>')
            svg.append(
                f'<text x="{rx0 - 5}" y="{yp + 3.2:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="8.2" fill="#334155">{lbl}</text>'
            )

    for pm in pms:
        xp = px_r(pm["r_bits"])
        svg.append(
            f'<text x="{xp:.1f}" y="{ry0 + rh + 14}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8.2" fill="#334155">q={pm["q"]}</text>'
        )
        svg.append(
            f'<text x="{xp:.1f}" y="{ry0 + rh + 25}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.6" fill="#059669">{pm["mean_2lp_balanced_cycles"]:.0f} cyc</text>'
        )

    for key, color, _lbl in r_series:
        pts = [(px_r(pm["r_bits"]), py_r(math.log10(pm[key]))) for pm in pms]
        d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        svg.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="2.2"/>')
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="{color}"/>')

    # Bottom legend with fitted OLS slopes vs log(r)
    leg_y = 408
    svg.append(f'<rect x="35" y="{leg_y - 16}" width="850" height="34" rx="4" fill="#ffffff" stroke="#cbd5e1" stroke-width="0.9"/>')
    lx_cur = 48
    for s_id, _key, color, label in series:
        sl = ols_all[s_id]["slope_log_r"]
        svg.append(f'<line x1="{lx_cur}" y1="{leg_y}" x2="{lx_cur + 18}" y2="{leg_y}" stroke="{color}" stroke-width="2.5"/>')
        svg.append(
            f'<text x="{lx_cur + 23}" y="{leg_y + 3.5}" font-family="DejaVu Sans, sans-serif" font-size="8.5" fill="#0f172a">'
            f"{label} (slope {sl:.3f})</text>"
        )
        lx_cur += 168

    svg.append("</svg>\n")
    OUT.write_text("\n".join(svg), encoding="utf-8")
    print(f"{OUT} ({OUT.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
