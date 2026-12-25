#!/usr/bin/env python3
"""Render REPORT.svg (< 64 KiB) from results/measurements.json.

Visualizes (left) pooled cold mean wall-clock ms/solve and ops30 scaling vs log2(r)
across uniform-cofactor (h = 4) q in {619, 911, 1327, 1801, 2411, 3203}, and (right)
2LP / rho and 1LP / rho dual ops30 & wall-clock crossover ratios + balanced 2LP cycles.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA = json.loads((ROOT / "results" / "measurements.json").read_text(encoding="utf-8"))
OUT = ROOT / "REPORT.svg"


def main() -> None:
    pss = DATA["prime_summaries"]
    ols = DATA["ols_6_primes"]

    w, h = 940, 445
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect width="100%" height="100%" fill="#f8fafc"/>',
        '<text x="470" y="24" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="13.5" font-weight="bold" fill="#0f172a">'
        "HUMBERT-G5-2LP-WALL-CROSSOVER-20261222 — Uniform h=4 F_{q^4} GTTD 2LP vs 1LP &amp; W=16 Pollard rho [pcc:unverified]</text>",
        '<text x="470" y="40" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="10.0" fill="#991b1b">'
        "Extension-Field E / F_{q^4} Weil-Descent Result ONLY (transfers_to_prime_field_fp = false; does NOT transfer to prime-field E(F_p))</text>",
    ]

    xs = [ps["r_bits"] for ps in pss]
    xmin, xmax = min(xs) - 0.65, max(xs) + 0.65

    # Panel A (Left): Cold Mean Wall-Clock Latency (ms/solve, log10 scale) vs log2(r)
    lx0, ly0, lw, lh = 66, 70, 380, 285
    svg.append(f'<rect x="{lx0}" y="{ly0}" width="{lw}" height="{lh}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>')
    svg.append(
        f'<text x="{lx0 + lw / 2}" y="{ly0 - 9}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="10.8" font-weight="bold" fill="#1e3a8a">'
        "Panel A: Pooled (n=10) Cold Wall-Clock ms/solve vs log2(r) (h=4)</text>"
    )

    w_series = [
        ("humbert_1lp_2core", "mean_1lp_ns", "#d97706", "1LP 2-core (wall ms)"),
        ("humbert_2lp_gttd", "mean_2lp_ns", "#059669", "2LP GTTD (wall ms)"),
        ("cyclefree_pollard_rho", "mean_rho_ns", "#1d4ed8", "Pollard rho W=16 (wall ms)"),
    ]
    all_y = [math.log10(ps["pooled"][key] / 1e6) for _, key, _, _ in w_series for ps in pss]
    ymin, ymax = 1.0, 2.95

    def px_l(x: float) -> float:
        return lx0 + (x - xmin) / (xmax - xmin) * lw

    def py_l(y: float) -> float:
        return ly0 + lh - (y - ymin) / (ymax - ymin) * lh

    for ms_val, lbl in [(15, "15 ms"), (30, "30 ms"), (60, "60 ms"), (120, "120 ms"), (250, "250 ms"), (500, "500 ms")]:
        lv = math.log10(ms_val)
        if ymin <= lv <= ymax:
            yp = py_l(lv)
            svg.append(f'<line x1="{lx0}" y1="{yp:.1f}" x2="{lx0 + lw}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="0.8"/>')
            svg.append(
                f'<text x="{lx0 - 6}" y="{yp + 3.2:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="8.5" fill="#475569">{lbl}</text>'
            )

    for ps in pss:
        xp = px_l(ps["r_bits"])
        svg.append(f'<line x1="{xp:.1f}" y1="{ly0}" x2="{xp:.1f}" y2="{ly0 + lh}" stroke="#f1f5f9" stroke-width="0.8"/>')
        svg.append(
            f'<text x="{xp:.1f}" y="{ly0 + lh + 13}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8.2" fill="#334155">q={ps["q"]}</text>'
        )
        svg.append(
            f'<text x="{xp:.1f}" y="{ly0 + lh + 24}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.6" fill="#64748b">{ps["r_bits"]:.1f}b</text>'
        )

    for s_id, key, color, _label in w_series:
        pts = [(px_l(ps["r_bits"]), py_l(math.log10(ps["pooled"][key] / 1e6))) for ps in pss]
        d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        dash = ' stroke-dasharray="5,3"' if s_id == "cyclefree_pollard_rho" else ""
        svg.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="2.2"{dash}/>')
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.3" fill="{color}"/>')

    # Panel B (Right): Dual Crossover Ratios (ops30 & wall-clock) vs Pollard rho
    rx0, ry0, rw, rh = 512, 70, 390, 285
    svg.append(f'<rect x="{rx0}" y="{ry0}" width="{rw}" height="{rh}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>')
    svg.append(
        f'<text x="{rx0 + rw / 2}" y="{ry0 - 9}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="10.8" font-weight="bold" fill="#1e3a8a">'
        "Panel B: IC / Pollard rho ops30 &amp; Wall Ratios + Balanced 2LP Cycles</text>"
    )

    r_series = [
        ("ratio_1lp_over_rho_mean_ns", "#f59e0b", "1LP / rho wall", True),
        ("ratio_1lp_over_rho_mean_ops30", "#b45309", "1LP / rho ops30", False),
        ("ratio_2lp_over_rho_mean_ns", "#10b981", "2LP / rho wall", True),
        ("ratio_2lp_over_rho_mean_ops30", "#047857", "2LP / rho ops30", False),
    ]
    rymin, rymax = -0.72, 0.85

    def px_r(x: float) -> float:
        return rx0 + (x - xmin) / (xmax - xmin) * rw

    def py_r(y: float) -> float:
        return ry0 + rh - (y - rymin) / (rymax - rymin) * rh

    for val, lbl in [
        (0.25, "0.25x"),
        (0.35, "0.35x"),
        (0.50, "0.50x"),
        (0.65, "0.65x gate"),
        (1.00, "1.00x parity"),
        (2.00, "2.0x"),
        (4.00, "4.0x"),
    ]:
        lv = math.log10(val)
        if rymin <= lv <= rymax:
            yp = py_r(lv)
            if val == 1.0:
                col, sw, dash = "#0f172a", "1.4", ' stroke-dasharray="4,3"'
            elif val == 0.65:
                col, sw, dash = "#dc2626", "1.2", ' stroke-dasharray="3,3"'
            else:
                col, sw, dash = "#e2e8f0", "0.8", ""
            svg.append(f'<line x1="{rx0}" y1="{yp:.1f}" x2="{rx0 + rw}" y2="{yp:.1f}" stroke="{col}" stroke-width="{sw}"{dash}/>')
            svg.append(
                f'<text x="{rx0 - 5}" y="{yp + 3.2:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="8.0" fill="#334155">{lbl}</text>'
            )

    for ps in pss:
        xp = px_r(ps["r_bits"])
        svg.append(
            f'<text x="{xp:.1f}" y="{ry0 + rh + 13}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8.2" fill="#334155">q={ps["q"]}</text>'
        )
        svg.append(
            f'<text x="{xp:.1f}" y="{ry0 + rh + 24}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="7.6" fill="#047857">{ps["pooled"]["mean_2lp_balanced_cycles"]:.0f} cyc</text>'
        )

    for key, color, _lbl, dashed in r_series:
        pts = [(px_r(ps["r_bits"]), py_r(math.log10(ps["pooled"][key]))) for ps in pss]
        d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        dash = ' stroke-dasharray="5,2.5"' if dashed else ""
        svg.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="2.1"{dash}/>')
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.1" fill="{color}"/>')

    # Bottom legend
    leg_y = 412
    svg.append(f'<rect x="30" y="{leg_y - 17}" width="880" height="35" rx="4" fill="#ffffff" stroke="#cbd5e1" stroke-width="0.9"/>')
    s_2lp_ops = ols["humbert_2lp_gttd_ops30"]["slope_log_r"]
    s_2lp_wall = ols["humbert_2lp_gttd_wall_ns"]["slope_log_r"]
    s_1lp_ops = ols["humbert_1lp_2core_ops30"]["slope_log_r"]
    s_rho_ops = ols["cyclefree_pollard_rho_ops30"]["slope_log_r"]
    items = [
        ("#047857", False, f"2LP GTTD ops30 (slope {s_2lp_ops:.3f}, 0.249x@3203)"),
        ("#10b981", True, f"2LP GTTD wall (slope {s_2lp_wall:.3f}, 0.365x@3203)"),
        ("#d97706", False, f"1LP 2-core (ops slope {s_1lp_ops:.3f}, 0.471x@3203)"),
        ("#1d4ed8", True, f"Pollard rho W=16 (ops slope {s_rho_ops:.3f})"),
    ]
    lx_cur = 42
    for color, dashed, text in items:
        dash = ' stroke-dasharray="4,2"' if dashed else ""
        svg.append(f'<line x1="{lx_cur}" y1="{leg_y}" x2="{lx_cur + 17}" y2="{leg_y}" stroke="{color}" stroke-width="2.5"{dash}/>')
        svg.append(
            f'<text x="{lx_cur + 22}" y="{leg_y + 3.5}" font-family="DejaVu Sans, sans-serif" font-size="8.2" fill="#0f172a">{text}</text>'
        )
        lx_cur += 218

    svg.append("</svg>\n")
    OUT.write_text("\n".join(svg), encoding="utf-8")
    print(f"{OUT} ({OUT.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
