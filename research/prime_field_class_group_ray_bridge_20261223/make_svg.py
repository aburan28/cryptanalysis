#!/usr/bin/env python3
"""Render REPORT.svg (< 64 KiB) from results/measurements.json.

Visualization-only script: performs zero curve arithmetic.
"""
from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA = json.loads((ROOT / "results" / "measurements.json").read_text(encoding="utf-8"))
OUT = ROOT / "REPORT.svg"

FEAT_COLORS = {
    "velu_w1_hensel": "#0284c7",
    "greenberg_can_jet1": "#0d9488",
    "twist_torsion_ray_fiber": "#7c3aed",
    "velu_branch_selector": "#db2777",
    "chm_full_denom_vec": "#475569",
    "velu_half_denom_vec": "#ea580c",
}
DISC_COLORS = {23: "#1d4ed8", 31: "#059669", 59: "#dc2626"}


def build_svg() -> str:
    w, h = 920, 440
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect width="100%" height="100%" fill="#f8fafc"/>',
        '<text x="460" y="28" text-anchor="middle" font-family="DejaVu Sans" font-size="15" font-weight="bold" fill="#0f172a">'
        "CLASS-GROUP-RAY-FIBER-BRIDGE-20261223: Volcano Ray-Fiber / CHM MI z-Scores &amp; Crater Walk vs Rho [pcc:unverified]"
        "</text>",
    ]

    # Left panel: Pooled MI z-scores across all 66 prime-order feature cells vs +-3.5 sigma
    lx0, ly0, lw, lh = 58, 56, 380, 310
    lines.append(
        f'<rect x="{lx0}" y="{ly0}" width="{lw}" height="{lh}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>'
    )
    lines.append(
        f'<text x="{lx0 + lw / 2}" y="{ly0 - 10}" text-anchor="middle" font-family="DejaVu Sans" font-size="11.5" font-weight="bold" fill="#1e3a8a">'
        "A. Prime-Order Feature MI z-Scores (66 Cells vs 3.5 sigma)"
        "</text>"
    )

    def y_of_z(z: float) -> float:
        zc = max(-4.5, min(4.5, z))
        return ly0 + lh - ((zc + 4.5) / 9.0) * lh

    for zv in [-3.5, -2.0, 0.0, 2.0, 3.5]:
        yp = y_of_z(zv)
        col = "#dc2626" if abs(zv) == 3.5 else ("#94a3b8" if zv == 0.0 else "#e2e8f0")
        dash = ' stroke-dasharray="5,4"' if abs(zv) == 3.5 else ""
        lines.append(
            f'<line x1="{lx0}" y1="{yp:.1f}" x2="{lx0 + lw}" y2="{yp:.1f}" stroke="{col}" stroke-width="1.1"{dash}/>'
        )
        lines.append(
            f'<text x="{lx0 - 6}" y="{yp + 3.5:.1f}" text-anchor="end" font-family="DejaVu Sans" font-size="9" fill="#334155">{zv:+.1f}</text>'
        )

    fcells = DATA["feature_cells"]
    for idx, c in enumerate(fcells):
        xp = lx0 + 12 + (idx / max(1, len(fcells) - 1)) * (lw - 24)
        yp = y_of_z(float(c["z_pooled"]))
        col = FEAT_COLORS.get(c["feature"], "#334155")
        lines.append(f'<circle cx="{xp:.1f}" cy="{yp:.1f}" r="3.4" fill="{col}" opacity="0.88"/>')

    lines.append(
        f'<text x="{lx0 + lw / 2}" y="{ly0 + lh + 20}" text-anchor="middle" font-family="DejaVu Sans" font-size="9.5" fill="#334155">'
        "Feature cell index (Arm A1 Z/p^2 Z, Arm A2 Cl(ell^2 O) floor, Arm B1 CHM/Velu)"
        "</text>"
    )

    # Legend for Left Panel
    leg_items = [
        ("velu_w1_hensel", "A1 Velu w1"),
        ("greenberg_can_jet1", "A1 Greenberg xi"),
        ("twist_torsion_ray_fiber", "A2 Twist ray"),
        ("velu_branch_selector", "A2 Velu branch"),
        ("chm_full_denom_vec", "B1 CHM full (=0)"),
        ("velu_half_denom_vec", "B1 Velu half-den"),
    ]
    for i, (k, label) in enumerate(leg_items):
        col = FEAT_COLORS[k]
        gx = lx0 + (i % 3) * 128
        gy = ly0 + lh + 38 + (i // 3) * 16
        lines.append(f'<circle cx="{gx + 5}" cy="{gy - 3}" r="3.5" fill="{col}"/>')
        lines.append(
            f'<text x="{gx + 13}" y="{gy}" font-family="DejaVu Sans" font-size="8.5" fill="#1e293b">{label}</text>'
        )

    # Right panel: Arm B(ii) Cold Blind crater_bridged_rho / cyclefree_pollard_rho ops30 across 14..20 bits
    rx0, ry0, rw, rh = 505, 56, 380, 310
    lines.append(
        f'<rect x="{rx0}" y="{ry0}" width="{rw}" height="{rh}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>'
    )
    lines.append(
        f'<text x="{rx0 + rw / 2}" y="{ry0 - 10}" text-anchor="middle" font-family="DejaVu Sans" font-size="11.5" font-weight="bold" fill="#1e3a8a">'
        "B. Cold Blind log2(ops30): Crater Walk vs Single-Curve Rho"
        "</text>"
    )

    dcells = DATA["dlp_cells"]
    all_ops = [float(c["crater_mean_ops30"]) for c in dcells] + [
        float(c["rho_mean_ops30"]) for c in dcells
    ]
    import math

    ymin = math.floor(min(math.log2(v) for v in all_ops) * 2) / 2.0 - 0.3
    ymax = math.ceil(max(math.log2(v) for v in all_ops) * 2) / 2.0 + 0.3

    def x_of_bits(b: int) -> float:
        return rx0 + 28 + ((b - 14) / 6.0) * (rw - 56)

    def y_of_log2(lv: float) -> float:
        return ry0 + rh - ((lv - ymin) / (ymax - ymin)) * rh

    for step_i in range(6):
        lv = ymin + (step_i / 5.0) * (ymax - ymin)
        yp = y_of_log2(lv)
        lines.append(
            f'<line x1="{rx0}" y1="{yp:.1f}" x2="{rx0 + rw}" y2="{yp:.1f}" stroke="#e2e8f0" stroke-width="1"/>'
        )
        lines.append(
            f'<text x="{rx0 - 6}" y="{yp + 3.5:.1f}" text-anchor="end" font-family="DejaVu Sans" font-size="9" fill="#334155">{lv:.1f}</text>'
        )

    for b in [14, 16, 18, 20]:
        xp = x_of_bits(b)
        lines.append(
            f'<line x1="{xp:.1f}" y1="{ry0}" x2="{xp:.1f}" y2="{ry0 + rh}" stroke="#f1f5f9" stroke-width="1"/>'
        )
        lines.append(
            f'<text x="{xp:.1f}" y="{ry0 + rh + 14}" text-anchor="middle" font-family="DejaVu Sans" font-size="9" fill="#334155">{b}b</text>'
        )

    for disc in [23, 31, 59]:
        sub = sorted([c for c in dcells if c["disc_abs"] == disc], key=lambda x: x["bits"])
        col = DISC_COLORS[disc]
        pts_c = " ".join(
            f"{x_of_bits(c['bits']):.1f},{y_of_log2(math.log2(float(c['crater_mean_ops30']))):.1f}"
            for c in sub
        )
        pts_r = " ".join(
            f"{x_of_bits(c['bits']):.1f},{y_of_log2(math.log2(float(c['rho_mean_ops30']))):.1f}"
            for c in sub
        )
        lines.append(f'<polyline fill="none" stroke="{col}" stroke-width="2.1" points="{pts_c}"/>')
        lines.append(
            f'<polyline fill="none" stroke="{col}" stroke-width="1.8" stroke-dasharray="5,4" points="{pts_r}"/>'
        )
        for c in sub:
            xc = x_of_bits(c["bits"])
            yc = y_of_log2(math.log2(float(c["crater_mean_ops30"])))
            yr = y_of_log2(math.log2(float(c["rho_mean_ops30"])))
            lines.append(f'<circle cx="{xc:.1f}" cy="{yc:.1f}" r="3.6" fill="{col}"/>')
            lines.append(
                f'<rect x="{xc - 3.0:.1f}" y="{yr - 3.0:.1f}" width="6.0" height="6.0" fill="#ffffff" stroke="{col}" stroke-width="1.6"/>'
            )

    lines.append(
        f'<text x="{rx0 + rw / 2}" y="{ry0 + rh + 28}" text-anchor="middle" font-family="DejaVu Sans" font-size="9.5" fill="#334155">'
        "Prime bit length (solid = crater_bridged_rho, dashed = cyclefree_pollard_rho)"
        "</text>"
    )
    for idx, disc in enumerate([23, 31, 59]):
        col = DISC_COLORS[disc]
        gx = rx0 + 18 + idx * 124
        gy = ry0 + rh + 48
        lines.append(f'<line x1="{gx}" y1="{gy - 3}" x2="{gx + 18}" y2="{gy - 3}" stroke="{col}" stroke-width="2.2"/>')
        lines.append(
            f'<text x="{gx + 23}" y="{gy}" font-family="DejaVu Sans" font-size="8.8" fill="#1e293b">|D0|={disc} (h=3)</text>'
        )

    lines.append("</svg>\n")
    return "\n".join(lines)


if __name__ == "__main__":
    svg = build_svg()
    OUT.write_text(svg, encoding="utf-8")
    assert OUT.stat().st_size < 65536
    print(f"{OUT} ({OUT.stat().st_size} bytes)")
