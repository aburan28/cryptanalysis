#!/usr/bin/env python3
"""Generate REPORT.svg (< 64 KiB) from results/measurements.json."""
from __future__ import annotations

import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA_PATH = ROOT / "results" / "measurements.json"
OUT_SVG = ROOT / "REPORT.svg"


def main() -> None:
    data = json.loads(DATA_PATH.read_text(encoding="utf-8"))
    padic_cells = data["padic_pooled_cells"]
    cm_cells = data["cm_cells"]
    psum = data["padic_summary"]
    csum = data["cm_summary"]

    w, h = 920, 480
    lines: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect width="100%" height="100%" fill="#f8fafc"/>',
        '<text x="460" y="28" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="15" font-weight="bold" fill="#0f172a">'
        "PADIC-CANONICAL-CM-LIFT-20261222: p-adic Canonical Torsor Test &amp; CM Hilbert Q-Lift Scaling [pcc:unverified]</text>",
        f'<text x="460" y="47" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="11" fill="#334155">'
        f'Verdict: {data["verdict"]} (falsifier_fired={str(data["falsifier_fired"]).lower()}) · '
        f'Planted={psum["planted_passed"]}/{psum["planted_total"]} · Anomalous={psum["anomalous_passed"]}/{psum["anomalous_total"]} · '
        f'Max blind sigma={psum["max_pooled_sigma"]:.2f} · CM min ops30 ratio (20-22b)={csum["min_ops30_ratio_20_22"]:.2f}x [pcc:unverified]</text>',
    ]

    # Left Panel: p-adic canonical blind lift z-scores
    lx0, ly0, lw, lh = 58, 86, 372, 320
    lines.append(f'<rect x="{lx0}" y="{ly0}" width="{lw}" height="{lh}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append(
        f'<text x="{lx0 + lw / 2:.1f}" y="{ly0 - 10}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="11.5" font-weight="bold" fill="#1e3a8a">'
        "Part 1: Blind E^can(Z/p^3 Z) Lift psi-Ratio z-Score (sigma)</text>"
    )

    y_min, y_max = -4.0, 4.0

    def map_ly(val: float) -> float:
        clamped = max(y_min, min(y_max, val))
        return ly0 + lh - (clamped - y_min) / (y_max - y_min) * lh

    # Shaded [-3, +3] null band
    y_pos3 = map_ly(3.0)
    y_neg3 = map_ly(-3.0)
    y_zero = map_ly(0.0)
    lines.append(
        f'<rect x="{lx0}" y="{y_pos3:.1f}" width="{lw}" height="{y_neg3 - y_pos3:.1f}" fill="#eff6ff" opacity="0.7"/>'
    )
    lines.append(
        f'<line x1="{lx0}" y1="{y_pos3:.1f}" x2="{lx0 + lw}" y2="{y_pos3:.1f}" stroke="#dc2626" stroke-width="1.2" stroke-dasharray="5,4"/>'
    )
    lines.append(
        f'<line x1="{lx0}" y1="{y_neg3:.1f}" x2="{lx0 + lw}" y2="{y_neg3:.1f}" stroke="#94a3b8" stroke-width="1.0" stroke-dasharray="4,4"/>'
    )
    lines.append(
        f'<line x1="{lx0}" y1="{y_zero:.1f}" x2="{lx0 + lw}" y2="{y_zero:.1f}" stroke="#475569" stroke-width="1.0"/>'
    )
    lines.append(
        f'<text x="{lx0 + lw - 6}" y="{y_pos3 - 4:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="9" fill="#dc2626">+3.0 sigma falsifier</text>'
    )

    for tick in [-3, -2, -1, 0, 1, 2, 3]:
        ty = map_ly(float(tick))
        lines.append(f'<line x1="{lx0 - 4}" y1="{ty:.1f}" x2="{lx0}" y2="{ty:.1f}" stroke="#64748b"/>')
        lines.append(
            f'<text x="{lx0 - 7}" y="{ty + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="9" fill="#334155">{tick:+d}</text>'
        )

    primes = [101, 257, 509, 1009]
    rules = [
        ("y_hensel", "#2563eb", "y-Hensel"),
        ("x_teichmuller", "#059669", "x-Teich"),
        ("phi2_isogeny", "#d97706", "Phi2-dupl"),
        ("min_padic_val", "#7c3aed", "min-v_p"),
    ]
    group_w = lw / len(primes)
    for pidx, pv in enumerate(primes):
        gx = lx0 + (pidx + 0.5) * group_w
        lines.append(
            f'<text x="{gx:.1f}" y="{ly0 + lh + 17}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="9.5" fill="#1e293b">p={pv}</text>'
        )
        for ridx, (rslug, rcol, _rlbl) in enumerate(rules):
            cell = next(c for c in padic_cells if c["p"] == pv and c["rule"] == rslug)
            bx = gx + (ridx - 1.5) * 16.0
            by = map_ly(cell["pooled_sigma"])
            top_y = min(by, y_zero)
            bh = max(1.5, abs(by - y_zero))
            lines.append(
                f'<rect x="{bx - 5.5:.1f}" y="{top_y:.1f}" width="11" height="{bh:.1f}" fill="{rcol}" opacity="0.88"/>'
            )
            lines.append(f'<circle cx="{bx:.1f}" cy="{by:.1f}" r="2.6" fill="{rcol}"/>')

    # Legend for Left Panel
    for ridx, (_rslug, rcol, rlbl) in enumerate(rules):
        leg_x = lx0 + 10 + ridx * 90
        leg_y = ly0 + lh + 36
        lines.append(f'<rect x="{leg_x}" y="{leg_y - 8}" width="10" height="10" fill="{rcol}"/>')
        lines.append(
            f'<text x="{leg_x + 14}" y="{leg_y}" font-family="DejaVu Sans, sans-serif" font-size="9" fill="#1e293b">{rlbl}</text>'
        )

    # Right Panel: Small-|D| CM Q-lift cold blind DLP log10(ops30) vs cyclefree_pollard_rho
    rx0, ry0, rw, rh = 492, 86, 392, 320
    lines.append(f'<rect x="{rx0}" y="{ry0}" width="{rw}" height="{rh}" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append(
        f'<text x="{rx0 + rw / 2:.1f}" y="{ry0 - 10}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="11.5" font-weight="bold" fill="#1e3a8a">'
        "Part 2: Small-|D| CM Q-Lift DLP vs Pollard Rho (log10 ops30)</text>"
    )

    bits_list = [16, 18, 20, 22]
    all_ops = [c["cm_mean_ops30"] for c in cm_cells] + [c["rho_mean_ops30"] for c in cm_cells]
    ly_min = math.floor(min(math.log10(v) for v in all_ops) * 2.0) / 2.0
    ly_max = math.ceil(max(math.log10(v) for v in all_ops) * 2.0) / 2.0

    def map_rx(b: int) -> float:
        return rx0 + 28 + (b - 16) / 6.0 * (rw - 56)

    def map_ry(ops_val: float) -> float:
        lv = math.log10(max(1.0, ops_val))
        return ry0 + rh - (lv - ly_min) / (ly_max - ly_min) * rh

    t_val = ly_min
    while t_val <= ly_max + 1e-9:
        ty = ry0 + rh - (t_val - ly_min) / (ly_max - ly_min) * rh
        lines.append(f'<line x1="{rx0}" y1="{ty:.1f}" x2="{rx0 + rw}" y2="{ty:.1f}" stroke="#e2e8f0"/>')
        lines.append(
            f'<text x="{rx0 - 6}" y="{ty + 3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="9" fill="#334155">10^{t_val:.1f}</text>'
        )
        t_val += 0.5

    for b in bits_list:
        bx = map_rx(b)
        lines.append(f'<line x1="{bx:.1f}" y1="{ry0 + rh}" x2="{bx:.1f}" y2="{ry0 + rh + 4}" stroke="#64748b"/>')
        lines.append(
            f'<text x="{bx:.1f}" y="{ry0 + rh + 17}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="9.5" fill="#1e293b">{b}-bit</text>'
        )

    disc_palette = [
        (7, "#2563eb"),
        (8, "#059669"),
        (11, "#d97706"),
        (19, "#7c3aed"),
        (43, "#db2777"),
    ]
    for disc, col in disc_palette:
        d_cells = sorted([c for c in cm_cells if c["disc"] == disc], key=lambda x: x["bits"])
        pts_cm = " ".join(f"{map_rx(c['bits']):.1f},{map_ry(c['cm_mean_ops30']):.1f}" for c in d_cells)
        lines.append(f'<polyline fill="none" stroke="{col}" stroke-width="1.9" points="{pts_cm}"/>')
        for c in d_cells:
            lines.append(
                f'<circle cx="{map_rx(c["bits"]):.1f}" cy="{map_ry(c["cm_mean_ops30"]):.1f}" r="3.0" fill="{col}"/>'
            )

    # Mean cyclefree_pollard_rho baseline curve (dashed dark slate)
    rho_pts = []
    for b in bits_list:
        b_cells = [c["rho_mean_ops30"] for c in cm_cells if c["bits"] == b]
        mean_rho = sum(b_cells) / len(b_cells)
        rx_p, ry_p = map_rx(b), map_ry(mean_rho)
        rho_pts.append(f"{rx_p:.1f},{ry_p:.1f}")
        lines.append(f'<rect x="{rx_p - 3:.1f}" y="{ry_p - 3:.1f}" width="6" height="6" fill="#0f172a"/>')
    lines.append(
        f'<polyline fill="none" stroke="#0f172a" stroke-width="2.2" stroke-dasharray="6,3" points="{" ".join(rho_pts)}"/>'
    )

    for didx, (disc, col) in enumerate(disc_palette):
        lx = rx0 + 4 + didx * 58
        ly = ry0 + rh + 36
        lines.append(f'<line x1="{lx}" y1="{ly - 4}" x2="{lx + 12}" y2="{ly - 4}" stroke="{col}" stroke-width="2.2"/>')
        lines.append(
            f'<text x="{lx + 15}" y="{ly}" font-family="DejaVu Sans, sans-serif" font-size="8.8" fill="#1e293b">D={disc}</text>'
        )
    lx_rho = rx0 + 298
    ly_rho = ry0 + rh + 36
    lines.append(
        f'<line x1="{lx_rho}" y1="{ly_rho - 4}" x2="{lx_rho + 14}" y2="{ly_rho - 4}" stroke="#0f172a" stroke-width="2.2" stroke-dasharray="4,2"/>'
    )
    lines.append(
        f'<text x="{lx_rho + 17}" y="{ly_rho}" font-family="DejaVu Sans, sans-serif" font-size="8.8" font-weight="bold" fill="#0f172a">Pollard rho</text>'
    )

    lines.append(
        f'<text x="460" y="{h - 12}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="9.5" fill="#475569">'
        f'CM curve-height slope vs log2(p) = {csum["curve_height_slope"]:.4f} (O(1)) · '
        f'Q-box smoothness slope = {csum["qbox_smooth_slope"]:.3f} · '
        f'DLP ops30 slope: CM={csum["cm_ops30_slope"]:.3f} vs rho={csum["rho_ops30_slope"]:.3f} [pcc:unverified]</text>'
    )
    lines.append("</svg>\n")

    svg_text = "\n".join(lines)
    OUT_SVG.write_text(svg_text, encoding="utf-8")
    size = OUT_SVG.stat().st_size
    assert size < 65536, f"REPORT.svg too large: {size} bytes"
    print(f"{OUT_SVG} ({size} bytes)")


if __name__ == "__main__":
    main()
