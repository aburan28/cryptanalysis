#!/usr/bin/env python3
"""Generate REPORT.svg (< 64 KiB) from results/measurements.json.

Visualization glue only: performs zero cryptographic computation.
"""
from __future__ import annotations

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "results" / "measurements.json"
OUT = ROOT / "REPORT.svg"


def build_svg() -> str:
    d = json.loads(DATA.read_text(encoding="utf-8"))
    ladder = d["panel2"]["ladder_summary"]
    ctrls = d["panel2"]["controls"]
    p3_rows = [row for row in d["panel3"]["cost_table"] if row["m"] == 4]

    # Left panel: k*(l) scaling ladder (ell = 4..8)
    # Right panel: ECC2K-130 m=4 cost in bits over matched Koblitz rho (2^60.81) at w=1 and w=2
    w, h = 960, 420
    lines: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}">',
        "<style>",
        "  text { font-family: DejaVu Sans, Arial, sans-serif; fill: #0f172a; }",
        "  .title { font-size: 13px; font-weight: bold; }",
        "  .sub { font-size: 10px; fill: #475569; }",
        "  .axis { stroke: #334155; stroke-width: 1.2; }",
        "  .grid { stroke: #e2e8f0; stroke-width: 0.8; }",
        "  .lbl { font-size: 10px; fill: #1e293b; }",
        "  .small { font-size: 9px; fill: #334155; }",
        "  .val { font-size: 9px; font-weight: bold; }",
        "</style>",
        f'<rect x="0" y="0" width="{w}" height="{h}" fill="#ffffff"/>',
        '<text x="480" y="24" text-anchor="middle" class="title">BIN-HYBRID-GUESS-E8-20261225: k*(l) Scaling Audit (l = 4..8, E8) &amp; ECC2K-130 (m = 4) Cost Margin [pcc:unverified]</text>',
    ]

    # --- PANEL A (Left): k*(l) scaling ladder ---
    ax0, ay0, aw, ah = 62, 62, 388, 280
    lines.append(
        f'<rect x="{ax0}" y="{ay0}" width="{aw}" height="{ah}" fill="#f8fafc" stroke="#cbd5e1" stroke-width="0.8"/>'
    )
    lines.append(
        f'<text x="{ax0 + aw / 2:.1f}" y="{ay0 - 12}" text-anchor="middle" class="title">A. Minimum Fixed Vars k*(l) vs Subspace Dimension l</text>'
    )

    def px(ell: float) -> float:
        return ax0 + 36 + (ell - 4.0) / 4.0 * (aw - 72)

    def py(k: float) -> float:
        return ay0 + ah - 22 - (k / 4.6) * (ah - 44)

    # Grid & y-axis ticks k = 0..4
    for kv in range(5):
        y = py(kv)
        lines.append(f'<line x1="{ax0}" y1="{y:.1f}" x2="{ax0 + aw}" y2="{y:.1f}" class="grid"/>')
        lbl = f"≥{kv}" if kv == 4 else str(kv)
        lines.append(f'<text x="{ax0 - 8}" y="{y + 3:.1f}" text-anchor="end" class="lbl">{lbl}</text>')

    # Shaded S_const boundary line k = 2
    y_k2 = py(2.0)
    lines.append(
        f'<line x1="{ax0}" y1="{y_k2:.1f}" x2="{ax0 + aw}" y2="{y_k2:.1f}" stroke="#dc2626" stroke-width="1.3" stroke-dasharray="5,4"/>'
    )
    lines.append(
        f'<text x="{ax0 + 8}" y="{y_k2 - 5:.1f}" class="small" fill="#b91c1c">S_const threshold: kappa(l) ≤ 2 (rejected at E8)</text>'
    )

    # Axes
    lines.append(f'<line x1="{ax0}" y1="{ay0}" x2="{ax0}" y2="{ay0 + ah}" class="axis"/>')
    lines.append(f'<line x1="{ax0}" y1="{ay0 + ah}" x2="{ax0 + aw}" y2="{ay0 + ah}" class="axis"/>')

    # X-axis ticks
    for row in ladder:
        ell = row["ell"]
        x = px(ell)
        lines.append(f'<line x1="{x:.1f}" y1="{ay0 + ah}" x2="{x:.1f}" y2="{ay0 + ah + 5}" class="axis"/>')
        tag = f"l={ell} (E8)" if ell == 8 else f"l={ell}"
        lines.append(f'<text x="{x:.1f}" y="{ay0 + ah + 17}" text-anchor="middle" class="lbl">{tag}</text>')
        lines.append(f'<text x="{x:.1f}" y="{ay0 + ah + 29}" text-anchor="middle" class="small">N={row["n_vars"]}</text>')

    # Series 1: semi_regular_null (l=5..8, all >= 4)
    sr_pts = [(c["ell"], c["mean_kstar_lb"]) for c in ctrls if c["arm"] == "semi_regular_null"]
    if sr_pts:
        pts_str = " ".join(f"{px(e):.1f},{py(v):.1f}" for e, v in sr_pts)
        lines.append(f'<polyline fill="none" stroke="#64748b" stroke-width="1.6" stroke-dasharray="3,3" points="{pts_str}"/>')
        for e, v in sr_pts:
            lines.append(f'<rect x="{px(e)-3.5:.1f}" y="{py(v)-3.5:.1f}" width="7" height="7" fill="#64748b"/>')

    # Series 2: random_var_order mean (l=5..8)
    rv_pts = [(c["ell"], c["mean_kstar_lb"]) for c in ctrls if c["arm"] == "random_var_order"]
    if rv_pts:
        pts_str = " ".join(f"{px(e):.1f},{py(v):.1f}" for e, v in rv_pts)
        lines.append(f'<polyline fill="none" stroke="#d97706" stroke-width="1.8" points="{pts_str}"/>')
        for e, v in rv_pts:
            lines.append(f'<polygon points="{px(e):.1f},{py(v)-4.5:.1f} {px(e)+4.5:.1f},{py(v)+3.5:.1f} {px(e)-4.5:.1f},{py(v)+3.5:.1f}" fill="#d97706"/>')

    # Series 3: Rule R1 max kappa(l) (lower bound at E8)
    r1_max_pts = [(row["ell"], row["kstar_lb_max"]) for row in ladder]
    pts_max = " ".join(f"{px(e):.1f},{py(v):.1f}" for e, v in r1_max_pts)
    lines.append(f'<polyline fill="none" stroke="#1d4ed8" stroke-width="2.4" points="{pts_max}"/>')
    for e, v in r1_max_pts:
        x, y = px(e), py(v)
        lines.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4.5" fill="#1d4ed8"/>')
        if e >= 7:
            txt = "≥4 (7/8)" if e == 8 else "2"
            lines.append(f'<text x="{x - 6:.1f}" y="{y - 8:.1f}" text-anchor="end" class="val" fill="#1d4ed8">{txt}</text>')

    # Series 4: Rule R1 mean k*(l)
    r1_mean_pts = [(row["ell"], row["kstar_lb_mean"]) for row in ladder]
    pts_mean = " ".join(f"{px(e):.1f},{py(v):.1f}" for e, v in r1_mean_pts)
    lines.append(f'<polyline fill="none" stroke="#0891b2" stroke-width="2.0" stroke-dasharray="6,3" points="{pts_mean}"/>')
    for e, v in r1_mean_pts:
        x, y = px(e), py(v)
        lines.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.5" fill="#0891b2"/>')
        if e >= 7:
            txt = f"≥{v:.2f}" if e == 8 else f"{v:.2f}"
            lines.append(f'<text x="{x + 6:.1f}" y="{y + 12:.1f}" class="small" fill="#0e7490">{txt}</text>')

    # Legend inside Panel A
    lx, ly = ax0 + 12, ay0 + 16
    lines.append(f'<rect x="{lx-4}" y="{ly-10}" width="188" height="62" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" stroke-width="0.6"/>')
    lines.append(f'<line x1="{lx}" y1="{ly}" x2="{lx+18}" y2="{ly}" stroke="#1d4ed8" stroke-width="2.4"/><circle cx="{lx+9}" cy="{ly}" r="3" fill="#1d4ed8"/><text x="{lx+24}" y="{ly+3}" class="small">Rule R1 max kappa(l)</text>')
    lines.append(f'<line x1="{lx}" y1="{ly+15}" x2="{lx+18}" y2="{ly+15}" stroke="#0891b2" stroke-width="2.0" stroke-dasharray="4,2"/><text x="{lx+24}" y="{ly+18}" class="small">Rule R1 mean k*(l)</text>')
    lines.append(f'<line x1="{lx}" y1="{ly+30}" x2="{lx+18}" y2="{ly+30}" stroke="#d97706" stroke-width="1.8"/><text x="{lx+24}" y="{ly+33}" class="small">random_var_order mean</text>')
    lines.append(f'<line x1="{lx}" y1="{ly+45}" x2="{lx+18}" y2="{ly+45}" stroke="#64748b" stroke-width="1.6" stroke-dasharray="3,2"/><text x="{lx+24}" y="{ly+48}" class="small">semi_regular_null (d_reg 7..10)</text>')

    lines.append(f'<text x="{ax0 - 42}" y="{ay0 + ah / 2:.1f}" text-anchor="middle" transform="rotate(-90 {ax0 - 42} {ay0 + ah / 2:.1f})" class="lbl">Fixed variables k* (deg-4 refutation)</text>')

    # --- PANEL B (Right): ECC2K-130 (m = 4) Cost Margin Over Matched Rho (2^60.81) ---
    bx0, by0, bw, bh = 528, 62, 404, 280
    lines.append(
        f'<rect x="{bx0}" y="{by0}" width="{bw}" height="{bh}" fill="#f8fafc" stroke="#cbd5e1" stroke-width="0.8"/>'
    )
    lines.append(
        f'<text x="{bx0 + bw / 2:.1f}" y="{by0 - 12}" text-anchor="middle" class="title">B. ECC2K-130 (m = 4) Margin Above Koblitz Rho (2^60.81)</text>'
    )

    def lookup(scen: str, kappa, w_val: float) -> float:
        for row in p3_rows:
            if row["scenario"] == scen and row["kappa"] == kappa and abs(row["w"] - w_val) < 1e-6:
                return float(row["vs_rho_bits"])
        raise KeyError((scen, kappa, w_val))

    bars = [
        ("Deg-4 k=0 floor\n(contradicted)", lookup("degree_4_k0_floor_contradicted", None, 1.0), lookup("degree_4_k0_floor_contradicted", None, 2.0), "#94a3b8"),
        ("S_const k=2\n(REJECTED)", lookup("S_const_k_eq_kappa", 2, 1.0), lookup("S_const_k_eq_kappa", 2, 2.0), "#0ea5e9"),
        ("Deg-5 k=0\nbaseline", lookup("degree_5_k0_baseline", None, 1.0), lookup("degree_5_k0_baseline", None, 2.0), "#2563eb"),
        ("S_lin kappa=1\n(conservative)", lookup("S_lin_k_eq_kappa_l_minus_6", 1, 1.0), lookup("S_lin_k_eq_kappa_l_minus_6", 1, 2.0), "#f59e0b"),
        ("S_lin kappa=2\n(empirical fit)", lookup("S_lin_k_eq_kappa_l_minus_6", 2, 1.0), lookup("S_lin_k_eq_kappa_l_minus_6", 2, 2.0), "#dc2626"),
        ("S_lin kappa≥3\n(cap at l=6)", lookup("S_lin_k_eq_kappa_l_minus_6", 3, 1.0), lookup("S_lin_k_eq_kappa_l_minus_6", 3, 2.0), "#7f1d1d"),
    ]

    max_bits = 120.0
    for bv in (0, 20, 40, 60, 80, 100, 120):
        x = bx0 + 104 + (bv / max_bits) * (bw - 120)
        lines.append(f'<line x1="{x:.1f}" y1="{by0}" x2="{x:.1f}" y2="{by0 + bh}" class="grid"/>')
        lines.append(f'<text x="{x:.1f}" y="{by0 + bh + 15}" text-anchor="middle" class="small">+{bv}</text>')

    x_zero = bx0 + 104
    lines.append(f'<line x1="{x_zero:.1f}" y1="{by0}" x2="{x_zero:.1f}" y2="{by0 + bh}" stroke="#059669" stroke-width="1.6"/>')
    lines.append(f'<line x1="{bx0 + 104}" y1="{by0 + bh}" x2="{bx0 + bw}" y2="{by0 + bh}" class="axis"/>')
    lines.append(f'<text x="{x_zero + 4:.1f}" y="{by0 + 12}" class="small" fill="#047857">Rho = 0 bits</text>')

    slot_h = (bh - 28) / len(bars)
    for idx, (label, v1, v2, col) in enumerate(bars):
        yc = by0 + 22 + idx * slot_h + slot_h * 0.5
        parts = label.split("\n")
        lines.append(f'<text x="{bx0 + 98}" y="{yc - 3:.1f}" text-anchor="end" class="small" font-weight="bold">{parts[0]}</text>')
        lines.append(f'<text x="{bx0 + 98}" y="{yc + 8:.1f}" text-anchor="end" class="small">{parts[1]}</text>')

        w1 = (v1 / max_bits) * (bw - 120)
        w2 = (v2 / max_bits) * (bw - 120)
        # w=1 bar (solid)
        lines.append(f'<rect x="{x_zero:.1f}" y="{yc - 11:.1f}" width="{w1:.1f}" height="10" fill="{col}" rx="1.5"/>')
        lines.append(f'<text x="{x_zero + w1 + 4:.1f}" y="{yc - 3:.1f}" class="val">+{v1:.2f} (w=1)</text>')
        # w=2 bar (translucent)
        lines.append(f'<rect x="{x_zero:.1f}" y="{yc + 1:.1f}" width="{w2:.1f}" height="9" fill="{col}" fill-opacity="0.42" rx="1.5"/>')
        lines.append(f'<text x="{x_zero + w2 + 4:.1f}" y="{yc + 9:.1f}" class="small">+{v2:.2f} (w=2)</text>')

    lines.append(
        f'<text x="{bx0 + 104 + (bw - 120) / 2:.1f}" y="{by0 + bh + 30}" text-anchor="middle" class="lbl">Bits above matched Koblitz rho (2^60.81) — lower is better</text>'
    )

    # Bottom footer summary
    lines.append(
        '<text x="480" y="396" text-anchor="middle" class="sub">Verdict: S_LIN_LEAD_CLOSED | msolve 0.11.0 parity: 22/22 (100%) | Planted-SAT false-UNSAT: 0/9 | E8 k* ≥ 4: 7/8 draws | Lean 4: 44 theorems (0 sorry) | F_p transfer: false [pcc:unverified]</text>'
    )
    lines.append("</svg>")
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    svg = build_svg()
    OUT.write_text(svg, encoding="utf-8")
    sz = OUT.stat().st_size
    assert sz < 65536, f"REPORT.svg too large: {sz} bytes"
    print(f"{OUT} ({sz} bytes)")
