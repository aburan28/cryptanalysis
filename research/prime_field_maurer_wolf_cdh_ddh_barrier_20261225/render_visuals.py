#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-maurer-wolf-cdh-ddh-barrier/results.json.
"""
import json
import math
from pathlib import Path
from reportlab.lib import colors
from reportlab.pdfgen import canvas as pdf_canvas


def esc(s: str) -> str:
    return (
        s.replace("&", "&amp;")
        .replace("<", "&lt;")
        .replace(">", "&gt;")
        .replace('"', "&quot;")
    )


def build_svg(data: dict) -> str:
    p1_rows = data["panel1_rows"]
    p1_sum = data["panel1_summary"]
    p2_sum = data["panel2_summary"]
    p3_sum = data["panel3_summary"]
    p3_dist = data["panel3_distinguishers"]

    W, H = 1140, 780
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #0f172a; }
  .title { font-size: 16px; font-weight: 700; }
  .subtitle { font-size: 9.8px; fill: #475569; }
  .ptitle { font-size: 12px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9px; fill: #475569; }
  .label { font-size: 9.8px; fill: #1e293b; font-weight: 600; }
  .legend { font-size: 9.2px; fill: #1e293b; }
  .box { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 8; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')
    svg.append(
        '<text x="24" y="28" class="title">Wave 65B: Maurer-Wolf CDH=&gt;DLP Reduction vs Cold Prime-Order E(F_p) DDH/CDH Barrier</text>'
    )
    svg.append(
        f'<text x="24" y="45" class="subtitle">'
        f'PRIME-MAURER-WOLF-CDH-DDH-BARRIER-20261225 | P1: {p1_sum["mw_verified"]}/{p1_sum["total_solves"]} MW (slope {p1_sum["mw_cdh_ols"]["slope"]:.3f}) vs rho ({p1_sum["rho_steps_ols"]["slope"]:.3f}) '
        f'| P2: SS AUC={p2_sum["ss_auc"]:.3f}, Even AUC={p2_sum["even_auc"]:.3f} | P3: 0/8 exceed chance (max|Z|={p3_sum["max_abs_pooled_z"]:.2f}) | P4: 89 Lean 4 thms [pcc:unverified]</text>'
    )

    # Panel cards (2x2 grid)
    cards = [
        (20, 60, 540, 340),
        (580, 60, 540, 340),
        (20, 418, 540, 342),
        (580, 418, 540, 342),
    ]
    for cx, cy, cw, ch in cards:
        svg.append(f'<rect x="{cx}" y="{cy}" width="{cw}" height="{ch}" class="box"/>')

    # --- Panel A: Maurer-Wolf CDH queries vs Cold W=16 Pollard rho (log2 vs log2 N) ---
    ax0, ay0, aw, ah = 82, 102, 452, 245
    svg.append(
        '<text x="36" y="83" class="ptitle">A. Positive Control 1A: Maurer-Wolf CDH Queries vs Cold Pollard rho (14..24b)</text>'
    )
    x_min, x_max = 13.0, 24.5
    y_min, y_max = 6.5, 13.5

    def px_a(v: float) -> float:
        return ax0 + (v - x_min) / (x_max - x_min) * aw

    def py_a(v: float) -> float:
        return ay0 + ah - (v - y_min) / (y_max - y_min) * ah

    for xt in [14, 16, 18, 20, 22, 24]:
        x = px_a(xt)
        svg.append(f'<line x1="{x:.1f}" y1="{ay0}" x2="{x:.1f}" y2="{ay0+ah}" class="grid"/>')
        svg.append(f'<text x="{x:.1f}" y="{ay0+ah+14}" text-anchor="middle" class="tick">{xt}b</text>')
    for yt in [7, 8, 9, 10, 11, 12, 13]:
        y = py_a(yt)
        svg.append(f'<line x1="{ax0}" y1="{y:.1f}" x2="{ax0+aw}" y2="{y:.1f}" class="grid"/>')
        svg.append(f'<text x="{ax0-7}" y="{y+3:.1f}" text-anchor="end" class="tick">2^{yt}</text>')
    svg.append(f'<line x1="{ax0}" y1="{ay0+ah}" x2="{ax0+aw}" y2="{ay0+ah}" class="axis"/>')
    svg.append(f'<line x1="{ax0}" y1="{ay0}" x2="{ax0}" y2="{ay0+ah}" class="axis"/>')
    svg.append(f'<text x="{ax0+aw/2:.1f}" y="{ay0+ah+31}" text-anchor="middle" class="label">Curve Order Bit-Length log2(N)</text>')
    svg.append(f'<text x="38" y="{ay0+ah/2:.1f}" text-anchor="middle" class="label" transform="rotate(-90 38 {ay0+ah/2:.1f})">Queries / Group Steps (log2)</text>')

    # OLS trendlines
    mw_ols = p1_sum["mw_cdh_ols"]
    rho_ols = p1_sum["rho_steps_ols"]
    for ols, col in [(mw_ols, "#0284c7"), (rho_ols, "#dc2626")]:
        x1, x2 = 13.2, 24.0
        y1 = ols["slope"] * x1 + ols["intercept"]
        y2 = ols["slope"] * x2 + ols["intercept"]
        svg.append(
            f'<line x1="{px_a(x1):.1f}" y1="{py_a(y1):.1f}" x2="{px_a(x2):.1f}" y2="{py_a(y2):.1f}" stroke="{col}" stroke-width="2.0" stroke-dasharray="5,3"/>'
        )
    # Points
    for r in p1_rows:
        ln_n = math.log2(r["order_n"])
        x = px_a(ln_n)
        ym = py_a(math.log2(r["mean_cdh_queries"]))
        yr = py_a(math.log2(r["mean_rho_steps"]))
        svg.append(f'<circle cx="{x:.1f}" cy="{ym:.1f}" r="4.0" fill="#0284c7" stroke="#ffffff" stroke-width="0.9"/>')
        svg.append(f'<rect x="{x-3.5:.1f}" y="{yr-3.5:.1f}" width="7" height="7" fill="#dc2626" stroke="#ffffff" stroke-width="0.8"/>')

    # Legend A
    svg.append('<rect x="92" y="109" width="268" height="44" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="4"/>')
    svg.append('<circle cx="104" cy="123" r="4" fill="#0284c7"/>')
    svg.append(f'<text x="114" y="126" class="legend">Maurer-Wolf CDH (slope {mw_ols["slope"]:.3f}, polylog R^2={p1_sum["mw_log_poly_fit_r2"]:.3f})</text>')
    svg.append('<rect x="100" y="135" width="7" height="7" fill="#dc2626"/>')
    svg.append(f'<text x="114" y="142" class="legend">Cold W=16 Pollard rho (slope {rho_ols["slope"]:.3f}, 4.29x at 24b)</text>')

    # --- Panel B: Auxiliary Smoothness Census over F_N ---
    bx0, by0, bw, bh = 642, 102, 452, 245
    svg.append(
        '<text x="596" y="83" class="ptitle">B. Auxiliary Curve E_aux(F_N) B-Smoothness Census (1,024 curves)</text>'
    )
    by_bits = {}
    for r in p1_rows:
        by_bits.setdefault(r["bits"], []).append(r)
    bit_keys = sorted(by_bits.keys())
    bar_w = bw / len(bit_keys) * 0.56

    for yt in [0, 10, 20, 30, 40]:
        y = by0 + bh - (yt / 45.0) * bh
        svg.append(f'<line x1="{bx0}" y1="{y:.1f}" x2="{bx0+bw}" y2="{y:.1f}" class="grid"/>')
        svg.append(f'<text x="{bx0-7}" y="{y+3:.1f}" text-anchor="end" class="tick">{yt}%</text>')
    svg.append(f'<line x1="{bx0}" y1="{by0+bh}" x2="{bx0+bw}" y2="{by0+bh}" class="axis"/>')
    svg.append(f'<line x1="{bx0}" y1="{by0}" x2="{bx0}" y2="{by0+bh}" class="axis"/>')
    svg.append(f'<text x="{bx0+bw/2:.1f}" y="{by0+bh+31}" text-anchor="middle" class="label">Target Order Bit-Length b (B = floor(0.5 b^2))</text>')
    svg.append(f'<text x="598" y="{by0+bh/2:.1f}" text-anchor="middle" class="label" transform="rotate(-90 598 {by0+bh/2:.1f})">B-Smooth Fraction (%)</text>')

    for idx, b in enumerate(bit_keys):
        rows_b = by_bits[b]
        frac_pct = 100.0 * sum(r["census_frac"] for r in rows_b) / len(rows_b)
        max_lpf = max(r["aux_lpf"] for r in rows_b)
        bound_b = rows_b[0]["aux_bound_b"]
        cx = bx0 + (idx + 0.5) * (bw / len(bit_keys))
        bh_bar = (frac_pct / 45.0) * bh
        svg.append(
            f'<rect x="{cx-bar_w/2:.1f}" y="{by0+bh-bh_bar:.1f}" width="{bar_w:.1f}" height="{bh_bar:.1f}" fill="#0d9488" rx="3"/>'
        )
        svg.append(f'<text x="{cx:.1f}" y="{by0+bh-bh_bar-5:.1f}" text-anchor="middle" class="tick">{frac_pct:.1f}%</text>')
        svg.append(f'<text x="{cx:.1f}" y="{by0+bh+13}" text-anchor="middle" class="tick">{b}b (B={bound_b})</text>')
        svg.append(f'<text x="{cx:.1f}" y="{by0+bh-bh_bar-16:.1f}" text-anchor="middle" class="tick" fill="#0f766e">q&lt;={max_lpf}</text>')

    svg.append(
        f'<text x="{bx0+bw-6}" y="{by0+16}" text-anchor="end" class="legend">'
        f'Pooled: {p1_sum["census_smooth_curves"]}/{p1_sum["census_total_curves"]} ({100*p1_sum["census_smooth_fraction"]:.1f}%) smooth; 16/16 cyclic E_aux found</text>'
    )

    # --- Panel C: Weak-Curve Positive Controls vs Cold Prime-Order E(F_p) ROC AUC ---
    cx0, cy0, cw_p, ch_p = 205, 456, 330, 268
    svg.append(
        '<text x="36" y="440" class="ptitle">C. DDH ROC AUC: Weak-Curve Controls vs Cold Prime-Order E(F_p)</text>'
    )
    items_c = [
        ("k=2 Tate Pairing (12 crv)", p2_sum["ss_auc"], "#16a34a"),
        ("2|#E 2-Descent (12 crv)", p2_sum["even_auc"], "#ea580c"),
    ]
    short_names = [
        "d1: xA*xB*xC / p^3",
        "d2: Legendre triple",
        "d3: Semaev S_3 / p",
        "d4: x(A+-B) prox",
        "d5: LSB XOR parity",
        "d6: 8x8 MI OOS LLR",
        "d7: Deg-2 OOS ridge",
        "d8: Secant det Leg",
    ]
    for d, nm in zip(p3_dist, short_names):
        items_c.append((nm, d["auc"], "#3b82f6"))

    # x axis: AUC from 0.40 to 1.02
    auc_min, auc_max = 0.40, 1.03

    def px_c(v: float) -> float:
        return cx0 + (v - auc_min) / (auc_max - auc_min) * cw_p

    # Shaded null band [0.49, 0.51]
    svg.append(
        f'<rect x="{px_c(0.49):.1f}" y="{cy0}" width="{px_c(0.51)-px_c(0.49):.1f}" height="{ch_p}" fill="#dbeafe" opacity="0.8"/>'
    )
    for xt in [0.45, 0.50, 0.60, 0.75, 0.90, 1.00]:
        x = px_c(xt)
        cls = "axis" if xt == 0.50 else "grid"
        svg.append(f'<line x1="{x:.1f}" y1="{cy0}" x2="{x:.1f}" y2="{cy0+ch_p}" class="{cls}"/>')
        svg.append(f'<text x="{x:.1f}" y="{cy0+ch_p+14}" text-anchor="middle" class="tick">{xt:.2f}</text>')
    svg.append(f'<line x1="{cx0}" y1="{cy0+ch_p}" x2="{cx0+cw_p}" y2="{cy0+ch_p}" class="axis"/>')
    svg.append(f'<text x="{cx0+cw_p/2:.1f}" y="{cy0+ch_p+30}" text-anchor="middle" class="label">ROC AUC (Chance = 0.500, Null Gate [0.49, 0.51])</text>')

    row_h = ch_p / len(items_c)
    for idx, (lbl, auc, col) in enumerate(items_c):
        ym = cy0 + (idx + 0.5) * row_h
        bh_r = row_h * 0.58
        x_base = px_c(0.50)
        x_val = px_c(auc)
        rx = min(x_base, x_val)
        rw = max(2.0, abs(x_val - x_base))
        svg.append(f'<rect x="{rx:.1f}" y="{ym-bh_r/2:.1f}" width="{rw:.1f}" height="{bh_r:.1f}" fill="{col}" rx="2"/>')
        svg.append(f'<circle cx="{x_val:.1f}" cy="{ym:.1f}" r="3.2" fill="{col}"/>')
        svg.append(f'<text x="{cx0-8}" y="{ym+3:.1f}" text-anchor="end" class="tick">{esc(lbl)}</text>')
        tx = x_val + 6 if auc >= 0.50 else x_val - 34
        svg.append(f'<text x="{min(tx, cx0+cw_p-28):.1f}" y="{ym+3:.1f}" class="tick">{auc:.4f}</text>')

    # --- Panel D: Cold Prime-Order Pooled Z-Scores & Formalization Summary ---
    dx0, dy0, dw, dh = 740, 456, 355, 224
    svg.append(
        '<text x="596" y="440" class="ptitle">D. Cold Prime-Order E(F_p) Pooled Z-Scores (65,536 Triples, 32 Curves)</text>'
    )
    z_min, z_max = -2.6, 2.6

    def px_d(v: float) -> float:
        return dx0 + (v - z_min) / (z_max - z_min) * dw

    # +-2.0 null band
    svg.append(
        f'<rect x="{px_d(-2.0):.1f}" y="{dy0}" width="{px_d(2.0)-px_d(-2.0):.1f}" height="{dh}" fill="#f0fdf4" opacity="0.9"/>'
    )
    for zt in [-2.0, -1.0, 0.0, 1.0, 2.0]:
        x = px_d(zt)
        if abs(zt) == 2.0:
            svg.append(f'<line x1="{x:.1f}" y1="{dy0}" x2="{x:.1f}" y2="{dy0+dh}" stroke="#ef4444" stroke-width="1.1" stroke-dasharray="4,3"/>')
        elif zt == 0.0:
            svg.append(f'<line x1="{x:.1f}" y1="{dy0}" x2="{x:.1f}" y2="{dy0+dh}" class="axis"/>')
        else:
            svg.append(f'<line x1="{x:.1f}" y1="{dy0}" x2="{x:.1f}" y2="{dy0+dh}" class="grid"/>')
        svg.append(f'<text x="{x:.1f}" y="{dy0+dh+13}" text-anchor="middle" class="tick">{zt:+.1f}</text>')
    svg.append(f'<line x1="{dx0}" y1="{dy0+dh}" x2="{dx0+dw}" y2="{dy0+dh}" class="axis"/>')
    svg.append(f'<text x="{dx0+dw/2:.1f}" y="{dy0+dh+28}" text-anchor="middle" class="label">Pooled Welch Z-Score (Null Gate |Z| &lt; 2.0)</text>')

    rh_d = dh / len(p3_dist)
    for idx, (d, nm) in enumerate(zip(p3_dist, short_names)):
        ym = dy0 + (idx + 0.5) * rh_d
        z = d["pooled_z"]
        x0 = px_d(0.0)
        xv = px_d(z)
        rx = min(x0, xv)
        rw = max(2.0, abs(xv - x0))
        svg.append(f'<rect x="{rx:.1f}" y="{ym-rh_d*0.28:.1f}" width="{rw:.1f}" height="{rh_d*0.56:.1f}" fill="#2563eb" rx="2"/>')
        svg.append(f'<text x="{dx0-8}" y="{ym+3:.1f}" text-anchor="end" class="tick">{esc(nm)}</text>')
        tx = xv + 5 if z >= 0 else xv - 33
        svg.append(f'<text x="{tx:.1f}" y="{ym+3:.1f}" class="tick">{z:+.2f}</text>')

    # Compact footer summary inside Panel D
    svg.append('<rect x="596" y="718" width="508" height="32" fill="#f1f5f9" stroke="#cbd5e1" rx="4"/>')
    svg.append(
        f'<text x="606" y="732" class="tick">'
        f'Approx-CDH Deg-2 OOS R^2 = {p3_sum["pooled_approx_cdh_r2"]:.4f}, MSB acc = {100*p3_sum["pooled_approx_cdh_msb_acc"]:.2f}% | '
        f'8x8 MI: {p3_sum["mean_mi_ddh_bits"]:.4f} (DDH) vs {p3_sum["mean_mi_rand_bits"]:.4f} (Rand) bits</text>'
    )
    svg.append(
        '<text x="606" y="744" class="tick">'
        'Lean 4 v4.34.1 (MaurerWolfCdhDdhBarrier.lean): 89 constructive theorems, 0 sorry, standard axioms only [pcc:unverified]</text>'
    )

    svg.append("</svg>\n")
    return "\n".join(svg)


def build_pdf(data: dict, pdf_path: Path) -> None:
    p1_rows = data["panel1_rows"]
    p1_sum = data["panel1_summary"]
    p2_sum = data["panel2_summary"]
    p3_sum = data["panel3_summary"]
    p3_dist = data["panel3_distinguishers"]

    W, H = 792.0, 560.0  # Landscape letter-like aspect
    c = pdf_canvas.Canvas(str(pdf_path), pagesize=(W, H))
    c.setTitle("Wave 65B: Maurer-Wolf CDH=>DLP vs Cold Prime-Order DDH/CDH Barrier")

    c.setFillColor(colors.HexColor("#f8fafc"))
    c.rect(0, 0, W, H, fill=1, stroke=0)

    c.setFillColor(colors.HexColor("#0f172a"))
    c.setFont("Helvetica-Bold", 13)
    c.drawString(18, H - 22, "Wave 65B: Maurer-Wolf CDH=>DLP Reduction vs Cold Prime-Order E(F_p) DDH/CDH Barrier")
    c.setFont("Helvetica", 7.8)
    c.setFillColor(colors.HexColor("#475569"))
    c.drawString(
        18,
        H - 34,
        f"PRIME-MAURER-WOLF-CDH-DDH-BARRIER-20261225 | P1: {p1_sum['mw_verified']}/{p1_sum['total_solves']} MW (slope {p1_sum['mw_cdh_ols']['slope']:.3f}) "
        f"vs rho ({p1_sum['rho_steps_ols']['slope']:.3f}) | P2: SS AUC={p2_sum['ss_auc']:.3f}, Even AUC={p2_sum['even_auc']:.3f} "
        f"| P3: 0/8 exceed chance (max|Z|={p3_sum['max_abs_pooled_z']:.2f}) | P4: 89 Lean 4 thms [pcc:unverified]",
    )

    # Four panel boxes (PDF origin is bottom-left)
    boxes = [
        (16, 286, 372, 232),   # A top-left
        (404, 286, 372, 232),  # B top-right
        (16, 16, 372, 256),    # C bottom-left
        (404, 16, 372, 256),   # D bottom-right
    ]
    for bx, by, bw, bh in boxes:
        c.setFillColor(colors.white)
        c.setStrokeColor(colors.HexColor("#cbd5e1"))
        c.setLineWidth(0.8)
        c.roundRect(bx, by, bw, bh, 5, fill=1, stroke=1)

    # Panel A
    c.setFillColor(colors.HexColor("#0f172a"))
    c.setFont("Helvetica-Bold", 9.2)
    c.drawString(24, 504, "A. Positive Control 1A: Maurer-Wolf CDH Queries vs Pollard rho")
    ax0, ay0, aw, ah = 56.0, 314.0, 316.0, 174.0
    x_min, x_max, y_min, y_max = 13.0, 24.5, 6.5, 13.5

    def px_a(v: float) -> float:
        return ax0 + (v - x_min) / (x_max - x_min) * aw

    def py_a(v: float) -> float:
        return ay0 + (v - y_min) / (y_max - y_min) * ah

    c.setStrokeColor(colors.HexColor("#e2e8f0"))
    c.setLineWidth(0.5)
    c.setFont("Helvetica", 7)
    c.setFillColor(colors.HexColor("#475569"))
    for xt in [14, 16, 18, 20, 22, 24]:
        x = px_a(xt)
        c.line(x, ay0, x, ay0 + ah)
        c.drawCentredString(x, ay0 - 9, f"{xt}b")
    for yt in [7, 9, 11, 13]:
        y = py_a(yt)
        c.line(ax0, y, ax0 + aw, y)
        c.drawRightString(ax0 - 4, y - 2.5, f"2^{yt}")
    c.setStrokeColor(colors.HexColor("#334155"))
    c.setLineWidth(0.8)
    c.line(ax0, ay0, ax0 + aw, ay0)
    c.line(ax0, ay0, ax0, ay0 + ah)

    mw_ols = p1_sum["mw_cdh_ols"]
    rho_ols = p1_sum["rho_steps_ols"]
    for ols, col in [(mw_ols, "#0284c7"), (rho_ols, "#dc2626")]:
        c.setStrokeColor(colors.HexColor(col))
        c.setLineWidth(1.4)
        c.setDash(4, 2)
        c.line(px_a(13.2), py_a(ols["slope"] * 13.2 + ols["intercept"]), px_a(24.0), py_a(ols["slope"] * 24.0 + ols["intercept"]))
    c.setDash()
    for r in p1_rows:
        x = px_a(math.log2(r["order_n"]))
        c.setFillColor(colors.HexColor("#0284c7"))
        c.circle(x, py_a(math.log2(r["mean_cdh_queries"])), 2.8, fill=1, stroke=0)
        c.setFillColor(colors.HexColor("#dc2626"))
        yr = py_a(math.log2(r["mean_rho_steps"]))
        c.rect(x - 2.4, yr - 2.4, 4.8, 4.8, fill=1, stroke=0)
    c.setFont("Helvetica", 7)
    c.setFillColor(colors.HexColor("#0284c7"))
    c.drawString(62, 476, f"MW CDH slope={mw_ols['slope']:.3f} (polylog R^2={p1_sum['mw_log_poly_fit_r2']:.3f})")
    c.setFillColor(colors.HexColor("#dc2626"))
    c.drawString(62, 466, f"Pollard rho slope={rho_ols['slope']:.3f} (4.29x at 24b)")

    # Panel B
    c.setFillColor(colors.HexColor("#0f172a"))
    c.setFont("Helvetica-Bold", 9.2)
    c.drawString(412, 504, "B. Auxiliary Curve E_aux(F_N) Smoothness Census (1,024 curves)")
    bx0, by0, bw, bh = 442.0, 314.0, 318.0, 174.0
    by_bits = {}
    for r in p1_rows:
        by_bits.setdefault(r["bits"], []).append(r)
    bit_keys = sorted(by_bits.keys())
    c.setFont("Helvetica", 7)
    c.setStrokeColor(colors.HexColor("#e2e8f0"))
    c.setFillColor(colors.HexColor("#475569"))
    for yt in [0, 10, 20, 30, 40]:
        y = by0 + (yt / 45.0) * bh
        c.line(bx0, y, bx0 + bw, y)
        c.drawRightString(bx0 - 4, y - 2.5, f"{yt}%")
    c.setStrokeColor(colors.HexColor("#334155"))
    c.line(bx0, by0, bx0 + bw, by0)
    c.line(bx0, by0, bx0, by0 + bh)
    slot = bw / len(bit_keys)
    for idx, b in enumerate(bit_keys):
        rows_b = by_bits[b]
        frac_pct = 100.0 * sum(r["census_frac"] for r in rows_b) / len(rows_b)
        cx = bx0 + (idx + 0.5) * slot
        h_bar = (frac_pct / 45.0) * bh
        c.setFillColor(colors.HexColor("#0d9488"))
        c.rect(cx - slot * 0.28, by0, slot * 0.56, h_bar, fill=1, stroke=0)
        c.setFillColor(colors.HexColor("#0f172a"))
        c.drawCentredString(cx, by0 + h_bar + 3, f"{frac_pct:.0f}%")
        c.setFillColor(colors.HexColor("#475569"))
        c.drawCentredString(cx, by0 - 9, f"{b}b")

    # Panel C
    c.setFillColor(colors.HexColor("#0f172a"))
    c.setFont("Helvetica-Bold", 9.2)
    c.drawString(24, 258, "C. DDH ROC AUC: Weak-Curve Controls vs Cold Prime-Order E(F_p)")
    cx0, cy0, cw_p, ch_p = 148.0, 44.0, 224.0, 202.0
    items_c = [
        ("k=2 Tate Pairing", p2_sum["ss_auc"], "#16a34a"),
        ("2|#E 2-Descent", p2_sum["even_auc"], "#ea580c"),
    ]
    short_names = [
        "d1: xA*xB*xC/p^3",
        "d2: Legendre triple",
        "d3: Semaev S_3/p",
        "d4: x(A+-B) prox",
        "d5: LSB XOR parity",
        "d6: 8x8 MI OOS",
        "d7: Deg-2 ridge",
        "d8: Secant det Leg",
    ]
    for d, nm in zip(p3_dist, short_names):
        items_c.append((nm, d["auc"], "#3b82f6"))

    def px_c(v: float) -> float:
        return cx0 + (v - 0.40) / 0.63 * cw_p

    c.setFillColor(colors.HexColor("#dbeafe"))
    c.rect(px_c(0.49), cy0, px_c(0.51) - px_c(0.49), ch_p, fill=1, stroke=0)
    c.setFont("Helvetica", 6.8)
    for xt in [0.45, 0.50, 0.60, 0.75, 0.90, 1.00]:
        x = px_c(xt)
        c.setStrokeColor(colors.HexColor("#334155" if xt == 0.50 else "#e2e8f0"))
        c.line(x, cy0, x, cy0 + ch_p)
        c.setFillColor(colors.HexColor("#475569"))
        c.drawCentredString(x, cy0 - 9, f"{xt:.2f}")
    rh = ch_p / len(items_c)
    for idx, (lbl, auc, col) in enumerate(items_c):
        ym = cy0 + ch_p - (idx + 0.5) * rh
        x0 = px_c(0.50)
        xv = px_c(auc)
        c.setFillColor(colors.HexColor(col))
        c.rect(min(x0, xv), ym - rh * 0.28, max(1.5, abs(xv - x0)), rh * 0.56, fill=1, stroke=0)
        c.setFillColor(colors.HexColor("#1e293b"))
        c.drawRightString(cx0 - 5, ym - 2.2, lbl)
        c.drawString(min(xv + 3, cx0 + cw_p - 22), ym - 2.2, f"{auc:.3f}")

    # Panel D
    c.setFillColor(colors.HexColor("#0f172a"))
    c.setFont("Helvetica-Bold", 9.2)
    c.drawString(412, 258, "D. Cold Prime-Order Pooled Z-Scores (65,536 Triples, 32 Curves)")
    dx0, dy0, dw, dh = 524.0, 68.0, 238.0, 178.0

    def px_d(v: float) -> float:
        return dx0 + (v + 2.6) / 5.2 * dw

    c.setFillColor(colors.HexColor("#f0fdf4"))
    c.rect(px_d(-2.0), dy0, px_d(2.0) - px_d(-2.0), dh, fill=1, stroke=0)
    c.setFont("Helvetica", 6.8)
    for zt in [-2.0, -1.0, 0.0, 1.0, 2.0]:
        x = px_d(zt)
        if abs(zt) == 2.0:
            c.setStrokeColor(colors.HexColor("#ef4444"))
            c.setDash(3, 2)
        elif zt == 0.0:
            c.setStrokeColor(colors.HexColor("#334155"))
            c.setDash()
        else:
            c.setStrokeColor(colors.HexColor("#e2e8f0"))
            c.setDash()
        c.line(x, dy0, x, dy0 + dh)
        c.setFillColor(colors.HexColor("#475569"))
        c.drawCentredString(x, dy0 - 9, f"{zt:+.1f}")
    c.setDash()
    rh_d = dh / len(p3_dist)
    for idx, (d, nm) in enumerate(zip(p3_dist, short_names)):
        ym = dy0 + dh - (idx + 0.5) * rh_d
        z = d["pooled_z"]
        x0 = px_d(0.0)
        xv = px_d(z)
        c.setFillColor(colors.HexColor("#2563eb"))
        c.rect(min(x0, xv), ym - rh_d * 0.28, max(1.5, abs(xv - x0)), rh_d * 0.56, fill=1, stroke=0)
        c.setFillColor(colors.HexColor("#1e293b"))
        c.drawRightString(dx0 - 5, ym - 2.2, nm)
        c.drawString(xv + 3 if z >= 0 else xv - 22, ym - 2.2, f"{z:+.2f}")

    c.setFillColor(colors.HexColor("#f1f5f9"))
    c.setStrokeColor(colors.HexColor("#cbd5e1"))
    c.rect(414, 24, 352, 26, fill=1, stroke=1)
    c.setFillColor(colors.HexColor("#1e293b"))
    c.setFont("Helvetica", 6.8)
    c.drawString(
        420,
        39,
        f"Approx-CDH Deg-2 OOS R^2={p3_sum['pooled_approx_cdh_r2']:.4f}, MSB={100*p3_sum['pooled_approx_cdh_msb_acc']:.2f}% | MI: {p3_sum['mean_mi_ddh_bits']:.4f} vs {p3_sum['mean_mi_rand_bits']:.4f} bits",
    )
    c.drawString(420, 29, "Lean 4 v4.34.1 (MaurerWolfCdhDdhBarrier.lean): 89 constructive theorems, 0 sorry [pcc:unverified]")

    c.showPage()
    c.save()


def main() -> None:
    study_dir = Path(__file__).resolve().parent
    repo_root = study_dir.parent.parent
    data = json.loads(
        (repo_root / "benchmarks" / "20261225-prime-maurer-wolf-cdh-ddh-barrier" / "results.json").read_text()
    )
    svg_text = build_svg(data)
    svg_path = study_dir / "REPORT.svg"
    pdf_path = study_dir / "REPORT.pdf"
    svg_path.write_text(svg_text)
    build_pdf(data, pdf_path)
    print(f"Wrote {svg_path.name} ({svg_path.stat().st_size} B) and {pdf_path.name} ({pdf_path.stat().st_size} B)")


if __name__ == "__main__":
    main()
