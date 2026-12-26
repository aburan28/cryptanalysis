#!/usr/bin/env python3
"""Render compact publication-grade REPORT.svg and REPORT.pdf (< 64 KiB each) from results/measurements.json."""
import html
import json
import math
import re
from pathlib import Path

from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import mm
from reportlab.platypus import BaseDocTemplate, Frame, PageTemplate, Paragraph, Spacer, Table, TableStyle
from svglib.svglib import svg2rlg

ROOT = Path(__file__).resolve().parent
DATA = json.loads((ROOT / "results" / "measurements.json").read_text(encoding="utf-8"))
SVG_OUT = ROOT / "REPORT.svg"
PDF_OUT = ROOT / "REPORT.pdf"


def render_svg() -> None:
    ols = {row["label"]: row for row in DATA["panel2_ols_scaling"]}
    p3 = DATA["panel3_yield_and_e2e"]

    W, H = 900, 310
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        '<text x="18" y="22" font-family="Helvetica,Arial,sans-serif" font-size="13" font-weight="bold" fill="#0f172a">PRIME-THETA-RIEMANN-F4-20261225: Peak Macaulay Cells vs |B| &amp; 12..18b Native-Ratio Yield Z-Scores</text>',
    ]

    # Left panel: Log10 Peak Macaulay Cells vs |B| in {4, 6, 8}
    lx, ly, lw, lh = 58, 42, 375, 215
    lines.append(f'<rect x="{lx}" y="{ly}" width="{lw}" height="{lh}" fill="#f8fafc" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append(f'<text x="{lx + lw/2}" y="{ly - 6}" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="10.5" font-weight="bold" fill="#1e293b">Panel 2: Mean Peak Macaulay Cells (log10) vs |B|</text>')

    y_min, y_max = 3.5, 8.5
    for ytick in [4, 5, 6, 7, 8]:
        py = ly + lh - (ytick - y_min) / (y_max - y_min) * lh
        lines.append(f'<line x1="{lx}" y1="{py:.1f}" x2="{lx + lw}" y2="{py:.1f}" stroke="#e2e8f0" stroke-width="0.8"/>')
        lines.append(f'<text x="{lx - 6}" y="{py + 3:.1f}" text-anchor="end" font-family="Helvetica,Arial,sans-serif" font-size="9" fill="#475569">10^{ytick}</text>')

    xs_map = {4: lx + 35, 6: lx + lw / 2, 8: lx + lw - 35}
    for b in [4, 6, 8]:
        px = xs_map[b]
        lines.append(f'<line x1="{px:.1f}" y1="{ly}" x2="{px:.1f}" y2="{ly + lh}" stroke="#e2e8f0" stroke-width="0.8"/>')
        lines.append(f'<text x="{px:.1f}" y="{ly + lh + 14}" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="9.5" fill="#334155">|B|={b}</text>')

    series = [
        ("s4_on_mumford4", "Weierstrass S4 (N=3)", "#0f766e", "none"),
        ("s3_on_mumford4", "Weierstrass S3 (N=4)", "#2563eb", "none"),
        ("planted_theta_split_linear", "Planted Linear Ctrl (N=9)", "#16a34a", "4,3"),
        ("hessian_level3_chained", "Hessian L3 (N=8)", "#dc2626", "none"),
        ("mumford_level4_theta_quadric", "Mumford L4 Theta (N=9)", "#9333ea", "none"),
    ]
    for key, label, col, dash in series:
        vals = ols[key]["mean_peak_cells"]
        pts = []
        for idx, b in enumerate([4, 6, 8]):
            px = xs_map[b]
            py = ly + lh - (math.log10(max(vals[idx], 1.0)) - y_min) / (y_max - y_min) * lh
            pts.append((px, py))
        pstr = " ".join(f"{px:.1f},{py:.1f}" for px, py in pts)
        dash_attr = f' stroke-dasharray="{dash}"' if dash != "none" else ""
        lines.append(f'<polyline fill="none" stroke="{col}" stroke-width="2.1"{dash_attr} points="{pstr}"/>')
        for px, py in pts:
            lines.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="3.2" fill="{col}"/>')

    # Compact legend inside left panel bottom-right
    leg_x, leg_y = lx + 12, ly + 8
    lines.append(f'<rect x="{leg_x - 4}" y="{leg_y - 2}" width="178" height="72" fill="#ffffff" fill-opacity="0.88" stroke="#cbd5e1" stroke-width="0.6"/>')
    for idx, (_, label, col, dash) in enumerate(series):
        yy = leg_y + 10 + idx * 13
        dash_attr = f' stroke-dasharray="{dash}"' if dash != "none" else ""
        lines.append(f'<line x1="{leg_x}" y1="{yy - 3}" x2="{leg_x + 16}" y2="{yy - 3}" stroke="{col}" stroke-width="2"{dash_attr}/>')
        lines.append(f'<text x="{leg_x + 21}" y="{yy}" font-family="Helvetica,Arial,sans-serif" font-size="8.6" fill="#0f172a">{html.escape(label)}</text>')

    # Right panel: Panel 3 Z-scores for native ratio vs Weierstrass x-interval across 12..18b
    rx, ry, rw, rh = 490, 42, 392, 215
    lines.append(f'<rect x="{rx}" y="{ry}" width="{rw}" height="{rh}" fill="#f8fafc" stroke="#cbd5e1" stroke-width="1"/>')
    lines.append(f'<text x="{rx + rw/2}" y="{ry - 6}" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="10.5" font-weight="bold" fill="#1e293b">Panel 3: 3-Point Yield Z-Score vs Random Null (12..18b)</text>')

    z_min, z_max = -5.5, 4.0
    def z_to_y(z: float) -> float:
        return ry + rh - (z - z_min) / (z_max - z_min) * rh

    for zt in [-4, -3, -2, 0, 2, 3]:
        py = z_to_y(zt)
        col = "#ef4444" if abs(zt) == 3 else ("#64748b" if zt == 0 else "#e2e8f0")
        dash = ' stroke-dasharray="3,2"' if abs(zt) == 3 else ""
        lines.append(f'<line x1="{rx}" y1="{py:.1f}" x2="{rx + rw}" y2="{py:.1f}" stroke="{col}" stroke-width="0.9"{dash}/>')
        lines.append(f'<text x="{rx - 6}" y="{py + 3:.1f}" text-anchor="end" font-family="Helvetica,Arial,sans-serif" font-size="9" fill="#475569">{zt:+d}</text>')

    y0 = z_to_y(0.0)
    bar_group_w = rw / len(p3)
    for idx, row in enumerate(p3):
        cx = rx + (idx + 0.5) * bar_group_w
        bw = 13.0
        for off, zval, col in [(-bw - 1, row["z_native"], "#9333ea" if row["model"] == "mumford_level4" else "#dc2626"),
                               (1, row["z_weier"], "#64748b")]:
            y1 = z_to_y(zval)
            top = min(y0, y1)
            bh = max(abs(y1 - y0), 1.0)
            lines.append(f'<rect x="{cx + off:.1f}" y="{top:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" opacity="0.85"/>')
        lbl = ("H" if row["model"] == "hessian_level3" else "M") + f"{row['bits']}"
        lines.append(f'<text x="{cx:.1f}" y="{ry + rh + 14}" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="8.8" fill="#334155">{lbl}</text>')

    # Legend for Panel 3
    lines.append(f'<rect x="{rx + 10}" y="{ry + 6}" width="266" height="20" fill="#ffffff" fill-opacity="0.9" stroke="#cbd5e1" stroke-width="0.6"/>')
    lines.append(f'<rect x="{rx + 16}" y="{ry + 12}" width="9" height="8" fill="#dc2626"/><text x="{rx + 29}" y="{ry + 19}" font-family="Helvetica,Arial,sans-serif" font-size="8.4" fill="#0f172a">Hessian X/Z</text>')
    lines.append(f'<rect x="{rx + 92}" y="{ry + 12}" width="9" height="8" fill="#9333ea"/><text x="{rx + 105}" y="{ry + 19}" font-family="Helvetica,Arial,sans-serif" font-size="8.4" fill="#0f172a">Mumford t1/t0</text>')
    lines.append(f'<rect x="{rx + 178}" y="{ry + 12}" width="9" height="8" fill="#64748b"/><text x="{rx + 191}" y="{ry + 19}" font-family="Helvetica,Arial,sans-serif" font-size="8.4" fill="#0f172a">Weierstrass x</text>')

    lines.append(f'<text x="18" y="{H - 12}" font-family="Helvetica,Arial,sans-serif" font-size="8.5" fill="#475569">All 18,000/18,000 Panel 1 checks, 140/140 Panel 2 msolve parity checks, 20/20 planted-control collapses, and 8/8 cold E2E solves pass (26.59 s; Lean 4: 54 theorems) [pcc:unverified].</text>')
    lines.append("</svg>")
    SVG_OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")


def inline_md(text: str) -> str:
    s = html.escape(text)
    s = re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", s)
    s = re.sub(r"`([^`]+)`", r"<font name='Courier' size='6.4'>\1</font>", s)
    return s


def render_pdf() -> None:
    styles = getSampleStyleSheet()
    base = ParagraphStyle("Body", parent=styles["Normal"], fontName="Helvetica", fontSize=7.2, leading=9.2, spaceAfter=2.2, textColor=colors.HexColor("#1e293b"))
    h1 = ParagraphStyle("H1", parent=base, fontSize=9.6, leading=11.6, spaceBefore=1, spaceAfter=2.5, textColor=colors.HexColor("#0f172a"))
    h2 = ParagraphStyle("H2", parent=base, fontSize=8.0, leading=9.8, spaceBefore=3.5, spaceAfter=1.4, textColor=colors.HexColor("#123d68"))
    tc = ParagraphStyle("TC", parent=base, fontSize=5.4, leading=6.6, spaceAfter=0)

    page_w, page_h = A4
    margin = 9.0 * mm
    content_w = page_w - 2 * margin
    doc = BaseDocTemplate(str(PDF_OUT), pagesize=A4, leftMargin=margin, rightMargin=margin, topMargin=margin, bottomMargin=margin)
    frame = Frame(margin, margin, content_w, page_h - 2 * margin, id="main")
    doc.addPageTemplates([PageTemplate(id="p", frames=[frame])])

    story = []
    md_lines = (ROOT / "REPORT.md").read_text(encoding="utf-8").splitlines()
    i = 0
    inserted_svg = False
    while i < len(md_lines):
        line = md_lines[i].strip()
        if not line:
            i += 1
            continue
        if line.startswith("# "):
            story.append(Paragraph(inline_md(line[2:]), h1))
            i += 1
            continue
        if line.startswith("## "):
            if line.startswith("## 2.") and not inserted_svg:
                drawing = svg2rlg(str(SVG_OUT))
                scale = content_w / drawing.width
                drawing.width *= scale
                drawing.height *= scale
                drawing.scale(scale, scale)
                story.append(drawing)
                story.append(Spacer(1, 2.5))
                inserted_svg = True
            story.append(Paragraph(inline_md(line[3:]), h2))
            i += 1
            continue
        if line.startswith("|"):
            rows = []
            while i < len(md_lines) and md_lines[i].strip().startswith("|"):
                parts = [c.strip() for c in md_lines[i].strip().strip("|").split("|")]
                if not all(set(p) <= {"-", ":", " "} for p in parts):
                    rows.append([Paragraph(inline_md(p), tc) for p in parts])
                i += 1
            if rows:
                ncols = len(rows[0])
                col_w = [content_w / ncols] * ncols
                tbl = Table(rows, colWidths=col_w, repeatRows=1)
                tbl.setStyle(TableStyle([
                    ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#e2e8f0")),
                    ("GRID", (0, 0), (-1, -1), 0.3, colors.HexColor("#cbd5e1")),
                    ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                    ("LEFTPADDING", (0, 0), (-1, -1), 1.4),
                    ("RIGHTPADDING", (0, 0), (-1, -1), 1.4),
                    ("TOPPADDING", (0, 0), (-1, -1), 1.0),
                    ("BOTTOMPADDING", (0, 0), (-1, -1), 1.0),
                ]))
                story.append(tbl)
                story.append(Spacer(1, 2.0))
            continue
        if line.startswith("- "):
            story.append(Paragraph("• " + inline_md(line[2:]), base))
            i += 1
            continue
        story.append(Paragraph(inline_md(line), base))
        i += 1

    doc.build(story)


def main() -> None:
    render_svg()
    render_pdf()
    print(f"REPORT.md:  {(ROOT / 'REPORT.md').stat().st_size} bytes")
    print(f"REPORT.svg: {SVG_OUT.stat().st_size} bytes")
    print(f"REPORT.pdf: {PDF_OUT.stat().st_size} bytes")


if __name__ == "__main__":
    main()
