#!/usr/bin/env python3
"""Generate REPORT.md, REPORT.svg (< 64 KiB), and REPORT.pdf (< 64 KiB) from results/measurements.json."""
from __future__ import annotations

import html
import json
import math
import re
from pathlib import Path

from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import mm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import (
    BaseDocTemplate,
    Frame,
    PageBreak,
    PageTemplate,
    Paragraph,
    Spacer,
    Table,
    TableStyle,
)
from svglib.svglib import svg2rlg

ROOT = Path(__file__).resolve().parent
DATA = json.loads((ROOT / "results" / "measurements.json").read_text(encoding="utf-8"))
ROWS = DATA["rows"]
CURVES = [("p1048583", 20), ("p4194319", 22), ("p16777259", 24)]
K_VALUES = [1, 4, 16, 64, 256]


def get_row(stream: str, curve: str, k: int, arm: str) -> dict:
    for r in ROWS:
        if r["stream"] == stream and r["curve"] == curve and r["k"] == k and r["arm"] == arm:
            return r
    raise KeyError((stream, curve, k, arm))


def build_svg() -> str:
    w, h = 760, 320
    pad_l, pad_r, pad_t, pad_b = 62, 24, 42, 46
    pw = (w - pad_l - pad_r - 40) // 2
    ph = h - pad_t - pad_b

    def panel(x0: int, title: str, metric_key: str, y_ticks: list[float], y_min_log: float, y_max_log: float) -> str:
        parts = [
            f'<rect x="{x0}" y="{pad_t}" width="{pw}" height="{ph}" fill="#f8fafc" stroke="#cbd5e1" stroke-width="1"/>',
            f'<text x="{x0 + pw/2}" y="{pad_t - 12}" text-anchor="middle" font-family="DejaVu Sans" font-size="11.5" font-weight="bold" fill="#0f172a">{html.escape(title)}</text>',
        ]

        def sx(k: int) -> float:
            idx = K_VALUES.index(k)
            return x0 + 18 + idx * (pw - 36) / (len(K_VALUES) - 1)

        def sy(val: float) -> float:
            lv = math.log10(max(val, 1e-6))
            frac = (lv - y_min_log) / (y_max_log - y_min_log)
            return pad_t + ph - 12 - frac * (ph - 24)

        # Horizontal grid + y ticks
        for tv in y_ticks:
            yy = sy(tv)
            parts.append(f'<line x1="{x0}" y1="{yy:.1f}" x2="{x0+pw}" y2="{yy:.1f}" stroke="#e2e8f0" stroke-width="0.8"/>')
            parts.append(f'<text x="{x0 - 6}" y="{yy + 3:.1f}" text-anchor="end" font-family="DejaVu Sans" font-size="8.5" fill="#475569">{tv:g}x</text>')

        # Parity line 1.0x
        y1 = sy(1.0)
        parts.append(f'<line x1="{x0}" y1="{y1:.1f}" x2="{x0+pw}" y2="{y1:.1f}" stroke="#334155" stroke-width="1.2" stroke-dasharray="4,3"/>')

        # X ticks
        for k in K_VALUES:
            xx = sx(k)
            parts.append(f'<text x="{xx:.1f}" y="{pad_t + ph + 14}" text-anchor="middle" font-family="DejaVu Sans" font-size="8.5" fill="#475569">K={k}</text>')

        series = [
            ("rho_independent_k", "#0284c7", "IC / rho_ind (A)"),
            ("rho_multitarget_shared", "#dc2626", "IC / rho_mt (A)"),
        ]
        for arm_cmp, color, label in series:
            pts = []
            for k in K_VALUES:
                ic = get_row("A", "p16777259", k, "m5_pure_batch_ic")
                cm = get_row("A", "p16777259", k, arm_cmp)
                ratio = ic[metric_key] / cm[metric_key]
                pts.append((sx(k), sy(ratio), ratio))
            poly = " ".join(f"{x:.1f},{y:.1f}" for x, y, _ in pts)
            parts.append(f'<polyline fill="none" stroke="{color}" stroke-width="2.2" points="{poly}"/>')
            for x, y, r in pts:
                parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.4" fill="{color}"/>')
                dy = -7 if arm_cmp == "rho_multitarget_shared" else 12
                parts.append(f'<text x="{x:.1f}" y="{y + dy:.1f}" text-anchor="middle" font-family="DejaVu Sans" font-size="7.2" fill="{color}">{r:.2f}x</text>')

        # Legend
        lx, ly = x0 + 10, pad_t + 14
        parts.append(f'<line x1="{lx}" y1="{ly}" x2="{lx+16}" y2="{ly}" stroke="#0284c7" stroke-width="2.2"/>')
        parts.append(f'<text x="{lx+20}" y="{ly+3}" font-family="DejaVu Sans" font-size="8" fill="#0f172a">IC / rho_ind</text>')
        parts.append(f'<line x1="{lx+92}" y1="{ly}" x2="{lx+108}" y2="{ly}" stroke="#dc2626" stroke-width="2.2"/>')
        parts.append(f'<text x="{lx+112}" y="{ly+3}" font-family="DejaVu Sans" font-size="8" fill="#0f172a">IC / rho_mt (shared DP)</text>')
        return "\n".join(parts)

    p1 = panel(pad_l, "p=24b Wall-Clock Ratio (Stream A)", "total_ns", [0.25, 0.5, 1, 2, 5, 10], -0.75, 1.18)
    p2 = panel(pad_l + pw + 40, "p=24b Exact ops30 Ratio (Stream A)", "total_ops30", [0.5, 1, 2, 5, 10, 20], -0.45, 1.40)

    return f'''<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">
<rect width="{w}" height="{h}" fill="#ffffff"/>
<text x="{w/2}" y="18" text-anchor="middle" font-family="DejaVu Sans" font-size="13" font-weight="bold" fill="#0f172a">MULTI-TARGET-BATCH-IC-20261222: Pure m=5 IC vs Independent &amp; Shared-DP Rho</text>
{p1}
{p2}
<text x="{w/2}" y="{h - 8}" text-anchor="middle" font-family="DejaVu Sans" font-size="8.5" fill="#64748b">Values &lt; 1.0x favor m5_pure_batch_ic (zero miss-collision cache). All empirical ratios [pcc:unverified].</text>
</svg>
'''


def build_markdown() -> str:
    lines = [
        "# MULTI-TARGET-BATCH-IC-20261222: Pure `m = 5` Batch IC vs Independent & Shared-DP Multi-Target Rho",
        "",
        f"- **Solves:** `{DATA['total_verified']}/{DATA['total_targets']}` (`100%`) verified `[x_j]G == Q_j` across Stream A and independent Stream A' in `{DATA['elapsed_ms']} ms` (`--release`, peak RSS `{DATA['peak_rss_kb']} KiB`) `[pcc:unverified]`",
        "- **Falsifier verdict:** **NOT TRIGGERED (NULL CONFIRMED)** — `m5_pure_batch_ic` (zero miss-collision cache) **never** beats true shared-DP `rho_multitarget_shared` in total wall-clock `ns` AND `ops30` at `p = 24` bits for any `K in {1, 4, 16, 64, 256}` (best `p = 24` ratios vs `rho_multitarget_shared`: `1.23x` wall / `1.82x` `ops30` at `K = 64` Stream A; `1.22x` wall at `K = 256` / `1.95x` `ops30` at `K = 64` Stream A') `[pcc:unverified]`",
        "- **Secondary finding:** `m5_pure_batch_ic` **decisively beats** `rho_independent_k` (`O(K * sqrt(n))`) at `p = 24` bits once `K >= 64` (`0.29x` wall / `0.53x` `ops30` at `K = 64`, `0.26x` wall / `0.55x` `ops30` at `K = 256` Stream A) `[pcc:unverified]`",
        "- **Zero `PCC-*` IDs minted;** all empirical numbers carry `[pcc:unverified]`.",
        "",
    ]

    for stream_name, label in [("A", "Stream A"), ("Ap", "Independent Stream A'")]:
        lines.append(f"## {label} (`p = 20, 22, 24` bits, `K in {{1, 4, 16, 64, 256}}`)")
        lines.append("")
        lines.append("| Bits | `K` | `ic_us` | `ri_us` | `rm_us` | `ic/ri` wall | `ic/rm` wall | `ic_o30` | `ri_o30` | `rm_o30` | `ic/ri` `o30` | `ic/rm` `o30` |")
        lines.append("|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
        for cid, bits in CURVES:
            for k in K_VALUES:
                ic = get_row(stream_name, cid, k, "m5_pure_batch_ic")
                ri = get_row(stream_name, cid, k, "rho_independent_k")
                rm = get_row(stream_name, cid, k, "rho_multitarget_shared")
                lines.append(
                    f"| `{bits}` | `{k}` | `{ic['total_ns']/1e3:.1f}` | `{ri['total_ns']/1e3:.1f}` | `{rm['total_ns']/1e3:.1f}` "
                    f"| `{ic['total_ns']/ri['total_ns']:.2f}x` | `{ic['total_ns']/rm['total_ns']:.2f}x` "
                    f"| `{ic['total_ops30']}` | `{ri['total_ops30']}` | `{rm['total_ops30']}` "
                    f"| `{ic['total_ops30']/ri['total_ops30']:.2f}x` | `{ic['total_ops30']/rm['total_ops30']:.2f}x` |"
                )
        lines.append("")

    # Crossover summary
    lines.append("## Crossover `K*(p)` Summary (`[pcc:unverified]`)")
    lines.append("")
    lines.append("| Bits | Stream | `K*` wall vs `rho_ind` | `K*` `o30` vs `rho_ind` | Best `ic/rm` wall (`K`) | Best `ic/rm` `o30` (`K`) | Beat `rho_mt` both? |")
    lines.append("|---:|---|---:|---:|---:|---:|---|")
    for cid, bits in CURVES:
        for stream_name in ["A", "Ap"]:
            kw_ind = next((k for k in K_VALUES if get_row(stream_name, cid, k, "m5_pure_batch_ic")["total_ns"] < get_row(stream_name, cid, k, "rho_independent_k")["total_ns"]), None)
            ko_ind = next((k for k in K_VALUES if get_row(stream_name, cid, k, "m5_pure_batch_ic")["total_ops30"] < get_row(stream_name, cid, k, "rho_independent_k")["total_ops30"]), None)
            best_w = min(((get_row(stream_name, cid, k, "m5_pure_batch_ic")["total_ns"] / get_row(stream_name, cid, k, "rho_multitarget_shared")["total_ns"], k) for k in K_VALUES))
            best_o = min(((get_row(stream_name, cid, k, "m5_pure_batch_ic")["total_ops30"] / get_row(stream_name, cid, k, "rho_multitarget_shared")["total_ops30"], k) for k in K_VALUES))
            any_both = any(
                get_row(stream_name, cid, k, "m5_pure_batch_ic")["total_ns"] < get_row(stream_name, cid, k, "rho_multitarget_shared")["total_ns"]
                and get_row(stream_name, cid, k, "m5_pure_batch_ic")["total_ops30"] < get_row(stream_name, cid, k, "rho_multitarget_shared")["total_ops30"]
                for k in K_VALUES
            )
            lines.append(
                f"| `{bits}` | `{stream_name}` | `{kw_ind if kw_ind else '>256'}` | `{ko_ind if ko_ind else '>256'}` "
                f"| `{best_w[0]:.2f}x` (`K={best_w[1]}`) | `{best_o[0]:.2f}x` (`K={best_o[1]}`) | `{'YES' if any_both else 'NO'}` |"
            )
    lines.append("")

    # Setup vs per-target breakdown at p=24
    ic24 = get_row("A", "p16777259", 256, "m5_pure_batch_ic")
    lines.extend([
        "## Key Findings (`[pcc:unverified]`)",
        "",
        f"- **Pure `m = 5` setup vs marginal query cost (`p = 24`, Stream A, `K = 256`):** one-time setup (`tb + fb_solve + la`) is `{ic24['setup_ns']/1e3:.1f} us` (`{ic24['setup_ops30']}` `ops30`), while all `256` online queries total `{ic24['query_ns']/1e3:.1f} us` (`{ic24['query_ops30']}` `ops30`), i.e. **`{ic24['query_ns']/256/1e3:.1f} us` / `{ic24['query_ops30']/256:.0f}` `ops30` per target** (`{ic24['query_trials']/256:.2f}` trials/target) `[pcc:unverified]`.",
        "- **Amortization beats independent rho cleanly:** against `rho_independent_k` (`O(K * sqrt(n))`), pure `m = 5` IC crosses over at **`K* = 16`** (wall) and **`K* = 64`** (`ops30`) at `p = 24` bits in both streams, reaching **`3.8x`–`4.2x` wall speedup** and **`1.8x`–`1.9x` fewer `ops30`** at `K = 256` `[pcc:unverified]`.",
        "- **True shared-DP multi-target rho dominates across the full range:** against `rho_multitarget_shared` (`O(sqrt(K * n))`), the ratio `ic / rm` exhibits the exact U-shaped curve predicted by Lean 4 theorem `ic_beats_sqrt_kn_expand` — falling from `18.71x` (`K = 1`) to a minimum of **`1.82x` `ops30`** (`K = 64`, Stream A), then **turning back up** to **`2.52x`** at `K = 256` as linear `K * t_q` overtakes sublinear `sqrt(K * n)` `[pcc:unverified]`.",
        "- **Lean 4 formalization:** `lean/MultiTargetBatchIC.lean` (`leanprover/lean4:v4.34.1`, `7` theorems, `0` warnings, `0 sorry`, standard axioms only) proves `ic_beats_rho_ind_iff`, `ic_never_beats_rho_ind_of_ge`, `ic_beats_rho_ind_mono`, `ic_beats_sqrt_kn_expand`, `ic_beats_sqrt_kn_upper_bound`, `ic_beats_sqrt_kn_lower_bound`, and `ic_impossible_when_setup_times_query_ge_n` `[pcc:unverified]`.",
        "",
    ])
    return "\n".join(lines)


def build_pdf() -> None:
    out = ROOT / "REPORT.pdf"
    page_w, page_h = A4
    margin = 13 * mm
    content_w = page_w - 2 * margin
    pdfmetrics.registerFont(TTFont("DejaVu", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"))
    pdfmetrics.registerFontFamily("DejaVu", normal="DejaVu", bold="DejaVu", italic="DejaVu", boldItalic="DejaVu")

    styles = getSampleStyleSheet()
    base = ParagraphStyle("Base", parent=styles["BodyText"], fontName="DejaVu", fontSize=7.8, leading=10.5, spaceAfter=3.6, textColor=colors.HexColor("#172033"))
    h1 = ParagraphStyle("H1", parent=base, fontSize=14.0, leading=17.5, spaceBefore=3, spaceAfter=6, keepWithNext=True, textColor=colors.HexColor("#0f172a"))
    h2 = ParagraphStyle("H2", parent=base, fontSize=10.8, leading=13.5, spaceBefore=7, spaceAfter=4, keepWithNext=True, textColor=colors.HexColor("#123d68"))
    small = ParagraphStyle("Small", parent=base, fontSize=6.2, leading=7.8, spaceAfter=1.5)
    caption = ParagraphStyle("Caption", parent=small, alignment=TA_CENTER, textColor=colors.HexColor("#475569"), spaceBefore=5)

    def inline(text: str) -> str:
        escaped = html.escape(text.strip(), quote=False)
        escaped = re.sub(r"`([^`]+)`", r'<font name="DejaVu" color="#7c2d12">\1</font>', escaped)
        escaped = re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", escaped)
        return escaped

    def table_flow(rows: list[list[str]]) -> Table:
        ncols = len(rows[0])
        widths = [content_w / ncols] * ncols
        tdata = []
        for ridx, row in enumerate(rows):
            st = ParagraphStyle(f"C{ridx}", parent=small, textColor=colors.white if ridx == 0 else colors.HexColor("#172033"))
            tdata.append([Paragraph(inline(cell), st) for cell in row])
        t = Table(tdata, colWidths=widths, repeatRows=1, hAlign="LEFT", splitByRow=1)
        t.setStyle(TableStyle([
            ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#1e496f")),
            ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#94a3b8")),
            ("VALIGN", (0, 0), (-1, -1), "TOP"),
            ("LEFTPADDING", (0, 0), (-1, -1), 2.0),
            ("RIGHTPADDING", (0, 0), (-1, -1), 2.0),
            ("TOPPADDING", (0, 0), (-1, -1), 2.0),
            ("BOTTOMPADDING", (0, 0), (-1, -1), 2.0),
            ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f1f5f9")]),
        ]))
        return t

    lines = (ROOT / "REPORT.md").read_text(encoding="utf-8").splitlines()
    story: list = []
    i = 0
    while i < len(lines):
        line = lines[i]
        if not line.strip():
            i += 1
            continue
        if line.startswith("|"):
            raw = []
            while i < len(lines) and lines[i].startswith("|"):
                raw.append(lines[i])
                i += 1
            trows = []
            for ridx, item in enumerate(raw):
                cells = [c.strip() for c in item.strip().strip("|").split("|")]
                if ridx == 1 and all(re.fullmatch(r":?-{3,}:?", c or "---") for c in cells):
                    continue
                trows.append(cells)
            story.append(table_flow(trows))
            story.append(Spacer(1, 4))
            continue
        m = re.match(r"^(#{1,2})\s+(.*)", line)
        if m:
            story.append(Paragraph(inline(m.group(2)), h1 if len(m.group(1)) == 1 else h2))
            i += 1
            continue
        if line.startswith("- "):
            story.append(Paragraph(inline(line[2:]), base, bulletText="•"))
            i += 1
            continue
        story.append(Paragraph(inline(line), base))
        i += 1

    story.append(PageBreak())
    story.append(Paragraph("Multi-target crossover figure (`p = 24` bits, Stream A)", h1))
    drawing = svg2rlg(str(ROOT / "REPORT.svg"))
    for node in [drawing]:
        if hasattr(node, "fontName"):
            node.fontName = "DejaVu"
    scale = min(content_w / drawing.width, 200 * mm / drawing.height)
    drawing.width *= scale
    drawing.height *= scale
    drawing.scale(scale, scale)
    story.append(drawing)
    story.append(Paragraph("Pure m=5 wide IC vs independent rho and true shared-DP multi-target rho [pcc:unverified].", caption))

    def footer(canvas, doc):
        canvas.saveState()
        canvas.setFont("DejaVu", 6.5)
        canvas.setFillColor(colors.HexColor("#64748b"))
        canvas.drawString(margin, 7 * mm, "MULTI-TARGET-BATCH-IC-20261222 [pcc:unverified]")
        canvas.drawRightString(page_w - margin, 7 * mm, f"page {doc.page}")
        canvas.restoreState()

    doc = BaseDocTemplate(
        str(out),
        pagesize=A4,
        pageCompression=1,
        leftMargin=margin,
        rightMargin=margin,
        topMargin=11 * mm,
        bottomMargin=12 * mm,
        title="MULTI-TARGET-BATCH-IC-20261222",
    )
    frame = Frame(doc.leftMargin, doc.bottomMargin, doc.width, doc.height, id="main")
    doc.addPageTemplates([PageTemplate(id="report", frames=[frame], onPage=footer)])
    doc.build(story)


def main() -> None:
    (ROOT / "REPORT.svg").write_text(build_svg(), encoding="utf-8")
    (ROOT / "REPORT.md").write_text(build_markdown(), encoding="utf-8")
    build_pdf()
    print(f"REPORT.svg: {(ROOT / 'REPORT.svg').stat().st_size} bytes")
    print(f"REPORT.pdf: {(ROOT / 'REPORT.pdf').stat().st_size} bytes")


if __name__ == "__main__":
    main()
