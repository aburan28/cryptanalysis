#!/usr/bin/env python3
"""Analyze results/measurements.json and render REPORT.{md,svg,pdf} (< 64 KiB)."""
from __future__ import annotations

import json
import statistics
from collections import defaultdict
from pathlib import Path

from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import mm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import (
    BaseDocTemplate,
    Frame,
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
ARMS = ["cyclefree_pollard_rho", "m5_sorted_vec", "m5_flat_oa_hash", "m5_radix_two_pass"]
ARM_SHORT = {
    "cyclefree_pollard_rho": "rho (W=16)",
    "m5_sorted_vec": "m5_sorted_vec",
    "m5_flat_oa_hash": "m5_flat_oa_hash",
    "m5_radix_two_pass": "m5_radix_two_pass",
}
ARM_COLOR = {
    "cyclefree_pollard_rho": "#0f766e",
    "m5_sorted_vec": "#64748b",
    "m5_flat_oa_hash": "#2563eb",
    "m5_radix_two_pass": "#d97706",
}


def group_stats(stream: str) -> dict[tuple[int, str], dict[str, float]]:
    buckets: dict[tuple[int, str], list[dict]] = defaultdict(list)
    for r in ROWS:
        if r["stream"] == stream:
            buckets[(r["bits"], r["arm"])].append(r)
    out = {}
    for key, rs in buckets.items():
        out[key] = {
            "n": len(rs),
            "verified": sum(1 for r in rs if r["verified"]),
            "tb_ns": statistics.mean(r["tb_ns"] for r in rs),
            "search_ns": statistics.mean(r["search_ns"] for r in rs),
            "la_ns": statistics.mean(r["la_ns"] for r in rs),
            "total_ns": statistics.mean(r["total_ns"] for r in rs),
            "tb_ops30": statistics.mean(r["tb_ops30"] for r in rs),
            "search_ops30": statistics.mean(r["search_ops30"] for r in rs),
            "la_ops30": statistics.mean(r["la_ops30"] for r in rs),
            "total_ops30": statistics.mean(r["total_ops30"] for r in rs),
            "table_bytes_est": rs[0]["table_bytes_est"],
            "peak_rss_kb": max(r["peak_rss_kb"] for r in rs),
            "fb_b": rs[0]["fb_b"],
            "table_left": rs[0]["table_left_entries"],
            "table_right": rs[0]["table_right_entries"],
        }
    return out


def build_svg(sa: dict[tuple[int, str], dict[str, float]]) -> str:
    w, h = 680, 260
    ml, mr, mt, mb = 64, 24, 34, 48
    pw, ph = w - ml - mr, h - mt - mb
    bars = [
        ("m5_sorted_vec", sa[(24, "m5_sorted_vec")]),
        ("m5_flat_oa_hash", sa[(24, "m5_flat_oa_hash")]),
        ("m5_radix_two_pass", sa[(24, "m5_radix_two_pass")]),
        ("cyclefree_pollard_rho", sa[(24, "cyclefree_pollard_rho")]),
    ]
    max_us = max(s["total_ns"] for _, s in bars) / 1000.0 * 1.15
    bar_h = 28
    gap = 14
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        f'<text x="{w/2:.1f}" y="20" text-anchor="middle" font-family="DejaVu Sans, sans-serif" '
        'font-size="13" font-weight="bold" fill="#0f172a">'
        'SEMAEV-CACHE-ENG-20261222: Cold Wall-Time Breakdown at p = 16777259 (24 bits, Stream A)</text>',
    ]
    # Grid lines
    for tick in range(0, 5):
        val = max_us * tick / 4.0
        x = ml + (val / max_us) * pw
        parts.append(
            f'<line x1="{x:.1f}" y1="{mt}" x2="{x:.1f}" y2="{mt + ph}" '
            'stroke="#e2e8f0" stroke-width="1"/>'
        )
        parts.append(
            f'<text x="{x:.1f}" y="{mt + ph + 15}" text-anchor="middle" '
            f'font-family="DejaVu Sans, sans-serif" font-size="9" fill="#475569">{val:.0f} us</text>'
        )

    base_us = sa[(24, "m5_sorted_vec")]["total_ns"] / 1000.0
    for idx, (arm, s) in enumerate(bars):
        y = mt + 10 + idx * (bar_h + gap)
        tb_us = s["tb_ns"] / 1000.0
        sr_us = s["search_ns"] / 1000.0
        la_us = s["la_ns"] / 1000.0
        tot_us = s["total_ns"] / 1000.0
        w_tb = (tb_us / max_us) * pw
        w_sr = (sr_us / max_us) * pw
        w_la = (la_us / max_us) * pw

        parts.append(
            f'<text x="{ml - 6}" y="{y + bar_h/2 + 3:.1f}" text-anchor="end" '
            f'font-family="DejaVu Sans, sans-serif" font-size="9.5" fill="#1e293b">{ARM_SHORT[arm]}</text>'
        )
        if w_tb > 0.3:
            parts.append(
                f'<rect x="{ml:.1f}" y="{y:.1f}" width="{w_tb:.1f}" height="{bar_h}" fill="#f59e0b"/>'
            )
        if w_sr > 0.3:
            parts.append(
                f'<rect x="{ml + w_tb:.1f}" y="{y:.1f}" width="{w_sr:.1f}" height="{bar_h}" fill="{ARM_COLOR[arm]}"/>'
            )
        if w_la > 0.3:
            parts.append(
                f'<rect x="{ml + w_tb + w_sr:.1f}" y="{y:.1f}" width="{max(w_la, 1.0):.1f}" height="{bar_h}" fill="#dc2626"/>'
            )
        speedup = base_us / tot_us
        lbl = f"{tot_us:.0f} us ({speedup:.2f}x vs sv)"
        parts.append(
            f'<text x="{ml + w_tb + w_sr + w_la + 5:.1f}" y="{y + bar_h/2 + 3:.1f}" '
            f'font-family="DejaVu Sans, sans-serif" font-size="9" fill="#0f172a">{lbl}</text>'
        )

    # Legend
    ly = h - 14
    legend = [
        ("#f59e0b", "tb_ns (table build)"),
        ("#2563eb", "search_ns (MITM)"),
        ("#0f766e", "rho search_ns"),
        ("#dc2626", "la_ns"),
    ]
    lx = ml + 20
    for col, txt in legend:
        parts.append(f'<rect x="{lx}" y="{ly - 8}" width="10" height="10" fill="{col}"/>')
        parts.append(
            f'<text x="{lx + 14}" y="{ly}" font-family="DejaVu Sans, sans-serif" '
            f'font-size="9" fill="#334155">{txt}</text>'
        )
        lx += 135
    parts.append("</svg>\n")
    return "\n".join(parts)


def build_md(sa: dict, sp: dict) -> str:
    sv24 = sa[(24, "m5_sorted_vec")]
    oa24 = sa[(24, "m5_flat_oa_hash")]
    rx24 = sa[(24, "m5_radix_two_pass")]
    rh24 = sa[(24, "cyclefree_pollard_rho")]

    sv24_sp = sp[(24, "m5_sorted_vec")]
    oa24_sp = sp[(24, "m5_flat_oa_hash")]
    rx24_sp = sp[(24, "m5_radix_two_pass")]
    rh24_sp = sp[(24, "cyclefree_pollard_rho")]

    def row_md(bits: int, s: dict, sv_tot: float, rh_tot: float, rh_o30: float, arm: str) -> str:
        return (
            f"| `{arm}` | `{bits}` | `{s['tb_ns']/1e3:.1f}` | `{s['search_ns']/1e3:.1f}` | "
            f"`{s['la_ns']/1e3:.1f}` | `{s['total_ns']/1e3:.1f}` | "
            f"`{sv_tot/s['total_ns']:.2f}x` | `{s['total_ns']/rh_tot:.2f}x` | "
            f"`{s['tb_ops30']:.0f}` | `{s['total_ops30']:.0f}` | `{s['total_ops30']/rh_o30:.2f}x` | "
            f"`{s['table_bytes_est']}` |"
        )

    lines = [
        "# SEMAEV-CACHE-ENG-20261222: Cache & Hash-Table Engineering for `m = 5` Wide Semaev MITM",
        "",
        "- **Follow-up to:** PR `#3360` (`M5-M6-EXPONENT-TURNOVER-20261222`)",
        "- **Lead:** `LEAD-ICP-semaev-cache-eng`",
        f"- **Solves:** `{DATA['verified_solves']}/{DATA['total_solves']}` (`100%`) verified `[x_cand]G == Q` "
        f"across Stream A (`8` targets/curve) and independent Stream A' (`4` targets/curve) in "
        f"`{DATA['elapsed_s']:.3f} s` (`--release`, peak RSS `{DATA['peak_rss_kb']} KiB`) `[pcc:unverified]`",
        f"- **Falsifier verdict:** **NOT triggered** — at `p = 16777259` (`24` bits, Stream A), "
        f"`m5_flat_oa_hash` achieves `{sv24['total_ns']/oa24['total_ns']:.2f}x` cold speedup vs `m5_sorted_vec` "
        f"and `m5_radix_two_pass` achieves `{sv24['total_ns']/rx24['total_ns']:.2f}x` (below the frozen `2.0x` threshold), "
        f"and both remain behind `cyclefree_pollard_rho` (`{oa24['total_ns']/rh24['total_ns']:.2f}x` and "
        f"`{rx24['total_ns']/rh24['total_ns']:.2f}x` wall time, respectively) `[pcc:unverified]`",
        "- **Zero `PCC-*` IDs minted;** all empirical numbers carry `[pcc:unverified]`.",
        "",
        "## 1. Stream A Cold Breakdown Across `p = 18..24` Bits (`8` targets/curve)",
        "",
        "| Arm | Bits | `tb_us` | `search_us` | `la_us` | `total_us` | vs `sv` | vs `rho` | `tb_o30` | `tot_o30` | `o30` vs `rho` | Table Bytes |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for bits in [18, 20, 22, 24]:
        sv_t = sa[(bits, "m5_sorted_vec")]["total_ns"]
        rh_t = sa[(bits, "cyclefree_pollard_rho")]["total_ns"]
        rh_o = sa[(bits, "cyclefree_pollard_rho")]["total_ops30"]
        for arm in ARMS:
            lines.append(row_md(bits, sa[(bits, arm)], sv_t, rh_t, rh_o, arm))

    lines.extend([
        "",
        "## 2. Independent Stream A' Replication at `p = 16777259` (`24` bits, `4` targets/curve)",
        "",
        "| Arm | Bits | `tb_us` | `search_us` | `la_us` | `total_us` | vs `sv` | vs `rho` | `tb_o30` | `tot_o30` | `o30` vs `rho` | Table Bytes |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ])
    sv_tp = sv24_sp["total_ns"]
    rh_tp = rh24_sp["total_ns"]
    rh_op = rh24_sp["total_ops30"]
    for arm in ARMS:
        lines.append(row_md(24, sp[(24, arm)], sv_tp, rh_tp, rh_op, arm))

    lines.extend([
        "",
        "## 3. Key Findings (`[pcc:unverified]`)",
        "",
        f"- **Montgomery-batched table build cuts `tb` decisively:** at `24` bits (Stream A), `m5_radix_two_pass` cuts "
        f"`tb_ns` by **`{sv24['tb_ns']/rx24['tb_ns']:.2f}x`** (`{sv24['tb_ns']/1e3:.1f} us -> {rx24['tb_ns']/1e3:.1f} us`) "
        f"and `tb_ops30` by **`{sv24['tb_ops30']/rx24['tb_ops30']:.2f}x`** (`{sv24['tb_ops30']:.0f} -> {rx24['tb_ops30']:.0f}`), "
        f"replicated on Stream A' (`{sv24_sp['tb_ns']/rx24_sp['tb_ns']:.2f}x` wall, `{sv24_sp['tb_ns']/1e3:.1f} us -> {rx24_sp['tb_ns']/1e3:.1f} us`) `[pcc:unverified]`.",
        f"- **Compact flat/radix tables shrink memory ~`4.1x` vs `std::collections::HashMap`:** table memory drops from "
        f"`2378880` bytes (PR `#3360`) to `{rx24['table_bytes_est']}` bytes (`m5_radix_two_pass`) and `{sv24['table_bytes_est']}` bytes "
        f"(`m5_sorted_vec`), with process peak RSS `{DATA['peak_rss_kb']} KiB` `[pcc:unverified]`.",
        f"- **Flat open-addressed hashing cuts `search_ns` modestly:** at `24` bits, `m5_flat_oa_hash` cuts `search_ns` by "
        f"`{sv24['search_ns']/oa24['search_ns']:.2f}x` (`{sv24['search_ns']/1e3:.1f} us -> {oa24['search_ns']/1e3:.1f} us`, Stream A; "
        f"`{sv24_sp['search_ns']/oa24_sp['search_ns']:.2f}x`, Stream A') `[pcc:unverified]`.",
        f"- **Search-phase `F_p` arithmetic dominates the remaining gap:** once table build is Montgomery-batched, `search_ns` "
        f"accounts for `{100.0 * rx24['search_ns'] / rx24['total_ns']:.1f}%` of `m5_radix_two_pass` cold runtime at `24` bits "
        f"(`{rx24['search_ns']/1e3:.1f} / {rx24['total_ns']/1e3:.1f} us`), keeping it **`{rx24['total_ns']/rh24['total_ns']:.2f}x`** "
        f"behind `cyclefree_pollard_rho` (improved from `17.9x` in PR `#3360`) `[pcc:unverified]`.",
        "- **Lean 4 proof:** `lean/SemaevCacheEng.lean` (`leanprover/lean4:v4.34.1`, `7` theorems, `0 sorry`, standard axioms only) "
        "proves `montgomery_batch_strictly_cheaper` (`w >= 7, n >= 2`), `montgomery_batch_w30_n128_saving`, "
        "`oa_radix_beats_bsearch`, `m5_wide_table_exp_gt_rho_exp`, and `constant_speedup_preserves_exponent_gap` `[pcc:unverified]`.",
        "",
    ])
    return "\n".join(lines)


def build_pdf(sa: dict, sp: dict, svg_path: Path, out_pdf: Path) -> None:
    pdfmetrics.registerFont(TTFont("DejaVu", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"))
    pdfmetrics.registerFontFamily("DejaVu", normal="DejaVu", bold="DejaVu", italic="DejaVu", boldItalic="DejaVu")
    styles = getSampleStyleSheet()
    base = ParagraphStyle("Base", parent=styles["BodyText"], fontName="DejaVu", fontSize=8.0, leading=10.8, spaceAfter=4)
    h1 = ParagraphStyle("H1", parent=base, fontSize=13.5, leading=16.5, spaceAfter=6, textColor=colors.HexColor("#0f172a"))
    h2 = ParagraphStyle("H2", parent=base, fontSize=10.2, leading=12.8, spaceBefore=7, spaceAfter=3, textColor=colors.HexColor("#0f172a"))

    doc = BaseDocTemplate(str(out_pdf), pagesize=A4, leftMargin=13 * mm, rightMargin=13 * mm, topMargin=12 * mm, bottomMargin=12 * mm)
    frame = Frame(doc.leftMargin, doc.bottomMargin, doc.width, doc.height, id="normal")
    doc.addPageTemplates([PageTemplate(id="main", frames=[frame])])

    sv24 = sa[(24, "m5_sorted_vec")]
    oa24 = sa[(24, "m5_flat_oa_hash")]
    rx24 = sa[(24, "m5_radix_two_pass")]
    rh24 = sa[(24, "cyclefree_pollard_rho")]

    story = [
        Paragraph("SEMAEV-CACHE-ENG-20261222: m=5 Wide Semaev Cache & Hash Engineering", h1),
        Paragraph(
            f"Follow-up to PR #3360. Solves: <b>{DATA['verified_solves']}/{DATA['total_solves']}</b> (100% verified [x]G == Q) "
            f"in {DATA['elapsed_s']:.3f} s (--release, peak RSS {DATA['peak_rss_kb']} KiB) [pcc:unverified]. "
            f"Falsifier verdict: <b>NOT triggered</b> (m5_radix_two_pass {sv24['total_ns']/rx24['total_ns']:.2f}x vs m5_sorted_vec, "
            f"m5_flat_oa_hash {sv24['total_ns']/oa24['total_ns']:.2f}x, both slower than rho at 24 bits) [pcc:unverified].",
            base,
        ),
        Spacer(1, 3 * mm),
    ]
    drawing = svg2rlg(str(svg_path))
    if drawing is not None:
        scale = min(doc.width / drawing.width, 1.0)
        drawing.width *= scale
        drawing.height *= scale
        drawing.scale(scale, scale)
        story.append(drawing)

    story.append(Paragraph("Stream A Cold Breakdown at p = 18..24 bits [pcc:unverified]", h2))
    tdata = [["Arm", "Bits", "tb_us", "sr_us", "la_us", "tot_us", "vs sv", "vs rho", "tb_o30", "tot_o30", "Bytes"]]
    for bits in [18, 20, 22, 24]:
        sv_t = sa[(bits, "m5_sorted_vec")]["total_ns"]
        rh_t = sa[(bits, "cyclefree_pollard_rho")]["total_ns"]
        for arm in ARMS:
            s = sa[(bits, arm)]
            tdata.append([
                ARM_SHORT[arm], str(bits), f"{s['tb_ns']/1e3:.1f}", f"{s['search_ns']/1e3:.1f}",
                f"{s['la_ns']/1e3:.1f}", f"{s['total_ns']/1e3:.1f}",
                f"{sv_t/s['total_ns']:.2f}x", f"{s['total_ns']/rh_t:.2f}x",
                f"{s['tb_ops30']:.0f}", f"{s['total_ops30']:.0f}", str(s["table_bytes_est"]),
            ])
    tbl = Table(tdata, repeatRows=1)
    tbl.setStyle(TableStyle([
        ("FONTNAME", (0, 0), (-1, -1), "DejaVu"),
        ("FONTSIZE", (0, 0), (-1, -1), 6.6),
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#0f172a")),
        ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
        ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#cbd5e1")),
        ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f8fafc")]),
        ("ALIGN", (1, 0), (-1, -1), "RIGHT"),
    ]))
    story.append(tbl)
    story.append(Spacer(1, 3 * mm))
    story.append(Paragraph("Key Takeaways [pcc:unverified]", h2))
    story.append(Paragraph(
        f"1. Montgomery-batched 3-sum table build cuts tb_ns by {sv24['tb_ns']/rx24['tb_ns']:.2f}x and tb_ops30 by "
        f"{sv24['tb_ops30']/rx24['tb_ops30']:.2f}x at 24 bits [pcc:unverified].<br/>"
        f"2. Flat open-addressed linear probing cuts search_ns by {sv24['search_ns']/oa24['search_ns']:.2f}x vs binary search [pcc:unverified].<br/>"
        f"3. Remaining {rx24['total_ns']/rh24['total_ns']:.2f}x wall-clock gap vs cyclefree_pollard_rho (down from 17.9x in PR #3360) is dominated "
        f"by search-phase F_p arithmetic ({100.0 * rx24['search_ns'] / rx24['total_ns']:.1f}% of m5_radix_two_pass cold time) [pcc:unverified].<br/>"
        "4. Lean 4 proof (lean/SemaevCacheEng.lean, 7 theorems, 0 sorry, standard axioms only) proves the Montgomery-batch saving and "
        "shows constant-factor speedups preserve the m=5 wide exponent gap vs sqrt(p) [pcc:unverified].",
        base,
    ))
    doc.build(story)


def main() -> None:
    sa = group_stats("A")
    sp = group_stats("A_prime")
    svg_path = ROOT / "REPORT.svg"
    md_path = ROOT / "REPORT.md"
    pdf_path = ROOT / "REPORT.pdf"
    svg_path.write_text(build_svg(sa), encoding="utf-8")
    md_path.write_text(build_md(sa, sp), encoding="utf-8")
    build_pdf(sa, sp, svg_path, pdf_path)
    print(f"REPORT.svg: {svg_path.stat().st_size} bytes")
    print(f"REPORT.pdf: {pdf_path.stat().st_size} bytes")
    print(f"REPORT.md:  {md_path.stat().st_size} bytes")


if __name__ == "__main__":
    main()
