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
ARMS = [
    "cyclefree_pollard_rho",
    "m5_baseline_radix",
    "m5_fused_oa_batch",
    "m5_fused_oa_batch_2core",
]
ARM_SHORT = {
    "cyclefree_pollard_rho": "rho (W=16)",
    "m5_baseline_radix": "baseline_radix",
    "m5_fused_oa_batch": "fused_oa_batch",
    "m5_fused_oa_batch_2core": "fused_oa_2core",
}
ARM_COLOR = {
    "cyclefree_pollard_rho": "#0f766e",
    "m5_baseline_radix": "#64748b",
    "m5_fused_oa_batch": "#2563eb",
    "m5_fused_oa_batch_2core": "#7c3aed",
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
            "trials": statistics.mean(r["trials_or_steps"] for r in rs),
            "full_relations": statistics.mean(r["full_relations"] for r in rs),
            "lp_collisions": statistics.mean(r["lp_collisions"] for r in rs),
            "table_bytes_est": rs[0]["table_bytes_est"],
            "peak_rss_kb": max(r["peak_rss_kb"] for r in rs),
            "fb_b": rs[0]["fb_b"],
            "table_left": rs[0]["table_left_entries"],
            "table_right": rs[0]["table_right_entries"],
        }
    return out


def build_svg(sa: dict[tuple[int, str], dict[str, float]]) -> str:
    w, h = 680, 265
    ml, mr, mt, mb = 104, 24, 34, 48
    pw, ph = w - ml - mr, h - mt - mb
    bars = [
        ("m5_baseline_radix", sa[(24, "m5_baseline_radix")]),
        ("m5_fused_oa_batch", sa[(24, "m5_fused_oa_batch")]),
        ("m5_fused_oa_batch_2core", sa[(24, "m5_fused_oa_batch_2core")]),
        ("cyclefree_pollard_rho", sa[(24, "cyclefree_pollard_rho")]),
    ]
    max_us = max(s["total_ns"] for _, s in bars) / 1000.0 * 1.24
    bar_h = 28
    gap = 14
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        f'<text x="{w/2:.1f}" y="20" text-anchor="middle" font-family="DejaVu Sans, sans-serif" '
        'font-size="12.5" font-weight="bold" fill="#0f172a">'
        'SEMAEV-SEARCH-OPT-20261222: Cold Wall Time at p = 16777259 (24 bits, Stream A)</text>',
    ]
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

    base_sr = sa[(24, "m5_baseline_radix")]["search_ns"]
    rho_tot = sa[(24, "cyclefree_pollard_rho")]["total_ns"]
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
            f'<text x="{ml - 8}" y="{y + bar_h/2 + 3:.1f}" text-anchor="end" '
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
        sr_sp = base_sr / s["search_ns"]
        vs_rho = s["total_ns"] / rho_tot
        lbl = f"{tot_us:.0f} us ({sr_sp:.2f}x sr, {vs_rho:.2f}x rho)" if arm != "cyclefree_pollard_rho" else f"{tot_us:.0f} us (1.00x rho)"
        parts.append(
            f'<text x="{ml + w_tb + w_sr + w_la + 5:.1f}" y="{y + bar_h/2 + 3:.1f}" '
            f'font-family="DejaVu Sans, sans-serif" font-size="8.8" fill="#0f172a">{lbl}</text>'
        )

    ly = h - 14
    legend = [
        ("#f59e0b", "tb_ns"),
        ("#2563eb", "search_ns (OA)"),
        ("#7c3aed", "search_ns (2-core)"),
        ("#0f766e", "rho"),
        ("#dc2626", "la_ns"),
    ]
    lx = ml - 20
    for col, txt in legend:
        parts.append(f'<rect x="{lx}" y="{ly - 8}" width="10" height="10" fill="{col}"/>')
        parts.append(
            f'<text x="{lx + 14}" y="{ly}" font-family="DejaVu Sans, sans-serif" '
            f'font-size="8.8" fill="#334155">{txt}</text>'
        )
        lx += 116
    parts.append("</svg>\n")
    return "\n".join(parts)


def build_md(sa: dict, sp: dict) -> str:
    b24 = sa[(24, "m5_baseline_radix")]
    oa24 = sa[(24, "m5_fused_oa_batch")]
    lp24 = sa[(24, "m5_fused_oa_batch_2core")]
    rh24 = sa[(24, "cyclefree_pollard_rho")]

    b24_sp = sp[(24, "m5_baseline_radix")]
    oa24_sp = sp[(24, "m5_fused_oa_batch")]
    lp24_sp = sp[(24, "m5_fused_oa_batch_2core")]
    rh24_sp = sp[(24, "cyclefree_pollard_rho")]

    b26 = sa[(26, "m5_baseline_radix")]
    oa26 = sa[(26, "m5_fused_oa_batch")]
    lp26 = sa[(26, "m5_fused_oa_batch_2core")]
    rh26 = sa[(26, "cyclefree_pollard_rho")]

    b26_sp = sp[(26, "m5_baseline_radix")]
    oa26_sp = sp[(26, "m5_fused_oa_batch")]
    lp26_sp = sp[(26, "m5_fused_oa_batch_2core")]
    rh26_sp = sp[(26, "cyclefree_pollard_rho")]

    def row_md(bits: int, s: dict, b_sr: float, rh_tot: float, arm: str) -> str:
        return (
            f"| `{arm}` | `{bits}` | `{s['tb_ns']/1e3:.1f}` | `{s['search_ns']/1e3:.1f}` | "
            f"`{s['la_ns']/1e3:.1f}` | `{s['total_ns']/1e3:.1f}` | "
            f"`{b_sr/s['search_ns']:.2f}x` | `{s['total_ns']/rh_tot:.2f}x` | "
            f"`{s['tb_ops30']:.0f}` | `{s['total_ops30']:.0f}` | "
            f"`{s['trials']:.1f}` | `{s['lp_collisions']:.1f}` | `{s['table_bytes_est']}` |"
        )

    lines = [
        "# SEMAEV-SEARCH-OPT-20261222: Search-Side Optimization for `m = 5` Wide Semaev MITM",
        "",
        "- **Follow-up to:** PR `#3369` (`SEMAEV-CACHE-ENG-20261222`)",
        "- **Lead:** `LEAD-ICP-semaev-search-opt`",
        f"- **Solves:** `{DATA['verified_solves']}/{DATA['total_solves']}` (`100%`) verified `[x_cand]G == Q` "
        f"across Stream A (`8` targets/curve) and independent Stream A' (`4` targets/curve) in "
        f"`{DATA['elapsed_s']:.3f} s` (`--release`, peak RSS `{DATA['peak_rss_kb']} KiB`) `[pcc:unverified]`",
        f"- **Falsifier verdict:** **TRIGGERED (FALSIFIED) on both criteria** — at `p = 16777259` (`24` bits, Stream A), "
        f"`m5_fused_oa_batch_2core` cuts `search_ns` by **`{b24['search_ns']/lp24['search_ns']:.2f}x`** "
        f"(`{b24['search_ns']/1e3:.1f} us -> {lp24['search_ns']/1e3:.1f} us`, clearing `>= 2.0x`) AND breaks "
        f"**`< 5.0x`** cold wall-clock vs `cyclefree_pollard_rho` at **`{lp24['total_ns']/rh24['total_ns']:.2f}x`** "
        f"(`{lp24['total_ns']/1e3:.1f} us / {rh24['total_ns']/1e3:.1f} us`), replicated on Stream A' "
        f"(`{b24_sp['search_ns']/lp24_sp['search_ns']:.2f}x` `search_ns`, `{lp24_sp['total_ns']/rh24_sp['total_ns']:.2f}x` vs `rho`) `[pcc:unverified]`",
        "- **Zero `PCC-*` IDs minted;** all empirical numbers carry `[pcc:unverified]`.",
        "",
        "## 1. Stream A Cold Breakdown Across `p = 20..26` Bits (`8` targets/curve)",
        "",
        "| Arm | Bits | `tb_us` | `search_us` | `la_us` | `total_us` | `sr` vs base | vs `rho` | `tb_o30` | `tot_o30` | Trials | LP | Table Bytes |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for bits in [20, 22, 24, 26]:
        b_sr = sa[(bits, "m5_baseline_radix")]["search_ns"]
        rh_t = sa[(bits, "cyclefree_pollard_rho")]["total_ns"]
        for arm in ARMS:
            lines.append(row_md(bits, sa[(bits, arm)], b_sr, rh_t, arm))

    lines.extend([
        "",
        "## 2. Independent Stream A' Replication at `p = 24` and `26` Bits (`4` targets/curve)",
        "",
        "| Arm | Bits | `tb_us` | `search_us` | `la_us` | `total_us` | `sr` vs base | vs `rho` | `tb_o30` | `tot_o30` | Trials | LP | Table Bytes |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ])
    for bits in [24, 26]:
        b_sr = sp[(bits, "m5_baseline_radix")]["search_ns"]
        rh_t = sp[(bits, "cyclefree_pollard_rho")]["total_ns"]
        for arm in ARMS:
            lines.append(row_md(bits, sp[(bits, arm)], b_sr, rh_t, arm))

    lines.extend([
        "",
        "## 3. Key Findings (`[pcc:unverified]`)",
        "",
        f"- **Packed OA hash + `chunk=256` Montgomery batch + multi-hit/early-stop (`m5_fused_oa_batch`) wins decisively at `26` bits:** "
        f"`search_ns` drops `{b26['search_ns']/oa26['search_ns']:.2f}x` at `26` bits (`{b26['search_ns']/1e3:.1f} -> {oa26['search_ns']/1e3:.1f} us`, Stream A; "
        f"`{b26_sp['search_ns']/oa26_sp['search_ns']:.2f}x`, Stream A') and `{b24['search_ns']/oa24['search_ns']:.2f}x` at `24` bits "
        f"(`{b24_sp['search_ns']/oa24_sp['search_ns']:.2f}x`, Stream A') as the radix bucket linear scan grows with `p` `[pcc:unverified]`.",
        f"- **Streaming `1LP`/`2`-core miss-collision cache (`m5_fused_oa_batch_2core`) is a massive unexpected win (refuting P3):** "
        f"harvesting direct `4`-FB relations `R_1 - u_1 = ±(R_2 - u_2)` cuts trials from `{oa24['trials']:.1f} -> {lp24['trials']:.1f}` "
        f"at `24` bits (`{lp24['lp_collisions']:.1f}` LP collisions) and `{oa26['trials']:.1f} -> {lp26['trials']:.1f}` at `26` bits, "
        f"driving `search_ns` speedup to **`{b24['search_ns']/lp24['search_ns']:.2f}x`** at `24` bits and "
        f"**`{b26['search_ns']/lp26['search_ns']:.2f}x`** at `26` bits (Stream A'; **`{b24_sp['search_ns']/lp24_sp['search_ns']:.2f}x`** and "
        f"**`{b26_sp['search_ns']/lp26_sp['search_ns']:.2f}x`**) `[pcc:unverified]`.",
        f"- **Cold wall-clock gap vs `cyclefree_pollard_rho` collapses from `17.9x` (`#3360`) -> `11.46x` (`#3369`) -> `{lp24['total_ns']/rh24['total_ns']:.2f}x` at `24` bits:** "
        f"and sits at **`{lp26['total_ns']/rh26['total_ns']:.2f}x`** (Stream A) / **`{lp26_sp['total_ns']/rh26_sp['total_ns']:.2f}x`** (Stream A') "
        f"at `26` bits (down from `{b26['total_ns']/rh26['total_ns']:.2f}x` / `{b26_sp['total_ns']/rh26_sp['total_ns']:.2f}x` for `m5_baseline_radix`) `[pcc:unverified]`.",
        f"- **Asymptotic scaling (P2 holds):** `m5_fused_oa_batch_2core` vs `rho` still widens monotonically across `p`: "
        f"`{sa[(20, 'm5_fused_oa_batch_2core')]['total_ns']/sa[(20, 'cyclefree_pollard_rho')]['total_ns']:.2f}x` (`20b`) -> "
        f"`{sa[(22, 'm5_fused_oa_batch_2core')]['total_ns']/sa[(22, 'cyclefree_pollard_rho')]['total_ns']:.2f}x` (`22b`) -> "
        f"`{lp24['total_ns']/rh24['total_ns']:.2f}x` (`24b`) -> "
        f"`{lp26['total_ns']/rh26['total_ns']:.2f}x` (`26b`), matching the `3/5` vs `1/2` table exponent gap `[pcc:unverified]`.",
        "- **Lean 4 proof:** `lean/SemaevSearchOpt.lean` (`leanprover/lean4:v4.34.1`, `7` theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only) "
        "proves `batched_query_strictly_cheaper`, `larger_chunk_lower_amortized`, `chunk256_beats_four_chunk64`, "
        "`chunk256_vs_unbatched_saving`, `packed_oa_beats_radix_scan`, `early_stop_monotone`, and "
        "`m5_search_opt_preserves_exponent_gap` `[pcc:unverified]`.",
        "",
    ])
    return "\n".join(lines)


def build_pdf(sa: dict, svg_path: Path, out_pdf: Path) -> None:
    pdfmetrics.registerFont(TTFont("DejaVu", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"))
    pdfmetrics.registerFontFamily("DejaVu", normal="DejaVu", bold="DejaVu", italic="DejaVu", boldItalic="DejaVu")
    styles = getSampleStyleSheet()
    base = ParagraphStyle("Base", parent=styles["BodyText"], fontName="DejaVu", fontSize=7.8, leading=10.5, spaceAfter=4)
    h1 = ParagraphStyle("H1", parent=base, fontSize=13.0, leading=16.0, spaceAfter=5, textColor=colors.HexColor("#0f172a"))
    h2 = ParagraphStyle("H2", parent=base, fontSize=9.8, leading=12.4, spaceBefore=6, spaceAfter=3, textColor=colors.HexColor("#0f172a"))

    doc = BaseDocTemplate(str(out_pdf), pagesize=A4, leftMargin=12 * mm, rightMargin=12 * mm, topMargin=12 * mm, bottomMargin=12 * mm)
    frame = Frame(doc.leftMargin, doc.bottomMargin, doc.width, doc.height, id="normal")
    doc.addPageTemplates([PageTemplate(id="main", frames=[frame])])

    b24 = sa[(24, "m5_baseline_radix")]
    lp24 = sa[(24, "m5_fused_oa_batch_2core")]
    rh24 = sa[(24, "cyclefree_pollard_rho")]
    b26 = sa[(26, "m5_baseline_radix")]
    lp26 = sa[(26, "m5_fused_oa_batch_2core")]
    rh26 = sa[(26, "cyclefree_pollard_rho")]

    story = [
        Paragraph("SEMAEV-SEARCH-OPT-20261222: m=5 Wide Semaev Search-Side Optimization", h1),
        Paragraph(
            f"Follow-up to PR #3369. Solves: <b>{DATA['verified_solves']}/{DATA['total_solves']}</b> (100% verified [x]G == Q) "
            f"in {DATA['elapsed_s']:.3f} s (--release, peak RSS {DATA['peak_rss_kb']} KiB) [pcc:unverified]. "
            f"Falsifier verdict: <b>TRIGGERED (FALSIFIED)</b> — at 24 bits Stream A, m5_fused_oa_batch_2core cuts search_ns by "
            f"<b>{b24['search_ns']/lp24['search_ns']:.2f}x</b> and achieves <b>{lp24['total_ns']/rh24['total_ns']:.2f}x</b> vs rho "
            f"(breaking &lt; 5.0x) [pcc:unverified].",
            base,
        ),
        Spacer(1, 2.5 * mm),
    ]
    drawing = svg2rlg(str(svg_path))
    if drawing is not None:
        scale = min(doc.width / drawing.width, 1.0)
        drawing.width *= scale
        drawing.height *= scale
        drawing.scale(scale, scale)
        story.append(drawing)

    story.append(Paragraph("Stream A Cold Breakdown at p = 20..26 bits [pcc:unverified]", h2))
    tdata = [["Arm", "Bits", "tb_us", "sr_us", "la_us", "tot_us", "sr sp", "vs rho", "tot_o30", "Trials", "LP"]]
    for bits in [20, 22, 24, 26]:
        b_sr = sa[(bits, "m5_baseline_radix")]["search_ns"]
        rh_t = sa[(bits, "cyclefree_pollard_rho")]["total_ns"]
        for arm in ARMS:
            s = sa[(bits, arm)]
            tdata.append([
                ARM_SHORT[arm], str(bits), f"{s['tb_ns']/1e3:.1f}", f"{s['search_ns']/1e3:.1f}",
                f"{s['la_ns']/1e3:.1f}", f"{s['total_ns']/1e3:.1f}",
                f"{b_sr/s['search_ns']:.2f}x", f"{s['total_ns']/rh_t:.2f}x",
                f"{s['total_ops30']:.0f}", f"{s['trials']:.1f}", f"{s['lp_collisions']:.1f}",
            ])
    tbl = Table(tdata, repeatRows=1)
    tbl.setStyle(TableStyle([
        ("FONTNAME", (0, 0), (-1, -1), "DejaVu"),
        ("FONTSIZE", (0, 0), (-1, -1), 6.5),
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#0f172a")),
        ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
        ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#cbd5e1")),
        ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f8fafc")]),
        ("ALIGN", (1, 0), (-1, -1), "RIGHT"),
    ]))
    story.append(tbl)
    story.append(Spacer(1, 2.5 * mm))
    story.append(Paragraph("Key Takeaways [pcc:unverified]", h2))
    story.append(Paragraph(
        f"1. m5_fused_oa_batch_2core cuts search_ns by {b24['search_ns']/lp24['search_ns']:.2f}x at 24 bits and "
        f"{b26['search_ns']/lp26['search_ns']:.2f}x at 26 bits vs m5_baseline_radix (Stream A) [pcc:unverified].<br/>"
        f"2. Cold wall-clock vs rho falls from 17.9x (#3360) -&gt; 11.46x (#3369) -&gt; {lp24['total_ns']/rh24['total_ns']:.2f}x at 24 bits "
        f"and {lp26['total_ns']/rh26['total_ns']:.2f}x at 26 bits [pcc:unverified].<br/>"
        "3. Streaming 1LP/2-core miss-collision cache cuts trials by ~2.2x-3.3x, refuting P3 [pcc:unverified].<br/>"
        "4. Lean 4 proof (lean/SemaevSearchOpt.lean, 7 theorems, 0 sorry, standard axioms only) formalizes the batched-query saving "
        "and asymptotic exponent persistence [pcc:unverified].",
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
    build_pdf(sa, svg_path, pdf_path)
    print(f"REPORT.svg: {svg_path.stat().st_size} bytes")
    print(f"REPORT.pdf: {pdf_path.stat().st_size} bytes")
    print(f"REPORT.md:  {md_path.stat().st_size} bytes")


if __name__ == "__main__":
    main()
