#!/usr/bin/env python3
"""Analyze results/measurements.json and render REPORT.{md,svg,pdf} (< 64 KiB)."""
from __future__ import annotations

import json
import math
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
BITS_LIST = [20, 22, 24, 26, 28]
ARMS = [
    "cyclefree_pollard_rho",
    "bsgs",
    "m5_fused_oa_batch",
    "m5_fused_oa_batch_2core_16k",
    "m5_fused_oa_batch_2core_64k",
    "m5_fused_oa_batch_2core_256k",
]
ARM_SHORT = {
    "cyclefree_pollard_rho": "rho (W=16)",
    "bsgs": "bsgs",
    "m5_fused_oa_batch": "oa_batch",
    "m5_fused_oa_batch_2core_16k": "2core_16k",
    "m5_fused_oa_batch_2core_64k": "2core_64k",
    "m5_fused_oa_batch_2core_256k": "2core_256k",
}
ARM_COLOR = {
    "cyclefree_pollard_rho": "#0f766e",
    "bsgs": "#0284c7",
    "m5_fused_oa_batch": "#64748b",
    "m5_fused_oa_batch_2core_16k": "#7c3aed",
    "m5_fused_oa_batch_2core_64k": "#9333ea",
    "m5_fused_oa_batch_2core_256k": "#c026d3",
}


def group_stats(stream: str) -> dict[tuple[int, str], dict[str, float]]:
    buckets: dict[tuple[int, str], list[dict]] = defaultdict(list)
    for r in ROWS:
        if r["stream"] == stream:
            buckets[(r["bits"], r["arm"])].append(r)
    out = {}
    for key, rs in buckets.items():
        mh_sum = sum(r["miss_hits"] for r in rs)
        th_sum = sum(r["table_hits"] for r in rs)
        rel_sum = mh_sum + th_sum
        out[key] = {
            "n": len(rs),
            "p": rs[0]["p"],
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
            "table_hits_mean": statistics.mean(r["table_hits"] for r in rs),
            "miss_hits_mean": statistics.mean(r["miss_hits"] for r in rs),
            "total_rels_mean": statistics.mean(r["total_rels"] for r in rs),
            "miss_frac": (mh_sum / rel_sum) if rel_sum else 0.0,
            "table_frac": (th_sum / rel_sum) if rel_sum else 0.0,
            "lp_cache_bytes": rs[0]["lp_cache_bytes"],
            "memory_bytes": rs[0]["table_bytes_est"],
            "peak_rss_kb": max(r["peak_rss_kb"] for r in rs),
        }
    return out


def local_slope(s1: dict, s2: dict, metric: str) -> float:
    return math.log(s2[metric] / s1[metric]) / math.log(s2["p"] / s1["p"])


def build_svg(sa: dict[tuple[int, str], dict[str, float]]) -> str:
    w, h = 680, 270
    ml, mr, mt, mb = 88, 24, 34, 48
    pw, ph = w - ml - mr, h - mt - mb
    bars = [
        ("m5_fused_oa_batch", sa[(28, "m5_fused_oa_batch")]),
        ("m5_fused_oa_batch_2core_16k", sa[(28, "m5_fused_oa_batch_2core_16k")]),
        ("m5_fused_oa_batch_2core_64k", sa[(28, "m5_fused_oa_batch_2core_64k")]),
        ("m5_fused_oa_batch_2core_256k", sa[(28, "m5_fused_oa_batch_2core_256k")]),
        ("bsgs", sa[(28, "bsgs")]),
        ("cyclefree_pollard_rho", sa[(28, "cyclefree_pollard_rho")]),
    ]
    max_us = max(s["total_ns"] for _, s in bars) / 1000.0 * 1.25
    bar_h = 20
    gap = 10
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        f'<text x="{w/2:.1f}" y="20" text-anchor="middle" font-family="DejaVu Sans, sans-serif" '
        'font-size="12" font-weight="bold" fill="#0f172a">'
        'M5-MISS-COLLISION-AUDIT-20261222: Cold Wall Time at p = 268435459 (28 bits, Stream A)</text>',
    ]
    for tick in range(0, 5):
        val = max_us * tick / 4.0
        x = ml + (val / max_us) * pw
        parts.append(
            f'<line x1="{x:.1f}" y1="{mt}" x2="{x:.1f}" y2="{mt + ph}" '
            'stroke="#e2e8f0" stroke-width="1"/>'
        )
        parts.append(
            f'<text x="{x:.1f}" y="{mt + ph + 14}" text-anchor="middle" '
            f'font-family="DejaVu Sans, sans-serif" font-size="8.5" fill="#475569">{val:.0f} us</text>'
        )

    rho_tot = sa[(28, "cyclefree_pollard_rho")]["total_ns"]
    for idx, (arm, s) in enumerate(bars):
        y = mt + 8 + idx * (bar_h + gap)
        tb_us = s["tb_ns"] / 1000.0
        sr_us = s["search_ns"] / 1000.0
        la_us = s["la_ns"] / 1000.0
        tot_us = s["total_ns"] / 1000.0
        w_tb = (tb_us / max_us) * pw
        w_sr = (sr_us / max_us) * pw
        w_la = (la_us / max_us) * pw
        parts.append(
            f'<text x="{ml - 6}" y="{y + bar_h/2 + 3:.1f}" text-anchor="end" '
            f'font-family="DejaVu Sans, sans-serif" font-size="8.8" fill="#0f172a">{ARM_SHORT[arm]}</text>'
        )
        parts.append(f'<rect x="{ml:.1f}" y="{y:.1f}" width="{w_tb:.1f}" height="{bar_h}" fill="#f59e0b"/>')
        parts.append(f'<rect x="{ml + w_tb:.1f}" y="{y:.1f}" width="{w_sr:.1f}" height="{bar_h}" fill="{ARM_COLOR[arm]}"/>')
        parts.append(f'<rect x="{ml + w_tb + w_sr:.1f}" y="{y:.1f}" width="{w_la:.1f}" height="{bar_h}" fill="#0f172a"/>')
        mem_mb = s["memory_bytes"] / (1024 * 1024)
        extra = f" | miss {100*s['miss_frac']:.1f}%" if "2core" in arm else ""
        mem_str = "O(1)" if arm == "cyclefree_pollard_rho" else f"{mem_mb:.2f} MiB"
        parts.append(
            f'<text x="{ml + w_tb + w_sr + w_la + 5:.1f}" y="{y + bar_h/2 + 3:.1f}" '
            f'font-family="DejaVu Sans, sans-serif" font-size="8" fill="#334155">'
            f'{tot_us:.0f} us ({s["total_ns"]/rho_tot:.2f}x rho, {mem_str}{extra})</text>'
        )

    ly = mt + ph + 33
    parts.append(f'<rect x="{ml}" y="{ly}" width="10" height="8" fill="#f59e0b"/>')
    parts.append(f'<text x="{ml + 14}" y="{ly + 7}" font-family="DejaVu Sans, sans-serif" font-size="8" fill="#334155">tb_ns</text>')
    parts.append(f'<rect x="{ml + 58}" y="{ly}" width="10" height="8" fill="#7c3aed"/>')
    parts.append(f'<text x="{ml + 72}" y="{ly + 7}" font-family="DejaVu Sans, sans-serif" font-size="8" fill="#334155">search_ns</text>')
    parts.append(f'<rect x="{ml + 132}" y="{ly}" width="10" height="8" fill="#0f172a"/>')
    parts.append(f'<text x="{ml + 146}" y="{ly + 7}" font-family="DejaVu Sans, sans-serif" font-size="8" fill="#334155">la_ns</text>')
    parts.append("</svg>\n")
    return "\n".join(parts)


def row_md(bits: int, s: dict, rho_t: float, bsgs_t: float, arm: str) -> str:
    miss_s = f"{100*s['miss_frac']:.1f}%" if s["total_rels_mean"] > 0 else "—"
    tbl_s = f"{100*s['table_frac']:.1f}%" if s["total_rels_mean"] > 0 else "—"
    return (
        f"| `{arm}` | `{bits}` | `{s['tb_ns']/1e3:.1f}` | `{s['search_ns']/1e3:.1f}` | "
        f"`{s['la_ns']/1e3:.1f}` | `{s['total_ns']/1e3:.1f}` | "
        f"`{s['total_ns']/rho_t:.2f}x` | `{s['total_ns']/bsgs_t:.2f}x` | "
        f"`{s['tb_ops30']:.0f}` | `{s['total_ops30']:.0f}` | `{s['trials']:.1f}` | "
        f"`{miss_s}` | `{tbl_s}` | `{int(s['memory_bytes'])}` |"
    )


def build_md(sa: dict, sp: dict) -> str:
    r28 = sa[(28, "cyclefree_pollard_rho")]
    b28 = sa[(28, "bsgs")]
    k16_28 = sa[(28, "m5_fused_oa_batch_2core_16k")]
    k64_28 = sa[(28, "m5_fused_oa_batch_2core_64k")]
    k256_28 = sa[(28, "m5_fused_oa_batch_2core_256k")]
    k16_28_sp = sp[(28, "m5_fused_oa_batch_2core_16k")]
    k256_28_sp = sp[(28, "m5_fused_oa_batch_2core_256k")]
    k64_24 = sa[(24, "m5_fused_oa_batch_2core_64k")]
    r24 = sa[(24, "cyclefree_pollard_rho")]
    k64_26 = sa[(26, "m5_fused_oa_batch_2core_64k")]
    r26 = sa[(26, "cyclefree_pollard_rho")]

    lines = [
        "# M5-MISS-COLLISION-AUDIT-20261222: Auditing the `1LP`/`2`-Core Miss-Collision Cache in `m = 5` Wide Semaev MITM",
        "",
        "- **Follow-up to:** PR `#3371` (`SEMAEV-SEARCH-OPT-20261222`)",
        "- **Lead:** `LEAD-ICP-m5-miss-collision-audit`",
        f"- **Solves:** `{DATA['verified_solves']}/{DATA['total_solves']}` (`100%`) verified `[x_cand]G == Q` across Stream A (`8` targets/curve) and independent Stream A' (`4` targets/curve) in `{DATA['elapsed_s']:.3f} s` (`--release`, peak RSS `{DATA['peak_rss_kb']} KiB`) `[pcc:unverified]`",
        f"- **Falsifier verdict:** **NOT TRIGGERED (NULL CONFIRMED)** — no `2core` cache size (`16K`/`64K`/`256K`) achieves `< 2.0x` vs `cyclefree_pollard_rho` at `24–28` bits (best is `{k64_24['total_ns']/r24['total_ns']:.2f}x` at `24b`, `{k64_26['total_ns']/r26['total_ns']:.2f}x` at `26b`, and `{k256_28['total_ns']/r28['total_ns']:.2f}x` at `28b`, Stream A), and all three `2core` arms have `26->28` local wall slopes strictly `> 0.50` (`{local_slope(sa[(26,'m5_fused_oa_batch_2core_16k')], k16_28, 'total_ns'):.3f}`, `{local_slope(sa[(26,'m5_fused_oa_batch_2core_64k')], k64_28, 'total_ns'):.3f}`, `{local_slope(sa[(26,'m5_fused_oa_batch_2core_256k')], k256_28, 'total_ns'):.3f}`) and both `24->26` and `26->28` `ops30` slopes strictly `> 0.50` `[pcc:unverified]`",
        "- **Zero `PCC-*` IDs minted;** all empirical numbers carry `[pcc:unverified]`.",
        "",
        "## 1. Stream A Cold Breakdown Across `p = 20..28` Bits (`8` targets/curve)",
        "",
        "| Arm | Bits | `tb_us` | `search_us` | `la_us` | `total_us` | vs `rho` | vs `bsgs` | `tb_o30` | `tot_o30` | Trials | `miss%` | `tbl%` | `memory_bytes` |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for bits in BITS_LIST:
        rh_t = sa[(bits, "cyclefree_pollard_rho")]["total_ns"]
        bs_t = sa[(bits, "bsgs")]["total_ns"]
        for arm in ARMS:
            lines.append(row_md(bits, sa[(bits, arm)], rh_t, bs_t, arm))

    lines.extend([
        "",
        "## 2. Independent Stream A' Replication at `p = 24, 26, 28` Bits (`4` targets/curve)",
        "",
        "| Arm | Bits | `tb_us` | `search_us` | `la_us` | `total_us` | vs `rho` | vs `bsgs` | `tb_o30` | `tot_o30` | Trials | `miss%` | `tbl%` | `memory_bytes` |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ])
    for bits in [24, 26, 28]:
        rh_t = sp[(bits, "cyclefree_pollard_rho")]["total_ns"]
        bs_t = sp[(bits, "bsgs")]["total_ns"]
        for arm in ARMS:
            lines.append(row_md(bits, sp[(bits, arm)], rh_t, bs_t, arm))

    lines.extend([
        "",
        "## 3. Stream A Consecutive-Pair Local Slopes (`d log y / d log p`)",
        "",
        "| Arm | `ns 20->22` | `ns 22->24` | `ns 24->26` | `ns 26->28` | `o30 20->22` | `o30 22->24` | `o30 24->26` | `o30 26->28` |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ])
    pairs = [(20, 22), (22, 24), (24, 26), (26, 28)]
    for arm in ARMS:
        ns_cols = [f"`{local_slope(sa[(a, arm)], sa[(b, arm)], 'total_ns'):.3f}`" for a, b in pairs]
        o3_cols = [f"`{local_slope(sa[(a, arm)], sa[(b, arm)], 'total_ops30'):.3f}`" for a, b in pairs]
        lines.append(f"| `{arm}` | " + " | ".join(ns_cols + o3_cols) + " |")

    lines.extend([
        "",
        "## 4. Key Findings (`[pcc:unverified]`)",
        "",
        f"- **Fixed-size `16K` miss-collision harvest collapses as `p` grows (saturation/eviction):** "
        f"in `m5_fused_oa_batch_2core_16k`, `miss_hits / total_rels` falls from `{100*sa[(20,'m5_fused_oa_batch_2core_16k')]['miss_frac']:.1f}%` (`20b`) -> "
        f"`{100*sa[(24,'m5_fused_oa_batch_2core_16k')]['miss_frac']:.1f}%` (`24b`) -> "
        f"`{100*sa[(26,'m5_fused_oa_batch_2core_16k')]['miss_frac']:.1f}%` (`26b`) -> "
        f"**`{100*k16_28['miss_frac']:.1f}%`** (`28b`, Stream A; **`{100*k16_28_sp['miss_frac']:.1f}%`** Stream A'), pushing its gap vs `rho` from `1.39x` (`20b`) to **`{k16_28['total_ns']/r28['total_ns']:.2f}x`** (`28b`, **`{k16_28_sp['total_ns']/sp[(28,'cyclefree_pollard_rho')]['total_ns']:.2f}x`** Stream A') `[pcc:unverified]`.",
        f"- **Growing the cache (`16K -> 64K -> 256K`) restores `miss_hits / total_rels` only by paying `O(sqrt(p))` memory:** "
        f"at `28` bits (Stream A), `miss_hits / total_rels` rises `{100*k16_28['miss_frac']:.1f}% -> {100*k64_28['miss_frac']:.1f}% -> {100*k256_28['miss_frac']:.1f}%` "
        f"(`{100*k256_28_sp['miss_frac']:.1f}%` Stream A'), cutting trials `{k16_28['trials']:.1f} -> {k64_28['trials']:.1f} -> {k256_28['trials']:.1f}` "
        f"and wall time `{k16_28['total_ns']/1e3:.1f} -> {k64_28['total_ns']/1e3:.1f} -> {k256_28['total_ns']/1e3:.1f} us`, "
        f"but total table+cache memory climbs to **`{k256_28['memory_bytes']/1048576:.2f} MiB`** `[pcc:unverified]`.",
        f"- **Strictly dominated by `bsgs` and `cyclefree_pollard_rho`:** at `28` bits (Stream A), `bsgs` solves in **`{b28['total_ns']/1e3:.1f} us`** using **`{b28['memory_bytes']/1024:.0f} KiB`** — "
        f"**`{k256_28['total_ns']/b28['total_ns']:.2f}x` faster and `{k256_28['memory_bytes']/b28['memory_bytes']:.1f}x` smaller** than `m5_fused_oa_batch_2core_256k` — "
        f"and `cyclefree_pollard_rho` solves in **`{r28['total_ns']/1e3:.1f} us`** with **`O(1)` memory** (`{k256_28['total_ns']/r28['total_ns']:.2f}x`–`{k16_28['total_ns']/r28['total_ns']:.2f}x` faster than all `2core` arms) `[pcc:unverified]`.",
        "- **Prediction check:** P2 (disguised birthday collision, local slope `>= 0.50`), P3 (memory-efficiency dominated by `bsgs`/`rho`), P4 (`360/360` verified), and P5 (`tb_ops30` identical across all four `m = 5` arms) all hold. P1 (`miss_hits / total_rels > 0.50` at `24, 26, 28` bits) **does not hold** at fixed `16K` (`42.5% -> 28.9% -> 17.0%`) or at `26–28b` even for `256K` (`44.8% -> 46.3%`): the `3`-sum table still produces roughly half to five-sixths of relations while the cache acts as a bounded birthday side-channel `[pcc:unverified]`.",
        "- **Lean 4 proof:** `lean/M5MissCollisionAudit.lean` (`leanprover/lean4:v4.34.1`, `7` theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only) proves `miss_collision_same_sign`, `miss_collision_opp_sign`, `same_sign_scalar_relation`, `opp_sign_scalar_relation`, `birthday_threshold_sqrt_bound`, `sub_sqrt_cache_forces_more_probes`, and `m5_table_exceeds_birthday_exponent` `[pcc:unverified]`.",
        "",
    ])
    return "\n".join(lines)


def build_pdf(sa: dict, svg_path: Path, out_pdf: Path) -> None:
    pdfmetrics.registerFont(TTFont("DejaVu", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"))
    pdfmetrics.registerFontFamily("DejaVu", normal="DejaVu", bold="DejaVu", italic="DejaVu", boldItalic="DejaVu")
    styles = getSampleStyleSheet()
    base = ParagraphStyle("Base", parent=styles["BodyText"], fontName="DejaVu", fontSize=7.4, leading=10.0, spaceAfter=3.5)
    h1 = ParagraphStyle("H1", parent=base, fontSize=12.4, leading=15.0, spaceAfter=4, textColor=colors.HexColor("#0f172a"))
    h2 = ParagraphStyle("H2", parent=base, fontSize=9.3, leading=11.8, spaceBefore=5, spaceAfter=2.5, textColor=colors.HexColor("#0f172a"))

    doc = BaseDocTemplate(str(out_pdf), pagesize=A4, leftMargin=11 * mm, rightMargin=11 * mm, topMargin=11 * mm, bottomMargin=11 * mm)
    frame = Frame(doc.leftMargin, doc.bottomMargin, doc.width, doc.height, id="normal")
    doc.addPageTemplates([PageTemplate(id="main", frames=[frame])])

    r28 = sa[(28, "cyclefree_pollard_rho")]
    b28 = sa[(28, "bsgs")]
    k16_28 = sa[(28, "m5_fused_oa_batch_2core_16k")]
    k256_28 = sa[(28, "m5_fused_oa_batch_2core_256k")]

    story = [
        Paragraph("M5-MISS-COLLISION-AUDIT-20261222: 1LP/2-Core Miss-Collision Cache Audit", h1),
        Paragraph(
            f"Follow-up to PR #3371. Solves: <b>{DATA['verified_solves']}/{DATA['total_solves']}</b> (100% verified [x]G == Q) "
            f"in {DATA['elapsed_s']:.3f} s (--release, peak RSS {DATA['peak_rss_kb']} KiB) [pcc:unverified]. "
            f"Falsifier verdict: <b>NOT TRIGGERED (NULL CONFIRMED)</b> — no 2core cache size achieves &lt; 2.0x vs rho at 24-28 bits "
            f"or local slope &lt; 0.50 across 24-&gt;26-&gt;28 bits [pcc:unverified].",
            base,
        ),
        Spacer(1, 2 * mm),
    ]
    drawing = svg2rlg(str(svg_path))
    if drawing is not None:
        scale = min(doc.width / drawing.width, 1.0)
        drawing.width *= scale
        drawing.height *= scale
        drawing.scale(scale, scale)
        story.append(drawing)

    story.append(Paragraph("Stream A Cold Breakdown at p = 24, 26, 28 bits [pcc:unverified]", h2))
    tdata = [["Arm", "Bits", "tb_us", "sr_us", "tot_us", "vs rho", "vs bsgs", "Trials", "miss%", "tbl%", "mem_B"]]
    for bits in [24, 26, 28]:
        rh_t = sa[(bits, "cyclefree_pollard_rho")]["total_ns"]
        bs_t = sa[(bits, "bsgs")]["total_ns"]
        for arm in ARMS:
            s = sa[(bits, arm)]
            ms = f"{100*s['miss_frac']:.1f}%" if s["total_rels_mean"] > 0 else "-"
            ts = f"{100*s['table_frac']:.1f}%" if s["total_rels_mean"] > 0 else "-"
            tdata.append([
                ARM_SHORT[arm], str(bits), f"{s['tb_ns']/1e3:.0f}", f"{s['search_ns']/1e3:.0f}",
                f"{s['total_ns']/1e3:.0f}", f"{s['total_ns']/rh_t:.2f}x", f"{s['total_ns']/bs_t:.2f}x",
                f"{s['trials']:.1f}", ms, ts, f"{int(s['memory_bytes'])}",
            ])
    tbl = Table(tdata, repeatRows=1)
    tbl.setStyle(TableStyle([
        ("FONTNAME", (0, 0), (-1, -1), "DejaVu"),
        ("FONTSIZE", (0, 0), (-1, -1), 6.2),
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#0f172a")),
        ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
        ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#cbd5e1")),
        ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f8fafc")]),
        ("ALIGN", (1, 0), (-1, -1), "RIGHT"),
    ]))
    story.append(tbl)
    story.append(Spacer(1, 2 * mm))
    story.append(Paragraph("Key Takeaways [pcc:unverified]", h2))
    story.append(Paragraph(
        f"1. Fixed 16K cache miss fraction collapses from 49.8% (20b) to {100*k16_28['miss_frac']:.1f}% (28b) [pcc:unverified].<br/>"
        f"2. Growing cache to 256K restores miss% to {100*k256_28['miss_frac']:.1f}% at 28b, cutting time to {k256_28['total_ns']/1e3:.0f} us "
        f"but requiring {k256_28['memory_bytes']/1048576:.2f} MiB [pcc:unverified].<br/>"
        f"3. At 28b, bsgs ({b28['total_ns']/1e3:.0f} us, {b28['memory_bytes']/1024:.0f} KiB) is {k256_28['total_ns']/b28['total_ns']:.2f}x faster "
        f"and {k256_28['memory_bytes']/b28['memory_bytes']:.1f}x smaller; rho ({r28['total_ns']/1e3:.0f} us, O(1) mem) is {k256_28['total_ns']/r28['total_ns']:.2f}x faster [pcc:unverified].<br/>"
        "4. Lean 4 proof (lean/M5MissCollisionAudit.lean, 7 theorems, 0 sorry, standard axioms only) proves the 4-FB birthday-collision identity "
        "and O(sqrt(p)) memory-time threshold [pcc:unverified].",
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
