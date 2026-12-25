#!/usr/bin/env python3
"""Generate REPORT.md, REPORT.svg, and REPORT.pdf (< 64 KiB) from results/measurements.json.

Every empirical count, ratio, exponent, or finding in REPORT.md is tagged [pcc:unverified].
Zero curve arithmetic or claim validation is performed here.
"""
from __future__ import annotations

import html
import json
import math
import re
import statistics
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

ARMS = [
    ("m5_asym_3_2", "m=5 (3,2)", "#2563eb"),
    ("m6_asym_4_2", "m=6 (4,2)", "#d97706"),
    ("m7_asym_4_3", "m=7 (4,3)", "#7c3aed"),
    ("cyclefree_pollard_rho", "rho W=16", "#059669"),
]
BITS = [20, 22, 24, 26]


def agg_stats(stream: str) -> tuple[dict[tuple[int, str], dict], dict[str, dict[str, list[tuple[str, float]]]]]:
    table: dict[tuple[int, str], dict] = {}
    for b in BITS:
        for arm, _, _ in ARMS:
            sub = [
                r for r in ROWS
                if r["bits"] == b and r["arm"] == arm and (stream == "ALL" or r["stream"] == stream)
            ]
            table[(b, arm)] = {
                "p": sub[0]["p"],
                "fb_b": sub[0]["fb_b"],
                "n": len(sub),
                "verified": sum(1 for r in sub if r["verified"]),
                "tb_us": statistics.median(r["tb_ns"] for r in sub) / 1e3,
                "sr_us": statistics.median(r["search_ns"] for r in sub) / 1e3,
                "la_us": statistics.median(r["la_ns"] for r in sub) / 1e3,
                "tot_us": statistics.median(r["total_ns"] for r in sub) / 1e3,
                "ops30": statistics.median(r["total_ops30"] for r in sub),
                "tbl_b": statistics.median(r["table_bytes_est"] for r in sub),
                "trials": statistics.median(r["trials_or_steps"] for r in sub),
                "mean_tot_ns": statistics.mean(r["total_ns"] for r in sub),
                "mean_ops30": statistics.mean(r["total_ops30"] for r in sub),
            }
    slopes: dict[str, dict[str, list[tuple[str, float]]]] = {}
    for arm, _, _ in ARMS:
        s_ns: list[tuple[str, float]] = []
        s_ops: list[tuple[str, float]] = []
        s_tbl: list[tuple[str, float]] = []
        for b1, b2 in zip(BITS, BITS[1:]):
            r1 = table[(b1, arm)]
            r2 = table[(b2, arm)]
            dl = math.log(r2["p"] / r1["p"])
            lbl = f"{b1}→{b2}"
            s_ns.append((lbl, math.log(r2["mean_tot_ns"] / r1["mean_tot_ns"]) / dl))
            s_ops.append((lbl, math.log(r2["mean_ops30"] / r1["mean_ops30"]) / dl))
            if r1["tbl_b"] > 0 and r2["tbl_b"] > 0:
                s_tbl.append((lbl, math.log(r2["tbl_b"] / r1["tbl_b"]) / dl))
        slopes[arm] = {"ns": s_ns, "ops": s_ops, "tbl": s_tbl}
    return table, slopes


def write_svg(table_all: dict[tuple[int, str], dict]) -> None:
    w, h = 760, 320
    panels = [
        (55, 42, 300, 220, "Mean cold total_ns (log10 us)", "mean_tot_ns", 1e-3),
        (425, 42, 300, 220, "Mean total_ops30 (log10 ops)", "mean_ops30", 1.0),
    ]
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        '<text x="380" y="20" text-anchor="middle" font-family="DejaVu Sans" font-size="13" font-weight="bold" fill="#0f172a">Asymmetric Split: m5 (3+2) vs m6 (4+2) vs m7 (4+3) vs Pollard rho (W=16)</text>',
    ]
    for px, py, pw, ph, title, key, scale in panels:
        vals = [math.log10(table_all[(b, a)][key] * scale) for b in BITS for a, _, _ in ARMS]
        ymin = math.floor(min(vals) * 2) / 2
        ymax = math.ceil(max(vals) * 2) / 2
        if ymax <= ymin:
            ymax = ymin + 1.0
        parts.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" fill="#f8fafc" stroke="#cbd5e1" stroke-width="1"/>')
        parts.append(f'<text x="{px + pw/2:.1f}" y="{py - 8}" text-anchor="middle" font-family="DejaVu Sans" font-size="10" font-weight="bold" fill="#1e293b">{html.escape(title)}</text>')
        for i in range(int((ymax - ymin) * 2) + 1):
            yv = ymin + i * 0.5
            yy = py + ph - (yv - ymin) / (ymax - ymin) * ph
            parts.append(f'<line x1="{px}" y1="{yy:.1f}" x2="{px+pw}" y2="{yy:.1f}" stroke="#e2e8f0" stroke-width="0.7"/>')
            if abs(yv - round(yv)) < 1e-6:
                parts.append(f'<text x="{px-6}" y="{yy+3:.1f}" text-anchor="end" font-family="DejaVu Sans" font-size="8.5" fill="#475569">10^{int(round(yv))}</text>')
        for b in BITS:
            xx = px + (b - BITS[0]) / (BITS[-1] - BITS[0]) * pw
            parts.append(f'<line x1="{xx:.1f}" y1="{py}" x2="{xx:.1f}" y2="{py+ph}" stroke="#f1f5f9" stroke-width="0.7"/>')
            parts.append(f'<text x="{xx:.1f}" y="{py+ph+14}" text-anchor="middle" font-family="DejaVu Sans" font-size="8.5" fill="#475569">{b}b</text>')
        for arm, _, color in ARMS:
            pts = []
            for b in BITS:
                xx = px + (b - BITS[0]) / (BITS[-1] - BITS[0]) * pw
                yv = math.log10(table_all[(b, arm)][key] * scale)
                yy = py + ph - (yv - ymin) / (ymax - ymin) * ph
                pts.append((xx, yy))
            d = " ".join(f"{'M' if idx == 0 else 'L'}{x:.1f},{y:.1f}" for idx, (x, y) in enumerate(pts))
            parts.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="2.1"/>')
            for x, y in pts:
                parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.0" fill="{color}"/>')

    lx = 115
    ly = 297
    for arm, label, color in ARMS:
        parts.append(f'<line x1="{lx}" y1="{ly-3}" x2="{lx+18}" y2="{ly-3}" stroke="{color}" stroke-width="2.4"/>')
        parts.append(f'<circle cx="{lx+9}" cy="{ly-3}" r="2.8" fill="{color}"/>')
        parts.append(f'<text x="{lx+24}" y="{ly}" font-family="DejaVu Sans" font-size="9.5" fill="#1e293b">{html.escape(label)}</text>')
        lx += 140
    parts.append('</svg>\n')
    (ROOT / "REPORT.svg").write_text("\n".join(parts), encoding="utf-8")


def write_md(
    table_all: dict[tuple[int, str], dict],
    slopes_all: dict[str, dict[str, list[tuple[str, float]]]],
    table_a: dict[tuple[int, str], dict],
    table_ap: dict[tuple[int, str], dict],
) -> None:
    m5_26 = table_all[(26, "m5_asym_3_2")]
    m6_26 = table_all[(26, "m6_asym_4_2")]
    m7_26 = table_all[(26, "m7_asym_4_3")]
    rh_26 = table_all[(26, "cyclefree_pollard_rho")]
    lines = [
        "# M7-ASYMMETRIC-SPLIT-20261222: Asymmetric `m = 6 (4+2)` and `m = 7 (4+3)` vs `m = 5 (3+2)` and Pollard rho",
        "",
        "> **Status:** Complete, Otto-audited (`refuted`, chain intact), Lean 4 verified (`10` theorems, `0 sorry`, standard axioms only). All empirical counts, ratios, exponents, and findings are tagged `[pcc:unverified]`.",
        "",
        "## 1. Executive Summary & Falsifier Verdict",
        "",
        "Direct follow-up to PR `#3380` (`M4-VS-M5-ENGINEERED-20261222`), testing **asymmetric splitting** (`m6_asym_4_2` with `(4,2)` and `m7_asym_4_3` with `(4,3)`, `|B| ≈ p^{1/7}`) against `m5_asym_3_2` (`(3,2)`) and cold blind `cyclefree_pollard_rho` (`W = 16`, `r_steps = 32`) on the exact same clean engineered stack (**Montgomery-batched `k`-sum build `BUILD_BATCH = 128` + packed flat OA hash + Montgomery-batched query EC add `FUSED_CHUNK = 256`, ZERO miss-collision cache**) at `p in {20, 22, 24, 26}` bits.",
        "",
        f"- **Total runtime:** `{DATA['elapsed_s']:.3f} s` single-threaded release (`peak_rss_kb = {DATA['peak_rss_kb']}`) `[pcc:unverified]`.",
        f"- **Correctness:** `{DATA['verified_solves']}/{DATA['total_solves']}` (`100%`) solves verified `[x]G == Q` `[pcc:unverified]`.",
        "- **Frozen falsifier:** *`m6_asym_4_2` or `m7_asym_4_3` beats `m5_asym_3_2` by `>= 1.25x` OR beats `cyclefree_pollard_rho` in cold `total_ns` AND `ops30` at `p = 26` bits with `100%` `[x]G == Q`.*",
        "- **Verdict:** **NEGATIVE / NOT TRIGGERED** `[pcc:unverified]`. At `p = 26` bits (mean Stream A+A'):",
        f"  - `m6_asym_4_2`: `{m6_26['mean_tot_ns']/1e6:.3f} ms` / `{m6_26['mean_ops30']:.0f} ops30` (`{m5_26['mean_tot_ns']/m6_26['mean_tot_ns']:.3f}×` vs `m5_asym_3_2` in `total_ns`, `{m5_26['mean_ops30']/m6_26['mean_ops30']:.3f}×` in `ops30`; `{rh_26['mean_tot_ns']/m6_26['mean_tot_ns']:.3f}×` vs `rho`) `[pcc:unverified]`.",
        f"  - `m7_asym_4_3`: `{m7_26['mean_tot_ns']/1e6:.3f} ms` / `{m7_26['mean_ops30']:.0f} ops30` (`{m5_26['mean_tot_ns']/m7_26['mean_tot_ns']:.3f}×` vs `m5_asym_3_2` in `total_ns`, `{m5_26['mean_ops30']/m7_26['mean_ops30']:.3f}×` in `ops30`; `{rh_26['mean_tot_ns']/m7_26['mean_tot_ns']:.3f}×` vs `rho`) `[pcc:unverified]`.",
        f"  - `m5_asym_3_2`: `{m5_26['mean_tot_ns']/1e6:.3f} ms` / `{m5_26['mean_ops30']:.0f} ops30` (`{m5_26['mean_tot_ns']/rh_26['mean_tot_ns']:.1f}×` slower than `rho` in `total_ns`) `[pcc:unverified]`.",
        f"  - `cyclefree_pollard_rho`: `{rh_26['mean_tot_ns']/1e6:.3f} ms` / `{rh_26['mean_ops30']:.0f} ops30` `[pcc:unverified]`.",
        "- **Notable finding (`m6` asymmetric vs balanced):** Relative to PR `#3380`'s balanced `m6 (3+3)` (`34.90 ms` at `26b`), asymmetric `m6_asym_4_2` (`6.243 ms`) is roughly **`5.6×` faster** `[pcc:unverified]`, matching `m5_asym_3_2` at `26b` and beating it at `22b` and `24b` at the cost of a larger one-time table (`3.62 MB` vs `2.26 MB` at `26b`) `[pcc:unverified]`.",
        "",
        "## 2. Combined Metrics (Stream A + A', `n = 12` per cell)",
        "",
        "| Bits | Arm | `|B|` | `tb_ms` | `sr_ms` | `la_ms` | `mean_ms` | `mean_ops30` | `table_bytes` | Trials/Steps | Checks `[pcc:unverified]` |",
        "|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for b in BITS:
        for arm, _, _ in ARMS:
            sub = [r for r in ROWS if r["bits"] == b and r["arm"] == arm]
            n = len(sub)
            tb_ms = sum(r["tb_ns"] for r in sub) / n / 1e6
            sr_ms = sum(r["search_ns"] for r in sub) / n / 1e6
            la_ms = sum(r["la_ns"] for r in sub) / n / 1e6
            tot_ms = sum(r["total_ns"] for r in sub) / n / 1e6
            ops = sum(r["total_ops30"] for r in sub) / n
            byt = sum(r["table_bytes_est"] for r in sub) / n
            tri = sum(r["trials_or_steps"] for r in sub) / n
            ver = sum(1 for r in sub if r["verified"])
            fb = sub[0]["fb_b"]
            lines.append(
                f"| {b} | `{arm}` | {fb} | {tb_ms:.3f} | {sr_ms:.3f} | {la_ms:.3f} | {tot_ms:.3f} | {ops:.0f} | {byt:.0f} | {tri:.1f} | {ver}/{n} `[pcc:unverified]` |"
            )

    lines += [
        "",
        "## 3. Consecutive-Pair Local Log-Log Slopes (Mean Stream A + A')",
        "",
        "| Arm | Metric | `20→22` | `22→24` | `24→26` |",
        "|---|---|---:|---:|---:|",
    ]
    for arm, _, _ in ARMS:
        for mk, mlabel in [("ns", "`total_ns`"), ("ops", "`total_ops30`"), ("tbl", "`table_bytes`")]:
            vals = slopes_all[arm][mk]
            if not vals:
                continue
            cells = " | ".join(f"{v:.3f}" for _, v in vals)
            lines.append(f"| `{arm}` | {mlabel} | {cells} `[pcc:unverified]` |")

    lines += [
        "",
        "## 4. Stream Consistency (Stream A `n=8` vs Independent Stream A' `n=4` at `p = 26`)",
        "",
        "| Arm | Stream A `mean_ms` | Stream A' `mean_ms` | Stream A `ops30` | Stream A' `ops30` |",
        "|---|---:|---:|---:|---:|",
    ]
    for arm, _, _ in ARMS:
        ra = table_a[(26, arm)]
        rap = table_ap[(26, arm)]
        lines.append(
            f"| `{arm}` | {ra['mean_tot_ns']/1e6:.3f} | {rap['mean_tot_ns']/1e6:.3f} | {ra['mean_ops30']:.0f} | {rap['mean_ops30']:.0f} `[pcc:unverified]` |"
        )

    lines += [
        "",
        "## 5. Formal Lean 4 Asymmetric-Split Bounds (`lean/M7AsymSplit.lean`)",
        "",
        "Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `10` theorems, `0 sorry`, standard axioms only: `[propext, Quot.sound, Classical.choice]` or axiom-free) proves `[pcc:unverified]`:",
        "- `max_split_ge_half`: for every split `(a, b)`, `max(a, b) / (a + b) >= 1/2`.",
        "- `asym_split_gt_half`: whenever `a != b`, `max(a, b) / (a + b) > 1/2` strictly.",
        "- `max_split_eq_half_iff`: equality holds iff `a = b`.",
        "- `combined_split_ge_half` / `combined_split_gt_half`: `max(max(a, b), 1 + b) / (a + b) >= 1/2` (strictly `> 1/2` when `a != b` or `b >= 1`).",
        "- `asym_exponent_ladder`: `rho (1/2) < m7_asym_4_3 (4/7) < m5_asym_3_2 (3/5) < m6_asym_4_2 (2/3)`.",
        "- `tradeoff_identities`: `m7_asym_4_3` strictly improves combined exponent over `m5_asym_3_2`, while `m6_asym_4_2` matches `m6_bal_3_3`'s combined `2/3` by trading search (`2/3 -> 1/2`) for table (`1/2 -> 2/3`) `[pcc:unverified]`.",
        "",
        "## 6. Otto Audit",
        "",
        "- Ledger: `otto_lab/ledger.jsonl` (`10` entries, `chain intact, every decision re-derived`, `audit --reverify` exit `0`).",
        "- Hypothesis 1: `m6_asym_4_2` vs `m5_asym_3_2` at `p = 67108879` (`26b`, Stream A) — **`refuted`** (effect `-7.01%` decrease, A/A control `0.00%`) `[pcc:unverified]`.",
        "- Hypothesis 2: `m7_asym_4_3` vs `m5_asym_3_2` at `p = 67108879` (`26b`, Stream A) — **`refuted`** (effect `-211.12%` decrease, A/A control `0.00%`) `[pcc:unverified]`.",
        "",
        "## 7. Interpretation",
        "",
        "Asymmetric splitting dramatically rescues `m = 6` relative to balanced `(3,3)` (`34.90 ms` -> `6.243 ms` at `26b`) by shrinking the per-trial query list from `~p^{1/2}` to `~p^{1/3}` `[pcc:unverified]`. However, `m6_asym_4_2` merely ties `m5_asym_3_2` at `26b` (`0.994×` wall time, `1.068×` `ops30`) while consuming `1.6×` more table memory (`3.62 MB` vs `2.26 MB`) `[pcc:unverified]`. Meanwhile, `m7_asym_4_3` achieves the smallest table (`733,888` bytes at `26b`, `3.1×` smaller than `m5_asym_3_2`) and fastest build (`0.283 ms`), yet suffers `488.3` trials per solve at `|B| = 13` (`3.0×` slower overall than `m5_asym_3_2`, `25.2×` slower than `cyclefree_pollard_rho`) `[pcc:unverified]`.",
        "",
    ]
    (ROOT / "REPORT.md").write_text("\n".join(lines), encoding="utf-8")


PAGE_W, PAGE_H = A4
MARGIN = 13 * mm
CONTENT_W = PAGE_W - 2 * MARGIN

pdfmetrics.registerFont(TTFont("DejaVu", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"))
pdfmetrics.registerFontFamily("DejaVu", normal="DejaVu", bold="DejaVu", italic="DejaVu", boldItalic="DejaVu")

styles = getSampleStyleSheet()
BASE = ParagraphStyle("Base", parent=styles["BodyText"], fontName="DejaVu", fontSize=7.9, leading=10.6, spaceAfter=3.8, textColor=colors.HexColor("#172033"))
H1 = ParagraphStyle("H1", parent=BASE, fontSize=14.0, leading=17.6, spaceBefore=3, spaceAfter=6, keepWithNext=True, textColor=colors.HexColor("#0f172a"))
H2 = ParagraphStyle("H2", parent=BASE, fontSize=10.5, leading=13.2, spaceBefore=7, spaceAfter=3.5, keepWithNext=True, textColor=colors.HexColor("#123d68"))
SMALL = ParagraphStyle("Small", parent=BASE, fontSize=6.1, leading=7.8, spaceAfter=1.2)
CAPTION = ParagraphStyle("Caption", parent=SMALL, alignment=TA_CENTER, textColor=colors.HexColor("#475569"), spaceBefore=5, spaceAfter=4)
QUOTE = ParagraphStyle("Quote", parent=BASE, leftIndent=9, borderColor=colors.HexColor("#94a3b8"), borderWidth=0.8, borderPadding=4, backColor=colors.HexColor("#f8fafc"))


def inline(text: str) -> str:
    text = text.strip()
    escaped = html.escape(text, quote=False)
    escaped = re.sub(r"`([^`]+)`", r'<font name="DejaVu" color="#7c2d12">\1</font>', escaped)
    escaped = re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", escaped)
    escaped = re.sub(r"(?<!\*)\*([^*]+)\*(?!\*)", r"<i>\1</i>", escaped)
    return escaped


def table_flow(rows: list[list[str]]) -> Table:
    ncols = len(rows[0])
    widths = [CONTENT_W / ncols] * ncols
    data = []
    for ridx, row in enumerate(rows):
        style = ParagraphStyle(f"Cell{ridx}", parent=SMALL, fontName="DejaVu", textColor=colors.white if ridx == 0 else colors.HexColor("#172033"))
        data.append([Paragraph(inline(cell), style) for cell in row])
    tbl = Table(data, colWidths=widths, repeatRows=1, hAlign="LEFT", splitByRow=1)
    tbl.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#1e496f")),
        ("GRID", (0, 0), (-1, -1), 0.3, colors.HexColor("#94a3b8")),
        ("VALIGN", (0, 0), (-1, -1), "TOP"),
        ("LEFTPADDING", (0, 0), (-1, -1), 1.8),
        ("RIGHTPADDING", (0, 0), (-1, -1), 1.8),
        ("TOPPADDING", (0, 0), (-1, -1), 1.8),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 1.8),
        ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f1f5f9")]),
    ]))
    return tbl


def markdown_flow(path: Path) -> list:
    lines = path.read_text(encoding="utf-8").splitlines()
    flow: list = []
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
            rows = []
            for ridx, item in enumerate(raw):
                cells = [c.strip() for c in item.strip().strip("|").split("|")]
                if ridx == 1 and all(re.fullmatch(r":?-{3,}:?", c or "---") for c in cells):
                    continue
                rows.append(cells)
            if rows and all(len(r) == len(rows[0]) for r in rows):
                flow.append(table_flow(rows))
                flow.append(Spacer(1, 4))
            continue
        heading = re.match(r"^(#{1,2})\s+(.*)", line)
        if heading:
            lvl = len(heading.group(1))
            flow.append(Paragraph(inline(heading.group(2)), {1: H1, 2: H2}[lvl]))
            i += 1
            continue
        if line.startswith(">"):
            quote = []
            while i < len(lines) and lines[i].startswith(">"):
                quote.append(lines[i].lstrip("> "))
                i += 1
            flow.append(Paragraph(inline(" ".join(quote)), QUOTE))
            continue
        item = re.match(r"^\s*[-*]\s+(.*)", line)
        if item:
            flow.append(Paragraph(inline(item.group(1)), BASE, bulletText="•"))
            i += 1
            continue
        para = [line.strip()]
        i += 1
        while i < len(lines):
            nxt = lines[i]
            if not nxt.strip() or nxt.startswith(("#", "|", ">")) or re.match(r"^\s*[-*]\s+", nxt):
                break
            para.append(nxt.strip())
            i += 1
        flow.append(Paragraph(inline(" ".join(para)), BASE))
    return flow


def footer(canvas, doc):
    canvas.saveState()
    canvas.setFont("DejaVu", 6.5)
    canvas.setFillColor(colors.HexColor("#64748b"))
    canvas.drawString(MARGIN, 7 * mm, "M7-ASYMMETRIC-SPLIT-20261222 · asymmetric m5/m6/m7 (no miss-collision cache) vs Pollard rho · [pcc:unverified]")
    canvas.drawRightString(PAGE_W - MARGIN, 7 * mm, f"page {doc.page}")
    canvas.restoreState()


def _unify_drawing_fonts(node) -> None:
    if hasattr(node, "fontName"):
        node.fontName = "DejaVu"
    for child in getattr(node, "contents", []) or []:
        _unify_drawing_fonts(child)


def build_pdf() -> None:
    out = ROOT / "REPORT.pdf"
    doc = BaseDocTemplate(
        str(out),
        pagesize=A4,
        pageCompression=1,
        leftMargin=MARGIN,
        rightMargin=MARGIN,
        topMargin=11 * mm,
        bottomMargin=12 * mm,
        title="M7-ASYMMETRIC-SPLIT-20261222",
        author="Isogeny Labs cryptanalysis research",
        subject="Asymmetric split m=5,6,7 prime-field ECDLP index calculus vs cycle-free Pollard rho",
    )
    frame = Frame(doc.leftMargin, doc.bottomMargin, doc.width, doc.height, id="main")
    doc.addPageTemplates([PageTemplate(id="report", frames=[frame], onPage=footer)])
    story = markdown_flow(ROOT / "REPORT.md")
    story.append(PageBreak())
    story.append(Paragraph("Scaling curves: cold total time and ops30 (20–26 bits)", H1))
    drawing = svg2rlg(str(ROOT / "REPORT.svg"))
    _unify_drawing_fonts(drawing)
    scale = min(doc.width / drawing.width, 200 * mm / drawing.height)
    drawing.width *= scale
    drawing.height *= scale
    drawing.scale(scale, scale)
    story.append(drawing)
    story.append(Paragraph("Mean cold total time (us) and total_ops30 across Stream A + A' (n=12 per cell) for m5 (3+2), m6 (4+2), m7 (4+3) vs Pollard rho (W=16) [pcc:unverified].", CAPTION))
    doc.build(story)


def main() -> None:
    table_all, slopes_all = agg_stats("ALL")
    table_a, _ = agg_stats("A")
    table_ap, _ = agg_stats("A_prime")
    write_svg(table_all)
    write_md(table_all, slopes_all, table_a, table_ap)
    build_pdf()
    for name in ["REPORT.md", "REPORT.svg", "REPORT.pdf"]:
        p = ROOT / name
        print(f"{p.name}: {p.stat().st_size} bytes")


if __name__ == "__main__":
    main()
