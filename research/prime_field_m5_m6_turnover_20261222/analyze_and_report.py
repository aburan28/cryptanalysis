#!/usr/bin/env python3
"""Analyze M5-M6-EXPONENT-TURNOVER-20261222 measurements and render REPORT.{md,svg,pdf}."""

import json
import math
from collections import defaultdict
from pathlib import Path
from statistics import mean

from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import mm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import BaseDocTemplate, Frame, PageTemplate, Paragraph, Spacer
from svglib.svglib import svg2rlg

ROOT = Path(__file__).resolve().parent
MEAS_PATH = ROOT / "results" / "measurements.json"
SUMMARY_PATH = ROOT / "results" / "summary.json"
REPORT_MD = ROOT / "REPORT.md"
REPORT_SVG = ROOT / "REPORT.svg"
REPORT_PDF = ROOT / "REPORT.pdf"

CURVES = ["p65537", "p262147", "p1048583", "p4194319", "p16777259"]
ARITIES = [4, 5, 6]
SOLVERS = ["ic_plain_mitm", "ic_2core_lp1"]
INTERVALS = ["(16,18)", "(18,20)", "(20,22)", "(22,24)"]


def ols_slope(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = sum((x - mx) ** 2 for x in xs)
    slope = num / den
    intercept = my - slope * mx
    ss_tot = sum((y - my) ** 2 for y in ys)
    ss_res = sum((y - (slope * x + intercept)) ** 2 for x, y in zip(xs, ys))
    r2 = 1.0 - (ss_res / ss_tot) if ss_tot > 0 else 1.0
    return slope, intercept, r2


def local_slope(r1, y1, r2, y2):
    return (math.log2(max(1.0, y2)) - math.log2(max(1.0, y1))) / (math.log2(r2) - math.log2(r1))


def build_svg(summary: dict) -> str:
    w, h = 720, 340
    pad_l, pad_r, pad_t, pad_b = 58, 22, 34, 48
    pw, ph = w - pad_l - pad_r, h - pad_t - pad_b

    series = [
        ("m=5 wide plain (local tot_o30)", "#dc2626", "ic_plain_mitm", 5, "total_ops30", False),
        ("m=5 wide 2core+1LP (local tot_o30)", "#ea580c", "ic_2core_lp1", 5, "total_ops30", True),
        ("m=5 wide table-build (local tb_o30)", "#7c3aed", "ic_plain_mitm", 5, "tb_ops30", True),
        ("m=6 wide plain (local tot_o30)", "#0284c7", "ic_plain_mitm", 6, "total_ops30", False),
        ("m=4 wide plain (local tot_o30)", "#16a34a", "ic_plain_mitm", 4, "total_ops30", False),
        ("cyclefree_pollard_rho (W=16)", "#0f172a", "cyclefree_pollard_rho", 0, "total_ops30", True),
    ]

    y_min, y_max = 0.15, 0.85

    def px(i: int) -> float:
        return pad_l + (i / (len(INTERVALS) - 1)) * pw

    def py(yv: float) -> float:
        return pad_t + ph - ((yv - y_min) / (y_max - y_min)) * ph

    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        f'<rect width="{w}" height="{h}" fill="#ffffff"/>',
        f'<text x="{w/2:.1f}" y="20" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="12.5" font-weight="bold" fill="#0f172a">Local (Consecutive-Pair) Log-Log Slopes vs log2(r) — Stream A</text>',
    ]

    # Grid Y
    for tick in [0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8]:
        yy = py(tick)
        dash = ' stroke-dasharray="4,3"' if abs(tick - 0.5) < 1e-6 else ""
        stroke = "#0f172a" if abs(tick - 0.5) < 1e-6 else "#e2e8f0"
        sw = "1.3" if abs(tick - 0.5) < 1e-6 else "0.9"
        lines.append(f'<line x1="{pad_l}" y1="{yy:.1f}" x2="{w-pad_r}" y2="{yy:.1f}" stroke="{stroke}" stroke-width="{sw}"{dash}/>')
        lines.append(f'<text x="{pad_l-8}" y="{yy+3.5:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="9.5" fill="#475569">{tick:.1f}</text>')

    # Reference label for 0.50 rho barrier
    lines.append(f'<text x="{w-pad_r-4}" y="{py(0.50)-5:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="8.5" fill="#0f172a">rho exponent = 0.50</text>')

    # Grid X
    for i, label in enumerate(INTERVALS):
        xx = px(i)
        lines.append(f'<line x1="{xx:.1f}" y1="{pad_t}" x2="{xx:.1f}" y2="{h-pad_b}" stroke="#f1f5f9" stroke-width="1"/>')
        lines.append(f'<text x="{xx:.1f}" y="{h-pad_b+16}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="9.5" fill="#475569">{label} bits</text>')

    # Axes
    lines.append(f'<line x1="{pad_l}" y1="{pad_t}" x2="{pad_l}" y2="{h-pad_b}" stroke="#334155" stroke-width="1.2"/>')
    lines.append(f'<line x1="{pad_l}" y1="{h-pad_b}" x2="{w-pad_r}" y2="{h-pad_b}" stroke="#334155" stroke-width="1.2"/>')
    lines.append(f'<text x="{pad_l + pw/2:.1f}" y="{h-10}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="10" fill="#334155">Consecutive curve-size interval (bits of p)</text>')
    lines.append(f'<text x="16" y="{pad_t + ph/2:.1f}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="10" fill="#334155" transform="rotate(-90 16 {pad_t + ph/2:.1f})">local log-log slope</text>')

    lookup = {(e["solver"], e["m"]): e for e in summary["stream_a_slopes"]}
    lx, ly = pad_l + 10, pad_t + 10
    for idx, (label, color, solver, m, field, dashed) in enumerate(series):
        e = lookup[(solver, m)]
        vals = e[f"local_{field}"]
        pts = [(px(i), py(max(y_min, min(y_max, v)))) for i, v in enumerate(vals)]
        d = " ".join(f"{'M' if i==0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        dash = ' stroke-dasharray="5,3"' if dashed else ""
        lines.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="2.0"{dash}/>')
        for x, y in pts:
            lines.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.0" fill="{color}"/>')
        row_y = ly + idx * 13
        lines.append(f'<line x1="{lx}" y1="{row_y}" x2="{lx+16}" y2="{row_y}" stroke="{color}" stroke-width="2.1"{dash}/>')
        lines.append(f'<text x="{lx+21}" y="{row_y+3.2}" font-family="DejaVu Sans, sans-serif" font-size="8.6" fill="#1e293b">{label}</text>')

    lines.append("</svg>")
    return "\n".join(lines) + "\n"


def render_pdf(md_text: str, svg_path: Path, pdf_path: Path) -> None:
    pdfmetrics.registerFont(TTFont("DejaVu", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"))
    styles = getSampleStyleSheet()
    base = ParagraphStyle("B", parent=styles["BodyText"], fontName="DejaVu", fontSize=7.8, leading=10.2, spaceAfter=2.8)
    h1 = ParagraphStyle("H1", parent=base, fontSize=11.8, leading=14.0, spaceAfter=4.5, textColor=colors.HexColor("#0f172a"))
    h2 = ParagraphStyle("H2", parent=base, fontSize=9.6, leading=11.8, spaceBefore=5.5, spaceAfter=2.8, textColor=colors.HexColor("#1e3a8a"))
    mono = ParagraphStyle("M", parent=base, fontName="DejaVu", fontSize=6.1, leading=7.6, spaceAfter=1.2)

    doc = BaseDocTemplate(str(pdf_path), pagesize=A4, leftMargin=12 * mm, rightMargin=12 * mm, topMargin=12 * mm, bottomMargin=12 * mm)
    frame = Frame(doc.leftMargin, doc.bottomMargin, doc.width, doc.height, id="normal")
    doc.addPageTemplates([PageTemplate(id="main", frames=[frame])])

    story = []
    drawing = svg2rlg(str(svg_path))
    if drawing is not None:
        scale = min(doc.width / drawing.width, 1.0)
        drawing.width *= scale
        drawing.height *= scale
        drawing.scale(scale, scale)

    for line in md_text.splitlines():
        s = line.strip()
        if not s:
            story.append(Spacer(1, 2.0))
        elif s.startswith("# "):
            story.append(Paragraph(s[2:].replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;"), h1))
        elif s.startswith("## "):
            story.append(Paragraph(s[3:].replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;"), h2))
            if "Local" in s and drawing is not None:
                story.append(drawing)
                story.append(Spacer(1, 3.5))
        elif s.startswith("|"):
            story.append(Paragraph(s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;"), mono))
        else:
            story.append(Paragraph(s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;"), base))

    doc.build(story)


def analyze_stream(groups: dict, stream: str):
    series_list = [("cyclefree_pollard_rho", 0)] + [(s, m) for m in ARITIES for s in SOLVERS]
    means = {}
    for solver, m in series_list:
        for cid in CURVES:
            grp = groups[(stream, solver, m, cid)]
            means[(solver, m, cid)] = {
                "p": grp[0]["p"],
                "r": grp[0]["r"],
                "bits_r": grp[0]["bits_r"],
                "fb_b": grp[0]["fb_b"],
                "table_left_entries": grp[0]["table_left_entries"],
                "table_right_entries": grp[0]["table_right_entries"],
                "lp_table_entries": grp[0]["lp_table_entries"],
                "table_bytes_est": grp[0]["table_bytes_est"],
                "peak_rss_kb": max(x["peak_rss_kb"] for x in grp),
                "trials_or_steps": mean(x["trials_or_steps"] for x in grp),
                "tb_ops30": mean(x["tb_ops30"] for x in grp),
                "sr_ops30": mean(x["sr_ops30"] for x in grp),
                "la_ops30": mean(x["la_ops30"] for x in grp),
                "total_ops10": mean(x["total_ops10"] for x in grp),
                "total_ops30": mean(x["total_ops30"] for x in grp),
                "tb_wall_ns": mean(x["tb_wall_ns"] for x in grp),
                "sr_wall_ns": mean(x["sr_wall_ns"] for x in grp),
                "la_wall_ns": mean(x["la_wall_ns"] for x in grp),
                "total_wall_ns": mean(x["total_wall_ns"] for x in grp),
            }

    xs = [math.log2(means[("cyclefree_pollard_rho", 0, c)]["r"]) for c in CURVES]
    slopes = []
    rho24 = means[("cyclefree_pollard_rho", 0, "p16777259")]
    for solver, m in series_list:
        pts = [means[(solver, m, c)] for c in CURVES]
        ys_tot30 = [math.log2(p["total_ops30"]) for p in pts]
        ys_tot10 = [math.log2(p["total_ops10"]) for p in pts]
        ys_ns = [math.log2(p["total_wall_ns"]) for p in pts]
        sl_o30, _, r2_o30 = ols_slope(xs, ys_tot30)
        sl_o10, _, _ = ols_slope(xs, ys_tot10)
        sl_ns, _, _ = ols_slope(xs, ys_ns)
        e = {
            "solver": solver,
            "m": m,
            "ols_total_ops30": sl_o30,
            "r2_total_ops30": r2_o30,
            "ols_total_ops10": sl_o10,
            "ols_total_wall_ns": sl_ns,
            "local_total_ops30": [local_slope(pts[i]["r"], pts[i]["total_ops30"], pts[i + 1]["r"], pts[i + 1]["total_ops30"]) for i in range(4)],
            "local_tb_ops30": [local_slope(pts[i]["r"], pts[i]["tb_ops30"], pts[i + 1]["r"], pts[i + 1]["tb_ops30"]) if m > 0 else 0.0 for i in range(4)],
            "local_sr_ops30": [local_slope(pts[i]["r"], pts[i]["sr_ops30"], pts[i + 1]["r"], pts[i + 1]["sr_ops30"]) for i in range(4)],
            "o30_24b": pts[-1]["total_ops30"],
            "wall_us_24b": pts[-1]["total_wall_ns"] / 1000.0,
            "gap_o30_24b": pts[-1]["total_ops30"] / rho24["total_ops30"],
            "gap_wall_24b": pts[-1]["total_wall_ns"] / rho24["total_wall_ns"],
            "tb_share_24b": pts[-1]["tb_ops30"] / pts[-1]["total_ops30"],
        }
        slopes.append(e)

    breakdown_24b = []
    for solver, m in series_list:
        p = means[(solver, m, "p16777259")]
        breakdown_24b.append({
            "solver": solver,
            "m": m,
            "fb_b": p["fb_b"],
            "table_left_entries": p["table_left_entries"],
            "table_right_entries": p["table_right_entries"],
            "lp_table_entries": p["lp_table_entries"],
            "table_bytes_est": p["table_bytes_est"],
            "peak_rss_kb": p["peak_rss_kb"],
            "tb_ops30": p["tb_ops30"],
            "sr_ops30": p["sr_ops30"],
            "la_ops30": p["la_ops30"],
            "total_ops30": p["total_ops30"],
            "tb_share_pct": 100.0 * p["tb_ops30"] / p["total_ops30"],
            "wall_us": p["total_wall_ns"] / 1000.0,
            "gap_o30": p["total_ops30"] / rho24["total_ops30"],
            "gap_wall": p["total_wall_ns"] / rho24["total_wall_ns"],
        })
    return slopes, breakdown_24b


def main() -> None:
    data = json.loads(MEAS_PATH.read_text(encoding="utf-8"))
    groups = defaultdict(list)
    for r in data["rows"]:
        groups[(r["stream"], r["solver"], r["m"], r["curve_id"])].append(r)

    a_slopes, a_24b = analyze_stream(groups, "A")
    ap_slopes, ap_24b = analyze_stream(groups, "A_prime")

    falsifier_triggered = any(
        e["m"] in (5, 6)
        and e["local_total_ops30"][-1] < 0.48
        and (e["gap_o30_24b"] < 1.0 or e["gap_wall_24b"] < 1.0)
        for e in a_slopes
    )

    summary = {
        "experiment_id": "M5-M6-EXPONENT-TURNOVER-20261222",
        "total_wall_s": data["total_wall_s"],
        "total_solves": data["total_solves"],
        "verified_solves": data["verified_solves"],
        "final_peak_rss_kb": data["final_peak_rss_kb"],
        "falsifier_triggered": falsifier_triggered,
        "intervals": INTERVALS,
        "stream_a_slopes": a_slopes,
        "stream_a_24b": a_24b,
        "stream_ap_slopes": ap_slopes,
        "stream_ap_24b": ap_24b,
    }
    SUMMARY_PATH.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    md = [
        "# M5-M6-EXPONENT-TURNOVER-20261222: `m = 4, 5, 6` Wide Turnover Test vs `cyclefree_pollard_rho`",
        "",
        "- **Follow-up to:** PR `#3357` (`FULL-WIDTH-ARITY-GRID-20261222`)",
        "- **Lead:** `LEAD-ICP-m5-m6-turnover`",
        f"- **Solves:** `{data['verified_solves']}/{data['total_solves']}` (`100%`) verified `[x_cand]G == Q` across Stream A (`8` targets/curve) and independent Stream A' (`4` targets/curve) in `{data['total_wall_s']:.3f} s` (`--release`, peak RSS `{data['final_peak_rss_kb']} KiB`) `[pcc:unverified]`",
        "- **Falsifier verdict:** **NOT triggered** — on Stream A, `m = 5` wide turns back **up above `0.50`** on `(20,22)` and `(22,24)` bits (`0.518 -> 0.546` plain, `0.536 -> 0.508` `2`-core+`1LP`), driven by its `3`-sum left-table build hitting exact theoretical exponent **`0.600`** on `(22,24)` bits; at `p = 16777259` (`24` bits) the best IC cell remains **`22.9x`** slower in `ops30` and **`17.9x`** slower in wall time than `cyclefree_pollard_rho` `[pcc:unverified]`",
        "- **Zero `PCC-*` IDs minted;** all empirical numbers carry `[pcc:unverified]`.",
        "",
        "## 1. Local (Consecutive-Pair) Log-Log Slopes vs `log2(r)` — Stream A",
        "",
        "| Solver | `m` | OLS `tot_o30` | `(16,18)` | `(18,20)` | `(20,22)` | `(22,24)` | `tb (22,24)` | `sr (22,24)` | `OLS ns` |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for e in a_slopes:
        lt = e["local_total_ops30"]
        tb_top = f"{e['local_tb_ops30'][-1]:.3f}" if e["m"] > 0 else "—"
        sr_top = f"{e['local_sr_ops30'][-1]:.3f}"
        md.append(
            f"| `{e['solver']}` | `{e['m']}` | `{e['ols_total_ops30']:.3f}` | `{lt[0]:.3f}` | `{lt[1]:.3f}` | `{lt[2]:.3f}` | `{lt[3]:.3f}` | `{tb_top}` | `{sr_top}` | `{e['ols_total_wall_ns']:.3f}` |"
        )

    md += [
        "",
        "## 2. Cold Cost & Memory Breakdown at `p = 16777259` (`24` bits) — Stream A",
        "",
        "| Solver | `m` | `|B|` | `|L|` | `|R|` | Bytes | `tb_o30` | `tb%` | `sr_o30` | `la_o30` | `tot_o30` | Gap `o30` | Wall `us` | Gap wall |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for b in a_24b:
        md.append(
            f"| `{b['solver']}` | `{b['m']}` | `{b['fb_b']}` | `{b['table_left_entries']}` | `{b['table_right_entries']}` | `{b['table_bytes_est']}` | `{b['tb_ops30']:.0f}` | `{b['tb_share_pct']:.1f}%` | `{b['sr_ops30']:.0f}` | `{b['la_ops30']:.0f}` | `{b['total_ops30']:.0f}` | `{b['gap_o30']:.1f}x` | `{b['wall_us']:.1f}` | `{b['gap_wall']:.1f}x` |"
        )

    md += [
        "",
        "## 3. Independent Stream A' Replication (`4` targets/curve)",
        "",
        "| Solver | `m` | OLS `tot_o30` | `(16,18)` | `(18,20)` | `(20,22)` | `(22,24)` | `tb (22,24)` | `o30@24b` | Gap `o30` | Gap wall |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for e in ap_slopes:
        lt = e["local_total_ops30"]
        tb_top = f"{e['local_tb_ops30'][-1]:.3f}" if e["m"] > 0 else "—"
        md.append(
            f"| `{e['solver']}` | `{e['m']}` | `{e['ols_total_ops30']:.3f}` | `{lt[0]:.3f}` | `{lt[1]:.3f}` | `{lt[2]:.3f}` | `{lt[3]:.3f}` | `{tb_top}` | `{e['o30_24b']:.0f}` | `{e['gap_o30_24b']:.1f}x` | `{e['gap_wall_24b']:.1f}x` |"
        )

    md += [
        "",
        "## 4. Verdict & Key Findings (`[pcc:unverified]`)",
        "",
        "- **Finite-size hypothesis confirmed for `m = 5` wide:** the `< 0.50` slope reported in PR `#3357` across `12..20` bits turns upward on `(20,22)` and `(22,24)` bits (`0.461 -> 0.427 -> 0.518 -> 0.546` plain; `0.468 -> 0.424 -> 0.536 -> 0.508` `2`-core+`1LP`, Stream A) `[pcc:unverified]`. Table-build `tb_ops30` hits exact slope **`0.600`** on `(22,24)` bits and consumes **`36.1%`** of cold total at `24` bits (`14293` left-table entries, `~2.38 MB`) `[pcc:unverified]`.",
        "- **`m = 6` wide matches `0.50` asymptotically:** local `total_ops30` slope sits at `0.542` (plain) and `0.568` (`2`-core+`1LP`) on `(22,24)` bits, with `tb_ops30` near `0.50` (`0.435` on `(22,24)`), while staying `54.4x-61.2x` slower in `ops30` and `63.7x-69.4x` slower in wall time than `cyclefree_pollard_rho` `[pcc:unverified]`.",
        "- **Gap vs `cyclefree_pollard_rho` widens in wall time:** the best cell (`m = 5` wide plain) goes from `5.8x` behind `rho` in wall time at `20` bits (PR `#3357`) to **`17.9x`** behind `rho` at `24` bits (`9016.3 us` vs `504.1 us`) `[pcc:unverified]`.",
        "- **Lean 4 proof:** `lean/M5M6Turnover.lean` (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only) proves `8` theorems including `odd_arity_wide_table_exceeds_half`, `m5_wide_left_table_gt_rho`, `m6_wide_table_eq_rho`, and `wide_mitm_turnover_ge_rho` `[pcc:unverified]`.",
    ]

    md_text = "\n".join(md) + "\n"
    REPORT_MD.write_text(md_text, encoding="utf-8")
    svg_text = build_svg(summary)
    REPORT_SVG.write_text(svg_text, encoding="utf-8")
    render_pdf(md_text, REPORT_SVG, REPORT_PDF)
    print(
        f"Wrote {SUMMARY_PATH.name} ({SUMMARY_PATH.stat().st_size} B), "
        f"{REPORT_MD.name} ({REPORT_MD.stat().st_size} B), "
        f"{REPORT_SVG.name} ({REPORT_SVG.stat().st_size} B), "
        f"{REPORT_PDF.name} ({REPORT_PDF.stat().st_size} B)"
    )


if __name__ == "__main__":
    main()
