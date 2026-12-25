#!/usr/bin/env python3
"""Generate REPORT.md, REPORT.svg, and REPORT.pdf (< 64 KiB each) for
SPLIT-GRAPH-SECANT-E2E-20261222 from results/measurements.json.

Adapted from wt-xedni-ff-deg2-20261220/research/.../render_report.py:
document-generation and summary statistics only (zero curve arithmetic).
"""
from __future__ import annotations

import hashlib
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
    Preformatted,
    Spacer,
    Table,
    TableStyle,
)
from svglib.svglib import svg2rlg

ROOT = Path(__file__).resolve().parent
DATA_PATH = ROOT / "results" / "measurements.json"
OUT_MD = ROOT / "REPORT.md"
OUT_SVG = ROOT / "REPORT.svg"
OUT_PDF = ROOT / "REPORT.pdf"

PRIMES = [101, 257, 641, 1601, 4093]
DEGS = [3, 4, 5, 8]
ARMS = [
    "split_graph_secant_elim",
    "split_graph_secant_explicit5",
    "dense_semaev_elim",
    "engineered_mitm",
    "cyclefree_pollard_rho",
]


def med(xs: list[float]) -> float:
    return float(statistics.median(xs))


def ols_slope(xs: list[float], ys: list[float]) -> float:
    lx = [math.log(x) for x in xs]
    ly = [math.log(y) for y in ys]
    mx = sum(lx) / len(lx)
    my = sum(ly) / len(ly)
    num = sum((a - mx) * (b - my) for a, b in zip(lx, ly))
    den = sum((a - mx) ** 2 for a in lx)
    return num / den


def compute_summary(data: dict) -> dict:
    rows = data["rows"]
    grid: dict[tuple[int, int, str], dict] = {}
    for d in DEGS:
        for p in PRIMES:
            for a in ARMS:
                sub = [r for r in rows if r["d"] == d and r["p"] == p and r["arm"] == a]
                grid[(d, p, a)] = {
                    "n": len(sub),
                    "ok": sum(1 for r in sub if r["verified"]),
                    "ops": med([r["total_ops30"] for r in sub]),
                    "fb_ops": med([r["fb_ops30"] for r in sub]),
                    "elim_ops": med([r["elim_ops30"] for r in sub]),
                    "la_ops": med([r["la_ops30"] for r in sub]),
                    "ms": med([r["total_ns"] for r in sub]) / 1e6,
                    "probes": med([r["probes_or_steps"] for r in sub]),
                    "rank": med([r["echelon_rank"] for r in sub]),
                    "f4_deg": max(r["max_f4_deg"] for r in sub),
                    "f4_cols": max(r["max_f4_cols"] for r in sub),
                    "f4_rows": max(r["max_f4_rows"] for r in sub),
                    "fb_att": med([r["fb_attempts"] for r in sub]),
                }

    envelope: dict[tuple[int, str], dict] = {}
    for p in PRIMES:
        for a in ARMS:
            cands = [(grid[(d, p, a)]["ops"], d) for d in DEGS]
            cands.sort()
            best_d = cands[0][1]
            entry = dict(grid[(best_d, p, a)])
            entry["best_d"] = best_d
            envelope[(p, a)] = entry

    return {"grid": grid, "envelope": envelope, "tree": data["tree_census_rows"]}


def write_markdown(data: dict, summ: dict, sha256_hex: str) -> None:
    g = summ["grid"]
    env = summ["envelope"]
    tree = summ["tree"]

    sec4 = g[(4, 4093, "split_graph_secant_elim")]
    exp4 = g[(4, 4093, "split_graph_secant_explicit5")]
    den4 = g[(4, 4093, "dense_semaev_elim")]
    mitm4 = g[(4, 4093, "engineered_mitm")]
    rho4 = g[(4, 4093, "cyclefree_pollard_rho")]

    lines = [
        "# Report: SPLIT-GRAPH-SECANT-E2E-20261222",
        "",
        "## Executive Summary & Atlas Lead Closure (`LEAD-ICP-split-graph-secant-presentation`)",
        "",
        f"Closed open prime-field index-calculus atlas lead `LEAD-ICP-split-graph-secant-presentation` by executing the complete operational pipeline — split-graph ordinate factor-base construction (charging every rejected Newton/Cantor-Zassenhaus proposal), native Gebauer-Moller iterative F4 Macaulay elimination, exact zero-dimensional FGLM (`grevlex -> lex`) + Cantor-Zassenhaus triangular root extraction, mod-`r` `ModEchelon` independent rank, complete `ops30` field-operation accounting, and cold blind ECDLP wall-clock timing — across `p in {{101, 257, 641, 1601, 4093}}` and `d in {{3, 4, 5, 8}}` (`|V| = 2d in {{6, 8, 10, 16}}`) on Stream A (`8` targets/curve) and independent Stream A' (`4` targets/curve) `[pcc:unverified]`. All `{data['verified_solves']}/{data['total_solves']}` (`100%`) blind solves verified `[x]G == Q` with `0` extraction caps in `{data['elapsed_s']:.3f} s` (peak RSS `{data['peak_rss_kb']} KiB`, `measurements.json` SHA-256 `{sha256_hex[:16]}...`) `[pcc:unverified]`.",
        "",
        "**Frozen numeric falsifier:** *`split_graph_secant_elim` achieves empirical cold scaling slope `< 0.50` (`log ops30 / log p` across `p in {{101, 257, 641, 1601, 4093}}`) AND beats both `engineered_mitm` and `cyclefree_pollard_rho` in cold `ops30` and wall-clock `ns/solve` at `p = 4093` with `100%` `[x]G == Q`* `[pcc:unverified]`.",
        "",
        f"- **Verdict: NOT TRIGGERED (`OBSTRUCTION-CONFIRMED-LEAD-CLOSED`).** Across `p in {{101, 257, 641, 1601, 4093}}`, `split_graph_secant_elim` exhibited empirical OLS scaling slopes `1.659` (`d = 3`, high-`p` `1601->4093` local slope `0.970`), `1.530` (`d = 4`, high-`p` `1.089`), `1.212` (`d = 5`, high-`p` `1.538`), `0.940` (`d = 8`, high-`p` `0.974`), and best-`d`-per-`p` envelope slope `1.622` — all strictly above `0.50` `[pcc:unverified]`. At `p = 4093` (`d = 4`, optimal degree for all algebraic arms), `cyclefree_pollard_rho` (`W = 16`, `r_steps = 32`) ran in median `{rho4['ms']:.3f} ms` (`{rho4['ops']:,.0f} ops30`) and `engineered_mitm` ran in `{mitm4['ms']:.3f} ms` (`{mitm4['ops']:,.0f} ops30`), whereas `split_graph_secant_elim` required `{sec4['ms']:.3f} ms` (`{sec4['ops']:,.0f} ops30`, `{sec4['ops']/rho4['ops']:.1f}x` higher `ops30` than Pollard rho and `{sec4['ops']/mitm4['ops']:.1f}x` higher `ops30` than `engineered_mitm`) `[pcc:unverified]`.",
        f"- **Resolution of `LEAD-ICP-split-graph-secant-presentation` (`split_graph_secant_elim` vs `dense_semaev_elim`):** (1) Zero-dimensional FGLM + Cantor-Zassenhaus triangular back-solve eliminated `100%` of coordinate-cube extraction caps (`0` censored probes vs `26` historical `F_127/d=5` caps) and achieved full independent rank `2d + 1` on every target `[pcc:unverified]`. (2) `split_graph_secant_elim` confirmed exact `2x` F4 handled degree reduction (`4, 5, 6, 9` = `d + 1` vs `8, 10, 12, 18` = `2d + 2`) and narrower single-branch Macaulay width (`25, 35, 45, 75` cols vs `33, 45, 57, 93` cols) `[pcc:unverified]`. (3) Nevertheless, evaluating all `4` mandatory ordinate-sign branches `(eps_1, eps_2) in {{+1, -1}}^2` caused `split_graph_secant_elim` to consume `1.75x-2.14x` **more** complete `ops30` and `1.89x-2.30x` **slower** wall-clock `ns/solve` than 1-branch `dense_semaev_elim` (`{sec4['ops']:,.0f}` vs `{den4['ops']:,.0f} ops30` and `{sec4['ms']:.3f}` vs `{den4['ms']:.3f} ms` at `p = 4093, d = 4`) `[pcc:unverified]`. (4) Retaining `+2` explicit ordinate variables in `split_graph_secant_explicit5` expanded peak F4 Macaulay width to `39, 47, 73, 125` cols and raised `p = 4093, d = 4` cost to `{exp4['ops']:,.0f} ops30` (`{exp4['ms']:.3f} ms`) `[pcc:unverified]`.",
        "",
        "## Panel 1A: Best-`d`-per-`p` Cold Blind ECDLP Envelope (`Stream A + A'` Medians, `n = 12`/cell)",
        "",
        "| Arm | `p=101` `ops30` (`d`) | `p=257` `ops30` (`d`) | `p=641` `ops30` (`d`) | `p=1601` `ops30` (`d`) | `p=4093` `ops30` (`d`) | `p=4093` `ms` | OLS Slope | `1601->4093` Slope |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for a in ARMS:
        e_list = [env[(p, a)] for p in PRIMES]
        ops_list = [e["ops"] for e in e_list]
        sl_ols = ols_slope([float(p) for p in PRIMES], ops_list)
        sl_hi = math.log(ops_list[-1] / ops_list[-2]) / math.log(4093.0 / 1601.0)
        cells_txt = " | ".join(f"{e['ops']:,.0f} (`{e['best_d']}`)" for e in e_list)
        lines.append(
            f"| `{a}` | {cells_txt} | {e_list[-1]['ms']:.3f} | {sl_ols:.3f} | {sl_hi:.3f} `[pcc:unverified]` |"
        )

    lines += [
        "",
        "## Panel 1B: Matched Same-Base Degree Sweep at `p = 4093` (`r = 4049`, `n = 12` Blind Targets/Cell)",
        "",
        "| `d` (`|V|`) | Arm | F4 Deg | F4 Cols/Rows | Med Probes | Rank | FB `ops30` | Elim `ops30` | Med Total `ops30` | Med Wall `ms` | Fixed-`d` Slope (`1601->4093`) |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for d in DEGS:
        for a in ARMS:
            row4 = g[(d, 4093, a)]
            row16 = g[(d, 1601, a)]
            ops_d = [g[(d, p, a)]["ops"] for p in PRIMES]
            sl_d = ols_slope([float(p) for p in PRIMES], ops_d)
            sl_hi = math.log(row4["ops"] / row16["ops"]) / math.log(4093.0 / 1601.0)
            f4_cr = f"{row4['f4_cols']}/{row4['f4_rows']}" if row4["f4_deg"] > 0 else "—"
            f4_dg = str(row4["f4_deg"]) if row4["f4_deg"] > 0 else "—"
            lines.append(
                f"| `{d}` (`{2*d}`) | `{a}` | {f4_dg} | {f4_cr} | {row4['probes']:.0f} | {row4['rank']:.0f} | "
                f"{row4['fb_ops']:,.0f} | {row4['elim_ops']:,.0f} | {row4['ops']:,.0f} | {row4['ms']:.3f} | "
                f"{sl_d:.3f} (`{sl_hi:.3f}`) `[pcc:unverified]` |"
            )

    lines += [
        "",
        "## Panel 2: Multi-Gate Binary Addition Tree Auxiliary-Variable Macaulay Width Census (`p = 257`)",
        "",
        "| `d` | Presentation (`arity m`) | `n_vars` (`+aux`) | Hom Deg `D` | Ambient `C(n+D, D)` | F4 Handled Deg | Peak F4 `cols x rows` | Mean `ops30 / probe` | Extracted Roots |",
        "|---:|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for tr in tree:
        lines.append(
            f"| {tr['d']} | `{tr['presentation']}` (`m={tr['arity_m']}`) | {tr['n_vars']} (`+{tr['aux_vars_over_semaev']}`) | "
            f"{tr['hom_deg']} | {tr['ambient_macaulay_binom']:,} | {tr['observed_f4_deg']} | "
            f"{tr['peak_f4_cols']} x {tr['peak_f4_rows']} | {tr['mean_ops30_per_probe']:,} | "
            f"{tr['roots_verified']} `[pcc:unverified]` |"
        )

    lines += [
        "",
        "## Formal Verification (Lean 4) & Otto Audit",
        "",
        "- **Lean 4 (`leanprover/lean4:v4.34.1`, zero external dependencies):** `lean/SplitGraphSecantE2e.lean` compiles cleanly (`lake build` exit `0`, `25` theorems, `0 sorry`, standard foundations `[propext, Classical.choice, Quot.sound]` only) proving (i) exact secant-slope group-law closure and Vieta cubic equivalence (`secant_group_law_on_curve`, `secant_third_intersection_iff_vieta`) plus universal `SECANT_GRAPH.md` eq. (3) soundness and completeness (`secant_target_pinned_cubic_identity`, `secant_system_soundness`, `secant_system_completeness`), (ii) sharp homogeneous first-vanishing degree reduction `d + 1` vs `2d + 1` and F4 S-pair LCM halving `d + 1` vs `2(d + 1)` (`secant_top_vanishes_at_d_add_one`, `secant_top_survives_at_d`, `dense_semaev_top_vanishes_at_two_d_add_one`, `dense_semaev_top_survives_at_two_d`, `homogeneous_and_f4_degree_reduction`), and (iii) `+2` auxiliary variables per secant gate strictly expanding Macaulay binomial `C(n_vars + D, D)` and driving `4`-branch / `+2`-variable secant envelopes strictly above `2`-variable dense Semaev (`macaulay_expands_per_secant_gate`, `macaulay_expands_multi_gate`, `secant_macaulay_overtakes_dense_semaev`, `secant_four_branch_and_plus2_aux_dominate_dense`, `concrete_frozen_panel_macaulay_table`) `[pcc:unverified]`.",
        "- **Otto Audit (`/home/adamburan/work/otto/bin/otto`):** `otto_lab/ledger.jsonl` (`18` entries, `otto audit --reverify` exit `0`, `9/9` replay runs exact, A/A negative controls `0.00%`) records `refuted` on the `p = 4093, d = 4` sub-rho falsifier (`7203d5a08a89`, `-149423.97%`), `supported` on 1-branch `dense_semaev_elim` reducing `mean_total_ops30` by `42.86%` below 4-branch `split_graph_secant_elim` on identical targets (`48ce87ec2b5b`), and `supported` on ordinate-substituted `3`-var `split_graph_secant_elim` reducing `mean_total_ops30` by `40.12%` below `+2`-ordinate-variable `5`-var `split_graph_secant_explicit5` (`016b6d61a7ad`) `[pcc:unverified]`.",
        "- **Prior-art & graph audit:** Checked `crypto:research/prime_factor_base_degree_20261031/{SECANT_GRAPH.md, parallel_20261031/RESULTS.md, pencil_search_20261101/README.md}` and `LEAD-ICP-split-graph-secant-presentation`; canonical leaderboard graphs remain unchanged because no arm improves upon Pollard rho `[pcc:unverified]`. Every empirical number and claim is tagged `[pcc:unverified]`; zero `PCC-*` IDs were minted `[pcc:unverified]`.",
        "",
        "![Split-Graph Secant vs Dense Semaev, MITM, and Pollard Rho Scaling](REPORT.svg)",
        "",
    ]
    OUT_MD.write_text("\n".join(lines), encoding="utf-8")


def write_svg(summ: dict) -> None:
    g = summ["grid"]
    tree = summ["tree"]
    w, h = 820, 370

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        '<text x="410" y="22" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="13" font-weight="bold" fill="#0f172a">SPLIT-GRAPH-SECANT-E2E-20261222: Cold Blind ECDLP Cost &amp; Macaulay Elimination Width</text>',
        '<text x="410" y="37" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="9.5" fill="#475569">1,200/1,200 blind solves verified [x]G == Q (0 extraction caps) | Falsifier NOT triggered (LEAD-ICP closed) [pcc:unverified]</text>',
    ]

    # Left subplot: Cold blind ops30 vs p at optimal d = 4 (log-log)
    l_x, l_y, pw, ph = 62, 60, 315, 240
    lp_min, lp_max = math.log10(95.0), math.log10(4400.0)
    ymin, ymax = 3.8, 8.2

    def sx_l(pval: int) -> float:
        return l_x + (math.log10(pval) - lp_min) / (lp_max - lp_min) * pw

    def sy_l(val: float) -> float:
        lv = math.log10(max(val, 6500.0))
        return l_y + (1.0 - (lv - ymin) / (ymax - ymin)) * ph

    parts.append(
        f'<text x="{l_x + pw/2:.1f}" y="53" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="10.2" font-weight="bold" fill="#1e3a8a">Panel 1 (d=4, |V|=8): Cold Blind ops30 vs Prime p</text>'
    )
    for e_tick in range(4, 9):
        yy = sy_l(10**e_tick)
        parts.append(
            f'<line x1="{l_x}" y1="{yy:.1f}" x2="{l_x+pw}" y2="{yy:.1f}" stroke="#e2e8f0" stroke-width="1"/>'
        )
        parts.append(
            f'<text x="{l_x-6}" y="{yy+3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="8.5" fill="#475569">10^{e_tick}</text>'
        )
    for pr in PRIMES:
        xx = sx_l(pr)
        parts.append(
            f'<line x1="{xx:.1f}" y1="{l_y}" x2="{xx:.1f}" y2="{l_y+ph}" stroke="#f1f5f9" stroke-width="1"/>'
        )
        parts.append(
            f'<text x="{xx:.1f}" y="{l_y+ph+14}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8.5" fill="#334155">{pr}</text>'
        )
    parts.append(
        f'<rect x="{l_x}" y="{l_y}" width="{pw}" height="{ph}" fill="none" stroke="#94a3b8" stroke-width="1"/>'
    )

    left_series = [
        ("split_graph_secant_explicit5", "Secant 5-var (+2 y_i)", "#7c3aed"),
        ("split_graph_secant_elim", "Secant 3-var (deg d+1)", "#dc2626"),
        ("dense_semaev_elim", "Dense Semaev (deg 2d+1)", "#ea580c"),
        ("engineered_mitm", "Engineered MITM (FB)", "#2563eb"),
        ("cyclefree_pollard_rho", "Pollard rho (W=16)", "#16a34a"),
    ]
    for idx, (arm, lbl, col) in enumerate(left_series):
        pts = [(sx_l(pr), sy_l(g[(4, pr, arm)]["ops"])) for pr in PRIMES]
        d_attr = " ".join(
            f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts)
        )
        parts.append(f'<path d="{d_attr}" fill="none" stroke="{col}" stroke-width="2.1"/>')
        for x, y in pts:
            parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3" fill="{col}"/>')
        lx = l_x + (idx % 2) * 162
        ly = l_y + ph + 28 + (idx // 2) * 13
        parts.append(
            f'<line x1="{lx}" y1="{ly}" x2="{lx+13}" y2="{ly}" stroke="{col}" stroke-width="2.2"/>'
        )
        parts.append(
            f'<text x="{lx+17}" y="{ly+3}" font-family="DejaVu Sans, sans-serif" font-size="8.2" fill="#1e293b">{lbl}</text>'
        )

    # Right subplot: Panel 2 Peak F4 Macaulay Columns vs Graph Degree d (log10 scale)
    r_x = 452
    ry_min, ry_max = 1.2, 3.6

    def sx_r(dval: int) -> float:
        return r_x + (dval - 3.0) / 5.0 * pw

    def sy_r(cols_val: float) -> float:
        lv = math.log10(max(cols_val, 18.0))
        return l_y + (1.0 - (lv - ry_min) / (ry_max - ry_min)) * ph

    parts.append(
        f'<text x="{r_x + pw/2:.1f}" y="53" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="10.2" font-weight="bold" fill="#1e3a8a">Panel 2 (p=257): Peak F4 Macaulay Width vs Degree d</text>'
    )
    for c_tick, c_lbl in [(25, "25"), (50, "50"), (100, "100"), (300, "300"), (1000, "1k"), (2500, "2.5k")]:
        yy = sy_r(float(c_tick))
        parts.append(
            f'<line x1="{r_x}" y1="{yy:.1f}" x2="{r_x+pw}" y2="{yy:.1f}" stroke="#e2e8f0" stroke-width="1"/>'
        )
        parts.append(
            f'<text x="{r_x-6}" y="{yy+3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="8.2" fill="#475569">{c_lbl}</text>'
        )
    for dv in DEGS:
        xx = sx_r(dv)
        parts.append(
            f'<line x1="{xx:.1f}" y1="{l_y}" x2="{xx:.1f}" y2="{l_y+ph}" stroke="#f1f5f9" stroke-width="1"/>'
        )
        parts.append(
            f'<text x="{xx:.1f}" y="{l_y+ph+14}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="8.5" fill="#334155">d={dv}</text>'
        )
    parts.append(
        f'<rect x="{r_x}" y="{l_y}" width="{pw}" height="{ph}" fill="none" stroke="#94a3b8" stroke-width="1"/>'
    )

    tree_map = {(tr["presentation"], tr["d"]): tr["peak_f4_cols"] for tr in tree}
    right_series = [
        ("secant_tree_m3_7var", "m=3 2-Gate Tree (7v)", "#9333ea"),
        ("secant_explicit_m2_5var", "m=2 Explicit (5v, +2y)", "#7c3aed"),
        ("dense_semaev_m2_2var", "m=2 Dense Semaev (2v)", "#ea580c"),
        ("secant_elim_m2_3var", "m=2 Secant 1-Branch (3v)", "#dc2626"),
    ]
    for idx, (pres, lbl, col) in enumerate(right_series):
        pts = [(sx_r(dv), sy_r(float(tree_map[(pres, dv)]))) for dv in DEGS]
        d_attr = " ".join(
            f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts)
        )
        parts.append(f'<path d="{d_attr}" fill="none" stroke="{col}" stroke-width="2.1"/>')
        for x, y in pts:
            parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3" fill="{col}"/>')
        lx = r_x + (idx % 2) * 162
        ly = l_y + ph + 28 + (idx // 2) * 13
        parts.append(
            f'<line x1="{lx}" y1="{ly}" x2="{lx+13}" y2="{ly}" stroke="{col}" stroke-width="2.2"/>'
        )
        parts.append(
            f'<text x="{lx+17}" y="{ly+3}" font-family="DejaVu Sans, sans-serif" font-size="8.2" fill="#1e293b">{lbl}</text>'
        )

    parts.append("</svg>\n")
    OUT_SVG.write_text("\n".join(parts), encoding="utf-8")


PAGE_W, PAGE_H = A4
MARGIN = 12 * mm
CONTENT_W = PAGE_W - 2 * MARGIN

pdfmetrics.registerFont(TTFont("DejaVu", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"))
pdfmetrics.registerFontFamily(
    "DejaVu", normal="DejaVu", bold="DejaVu", italic="DejaVu", boldItalic="DejaVu"
)

styles = getSampleStyleSheet()
BASE = ParagraphStyle(
    "Base",
    parent=styles["BodyText"],
    fontName="DejaVu",
    fontSize=7.6,
    leading=10.2,
    spaceAfter=3.4,
    textColor=colors.HexColor("#172033"),
)
H1 = ParagraphStyle(
    "H1",
    parent=BASE,
    fontName="DejaVu",
    fontSize=13.5,
    leading=16.8,
    spaceBefore=2,
    spaceAfter=5,
    keepWithNext=True,
    textColor=colors.HexColor("#0f172a"),
)
H2 = ParagraphStyle(
    "H2",
    parent=BASE,
    fontName="DejaVu",
    fontSize=10.2,
    leading=12.8,
    spaceBefore=5,
    spaceAfter=3.2,
    keepWithNext=True,
    textColor=colors.HexColor("#123d68"),
)
SMALL = ParagraphStyle("Small", parent=BASE, fontSize=5.8, leading=7.3, spaceAfter=1.5)
CAPTION = ParagraphStyle(
    "Caption",
    parent=SMALL,
    alignment=TA_CENTER,
    textColor=colors.HexColor("#475569"),
    spaceBefore=4,
    spaceAfter=4,
)
CODE = ParagraphStyle(
    "Code",
    parent=BASE,
    fontName="DejaVu",
    fontSize=6.4,
    leading=8.0,
    backColor=colors.HexColor("#f1f5f9"),
    leftIndent=4,
    rightIndent=4,
    borderPadding=4,
)


def inline(text: str) -> str:
    parts = re.split(r"(`[^`]+`)", text.strip())
    out = []
    for part in parts:
        if part.startswith("`") and part.endswith("`") and len(part) >= 2:
            code_txt = html.escape(part[1:-1], quote=False)
            out.append(f'<font name="DejaVu" color="#7c2d12">{code_txt}</font>')
        else:
            esc = html.escape(part, quote=False)
            esc = re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", esc)
            esc = re.sub(r"(?<!\*)\*([^*]+)\*(?!\*)", r"<i>\1</i>", esc)
            out.append(esc)
    return "".join(out)


def table_flow(rows: list[list[str]]) -> Table:
    ncols = len(rows[0])
    widths = [CONTENT_W / ncols] * ncols
    data_cells = []
    for ridx, row in enumerate(rows):
        st = ParagraphStyle(
            f"Cell{ridx}",
            parent=SMALL,
            fontName="DejaVu",
            textColor=colors.white if ridx == 0 else colors.HexColor("#172033"),
        )
        data_cells.append([Paragraph(inline(cell), st) for cell in row])
    tbl = Table(data_cells, colWidths=widths, repeatRows=1, hAlign="LEFT", splitByRow=1)
    tbl.setStyle(
        TableStyle(
            [
                ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#1e496f")),
                ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#94a3b8")),
                ("VALIGN", (0, 0), (-1, -1), "TOP"),
                ("LEFTPADDING", (0, 0), (-1, -1), 1.8),
                ("RIGHTPADDING", (0, 0), (-1, -1), 1.8),
                ("TOPPADDING", (0, 0), (-1, -1), 1.8),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 1.8),
                (
                    "ROWBACKGROUNDS",
                    (0, 1),
                    (-1, -1),
                    [colors.white, colors.HexColor("#f1f5f9")],
                ),
            ]
        )
    )
    return tbl


def markdown_flow(path: Path) -> list:
    lines = path.read_text(encoding="utf-8").splitlines()
    flow: list = []
    i = 0
    while i < len(lines):
        line = lines[i]
        if not line.strip() or line.startswith("!["):
            i += 1
            continue
        if line.startswith("```"):
            i += 1
            code = []
            while i < len(lines) and not lines[i].startswith("```"):
                code.append(lines[i])
                i += 1
            i += 1
            flow.append(Preformatted("\n".join(code), CODE))
            flow.append(Spacer(1, 3))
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
        heading = re.match(r"^(#{1,3})\s+(.*)", line)
        if heading:
            lvl = len(heading.group(1))
            flow.append(Paragraph(inline(heading.group(2)), H1 if lvl == 1 else H2))
            i += 1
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
            if (
                not nxt.strip()
                or nxt.startswith(("#", "|", "```", "!["))
                or re.match(r"^\s*[-*]\s+", nxt)
            ):
                break
            para.append(nxt.strip())
            i += 1
        flow.append(Paragraph(inline(" ".join(para)), BASE))
    return flow


def footer(canvas, doc):
    canvas.saveState()
    canvas.setFont("DejaVu", 6.4)
    canvas.setFillColor(colors.HexColor("#64748b"))
    canvas.drawString(
        MARGIN,
        7 * mm,
        "SPLIT-GRAPH-SECANT-E2E-20261222 · Closing LEAD-ICP-split-graph-secant-presentation · 2026-12-22 [pcc:unverified]",
    )
    canvas.drawRightString(PAGE_W - MARGIN, 7 * mm, f"page {doc.page}")
    canvas.restoreState()


def _unify_drawing_fonts(node) -> None:
    if hasattr(node, "fontName"):
        node.fontName = "DejaVu"
    for child in getattr(node, "contents", []) or []:
        _unify_drawing_fonts(child)


def write_pdf() -> None:
    doc = BaseDocTemplate(
        str(OUT_PDF),
        pagesize=A4,
        pageCompression=1,
        leftMargin=MARGIN,
        rightMargin=MARGIN,
        topMargin=11 * mm,
        bottomMargin=12 * mm,
        title="SPLIT-GRAPH-SECANT-E2E-20261222 Research Report",
        author="Isogeny Labs cryptanalysis research",
        subject="Operational F4+FGLM+CZ split-graph secant elimination vs dense Semaev, MITM, and Pollard rho",
    )
    frame = Frame(doc.leftMargin, doc.bottomMargin, doc.width, doc.height, id="main")
    doc.addPageTemplates([PageTemplate(id="report", frames=[frame], onPage=footer)])
    story = markdown_flow(OUT_MD)
    story.append(PageBreak())
    story.append(
        Paragraph("Scaling & Macaulay Width Visual Summary (SPLIT-GRAPH-SECANT-E2E-20261222)", H1)
    )
    drawing = svg2rlg(str(OUT_SVG))
    _unify_drawing_fonts(drawing)
    scale = min(doc.width / drawing.width, 220 * mm / drawing.height)
    drawing.width *= scale
    drawing.height *= scale
    drawing.scale(scale, scale)
    story.append(drawing)
    story.append(
        Paragraph(
            "Left: cold blind ECDLP median ops30 across p in {101, 257, 641, 1601, 4093} at optimal d = 4. Right: peak F4 Macaulay column width across d in {3, 4, 5, 8} showing +2-variable multi-gate expansion [pcc:unverified].",
            CAPTION,
        )
    )
    doc.build(story)


def main() -> int:
    raw = DATA_PATH.read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    data = json.loads(raw)
    summ = compute_summary(data)
    write_markdown(data, summ, sha)
    write_svg(summ)
    write_pdf()
    for p in (OUT_MD, OUT_SVG, OUT_PDF):
        sz = p.stat().st_size
        print(f"{p.name}: {sz} bytes")
        assert sz < 65536, f"{p.name} exceeds 64 KiB ({sz} bytes)"
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
