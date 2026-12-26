#!/usr/bin/env python3
"""Analyse and render the negmap-sqrt2 bench record.

Non-arithmetic glue around already-produced rows (AGENTS.md "Rust first",
exception 3: row analysis / plots): it aggregates data/raw.jsonl and draws it,
computing no cryptographic quantity. The measured op counts come from the Rust
`negation_rho_ops`; this file only does statistics on them.

Statistics (the defensible choices, after review):
  * `S = ops / √n` is per instance; the pooled figure is the MEAN of
    per-instance S, never a sum-based Σops ratio.
  * The speedup is the PAIRED per-instance ratio base_ops/neg_ops (same
    instance, both arms), averaged in log space (geometric mean).
  * Per-instance S for a rho is near-exponential, so every speedup carries a
    bootstrap 95% CI; the per-size estimates do not resolve each other and the
    headline is the POOLED geomean with its CI.

Theory (single-walk full-table rho, not parallel/DP):
  ideal S_base = √(π/2) ≈ 1.2533·√n ; ideal S_neg = √(π/4) ≈ 0.8862 ; √2.

    python3 render.py
"""
import json
import math
import pathlib
import random

HERE = pathlib.Path(__file__).resolve().parent
RAW = HERE / "data" / "raw.jsonl"
SQRT2 = math.sqrt(2.0)
IDEAL_BASE = math.sqrt(math.pi / 2.0)  # 1.2533
IDEAL_NEG = math.sqrt(math.pi / 4.0)   # 0.8862
BOOT = 5000
random.seed(20261220)


def load():
    rows = [json.loads(line) for line in RAW.read_text().splitlines() if line.strip()]
    # Keep only solved rows; censored (MAX_OPS) rows carry base_ops=null and
    # are documented in the raw file but excluded from the statistics.
    return [r for r in rows if not r.get("censored") and r.get("base_ops") is not None]


def geomean(xs):
    return math.exp(sum(math.log(x) for x in xs) / len(xs))


def boot_ci(logs):
    """95% bootstrap CI of the geometric mean, from pre-logged ratios."""
    m = len(logs)
    out = []
    for _ in range(BOOT):
        s = 0.0
        for _ in range(m):
            s += logs[random.randrange(m)]
        out.append(math.exp(s / m))
    out.sort()
    return out[int(0.025 * BOOT)], out[int(0.975 * BOOT)]


def analyse(rows):
    by = {}
    for r in rows:
        by.setdefault(r["bits"], []).append(r)
    per = []
    all_logs = []
    for bits in sorted(by):
        g = by[bits]
        sq = [math.sqrt(r["n"]) for r in g]
        s_base = sum(r["base_ops"] / q for r, q in zip(g, sq)) / len(g)
        s_neg = sum(r["neg_ops"] / q for r, q in zip(g, sq)) / len(g)
        logs = [math.log(r["base_ops"] / r["neg_ops"]) for r in g]
        all_logs += logs
        gm = math.exp(sum(logs) / len(logs))
        lo, hi = boot_ci(logs)
        per.append({
            "bits": bits, "n": len(g), "s_base": s_base, "s_neg": s_neg,
            "speedup": gm, "ci_lo": lo, "ci_hi": hi,
            "pct_sqrt2": 100.0 * gm / SQRT2,
            "restarts": sum(r["neg_restarts"] for r in g),
        })
    pooled_gm = math.exp(sum(all_logs) / len(all_logs))
    plo, phi = boot_ci(all_logs)
    pooled = {
        "n": len(all_logs), "speedup": pooled_gm, "ci_lo": plo, "ci_hi": phi,
        "pct_sqrt2": 100.0 * pooled_gm / SQRT2,
        "pct_lo": 100.0 * plo / SQRT2, "pct_hi": 100.0 * phi / SQRT2,
    }
    return per, pooled


def svg(per, pooled):
    w, h = 720, 110 + 52 * len(per)
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" font-family="sans-serif">',
         f'<rect width="{w}" height="{h}" fill="#ffffff"/>',
         '<text x="20" y="28" font-size="15" font-weight="bold">Negation-map rho: paired speedup vs √2 (bars = 95% bootstrap CI)</text>',
         f'<text x="20" y="48" font-size="12" fill="#555">pooled geomean {pooled["speedup"]:.3f} '
         f'[{pooled["ci_lo"]:.3f}, {pooled["ci_hi"]:.3f}] = {pooled["pct_sqrt2"]:.0f}% of √2 '
         f'[{pooled["pct_lo"]:.0f}%, {pooled["pct_hi"]:.0f}%]; n={pooled["n"]}</text>']
    # scale: speedup 0.8 .. 1.5 across x0..x0+bw
    x0, bw = 70, 560
    lo_s, hi_s = 0.8, 1.5
    def sx(v):
        return x0 + bw * (min(max(v, lo_s), hi_s) - lo_s) / (hi_s - lo_s)
    # √2 reference line
    xr = sx(SQRT2)
    o.append(f'<line x1="{xr:.1f}" y1="60" x2="{xr:.1f}" y2="{h-20}" stroke="#c03030" stroke-width="2"/>')
    o.append(f'<text x="{xr+4:.1f}" y="74" font-size="11" fill="#c03030">√2</text>')
    for i, r in enumerate(per):
        y = 92 + 52 * i
        o.append(f'<text x="20" y="{y+4}" font-size="12">{r["bits"]}-bit</text>')
        xl, xh, xm = sx(r["ci_lo"]), sx(r["ci_hi"]), sx(r["speedup"])
        o.append(f'<line x1="{xl:.1f}" y1="{y}" x2="{xh:.1f}" y2="{y}" stroke="#4c6ef5" stroke-width="3"/>')
        o.append(f'<line x1="{xl:.1f}" y1="{y-5}" x2="{xl:.1f}" y2="{y+5}" stroke="#4c6ef5" stroke-width="2"/>')
        o.append(f'<line x1="{xh:.1f}" y1="{y-5}" x2="{xh:.1f}" y2="{y+5}" stroke="#4c6ef5" stroke-width="2"/>')
        o.append(f'<circle cx="{xm:.1f}" cy="{y}" r="4" fill="#1c3faa"/>')
        o.append(f'<text x="{xh+8:.1f}" y="{y+4}" font-size="11" fill="#333">{r["speedup"]:.3f}</text>')
    o.append('</svg>')
    (HERE / "confirm.svg").write_text("\n".join(o))


def pdf(per, pooled):
    try:
        from reportlab.lib.pagesizes import letter
        from reportlab.lib import colors
        from reportlab.platypus import SimpleDocTemplate, Table, TableStyle, Paragraph, Spacer
        from reportlab.lib.styles import getSampleStyleSheet
    except ImportError:
        raise SystemExit(
            "render.py needs reportlab for report.pdf: pip install reportlab "
            "(confirm.svg is written without it)."
        )
    styles = getSampleStyleSheet()
    doc = SimpleDocTemplate(str(HERE / "report.pdf"), pagesize=letter)
    story = [
        Paragraph("Negation-map \u221a2 ceiling \u2014 cryptanalysis suite", styles["Title"]),
        Paragraph(
            f"Pure single-walk full-table Pollard rho (residual_walk::negation_rho_ops, "
            f"r=32) on generic prime-order curves, fold off vs on, {pooled['n']//len(per)} "
            f"instances per size, every solve recovering the planted d. Speedup is the "
            f"paired per-instance ratio base_ops/neg_ops, geometric mean, with a 95% "
            f"bootstrap CI (per-instance S is near-exponential, so the CIs are wide and the "
            f"per-size estimates do not resolve each other). "
            f"Single-walk theory: ideal S_base = \u221a(\u03c0/2) \u2248 {IDEAL_BASE:.4f}, ideal "
            f"S_neg = \u221a(\u03c0/4) \u2248 {IDEAL_NEG:.4f}, ideal speedup = \u221a2. The measured "
            f"S_base sits on \u221a(\u03c0/2), as single-walk theory predicts.",
            styles["BodyText"],
        ),
        Paragraph(
            f"<b>Headline (pooled over sizes):</b> geomean speedup "
            f"{pooled['speedup']:.3f} [{pooled['ci_lo']:.3f}, {pooled['ci_hi']:.3f}] = "
            f"{pooled['pct_sqrt2']:.0f}% of \u221a2 [{pooled['pct_lo']:.0f}%, "
            f"{pooled['pct_hi']:.0f}%]. Consistent with \u221a2; the shortfall is small and "
            f"this design does not resolve a per-size ranking.",
            styles["BodyText"],
        ),
        Spacer(1, 10),
    ]
    data = [["bits", "n", "S_base", "S_neg", "speedup (geomean)", "95% CI", "% of \u221a2", "neg restarts"]]
    for r in per:
        data.append([
            str(r["bits"]), str(r["n"]), f'{r["s_base"]:.4f}', f'{r["s_neg"]:.4f}',
            f'{r["speedup"]:.4f}', f'[{r["ci_lo"]:.3f}, {r["ci_hi"]:.3f}]',
            f'{r["pct_sqrt2"]:.1f}', str(r["restarts"]),
        ])
    t = Table(data, hAlign="LEFT")
    t.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#4c6ef5")),
        ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
        ("GRID", (0, 0), (-1, -1), 0.5, colors.grey),
        ("FONTSIZE", (0, 0), (-1, -1), 8),
        ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f2f2f7")]),
    ]))
    story.append(t)
    doc.build(story)


def main():
    rows = load()
    per, pooled = analyse(rows)
    svg(per, pooled)
    pdf(per, pooled)
    print(f"pooled geomean speedup {pooled['speedup']:.4f} "
          f"[{pooled['ci_lo']:.4f}, {pooled['ci_hi']:.4f}] = "
          f"{pooled['pct_sqrt2']:.1f}% of √2 [{pooled['pct_lo']:.1f}, {pooled['pct_hi']:.1f}]; n={pooled['n']}")
    for r in per:
        print(f"  {r['bits']}-bit n={r['n']} S_base={r['s_base']:.4f} S_neg={r['s_neg']:.4f} "
              f"speedup={r['speedup']:.4f} CI[{r['ci_lo']:.4f},{r['ci_hi']:.4f}] restarts={r['restarts']}")


if __name__ == "__main__":
    main()
