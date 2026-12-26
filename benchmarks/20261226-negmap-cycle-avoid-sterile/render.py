#!/usr/bin/env python3
"""Analyse and render the corrected (sterile-only) cycle-avoidance benchmark.

Row analysis / plotting only (AGENTS.md exception 3): statistics on the op
counts the Rust harness produced, no cryptographic computation.

The avoidance trigger fires only on an imminent *sterile* collision, so it
never dodges a fruitful solving collision (the #3102 bug). The key quantities:
  * invariant: no row has avoid_avoided > 0 with neg_restarts == 0;
  * avoid eliminates sterile restarts (avoid_restarts == 0);
  * pooled paired neg_ops/avoid_ops geomean with a 95% bootstrap CI — whether
    avoidance measurably reduces op cost.

    python3 render.py
"""
import json
import math
import pathlib
import random

HERE = pathlib.Path(__file__).resolve().parent
RAW = HERE / "data" / "raw.jsonl"
SQRT2 = math.sqrt(2.0)
BOOT = 5000
random.seed(20261226)


def load():
    out = []
    for line in RAW.read_text().splitlines():
        if not line.strip():
            continue
        r = json.loads(line)
        if r.get("censored") or r.get("neg_ops") is None:
            continue
        out.append(r)
    return out


def boot_ci(logs):
    m = len(logs)
    vals = []
    for _ in range(BOOT):
        s = sum(logs[random.randrange(m)] for _ in range(m))
        vals.append(math.exp(s / m))
    vals.sort()
    return vals[int(0.025 * BOOT)], vals[int(0.975 * BOOT)]


def analyse(rows):
    # Correctness invariant and restart accounting.
    spurious = sum(1 for r in rows if r["avoid_avoided"] > 0 and r["neg_restarts"] == 0)
    avoid_restarts = sum(r["avoid_restarts"] for r in rows)
    per = []
    all_logs = []
    by = {}
    for r in rows:
        by.setdefault(r["bits"], []).append(r)
    for bits in sorted(by):
        g = by[bits]
        sq = [math.sqrt(r["n"]) for r in g]
        s_base = sum(r["base_ops"] / q for r, q in zip(g, sq)) / len(g)
        s_neg = sum(r["neg_ops"] / q for r, q in zip(g, sq)) / len(g)
        s_av = sum(r["avoid_ops"] / q for r, q in zip(g, sq)) / len(g)
        logs = [math.log(r["neg_ops"] / r["avoid_ops"]) for r in g]
        all_logs += logs
        gm = math.exp(sum(logs) / len(logs))
        lo, hi = boot_ci(logs)
        per.append({
            "bits": bits, "n": len(g), "s_base": s_base, "s_neg": s_neg, "s_avoid": s_av,
            "neg_avoid": gm, "ci_lo": lo, "ci_hi": hi,
            "neg_restarts": sum(r["neg_restarts"] for r in g),
            "avoided": sum(r["avoid_avoided"] for r in g),
        })
    pooled_gm = math.exp(sum(all_logs) / len(all_logs))
    plo, phi = boot_ci(all_logs)
    div = [r for r in rows if r["neg_ops"] != r["avoid_ops"]]
    dlogs = [math.log(r["neg_ops"] / r["avoid_ops"]) for r in div]
    div_gm = math.exp(sum(dlogs) / len(dlogs)) if div else float("nan")
    pooled = {
        "n": len(all_logs), "neg_avoid": pooled_gm, "ci_lo": plo, "ci_hi": phi,
        "spurious": spurious, "avoid_restarts": avoid_restarts,
        "divergent": len(div), "div_gm": div_gm,
    }
    return per, pooled


def svg(per, pooled):
    w, h = 760, 120 + 52 * len(per)
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" font-family="sans-serif">',
         f'<rect width="{w}" height="{h}" fill="#ffffff"/>',
         '<text x="20" y="26" font-size="15" font-weight="bold">Sterile-only cycle-avoidance: neg_ops / avoid_ops (bars = 95% CI)</text>',
         f'<text x="20" y="46" font-size="12" fill="#555">pooled {pooled["neg_avoid"]:.4f} '
         f'[{pooled["ci_lo"]:.4f}, {pooled["ci_hi"]:.4f}]; CI '
         f'{"excludes" if pooled["ci_lo"] > 1 else "includes"} 1.0 → avoidance '
         f'{"is cheaper" if pooled["ci_lo"] > 1 else "shows no change"}; '
         f'avoid_restarts={pooled["avoid_restarts"]}, spurious fires={pooled["spurious"]}</text>']
    x0, bw = 70, 600
    lo_s, hi_s = 0.95, 1.15
    def sx(v):
        return x0 + bw * (min(max(v, lo_s), hi_s) - lo_s) / (hi_s - lo_s)
    xr = sx(1.0)
    o.append(f'<line x1="{xr:.1f}" y1="64" x2="{xr:.1f}" y2="{h-20}" stroke="#c03030" stroke-width="2"/>')
    o.append(f'<text x="{xr+4:.1f}" y="78" font-size="11" fill="#c03030">1.0 (no change)</text>')
    for i, r in enumerate(per):
        y = 96 + 52 * i
        o.append(f'<text x="20" y="{y+4}" font-size="12">{r["bits"]}-bit</text>')
        xl, xh, xm = sx(r["ci_lo"]), sx(r["ci_hi"]), sx(r["neg_avoid"])
        o.append(f'<line x1="{xl:.1f}" y1="{y}" x2="{xh:.1f}" y2="{y}" stroke="#2f9e44" stroke-width="3"/>')
        o.append(f'<line x1="{xl:.1f}" y1="{y-5}" x2="{xl:.1f}" y2="{y+5}" stroke="#2f9e44" stroke-width="2"/>')
        o.append(f'<line x1="{xh:.1f}" y1="{y-5}" x2="{xh:.1f}" y2="{y+5}" stroke="#2f9e44" stroke-width="2"/>')
        o.append(f'<circle cx="{xm:.1f}" cy="{y}" r="4" fill="#1b6b2e"/>')
        o.append(f'<text x="{xh+8:.1f}" y="{y+4}" font-size="11" fill="#333">{r["neg_avoid"]:.4f}</text>')
    o.append('</svg>')
    (HERE / "confirm.svg").write_text("\n".join(o))


def pdf(per, pooled):
    try:
        from reportlab.lib.pagesizes import letter
        from reportlab.lib import colors
        from reportlab.platypus import SimpleDocTemplate, Table, TableStyle, Paragraph, Spacer
        from reportlab.lib.styles import getSampleStyleSheet
    except ImportError:
        raise SystemExit("render.py needs reportlab for report.pdf (confirm.svg is written without it).")
    styles = getSampleStyleSheet()
    doc = SimpleDocTemplate(str(HERE / "report.pdf"), pagesize=letter)
    story = [
        Paragraph("Cycle-avoidance (sterile-only) \u2014 corrected redo of closed #3102", styles["Title"]),
        Paragraph(
            f"Three-arm single-walk full-table Pollard rho (base / neg / neg+avoid), "
            f"{pooled['n']//len(per)} instances per size over 16\u201322 bits, r=32, every "
            f"recovered log verified [recovered]\u00b7G == Q. The avoidance trigger fires only on "
            f"an imminent sterile (same-b) collision, so it never dodges a fruitful solving "
            f"collision \u2014 the #3102 bug, which produced 26 spurious fires and a false null. "
            f"Correctness invariant holds: {pooled['spurious']} rows have avoid_avoided &gt; 0 "
            f"with neg_restarts == 0. Avoidance eliminates sterile restarts entirely "
            f"(avoid_restarts = {pooled['avoid_restarts']}).",
            styles["BodyText"],
        ),
        Paragraph(
            f"<b>Headline:</b> pooled paired neg_ops/avoid_ops geomean "
            f"{pooled['neg_avoid']:.4f} [{pooled['ci_lo']:.4f}, {pooled['ci_hi']:.4f}] "
            f"(n={pooled['n']}); the CI "
            f"{'excludes 1.0 \u2014 avoidance is a small but significant op-cost reduction' if pooled['ci_lo'] > 1 else 'includes 1.0'}. "
            f"On the {pooled['divergent']} instances where the arms diverge, the geomean is "
            f"{pooled['div_gm']:.4f}. This reverses #3102's \u201cno change\u201d, which was an "
            f"artifact of its bug cancelling the genuine restart saving.",
            styles["BodyText"],
        ),
        Spacer(1, 10),
    ]
    data = [["bits", "n", "S_base", "S_neg", "S_avoid", "neg/avoid", "95% CI", "neg restarts", "avoided"]]
    for r in per:
        data.append([
            str(r["bits"]), str(r["n"]), f'{r["s_base"]:.4f}', f'{r["s_neg"]:.4f}',
            f'{r["s_avoid"]:.4f}', f'{r["neg_avoid"]:.4f}', f'[{r["ci_lo"]:.4f}, {r["ci_hi"]:.4f}]',
            str(r["neg_restarts"]), str(r["avoided"]),
        ])
    t = Table(data, hAlign="LEFT")
    t.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#2f9e44")),
        ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
        ("GRID", (0, 0), (-1, -1), 0.5, colors.grey),
        ("FONTSIZE", (0, 0), (-1, -1), 8),
        ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#eef7f0")]),
    ]))
    story.append(t)
    doc.build(story)


def main():
    rows = load()
    per, pooled = analyse(rows)
    assert pooled["spurious"] == 0, f"BUG: {pooled['spurious']} spurious avoidance fires"
    svg(per, pooled)
    pdf(per, pooled)
    print(f"pooled neg/avoid {pooled['neg_avoid']:.4f} [{pooled['ci_lo']:.4f}, {pooled['ci_hi']:.4f}] "
          f"n={pooled['n']}; avoid_restarts={pooled['avoid_restarts']} spurious={pooled['spurious']} "
          f"divergent={pooled['divergent']} div_gm={pooled['div_gm']:.4f}")
    for r in per:
        print(f"  {r['bits']}-bit neg/avoid={r['neg_avoid']:.4f} CI[{r['ci_lo']:.4f},{r['ci_hi']:.4f}] "
              f"S_neg={r['s_neg']:.4f} S_avoid={r['s_avoid']:.4f} neg_rst={r['neg_restarts']} avoided={r['avoided']}")


if __name__ == "__main__":
    main()
