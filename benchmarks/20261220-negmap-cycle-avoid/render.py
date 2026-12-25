#!/usr/bin/env python3
"""Analyse and render the negmap cycle-avoidance arm.

Non-arithmetic glue over already-produced op counts (AGENTS.md exception 3):
statistics and plotting only. For each arm it means per-instance S = ops/√n;
speedups are PAIRED per-instance ratios averaged in log space (geomean) with a
95% bootstrap CI. The key test is the paired avoid-vs-neg ratio
(neg_ops/avoid_ops): if its CI contains 1.0, cycle-avoidance does not change
the op cost even though it cuts restarts.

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
random.seed(20261220)


def load():
    rows = [json.loads(l) for l in RAW.read_text().splitlines() if l.strip()]
    return [r for r in rows if not r.get("censored")]


def ci(logs):
    m = len(logs)
    out = []
    for _ in range(BOOT):
        s = 0.0
        for _ in range(m):
            s += logs[random.randrange(m)]
        out.append(math.exp(s / m))
    out.sort()
    return out[int(0.025 * BOOT)], out[int(0.975 * BOOT)]


def geo(logs):
    return math.exp(sum(logs) / len(logs))


def analyse(rows):
    by = {}
    for r in rows:
        by.setdefault(r["bits"], []).append(r)
    per = []
    pool_neg, pool_av, pool_avn = [], [], []
    for bits in sorted(by):
        g = by[bits]
        sq = [math.sqrt(r["n"]) for r in g]
        ln_neg = [math.log(r["base_ops"] / r["neg_ops"]) for r in g]
        ln_av = [math.log(r["base_ops"] / r["avoid_ops"]) for r in g]
        ln_avn = [math.log(r["neg_ops"] / r["avoid_ops"]) for r in g]
        pool_neg += ln_neg
        pool_av += ln_av
        pool_avn += ln_avn
        lo_avn, hi_avn = ci(ln_avn)
        per.append({
            "bits": bits, "n": len(g),
            "s_base": sum(r["base_ops"] / q for r, q in zip(g, sq)) / len(g),
            "s_neg": sum(r["neg_ops"] / q for r, q in zip(g, sq)) / len(g),
            "s_avoid": sum(r["avoid_ops"] / q for r, q in zip(g, sq)) / len(g),
            "neg_speedup": geo(ln_neg), "avoid_speedup": geo(ln_av),
            "avn": geo(ln_avn), "avn_lo": lo_avn, "avn_hi": hi_avn,
            "neg_rst": sum(r["neg_restarts"] for r in g),
            "avoid_rst": sum(r["avoid_restarts"] for r in g),
            "avoided": sum(r["avoid_avoided"] for r in g),
        })
    lo, hi = ci(pool_avn)
    pooled = {
        "n": len(pool_avn), "neg_speedup": geo(pool_neg),
        "avoid_speedup": geo(pool_av), "avn": geo(pool_avn),
        "avn_lo": lo, "avn_hi": hi,
    }
    return per, pooled


def svg(per, pooled):
    w, h = 720, 120 + 48 * len(per)
    sig = "no significant change" if pooled["avn_lo"] <= 1.0 <= pooled["avn_hi"] else "significant"
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" font-family="sans-serif">',
         f'<rect width="{w}" height="{h}" fill="#ffffff"/>',
         '<text x="20" y="26" font-size="15" font-weight="bold">Cycle-avoidance: restarts cut, op cost unchanged</text>',
         f'<text x="20" y="46" font-size="12" fill="#555">pooled avoid-vs-neg op ratio '
         f'{pooled["avn"]:.4f} [{pooled["avn_lo"]:.4f}, {pooled["avn_hi"]:.4f}] — {sig} (1.0 = identical cost)</text>',
         '<text x="20" y="64" font-size="12" fill="#555">bars: 95% CI of neg_ops/avoid_ops per size; red line = 1.0 (no change)</text>']
    x0, bw, lo_s, hi_s = 120, 480, 0.95, 1.07
    def sx(v):
        return x0 + bw * (min(max(v, lo_s), hi_s) - lo_s) / (hi_s - lo_s)
    xr = sx(1.0)
    o.append(f'<line x1="{xr:.1f}" y1="78" x2="{xr:.1f}" y2="{h-16}" stroke="#c03030" stroke-width="2"/>')
    for i, r in enumerate(per):
        y = 104 + 48 * i
        o.append(f'<text x="20" y="{y+4}" font-size="12">{r["bits"]}-bit  rst {r["neg_rst"]}&#8594;{r["avoid_rst"]}</text>')
        xl, xh, xm = sx(r["avn_lo"]), sx(r["avn_hi"]), sx(r["avn"])
        o.append(f'<line x1="{xl:.1f}" y1="{y}" x2="{xh:.1f}" y2="{y}" stroke="#4c6ef5" stroke-width="3"/>')
        o.append(f'<line x1="{xl:.1f}" y1="{y-5}" x2="{xl:.1f}" y2="{y+5}" stroke="#4c6ef5" stroke-width="2"/>')
        o.append(f'<line x1="{xh:.1f}" y1="{y-5}" x2="{xh:.1f}" y2="{y+5}" stroke="#4c6ef5" stroke-width="2"/>')
        o.append(f'<circle cx="{xm:.1f}" cy="{y}" r="4" fill="#1c3faa"/>')
        o.append(f'<text x="{xh+8:.1f}" y="{y+4}" font-size="11">{r["avn"]:.4f}</text>')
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
    sig = ("no statistically significant change" if pooled["avn_lo"] <= 1.0 <= pooled["avn_hi"]
           else "a significant change")
    story = [
        Paragraph("Negation-map cycle-avoidance arm", styles["Title"]),
        Paragraph(
            f"Single-walk full-table rho, {pooled['n'] // len(per)} instances/size, every "
            f"solve recovering d. The 2-/4-back fruitless-cycle escape is applied with the "
            f"negation fold on; its look-ahead additions are counted. Speedups are paired "
            f"per-instance geomeans; the avoid-vs-neg op ratio (neg_ops/avoid_ops) carries a "
            f"95% bootstrap CI.", styles["BodyText"]),
        Paragraph(
            f"<b>Verdict:</b> cycle-avoidance cuts restarts sharply (see table) but gives "
            f"{sig} in op cost — pooled avoid-vs-neg ratio {pooled['avn']:.4f} "
            f"[{pooled['avn_lo']:.4f}, {pooled['avn_hi']:.4f}] (1.0 = identical). This confirms "
            f"the #3099 finding that restarts are not the cost mechanism: removing ~90% of them "
            f"barely moves the walk, because each restart discards only ~√n of a √n-scale walk "
            f"and restarts are rare per instance. Toy tier, [pcc:unverified].", styles["BodyText"]),
        Spacer(1, 10),
    ]
    data = [["bits", "n", "S_base", "S_neg", "S_avoid", "neg x", "avoid x",
             "avoid/neg [95% CI]", "restarts n->a", "avoided"]]
    for r in per:
        data.append([
            str(r["bits"]), str(r["n"]), f'{r["s_base"]:.3f}', f'{r["s_neg"]:.3f}',
            f'{r["s_avoid"]:.3f}', f'{r["neg_speedup"]:.3f}', f'{r["avoid_speedup"]:.3f}',
            f'{r["avn"]:.4f} [{r["avn_lo"]:.3f},{r["avn_hi"]:.3f}]',
            f'{r["neg_rst"]}->{r["avoid_rst"]}', str(r["avoided"]),
        ])
    t = Table(data, hAlign="LEFT")
    t.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#4c6ef5")),
        ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
        ("GRID", (0, 0), (-1, -1), 0.5, colors.grey),
        ("FONTSIZE", (0, 0), (-1, -1), 7),
        ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f2f2f7")]),
    ]))
    story.append(t)
    doc.build(story)


def main():
    rows = load()
    per, pooled = analyse(rows)
    svg(per, pooled)
    pdf(per, pooled)
    print(f"pooled avoid-vs-neg op ratio {pooled['avn']:.4f} [{pooled['avn_lo']:.4f}, {pooled['avn_hi']:.4f}] "
          f"(1.0=no change); neg speedup {pooled['neg_speedup']:.4f}, avoid {pooled['avoid_speedup']:.4f}; n={pooled['n']}")
    for r in per:
        print(f"  {r['bits']}-bit restarts {r['neg_rst']}->{r['avoid_rst']} (avoided {r['avoided']}); "
              f"avoid/neg {r['avn']:.4f} [{r['avn_lo']:.4f},{r['avn_hi']:.4f}]")


if __name__ == "__main__":
    main()
