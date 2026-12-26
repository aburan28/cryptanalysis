#!/usr/bin/env python3
"""Distinguished-point precomputation time-memory tradeoff: analysis + figure.

Reads the measured rows (analysis/plot only, AGENTS.md exception 3 -- computes no
cryptographic quantity) and renders a hand-rolled log-log SVG of online cost A
versus offline precomputation P, with the sqrt(n) floor and the matched-rho
baseline. The measurement itself is produced by the zero-dependency Rust binary
`research/precompute_tmd_20261226/native` and stored in `data/results.json`.

    python3 render.py
"""
import json
import math
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
DATA = HERE / "data" / "results.json"


def summary(d):
    print(f"precompute-TMD  bits={d['bits']}  dp_bits={d['dp_bits']}  "
          f"targets/row={d['targets_per_row']}  all_verified={d['all_verified']}")
    for c in d["curves"]:
        fl = float(c["sqrt_floor"])
        print(f"\ncurve n={c['n']}  sqrt(pi n/2) floor={fl:.1f}  "
              f"matched_rho={c['matched_rho_mean']} "
              f"[{c['matched_rho_ci_lo']},{c['matched_rho_ci_hi']}]")
        print(f"  {'P_off':>8} {'W(DPs)':>7} {'A_online':>10} {'95% CI':>18} "
              f"{'A/floor':>8} {'speedup':>8} {'ctrl/floor':>10}")
        for r in c["rows"]:
            a = float(r["online_mean"])
            ci = f"[{r['online_ci_lo']},{r['online_ci_hi']}]"
            print(f"  {r['precompute_steps']:>8} {r['table_size']:>7} {a:>10.1f} "
                  f"{ci:>18} {a/fl:>8.3f} {r['speedup_vs_matched_rho']:>8} "
                  f"{float(r['control_mean'])/fl:>10.3f}")


# ---------------------------------------------------------------- SVG figure

W, H = 720, 460
PADL, PADR, PADT, PADB = 70, 190, 40, 55
COLORS = ["#2f6f9f", "#c2572e", "#3f8f5f"]  # one per curve


def svg(d):
    # axis ranges across all curves
    xs, ys = [], []
    for c in d["curves"]:
        for r in c["rows"]:
            xs.append(float(r["precompute_steps"]))
            ys.append(float(r["online_mean"]))
        ys.append(float(c["sqrt_floor"]))
    xmin, xmax = min(xs) * 0.7, max(xs) * 1.4
    ymin, ymax = min(ys) * 0.6, max(ys) * 1.5
    lx0, lx1 = math.log10(xmin), math.log10(xmax)
    ly0, ly1 = math.log10(ymin), math.log10(ymax)

    def px(x):
        return PADL + (math.log10(x) - lx0) / (lx1 - lx0) * (W - PADL - PADR)

    def py(y):
        return H - PADB - (math.log10(y) - ly0) / (ly1 - ly0) * (H - PADT - PADB)

    s = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" '
         f'viewBox="0 0 {W} {H}" font-family="sans-serif">']
    s.append(f'<rect width="{W}" height="{H}" fill="#ffffff"/>')
    s.append(f'<text x="{PADL}" y="24" font-size="15" font-weight="bold" '
             f'fill="#222">Distinguished-point precomputation tradeoff: '
             f'online cost A vs offline work P</text>')
    # gridlines (powers of 10)
    for e in range(int(math.floor(lx0)), int(math.ceil(lx1)) + 1):
        x = px(10 ** e)
        if PADL <= x <= W - PADR:
            s.append(f'<line x1="{x:.1f}" y1="{PADT}" x2="{x:.1f}" y2="{H-PADB}" '
                     f'stroke="#eee"/>')
            s.append(f'<text x="{x:.1f}" y="{H-PADB+16}" font-size="11" '
                     f'text-anchor="middle" fill="#555">1e{e}</text>')
    for e in range(int(math.floor(ly0)), int(math.ceil(ly1)) + 1):
        y = py(10 ** e)
        if PADT <= y <= H - PADB:
            s.append(f'<line x1="{PADL}" y1="{y:.1f}" x2="{W-PADR}" y2="{y:.1f}" '
                     f'stroke="#eee"/>')
            s.append(f'<text x="{PADL-8}" y="{y+4:.1f}" font-size="11" '
                     f'text-anchor="end" fill="#555">1e{e}</text>')
    s.append(f'<text x="{(PADL+W-PADR)/2:.0f}" y="{H-8}" font-size="12" '
             f'text-anchor="middle" fill="#333">offline precomputation steps P</text>')
    s.append(f'<text x="18" y="{(PADT+H-PADB)/2:.0f}" font-size="12" '
             f'fill="#333" transform="rotate(-90 18 {(PADT+H-PADB)/2:.0f})">'
             f'online steps per target A</text>')

    for i, c in enumerate(d["curves"]):
        col = COLORS[i % len(COLORS)]
        fl = float(c["sqrt_floor"])
        # sqrt(n) floor line
        s.append(f'<line x1="{PADL}" y1="{py(fl):.1f}" x2="{W-PADR}" '
                 f'y2="{py(fl):.1f}" stroke="{col}" stroke-dasharray="4 3" '
                 f'stroke-width="1" opacity="0.55"/>')
        pts = [(px(float(r["precompute_steps"])), py(float(r["online_mean"])))
               for r in c["rows"]]
        path = " ".join(f'{"M" if k==0 else "L"}{x:.1f} {y:.1f}'
                        for k, (x, y) in enumerate(pts))
        s.append(f'<path d="{path}" fill="none" stroke="{col}" stroke-width="2"/>')
        for (x, y), r in zip(pts, c["rows"]):
            # CI whisker
            lo, hi = py(float(r["online_ci_lo"])), py(float(r["online_ci_hi"]))
            s.append(f'<line x1="{x:.1f}" y1="{lo:.1f}" x2="{x:.1f}" '
                     f'y2="{hi:.1f}" stroke="{col}" stroke-width="1"/>')
            s.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="{col}"/>')

    # legend
    lx = W - PADR + 14
    s.append(f'<text x="{lx}" y="{PADT+6}" font-size="12" font-weight="bold" '
             f'fill="#222">curves (n)</text>')
    for i, c in enumerate(d["curves"]):
        col = COLORS[i % len(COLORS)]
        yy = PADT + 26 + i * 20
        s.append(f'<circle cx="{lx+6}" cy="{yy-4}" r="3.5" fill="{col}"/>')
        s.append(f'<text x="{lx+16}" y="{yy}" font-size="11" fill="#333">'
                 f'{c["n"]}</text>')
    yb = PADT + 26 + len(d["curves"]) * 20 + 14
    s.append(f'<line x1="{lx}" y1="{yb-4}" x2="{lx+12}" y2="{yb-4}" '
             f'stroke="#555" stroke-dasharray="4 3"/>')
    s.append(f'<text x="{lx+16}" y="{yb}" font-size="11" fill="#333">'
             f'sqrt(n) floor</text>')
    s.append(f'<text x="{lx}" y="{yb+26}" font-size="10.5" fill="#666">'
             f'A falls below the floor</text>')
    s.append(f'<text x="{lx}" y="{yb+40}" font-size="10.5" fill="#666">'
             f'only once P exceeds ~sqrt(n);</text>')
    s.append(f'<text x="{lx}" y="{yb+54}" font-size="10.5" fill="#666">'
             f'whiskers are 95% bootstrap CI.</text>')
    s.append("</svg>")
    return "\n".join(s)


def pdf(d):
    try:
        from reportlab.lib import colors
        from reportlab.lib.pagesizes import letter
        from reportlab.lib.styles import getSampleStyleSheet
        from reportlab.platypus import Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle
    except ImportError:
        print("reportlab not installed: skipping report.pdf (report.svg still written)")
        return
    styles = getSampleStyleSheet()
    doc = SimpleDocTemplate(str(HERE / "report.pdf"), pagesize=letter)
    story = [
        Paragraph("Distinguished-point precomputation time\u2013memory tradeoff (toy)", styles["Title"]),
        Paragraph(
            f"van Oorschot\u2013Wiener distinguished-point collision search on "
            f"{len(d['curves'])} generic prime-order toy curves (n ~ 2^{d['bits']}, "
            f"DP rate 2^-{d['dp_bits']}), {d['targets_per_row']} planted targets per row, "
            f"every solve verified [d]G==Q (all_verified={d['all_verified']}). Online cost A "
            f"is total group operations per target; the baseline is a matched DP rho (empty "
            f"table) at the sqrt(pi n/2) floor. 95% bootstrap CIs.",
            styles["BodyText"],
        ),
        Paragraph(
            "<b>Reading:</b> the sqrt(n) floor is real (a table with P &lt; sqrt(n) barely "
            "helps); large precomputation drives A to ~2% of the floor (34\u201361x vs matched "
            "rho); a same-size <i>sterile</i> table gives no speedup (control stays at the "
            "floor). Honest limit: A*P/n is not scale-invariant at toy size (sub-linear "
            "returns at large P) \u2014 the measured relationship is reported, the idealized "
            "A*P=n law is not claimed.",
            styles["BodyText"],
        ),
        Spacer(1, 10),
    ]
    head = ["n", "sqrt(n) floor", "P (offline)", "W (DPs)", "A (online)", "A/floor",
            "speedup", "ctrl/floor"]
    data = [head]
    for c in d["curves"]:
        fl = float(c["sqrt_floor"])
        for r in c["rows"]:
            a = float(r["online_mean"])
            data.append([
                str(c["n"]), f"{fl:.0f}", str(r["precompute_steps"]), str(r["table_size"]),
                f"{a:.1f}", f"{a/fl:.3f}", f"{r['speedup_vs_matched_rho']}x",
                f"{float(r['control_mean'])/fl:.2f}",
            ])
    t = Table(data, hAlign="LEFT")
    t.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#2f6f9f")),
        ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
        ("GRID", (0, 0), (-1, -1), 0.5, colors.grey),
        ("FONTSIZE", (0, 0), (-1, -1), 7.5),
        ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f2f4f8")]),
    ]))
    story.append(t)
    doc.build(story)


def main():
    d = json.loads(DATA.read_text())
    summary(d)
    out = HERE / "report.svg"
    out.write_text(svg(d))
    print(f"\nwrote {out}")
    pdf(d)
    if (HERE / "report.pdf").exists():
        print(f"wrote {HERE / 'report.pdf'}")


if __name__ == "__main__":
    main()
