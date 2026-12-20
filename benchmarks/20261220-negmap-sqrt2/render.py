#!/usr/bin/env python3
"""Render report.pdf and confirm.svg for the negmap-sqrt2 bench record.

Non-arithmetic glue around already-produced rows (AGENTS.md "Rust first",
exception 3): it only aggregates and draws data/raw.jsonl, computing no
cryptographic quantity. Run from the entry directory:

    python3 render.py
"""
import json
import math
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
RAW = HERE / "data" / "raw.jsonl"
SQRT2 = math.sqrt(2.0)


def aggregate():
    by_bits = {}
    for line in RAW.read_text().splitlines():
        if not line.strip():
            continue
        r = json.loads(line)
        b = by_bits.setdefault(r["bits"], {"base": 0, "neg": 0, "rst": 0, "sb": 0.0, "sn": 0.0, "n": 0})
        sqrt_n = math.sqrt(r["n"])
        b["base"] += r["base_ops"]
        b["neg"] += r["neg_ops"]
        b["rst"] += r["neg_restarts"]
        b["sb"] += r["base_ops"] / sqrt_n
        b["sn"] += r["neg_ops"] / sqrt_n
        b["n"] += 1
    rows = []
    for bits in sorted(by_bits):
        d = by_bits[bits]
        # Aggregate consistently in the S unit: S is defined per instance as
        # ops/sqrt(n_i), so the pooled figure is the MEAN of per-instance S
        # (each normalised by its own order), and the speedup is the ratio of
        # those means. A sum-based ratio (Σops_base/Σops_neg) is a different,
        # order-weighted quantity and would not match the S columns.
        s_base = d["sb"] / d["n"]
        s_neg = d["sn"] / d["n"]
        speedup = s_base / s_neg
        rows.append({
            "bits": bits,
            "s_base": s_base,
            "s_neg": s_neg,
            "ratio": s_neg / s_base,
            "speedup": speedup,
            "pct_sqrt2": 100.0 * speedup / SQRT2,
            "restarts": d["rst"],
            "n": d["n"],
        })
    return rows


def svg(rows):
    w, h = 640, 80 + 46 * len(rows)
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" font-family="sans-serif">']
    out.append(f'<rect width="{w}" height="{h}" fill="#ffffff"/>')
    out.append('<text x="20" y="30" font-size="16" font-weight="bold">Negation-map rho: % of the sqrt(2) ceiling kept</text>')
    x0, bw = 220, 360
    for i, r in enumerate(rows):
        y = 60 + 46 * i
        out.append(f'<text x="20" y="{y+16}" font-size="13">{r["bits"]}-bit  speedup {r["speedup"]:.3f}x</text>')
        out.append(f'<rect x="{x0}" y="{y}" width="{bw}" height="22" fill="#e8e8ef"/>')
        fw = bw * min(r["pct_sqrt2"], 100.0) / 100.0
        out.append(f'<rect x="{x0}" y="{y}" width="{fw:.1f}" height="22" fill="#4c6ef5"/>')
        out.append(f'<line x1="{x0+bw}" y1="{y-3}" x2="{x0+bw}" y2="{y+25}" stroke="#c03030" stroke-width="2"/>')
        out.append(f'<text x="{x0+bw+6}" y="{y+16}" font-size="12" fill="#c03030">full sqrt2</text>')
        out.append(f'<text x="{x0+6}" y="{y+16}" font-size="12" fill="#ffffff">{r["pct_sqrt2"]:.1f}%</text>')
    out.append('</svg>')
    (HERE / "confirm.svg").write_text("\n".join(out))


def pdf(rows):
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
            "Pure Pollard rho (residual_walk::negation_rho_ops, full-table collision "
            "detection, r=32) on generic prime-order curves, fold off vs on, 64 instances "
            "per size, every solve recovering the planted d. Unit S = group operations / \u221aN. "
            "A full \u221a2 would give speedup 1.4142; the gap is the fruitless-cycle restarts, "
            "which fall only on the negation arm.",
            styles["BodyText"],
        ),
        Spacer(1, 12),
    ]
    data = [["bits", "S_base", "S_neg", "ratio", "speedup", "% of \u221a2", "neg restarts (base 0)"]]
    for r in rows:
        data.append([
            str(r["bits"]), f'{r["s_base"]:.4f}', f'{r["s_neg"]:.4f}',
            f'{r["ratio"]:.4f}', f'{r["speedup"]:.4f}', f'{r["pct_sqrt2"]:.1f}', str(r["restarts"]),
        ])
    t = Table(data, hAlign="LEFT")
    t.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#4c6ef5")),
        ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
        ("GRID", (0, 0), (-1, -1), 0.5, colors.grey),
        ("FONTSIZE", (0, 0), (-1, -1), 9),
        ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f2f2f7")]),
    ]))
    story.append(t)
    doc.build(story)


def main():
    rows = aggregate()
    svg(rows)
    pdf(rows)
    print("wrote report.pdf and confirm.svg for", len(rows), "sizes")


if __name__ == "__main__":
    main()
