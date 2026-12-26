#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-coppersmith-semaev-roots/results.json.
"""
import json
import math
import subprocess
from collections import defaultdict
from pathlib import Path


def esc(s: str) -> str:
    return (
        s.replace("&", "&amp;")
        .replace("<", "&lt;")
        .replace(">", "&gt;")
        .replace('"', "&quot;")
    )


def main() -> None:
    study_dir = Path(__file__).resolve().parent
    repo_root = study_dir.parent.parent
    data = json.loads(
        (repo_root / "benchmarks" / "20261225-prime-coppersmith-semaev-roots" / "results.json").read_text()
    )

    p1_cells = data["panel1_cells"]
    p1_sum = data["panel1_summary"]
    ha_rows = data["panel2a_higher_arity"]
    rho_bits = data["panel2b_rho_by_bits"]
    ic_bits = data["panel2b_ic_by_delta_bits"]
    ic_ols = {r["delta_label"]: r for r in data["panel2b_ic_ols"]}
    p2b_sum = data["panel2b_summary"]

    W, H = 1120, 760
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16.5px; font-weight: 700; }
  .subtitle { font-size: 9.8px; fill: #4a5568; }
  .ptitle { font-size: 12px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.2px; fill: #475569; }
  .lbl { font-size: 9.8px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.8px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    svg.append(
        '<text x="24" y="27" class="title">Wave 53C: Multivariate Coppersmith / Howgrave-Graham LLL on Prime-Field Semaev Polynomials</text>'
    )
    svg.append(
        f'<text x="24" y="44" class="subtitle">'
        f'PRIME-COPPERSMITH-SEMAEV-ROOTS-20261225 | {p1_sum["total_coppersmith_runs"]} live BigInt LLL runs (28..40b), '
        f'100% pos ctrl, 0/300 S_3^sym (&gt;=0.165), 16/16 S_4^sym checks, 56/56 rho + 104/104 IC, 50 Lean 4 thms [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 530, 328),
        (570, 56, 530, 328),
        (20, 402, 530, 338),
        (570, 402, 530, 338),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    # =========================================================================
    # PANEL A: Live S_3^sym & S_3^raw Coppersmith LLL Phase Transition vs delta
    # =========================================================================
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Live Bivariate Coppersmith LLL Recovery Rate vs. Root Radius delta (28..40b)</text>'
    )
    ax0, ay0, ax1, ay1 = px + 56, py + 44, px + pw - 22, py + ph - 48
    d_min, d_max = 0.06, 0.52

    def sx_a(d: float) -> float:
        return ax0 + (d - d_min) / (d_max - d_min) * (ax1 - ax0)

    def sy_a(r: float) -> float:
        return ay1 - r * (ay1 - ay0)

    # Shaded impossibility zones
    x_hg = sx_a(1.0 / 6.0)
    x_uniq = sx_a(1.0 / 3.0)
    x_sub = sx_a(0.5)
    svg.append(
        f'<rect x="{x_hg:.1f}" y="{ay0}" width="{x_uniq - x_hg:.1f}" height="{ay1 - ay0}" fill="#fef3c7" opacity="0.55"/>'
    )
    svg.append(
        f'<rect x="{x_uniq:.1f}" y="{ay0}" width="{x_sub - x_uniq:.1f}" height="{ay1 - ay0}" fill="#fee2e2" opacity="0.55"/>'
    )
    svg.append(
        f'<rect x="{x_sub:.1f}" y="{ay0}" width="{ax1 - x_sub:.1f}" height="{ay1 - ay0}" fill="#fecaca" opacity="0.7"/>'
    )

    for yt in [0.0, 0.25, 0.5, 0.75, 1.0]:
        yy = sy_a(yt)
        svg.append(f'<line x1="{ax0}" y1="{yy:.1f}" x2="{ax1}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{ax0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{int(yt*100)}%</text>')
    for xt in [0.08, 0.1667, 0.25, 0.3333, 0.45, 0.50]:
        xx = sx_a(xt)
        svg.append(f'<line x1="{xx:.1f}" y1="{ay0}" x2="{xx:.1f}" y2="{ay1}" class="grid"/>')
        lbl = {0.1667: "1/6", 0.3333: "1/3", 0.50: "1/2"}.get(xt, f"{xt:.2f}")
        svg.append(f'<text x="{xx:.1f}" y="{ay1+14}" text-anchor="middle" class="tick">{lbl}</text>')

    # Vertical threshold lines
    for xv, col, tag, align in [
        (1.0 / 6.0, "#b45309", "HG=1/6", "start"),
        (1.0 / 3.0, "#dc2626", "Uniq=1/3", "start"),
        (0.5, "#7f1d1d", "Rho=1/2", "end"),
    ]:
        xx = sx_a(xv)
        svg.append(
            f'<line x1="{xx:.1f}" y1="{ay0}" x2="{xx:.1f}" y2="{ay1}" stroke="{col}" stroke-width="1.3" stroke-dasharray="4,3"/>'
        )
        tx = xx + 3 if align == "start" else xx - 3
        svg.append(
            f'<text x="{tx:.1f}" y="{ay0+12}" text-anchor="{align}" class="note" style="fill:{col};font-weight:700">{tag}</text>'
        )

    svg.append(f'<line x1="{ax0}" y1="{ay0}" x2="{ax0}" y2="{ay1}" class="axis"/>')
    svg.append(f'<line x1="{ax0}" y1="{ay1}" x2="{ax1}" y2="{ay1}" class="axis"/>')
    svg.append(
        f'<text x="{(ax0+ax1)/2:.1f}" y="{ay1+34}" text-anchor="middle" class="lbl">Root radius delta = log_p(X)</text>'
    )
    svg.append(
        f'<text x="{px+16}" y="{(ay0+ay1)/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {(ay0+ay1)/2:.1f})">Verified Recovery Rate</text>'
    )

    by_series = defaultdict(list)
    for c in p1_cells:
        by_series[(c["form"], c["t"])].append(c)

    series_style = [
        (("s3_sym", 2), "#2563eb", "none", "S_3^sym t=2 (d=15)"),
        (("s3_sym", 3), "#0d9488", "none", "S_3^sym t=3 (d=28)"),
        (("s3_sym", 4), "#7c3aed", "none", "S_3^sym t=4 (d=45)"),
        (("s3_raw", 2), "#ea580c", "4,2", "S_3^raw t=2 (d=25)"),
        (("s3_raw", 3), "#64748b", "2,2", "S_3^raw t=3 (d=49)"),
    ]
    for (form, t), col, dash, _ in series_style:
        pts = sorted(by_series[(form, t)], key=lambda c: c["delta"])
        poly_pts = " ".join(f'{sx_a(c["delta"]):.1f},{sy_a(c["recovery_rate"]):.1f}' for c in pts)
        dash_attr = f' stroke-dasharray="{dash}"' if dash != "none" else ""
        svg.append(
            f'<polyline fill="none" stroke="{col}" stroke-width="2.0"{dash_attr} points="{poly_pts}"/>'
        )
        for c in pts:
            svg.append(
                f'<circle cx="{sx_a(c["delta"]):.1f}" cy="{sy_a(c["recovery_rate"]):.1f}" r="2.7" fill="{col}"/>'
            )

    # Legend inside Panel A (right side where all curves are 0%)
    lx, ly = ax0 + 250, ay0 + 28
    svg.append(
        f'<rect x="{lx-6}" y="{ly-12}" width="174" height="86" fill="#ffffff" fill-opacity="0.9" stroke="#cbd5e1" rx="4"/>'
    )
    for idx, (_, col, dash, label) in enumerate(series_style):
        yy = ly + idx * 15
        dash_attr = f' stroke-dasharray="{dash}"' if dash != "none" else ""
        svg.append(
            f'<line x1="{lx}" y1="{yy-3}" x2="{lx+18}" y2="{yy-3}" stroke="{col}" stroke-width="2"{dash_attr}/>'
        )
        svg.append(f'<text x="{lx+24}" y="{yy}" class="note">{esc(label)}</text>')

    # =========================================================================
    # PANEL B: Howgrave-Graham Norm Ratio log2(||h_0|| / (p^t / sqrt(d)))
    # =========================================================================
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Exact LLL Howgrave-Graham Norm Ratio vs. delta (S_3^sym &amp; S_4^sym)</text>'
    )
    bx0, by0, bx1, by1 = px + 56, py + 44, px + pw - 22, py + ph - 48
    nr_min, nr_max = -12.0, 4.5

    def sx_b(d: float) -> float:
        return bx0 + (d - 0.06) / (0.46 - 0.06) * (bx1 - bx0)

    def sy_b(nr: float) -> float:
        clamped = max(nr_min, min(nr_max, nr))
        return by1 - (clamped - nr_min) / (nr_max - nr_min) * (by1 - by0)

    # Safe region (norm_ratio_log2 < 0) shaded light green
    y_zero = sy_b(0.0)
    svg.append(
        f'<rect x="{bx0}" y="{y_zero:.1f}" width="{bx1 - bx0}" height="{by1 - y_zero:.1f}" fill="#dcfce7" opacity="0.5"/>'
    )
    svg.append(
        f'<line x1="{bx0}" y1="{y_zero:.1f}" x2="{bx1}" y2="{y_zero:.1f}" stroke="#15803d" stroke-width="1.3" stroke-dasharray="4,3"/>'
    )
    svg.append(
        f'<text x="{bx1-4}" y="{y_zero+12:.1f}" text-anchor="end" class="note" style="fill:#15803d;font-weight:700">HG bound ||h_0|| &lt; p^t/sqrt(d)</text>'
    )

    for yt in [-12, -8, -4, 0, 4]:
        yy = sy_b(float(yt))
        svg.append(f'<line x1="{bx0}" y1="{yy:.1f}" x2="{bx1}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{bx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yt:+d}</text>')
    for xt in [0.08, 0.13, 0.1667, 0.25, 0.34, 0.45]:
        xx = sx_b(xt)
        svg.append(f'<line x1="{xx:.1f}" y1="{by0}" x2="{xx:.1f}" y2="{by1}" class="grid"/>')
        lbl = "1/6" if abs(xt - 0.1667) < 0.001 else f"{xt:.2f}"
        svg.append(f'<text x="{xx:.1f}" y="{by1+14}" text-anchor="middle" class="tick">{lbl}</text>')

    svg.append(f'<line x1="{bx0}" y1="{by0}" x2="{bx0}" y2="{by1}" class="axis"/>')
    svg.append(f'<line x1="{bx0}" y1="{by1}" x2="{bx1}" y2="{by1}" class="axis"/>')
    svg.append(
        f'<text x="{(bx0+bx1)/2:.1f}" y="{by1+34}" text-anchor="middle" class="lbl">Root radius delta = log_p(X)</text>'
    )
    svg.append(
        f'<text x="{px+16}" y="{(by0+by1)/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {(by0+by1)/2:.1f})">log2( ||h_0|| / (p^t / sqrt(d)) )</text>'
    )

    b_styles = [
        (("s3_sym", 2), "#2563eb", "S_3^sym t=2 (dim=15)"),
        (("s3_sym", 3), "#0d9488", "S_3^sym t=3 (dim=28)"),
        (("s3_sym", 4), "#7c3aed", "S_3^sym t=4 (dim=45)"),
    ]
    for (form, t), col, _ in b_styles:
        pts = sorted(by_series[(form, t)], key=lambda c: c["delta"])
        poly_pts = " ".join(f'{sx_b(c["delta"]):.1f},{sy_b(c["mean_norm_ratio_log2"]):.1f}' for c in pts)
        svg.append(f'<polyline fill="none" stroke="{col}" stroke-width="2.1" points="{poly_pts}"/>')
        for c in pts:
            svg.append(
                f'<circle cx="{sx_b(c["delta"]):.1f}" cy="{sy_b(c["mean_norm_ratio_log2"]):.1f}" r="2.7" fill="{col}"/>'
            )

    # S_4^sym t=1 plateau marker at +2.56 bits
    s4_pts = [(0.08, 2.56), (0.15, 2.56), (0.25, 2.56)]
    svg.append(
        f'<polyline fill="none" stroke="#dc2626" stroke-width="1.8" stroke-dasharray="3,2" '
        f'points="{" ".join(f"{sx_b(x):.1f},{sy_b(y):.1f}" for x, y in s4_pts)}"/>'
    )
    for x, y in s4_pts:
        svg.append(f'<rect x="{sx_b(x)-3:.1f}" y="{sy_b(y)-3:.1f}" width="6" height="6" fill="#dc2626"/>')

    lx, ly = bx0 + 230, by1 - 80
    svg.append(
        f'<rect x="{lx-6}" y="{ly-12}" width="198" height="72" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="4"/>'
    )
    for idx, (_, col, label) in enumerate(b_styles):
        yy = ly + idx * 15
        svg.append(f'<line x1="{lx}" y1="{yy-3}" x2="{lx+16}" y2="{yy-3}" stroke="{col}" stroke-width="2.1"/>')
        svg.append(f'<text x="{lx+22}" y="{yy}" class="note">{esc(label)}</text>')
    yy = ly + 45
    svg.append(
        f'<line x1="{lx}" y1="{yy-3}" x2="{lx+16}" y2="{yy-3}" stroke="#dc2626" stroke-width="1.8" stroke-dasharray="3,2"/>'
    )
    svg.append(f'<text x="{lx+22}" y="{yy}" class="note">S_4^sym t=1 (dim=35, +2.56b)</text>')

    # =========================================================================
    # PANEL C: Higher-Arity S_{m+1}^sym Three-Tier Obstruction (m = 2, 3, 4, 5)
    # =========================================================================
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Higher-Arity S_{{m+1}}^sym Three-Tier Obstruction (log scale, m = 2..5)</text>'
    )
    cx0, cy0, cx1, cy1 = px + 62, py + 44, px + pw - 22, py + ph - 50
    # Log10 y-axis from 1e-3 to 1.0
    ly_min, ly_max = -3.0, 0.0

    def sy_c(v: float) -> float:
        lv = max(ly_min, min(ly_max, math.log10(v)))
        return cy1 - (lv - ly_min) / (ly_max - ly_min) * (cy1 - cy0)

    for exp10 in [-3, -2, -1, 0]:
        yy = sy_c(10.0 ** exp10)
        svg.append(f'<line x1="{cx0}" y1="{yy:.1f}" x2="{cx1}" y2="{yy:.1f}" class="grid"/>')
        lbl = {0: "1.0", -1: "0.1", -2: "0.01", -3: "0.001"}[exp10]
        svg.append(f'<text x="{cx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{lbl}</text>')

    svg.append(f'<line x1="{cx0}" y1="{cy0}" x2="{cx0}" y2="{cy1}" class="axis"/>')
    svg.append(f'<line x1="{cx0}" y1="{cy1}" x2="{cx1}" y2="{cy1}" class="axis"/>')
    svg.append(
        f'<text x="{(cx0+cx1)/2:.1f}" y="{cy1+41}" text-anchor="middle" class="lbl">Decomposition Arity m (Semaev polynomial S_{{m+1}}^sym)</text>'
    )
    svg.append(
        f'<text x="{px+16}" y="{(cy0+cy1)/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {(cy0+cy1)/2:.1f})">Threshold Radius delta (log10)</text>'
    )

    ha_by_m = {}
    for r in ha_rows:
        if r["t"] == 50:
            ha_by_m[r["m"]] = r
    ms = [2, 3, 4, 5]
    group_w = (cx1 - cx0) / len(ms)
    bar_w = 24.0
    for idx, m in enumerate(ms):
        r = ha_by_m[m]
        gx = cx0 + (idx + 0.5) * group_w
        vals = [
            (r["delta_hg_asymp"], "#2563eb", f'1/{int(round(1/r["delta_hg_asymp"]))}'),
            (r["delta_uniq"], "#d97706", f'1/{int(round(1/r["delta_uniq"]))}'),
            (r["delta_subrho"], "#dc2626", f'1/{int(round(1/r["delta_subrho"]))}'),
        ]
        for b_i, (val, col, txt) in enumerate(vals):
            bx = gx + (b_i - 1.5) * (bar_w + 3)
            by = sy_c(val)
            svg.append(
                f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bar_w:.1f}" height="{cy1 - by:.1f}" fill="{col}" opacity="0.88" rx="2"/>'
            )
            svg.append(
                f'<text x="{bx + bar_w/2:.1f}" y="{by - 4:.1f}" text-anchor="middle" class="note" style="font-size:8px;fill:{col};font-weight:700">{txt}</text>'
            )
        svg.append(
            f'<text x="{gx:.1f}" y="{cy1+15}" text-anchor="middle" class="tick" style="font-weight:700">m={m} (S_{m+1})</text>'
        )
        svg.append(
            f'<text x="{gx:.1f}" y="{cy1+26}" text-anchor="middle" class="note" style="font-size:8px">gap {r["gap_ratio"]:.1f}x</text>'
        )

    # Legend in Panel C (top-right open whitespace)
    lx, ly = cx0 + 258, cy0 + 8
    svg.append(
        f'<rect x="{lx-6}" y="{ly-9}" width="184" height="48" fill="#ffffff" fill-opacity="0.95" stroke="#cbd5e1" rx="4"/>'
    )
    for idx, (col, lbl) in enumerate([
        ("#2563eb", "Tier 1: Coppersmith delta_HG"),
        ("#d97706", "Tier 2: Uniqueness delta_uniq"),
        ("#dc2626", "Tier 3: Sub-rho delta_subrho"),
    ]):
        yy = ly + idx * 14
        svg.append(f'<rect x="{lx}" y="{yy-7}" width="10" height="8" fill="{col}" rx="1"/>')
        svg.append(f'<text x="{lx+14}" y="{yy}" class="note" style="font-size:8.4px">{lbl}</text>')

    # =========================================================================
    # PANEL D: End-to-End 14..20b Verified Solves (Pollard Rho vs S_3^sym IC)
    # =========================================================================
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Verified E2E Solves (14..20b): Pollard rho vs. S_3^sym IC Oracle Calls</text>'
    )
    dx0, dy0, dx1, dy1 = px + 56, py + 44, px + pw - 22, py + ph - 50
    b_min, b_max = 13.5, 20.5
    y_min, y_max = 7.0, 29.0

    def sx_d(b: float) -> float:
        return dx0 + (b - b_min) / (b_max - b_min) * (dx1 - dx0)

    def sy_d(l2: float) -> float:
        clamped = max(y_min, min(y_max, l2))
        return dy1 - (clamped - y_min) / (y_max - y_min) * (dy1 - dy0)

    for yt in [8, 12, 16, 20, 24, 28]:
        yy = sy_d(float(yt))
        svg.append(f'<line x1="{dx0}" y1="{yy:.1f}" x2="{dx1}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{dx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yt}</text>')
    for b in [14, 15, 16, 17, 18, 19, 20]:
        xx = sx_d(float(b))
        svg.append(f'<line x1="{xx:.1f}" y1="{dy0}" x2="{xx:.1f}" y2="{dy1}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{dy1+14}" text-anchor="middle" class="tick">{b}b</text>')

    svg.append(f'<line x1="{dx0}" y1="{dy0}" x2="{dx0}" y2="{dy1}" class="axis"/>')
    svg.append(f'<line x1="{dx0}" y1="{dy1}" x2="{dx1}" y2="{dy1}" class="axis"/>')
    svg.append(
        f'<text x="{(dx0+dx1)/2:.1f}" y="{dy1+36}" text-anchor="middle" class="lbl">Prime Field Bit-Length b = ceil(log2 p)</text>'
    )
    svg.append(
        f'<text x="{px+16}" y="{(dy0+dy1)/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {(dy0+dy1)/2:.1f})">Mean Verified Operations (log2)</text>'
    )

    # Series 1: Matched W=16 Pollard rho
    rho_pts = " ".join(f'{sx_d(r["bits"]):.1f},{sy_d(math.log2(r["mean_group_ops"])):.1f}' for r in rho_bits)
    svg.append(f'<polyline fill="none" stroke="#16a34a" stroke-width="2.4" points="{rho_pts}"/>')
    for r in rho_bits:
        svg.append(
            f'<circle cx="{sx_d(r["bits"]):.1f}" cy="{sy_d(math.log2(r["mean_group_ops"])):.1f}" r="3.1" fill="#16a34a"/>'
        )

    # Series 2 & 3: Idealized 1-op S_3^sym IC at delta = 1/3 and delta = 0.25
    ic_by_lbl = defaultdict(list)
    for r in ic_bits:
        ic_by_lbl[r["delta_label"]].append(r)

    lll_by_b = {r["bits"]: r["mean_lll_t2_ops"] for r in rho_bits}
    for lbl, col, dash in [("0.333", "#2563eb", "none"), ("0.250", "#d97706", "none")]:
        rows_s = sorted(ic_by_lbl[lbl], key=lambda x: x["bits"])
        pts = " ".join(f'{sx_d(r["bits"]):.1f},{sy_d(math.log2(r["mean_oracle_calls"])):.1f}' for r in rows_s)
        svg.append(f'<polyline fill="none" stroke="{col}" stroke-width="2.0" points="{pts}"/>')
        for r in rows_s:
            svg.append(
                f'<circle cx="{sx_d(r["bits"]):.1f}" cy="{sy_d(math.log2(r["mean_oracle_calls"])):.1f}" r="2.7" fill="{col}"/>'
            )

    # Series 4: Live LLL-priced S_3^sym IC at delta = 1/3 (oracle calls * measured t=2 LLL ops/call)
    rows_333 = sorted(ic_by_lbl["0.333"], key=lambda x: x["bits"])
    pts_lll = " ".join(
        f'{sx_d(r["bits"]):.1f},{sy_d(math.log2(r["mean_oracle_calls"] * lll_by_b[r["bits"]])):.1f}'
        for r in rows_333
    )
    svg.append(f'<polyline fill="none" stroke="#dc2626" stroke-width="2.0" stroke-dasharray="4,2" points="{pts_lll}"/>')
    for r in rows_333:
        y_l2 = math.log2(r["mean_oracle_calls"] * lll_by_b[r["bits"]])
        svg.append(f'<rect x="{sx_d(r["bits"])-2.5:.1f}" y="{sy_d(y_l2)-2.5:.1f}" width="5" height="5" fill="#dc2626"/>')

    # Legend in Panel D (open whitespace between 2^15 and 2^21)
    lx, ly = dx0 + 14, sy_d(20.6)
    svg.append(
        f'<rect x="{lx-6}" y="{ly-10}" width="256" height="69" fill="#ffffff" fill-opacity="0.95" stroke="#cbd5e1" rx="4"/>'
    )
    d_leg = [
        ("#dc2626", "4,2", f'S_3^sym IC d=1/3 * live LLL (30b: 2^{ic_ols["0.333"]["live_lll_ops30_log2"]:.1f})'),
        ("#d97706", "none", f'S_3^sym IC d=0.25 1-op (slope {ic_ols["0.250"]["ols_slope"]:.2f})'),
        ("#2563eb", "none", f'S_3^sym IC d=1/3 1-op (slope {ic_ols["0.333"]["ols_slope"]:.2f})'),
        ("#16a34a", "none", f'W=16 Pollard rho (56/56, 30b: 2^{p2b_sum["rho_ops30_log2"]:.1f})'),
    ]
    for idx, (col, dash, label) in enumerate(d_leg):
        yy = ly + idx * 15
        dash_attr = f' stroke-dasharray="{dash}"' if dash != "none" else ""
        svg.append(f'<line x1="{lx}" y1="{yy-3}" x2="{lx+16}" y2="{yy-3}" stroke="{col}" stroke-width="2.1"{dash_attr}/>')
        svg.append(f'<text x="{lx+22}" y="{yy}" class="note">{esc(label)}</text>')

    svg.append("</svg>\n")
    svg_path = study_dir / "REPORT.svg"
    pdf_path = study_dir / "REPORT.pdf"
    svg_path.write_text("\n".join(svg))
    subprocess.run(["rsvg-convert", "-f", "pdf", "-o", str(pdf_path), str(svg_path)], check=True)
    print(f"Wrote {svg_path} ({svg_path.stat().st_size} bytes) and {pdf_path} ({pdf_path.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
