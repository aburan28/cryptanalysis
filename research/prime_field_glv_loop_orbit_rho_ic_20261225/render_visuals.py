#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-glv-loop-orbit-rho-ic/results.json.
"""
import json
import math
import subprocess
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
        (repo_root / "benchmarks" / "20261225-prime-glv-loop-orbit-rho-ic" / "results.json").read_text()
    )

    p1_rows = data["panel1_rows"]
    p1_sum = data["panel1_summary"]
    p2a_rows = data["panel2a_rows"]
    p2a_sum = data["panel2a_summary"]
    p2b_glv = data["panel2b_glv_rows"]
    p2b_am3 = data["panel2b_am3_rows"]
    p2b_sum = data["panel2b_summary"]

    W, H = 1140, 770
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16.5px; font-weight: 700; }
  .subtitle { font-size: 10px; fill: #4a5568; }
  .ptitle { font-size: 12px; font-weight: 700; fill: #0f172a; }
  .lbl { font-size: 10px; fill: #334155; }
  .tick { font-size: 9px; fill: #475569; }
  .note { font-size: 9px; fill: #1e293b; }
  .grid { stroke: #e2e8f0; stroke-width: 1; }
  .axis { stroke: #64748b; stroke-width: 1.2; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#ffffff"/>')

    # Header
    svg.append(
        '<text x="24" y="28" class="title">Wave 56D: Non-Unit Endomorphism Orbit Explosion, GLV-2 Positive Control, Incremental IC, &amp; a=-3 Routing</text>'
    )
    svg.append(
        f'<text x="24" y="45" class="subtitle">PRIME-GLV-LOOP-ORBIT-RHO-IC-20261225 | 32 prime-order curves (14..24b), 49,152 GLV-2 k*P parity checks, 432/432 verified cold ECDLP solves, 53 Lean 4 theorems (0 sorry) [pcc:unverified]</text>'
    )

    def draw_panel_box(px: int, py: int, pw: int, ph: int, title: str):
        svg.append(
            f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="6" fill="#f8fafc" stroke="#cbd5e1" stroke-width="1"/>'
        )
        svg.append(f'<text x="{px+12}" y="{py+20}" class="ptitle">{esc(title)}</text>')

    # =========================================================================
    # Panel A (Top-Left): Unit vs Non-Unit ord_N(lambda) / sqrt(N) across 14..24b
    # =========================================================================
    px, py, pw, ph = 24, 60, 540, 330
    draw_panel_box(
        px,
        py,
        pw,
        ph,
        f"A. Unit vs Non-Unit Orbit Ratio ord_N(lam)/sqrt(N) (slope = +{p1_sum['nonunit_ord_ratio_log_slope']:.3f})",
    )
    gx0, gy0, gw, gh = px + 58, py + 38, pw - 78, ph - 82
    svg.append(f'<rect x="{gx0}" y="{gy0}" width="{gw}" height="{gh}" fill="#ffffff" stroke="#cbd5e1"/>')

    # Y axis: log10(ord / sqrt(N)) from -3.5 to +4.0
    ymin, ymax = -3.5, 4.0
    xmin, xmax = 13.5, 24.5

    def ax_x(b: float) -> float:
        return gx0 + (b - xmin) / (xmax - xmin) * gw

    def ax_y(ly: float) -> float:
        return gy0 + gh - (ly - ymin) / (ymax - ymin) * gh

    for lv in [-3, -2, -1, 0, 1, 2, 3, 4]:
        yy = ax_y(lv)
        stroke = "#dc2626" if lv == 0 else "#e2e8f0"
        dash = ' stroke-dasharray="5,3"' if lv == 0 else ""
        w_l = "1.5" if lv == 0 else "1"
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="{stroke}" stroke-width="{w_l}"{dash}/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">10^{lv}</text>')
    for b in [14, 16, 18, 20, 22, 24]:
        xx = ax_x(b)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{b}b</text>')

    # Threshold label
    y_thresh = ax_y(0.0)
    svg.append(f'<text x="{gx0+gw-4}" y="{y_thresh-4:.1f}" text-anchor="end" class="tick" fill="#dc2626">Birthday floor ord_N = sqrt(N)</text>')

    fam_colors = {
        "j0": "#2563eb",
        "j1728": "#7c3aed",
        "small_cm": "#d97706",
        "generic_velu_loop": "#dc2626",
    }
    fam_jitter = {"j0": -0.22, "j1728": -0.07, "small_cm": 0.07, "generic_velu_loop": 0.22}

    for r in p1_rows:
        xx = ax_x(r["bits"] + fam_jitter[r["family"]])
        ly = math.log10(max(r["ord_over_sqrt_n"], 1e-4))
        yy = ax_y(ly)
        if r["is_unit"]:
            svg.append(
                f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.0" fill="#059669" fill-opacity="0.75" stroke="#065f46" stroke-width="0.6"/>'
            )
        else:
            col = fam_colors[r["family"]]
            svg.append(
                f'<rect x="{xx-3.2:.1f}" y="{yy-3.2:.1f}" width="6.4" height="6.4" fill="{col}" fill-opacity="0.82" stroke="#0f172a" stroke-width="0.5"/>'
            )

    # Legend A
    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="218" height="72" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    items_a = [
        ("#059669", "circle", "Units (-1, omega, zeta6, i): 56/56 <= 6"),
        ("#2563eb", "rect", "j=0 non-units (1-w, 2-w): 16/16 > sqrt(N)"),
        ("#7c3aed", "rect", "j=1728 non-units (1+i, 2+i): 16/16 > sqrt(N)"),
        ("#d97706", "rect", "Small-CM D=-7,-8,-11,-19: 8/8 > sqrt(N)"),
        ("#dc2626", "rect", "Generic Velu 5^L loops: 8/8 > sqrt(N)"),
    ]
    for idx, (col, shape, text) in enumerate(items_a):
        ly = gy0 + 18 + idx * 13
        if shape == "circle":
            svg.append(f'<circle cx="{gx0+17}" cy="{ly-3}" r="3.2" fill="{col}"/>')
        else:
            svg.append(f'<rect x="{gx0+14}" y="{ly-6}" width="6.2" height="6.2" fill="{col}"/>')
        svg.append(f'<text x="{gx0+25}" y="{ly}" class="note">{esc(text)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Subgroup prime bit-length b</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">ord_N(lambda) / sqrt(N)</text>'
    )

    # =========================================================================
    # Panel B (Top-Right): Positive Control — Live GLV-2 k*P Speedup (16..24b)
    # =========================================================================
    px, py, pw, ph = 576, 60, 540, 330
    draw_panel_box(
        px,
        py,
        pw,
        ph,
        f"B. Positive Control: Live GLV-2 k*P Speedup (mean {p2a_sum['mean_speedup_ms_vs_binary']:.2f}x M+S / {p2a_sum['mean_speedup_wall_vs_binary']:.2f}x wall)",
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 74, ph - 82
    svg.append(f'<rect x="{gx0}" y="{gy0}" width="{gw}" height="{gh}" fill="#ffffff" stroke="#cbd5e1"/>')

    bmin, bmax = 15.5, 24.5
    smin, smax = 0.9, 1.85

    def bx_x(b: float) -> float:
        return gx0 + (b - bmin) / (bmax - bmin) * gw

    def bx_y(v: float) -> float:
        return gy0 + gh - (v - smin) / (smax - smin) * gh

    for sv in [1.0, 1.2, 1.4, 1.6, 1.8]:
        yy = bx_y(sv)
        stroke = "#94a3b8" if abs(sv - 1.0) < 1e-6 else "#e2e8f0"
        dash = ' stroke-dasharray="4,3"' if abs(sv - 1.0) < 1e-6 else ""
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="{stroke}"{dash}/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{sv:.1f}x</text>')
    for b in [16, 17, 18, 20, 22, 24]:
        xx = bx_x(b)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{b}b</text>')

    series_b = [
        ("j1728", "speedup_ms_vs_binary", "#7c3aed", "solid", "j=1728 GLV-2 M+S speedup"),
        ("j0", "speedup_ms_vs_binary", "#2563eb", "solid", "j=0 GLV-2 M+S speedup"),
        ("j1728", "speedup_wall_vs_binary", "#c026d3", "dashed", "j=1728 GLV-2 wall speedup"),
        ("j0", "speedup_wall_vs_binary", "#059669", "dashed", "j=0 GLV-2 wall speedup"),
    ]
    for fam, key, col, style, _label in series_b:
        pts = [(r["bits"], r[key]) for r in p2a_rows if r["family"] == fam]
        pts.sort()
        path_d = " ".join(
            f"{'M' if i == 0 else 'L'}{bx_x(b):.1f},{bx_y(v):.1f}" for i, (b, v) in enumerate(pts)
        )
        dash = ' stroke-dasharray="5,3"' if style == "dashed" else ""
        svg.append(f'<path d="{path_d}" fill="none" stroke="{col}" stroke-width="2.1"{dash}/>')
        for b, v in pts:
            svg.append(f'<circle cx="{bx_x(b):.1f}" cy="{bx_y(v):.1f}" r="3.2" fill="{col}"/>')

    # Legend B
    svg.append(f'<rect x="{gx0+10}" y="{gy0+gh-66}" width="218" height="60" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (_fam, _key, col, style, label) in enumerate(series_b):
        ly = gy0 + gh - 53 + idx * 14
        dash = ' stroke-dasharray="4,2"' if style == "dashed" else ""
        svg.append(f'<line x1="{gx0+18}" y1="{ly-3}" x2="{gx0+36}" y2="{ly-3}" stroke="{col}" stroke-width="2.1"{dash}/>')
        svg.append(f'<text x="{gx0+42}" y="{ly}" class="note">{esc(label)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Subgroup prime bit-length b (49,152/49,152 exact parity)</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Speedup vs plain binary D&amp;A</text>'
    )

    # =========================================================================
    # Panel C (Bottom-Left): IC Candidate Generation — Incremental 1-Add vs Fresh GLV-2
    # =========================================================================
    px, py, pw, ph = 24, 406, 540, 340
    draw_panel_box(
        px,
        py,
        pw,
        ph,
        f"C. Cold m=2 IC Sampling: Incremental 1-Add vs Fresh GLV-2 ({p2b_sum['min_inc_vs_glv2_ms_ratio']:.1f}x..{p2b_sum['max_inc_vs_glv2_ms_ratio']:.1f}x M+S)",
    )
    gx0, gy0, gw, gh = px + 58, py + 38, pw - 78, ph - 84
    svg.append(f'<rect x="{gx0}" y="{gy0}" width="{gw}" height="{gh}" fill="#ffffff" stroke="#cbd5e1"/>')

    cmax = 32.0
    for yv in [0, 5, 10, 15, 20, 25, 30]:
        yy = gy0 + gh - (yv / cmax) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}x</text>')

    n_groups = len(p2b_glv)
    grp_w = gw / n_groups
    bar_w = 24.0
    for idx, r in enumerate(p2b_glv):
        cx = gx0 + (idx + 0.5) * grp_w
        bars = [
            (r["inc_vs_glv2_gops_ratio"], "#2563eb", f"{r['inc_vs_glv2_gops_ratio']:.1f}x"),
            (r["inc_vs_glv2_ms_ratio"], "#dc2626", f"{r['inc_vs_glv2_ms_ratio']:.1f}x"),
            (r["inc_vs_glv2_wall_ratio"], "#059669", f"{r['inc_vs_glv2_wall_ratio']:.1f}x"),
        ]
        for bi, (val, col, txt) in enumerate(bars):
            bx = cx + (bi - 1.5) * (bar_w + 4) + 2
            bh = (val / cmax) * gh
            by = gy0 + gh - bh
            svg.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bar_w:.1f}" height="{bh:.1f}" fill="{col}" rx="2"/>')
            svg.append(f'<text x="{bx+bar_w/2:.1f}" y="{by-4:.1f}" text-anchor="middle" class="tick">{txt}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{r["bits"]}b (B={r["fb_size"]})</text>')

    # Legend C
    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="246" height="48" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (col, txt) in enumerate([
        ("#2563eb", "Group ops ratio: fresh GLV-2 / inc 1-add"),
        ("#dc2626", "Field M+S ratio: fresh GLV-2 / inc 1-add"),
        ("#059669", "Wall time ratio: fresh GLV-2 / inc 1-add"),
    ]):
        ly = gy0 + 18 + idx * 14
        svg.append(f'<rect x="{gx0+14}" y="{ly-7}" width="10" height="8" fill="{col}" rx="1"/>')
        svg.append(f'<text x="{gx0+29}" y="{ly}" class="note">{esc(txt)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Cold ECDLP bit-length b (Theta(log N) gap closes revisit_when)</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Dominance factor (fresh GLV-2 / inc 1-add)</text>'
    )

    # =========================================================================
    # Panel D (Bottom-Right): End-to-End S = ops / sqrt(N) & a = -3 Routing
    # =========================================================================
    px, py, pw, ph = 576, 406, 540, 340
    draw_panel_box(
        px,
        py,
        pw,
        ph,
        f"D. Cold ECDLP S = ops/sqrt(N) (432/432 verified) & a=-3 Routing (0.0% pure-add)",
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 74, ph - 84
    svg.append(f'<rect x="{gx0}" y="{gy0}" width="{gw}" height="{gh}" fill="#ffffff" stroke="#cbd5e1"/>')

    dxmin, dxmax = 13.5, 20.5
    dymin, dymax = 0.0, 50.0

    def dx_x(b: float) -> float:
        return gx0 + (b - dxmin) / (dxmax - dxmin) * gw

    def dx_y(v: float) -> float:
        return gy0 + gh - (v - dymin) / (dymax - dymin) * gh

    for yv in [0, 10, 20, 30, 40, 50]:
        yy = dx_y(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for b in [14, 16, 18, 20]:
        xx = dx_x(b)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{b}b</text>')

    lines_d = [
        ([(r["bits"], r["ic_glv2_total_s"]) for r in p2b_glv], "#dc2626", "solid", "m=2 IC (fresh GLV-2 aP+bQ) — diverges"),
        ([(r["bits"], r["ic_inc_total_s"]) for r in p2b_glv], "#d97706", "solid", "m=2 IC (incremental 1-add) — still N^(1/6)"),
        ([(r["bits"], r["rho_orig_s"]) for r in p2b_am3], "#2563eb", "solid", "W=16 Pollard rho (generic E, O(sqrt N))"),
        ([(r["bits"], r["rho_am3_s"]) for r in p2b_am3], "#059669", "dashed", "W=16 Pollard rho (a=-3 neighbour, 0% add diff)"),
    ]
    for pts, col, style, _label in lines_d:
        path_d = " ".join(
            f"{'M' if i == 0 else 'L'}{dx_x(b):.1f},{dx_y(v):.1f}" for i, (b, v) in enumerate(pts)
        )
        dash = ' stroke-dasharray="5,3"' if style == "dashed" else ""
        svg.append(f'<path d="{path_d}" fill="none" stroke="{col}" stroke-width="2.2"{dash}/>')
        for b, v in pts:
            svg.append(f'<circle cx="{dx_x(b):.1f}" cy="{dx_y(v):.1f}" r="3.2" fill="{col}"/>')

    # Legend D + annotation
    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="268" height="72" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (_pts, col, style, label) in enumerate(lines_d):
        ly = gy0 + 18 + idx * 14
        dash = ' stroke-dasharray="4,2"' if style == "dashed" else ""
        svg.append(f'<line x1="{gx0+16}" y1="{ly-3}" x2="{gx0+34}" y2="{ly-3}" stroke="{col}" stroke-width="2.2"{dash}/>')
        svg.append(f'<text x="{gx0+40}" y="{ly}" class="note">{esc(label)}</text>')
    svg.append(
        f'<text x="{gx0+16}" y="{gy0+73}" class="note" fill="#475569">25%-dbl stress walk max a=-3 saving: {p2b_sum["max_am3_mixed_saving_pct"]:.2f}% (&lt;=5%)</text>'
    )

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Subgroup prime bit-length b (lower is better)</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Total cost S = group ops / sqrt(N)</text>'
    )

    svg.append("</svg>\n")
    svg_path = study_dir / "REPORT.svg"
    pdf_path = study_dir / "REPORT.pdf"
    svg_path.write_text("\n".join(svg))
    subprocess.run(
        ["rsvg-convert", "-f", "pdf", "-o", str(pdf_path), str(svg_path)],
        check=True,
    )
    print(f"Wrote {svg_path.name} ({svg_path.stat().st_size} B) and {pdf_path.name} ({pdf_path.stat().st_size} B)")


if __name__ == "__main__":
    main()
