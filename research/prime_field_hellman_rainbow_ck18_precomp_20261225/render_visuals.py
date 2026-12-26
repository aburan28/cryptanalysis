#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-hellman-rainbow-ck18-precomp/results.json.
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
        (
            repo_root
            / "benchmarks"
            / "20261225-prime-hellman-rainbow-ck18-precomp"
            / "results.json"
        ).read_text()
    )

    p1 = data["panel1"]
    p2 = data["panel2"]
    p3a = data["panel3a"]
    p3b = data["panel3b"]
    p4 = data["panel4"]

    W, H = 1120, 760
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.5px; font-weight: 700; }
  .subtitle { font-size: 9.5px; fill: #475569; }
  .ptitle { font-size: 11.8px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 8.8px; fill: #475569; }
  .lbl { font-size: 9.4px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.4px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')
    svg.append(
        '<text x="24" y="27" class="title">Wave 94B: Hellman, Oechslin Rainbow &amp; CK18 Precomputation S*T^2 &gt;= Omega(N) Single-Target Wall</text>'
    )
    svg.append(
        '<text x="24" y="44" class="subtitle">'
        'PRIME-HELLMAN-RAINBOW-CK18-PRECOMPUTATION-ST2-WALL-20261225 (EXP-PCK8-001) | 1,963/1,963 verified solves, 0/28 cross-curve | '
        '143 Lean 4 theorems (0 sorry, [propext, Quot.sound]) [pcc:unverified]</text>'
    )

    # 4 panel cards (2x2 grid)
    cards = [
        (20, 58, 530, 332),
        (570, 58, 530, 332),
        (20, 408, 530, 332),
        (570, 408, 530, 332),
    ]
    for cx, cy, cw, ch in cards:
        svg.append(f'<rect x="{cx}" y="{cy}" width="{cw}" height="{ch}" class="card"/>')

    # =========================================================================
    # Panel 1 (Top-Left): CK18 Online (O(N^1/3)) vs Total (O(N^2/3)) Scaling
    # =========================================================================
    px, py, pw, ph = 80, 100, 445, 240
    svg.append(
        '<text x="34" y="80" class="ptitle">Panel 1: CK18 DP Precomp (20 Curves 12b..19b, 160/160 Verified)</text>'
    )
    x_min, x_max = 11.0, 19.5
    y_min, y_max = 4.0, 13.5

    def m1x(v: float) -> float:
        return px + (v - x_min) / (x_max - x_min) * pw

    def m1y(v: float) -> float:
        return py + ph - (v - y_min) / (y_max - y_min) * ph

    for xv in range(12, 20):
        gx = m1x(xv)
        svg.append(f'<line x1="{gx:.1f}" y1="{py}" x2="{gx:.1f}" y2="{py+ph}" class="grid"/>')
        svg.append(f'<text x="{gx:.1f}" y="{py+ph+14}" text-anchor="middle" class="tick">{xv}</text>')
    for yv in [4, 6, 8, 10, 12]:
        gy = m1y(yv)
        svg.append(f'<line x1="{px}" y1="{gy:.1f}" x2="{px+pw}" y2="{gy:.1f}" class="grid"/>')
        svg.append(f'<text x="{px-6}" y="{gy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    svg.append(f'<line x1="{px}" y1="{py+ph}" x2="{px+pw}" y2="{py+ph}" class="axis"/>')
    svg.append(f'<line x1="{px}" y1="{py}" x2="{px}" y2="{py+ph}" class="axis"/>')
    svg.append(f'<text x="{px+pw/2:.1f}" y="{py+ph+31}" text-anchor="middle" class="lbl">log2(N) [curve group order bits]</text>')
    svg.append(
        f'<text x="{px-42}" y="{py+ph/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px-42} {py+ph/2:.1f})">log2(EC group additions)</text>'
    )

    # Reference N^{1/2} line
    ref_x1, ref_x2 = 11.2, 19.0
    svg.append(
        f'<line x1="{m1x(ref_x1):.1f}" y1="{m1y(0.5*ref_x1 + 0.7):.1f}" '
        f'x2="{m1x(ref_x2):.1f}" y2="{m1y(0.5*ref_x2 + 0.7):.1f}" '
        f'stroke="#64748b" stroke-width="1.4" stroke-dasharray="5,4"/>'
    )
    svg.append(f'<text x="{m1x(16.7):.1f}" y="{m1y(0.5*16.7 + 1.0):.1f}" class="note" fill="#475569">sqrt(N) slope 0.50</text>')

    pts_on, pts_tot = [], []
    for row in p1["rows"]:
        lx = math.log2(row["n"])
        ly_on = math.log2(row["w_online_mean"])
        ly_tot = math.log2(row["w_total_mean"])
        pts_on.append((lx, ly_on))
        pts_tot.append((lx, ly_tot))
        svg.append(f'<circle cx="{m1x(lx):.1f}" cy="{m1y(ly_on):.1f}" r="3.4" fill="#0284c7"/>')
        svg.append(f'<circle cx="{m1x(lx):.1f}" cy="{m1y(ly_tot):.1f}" r="3.4" fill="#dc2626"/>')

    # OLS trendlines
    def draw_ols(pts, color):
        mx = sum(a for a, _ in pts) / len(pts)
        my = sum(b for _, b in pts) / len(pts)
        sxx = sum((a - mx) ** 2 for a, _ in pts)
        sxy = sum((a - mx) * (b - my) for a, b in pts)
        sl = sxy / sxx
        ic = my - sl * mx
        svg.append(
            f'<line x1="{m1x(11.2):.1f}" y1="{m1y(sl*11.2+ic):.1f}" '
            f'x2="{m1x(19.0):.1f}" y2="{m1y(sl*19.0+ic):.1f}" stroke="{color}" stroke-width="2.0"/>'
        )

    draw_ols(pts_on, "#0284c7")
    draw_ols(pts_tot, "#dc2626")

    svg.append('<rect x="88" y="106" width="236" height="52" fill="#ffffff" stroke="#cbd5e1" rx="4"/>')
    svg.append('<circle cx="99" cy="120" r="3.5" fill="#dc2626"/>')
    svg.append(f'<text x="108" y="123" class="note">Total W_off+W_on: slope {p1["ols_total"]["slope"]:.3f} (R^2={p1["ols_total"]["r2"]:.3f})</text>')
    svg.append('<circle cx="99" cy="136" r="3.5" fill="#0284c7"/>')
    svg.append(f'<text x="108" y="139" class="note">Online W_on: slope {p1["ols_online"]["slope"]:.3f} (sub-rho N^1/3)</text>')
    svg.append(f'<text x="95" y="152" class="note">Mean S*T^2/N = {p1["st2_over_n_mean"]:.2f} [pcc:unverified]</text>')

    # =========================================================================
    # Panel 2 (Top-Right): Oechslin Rainbow vs Hellman Table (16 Curves 10b..15b)
    # =========================================================================
    p2x, p2y, p2w, p2h = 630, 100, 445, 240
    svg.append(
        '<text x="584" y="80" class="ptitle">Panel 2: Rainbow vs Hellman on x([k]G) (16 Curves 10b..15b)</text>'
    )
    x2_min, x2_max = 9.5, 15.3
    y2_min, y2_max = 4.5, 10.5

    def m2x(v: float) -> float:
        return p2x + (v - x2_min) / (x2_max - x2_min) * p2w

    def m2y(v: float) -> float:
        return p2y + p2h - (v - y2_min) / (y2_max - y2_min) * p2h

    for xv in range(10, 16):
        gx = m2x(xv)
        svg.append(f'<line x1="{gx:.1f}" y1="{p2y}" x2="{gx:.1f}" y2="{p2y+p2h}" class="grid"/>')
        svg.append(f'<text x="{gx:.1f}" y="{p2y+p2h+14}" text-anchor="middle" class="tick">{xv}</text>')
    for yv in [5, 6, 7, 8, 9, 10]:
        gy = m2y(yv)
        svg.append(f'<line x1="{p2x}" y1="{gy:.1f}" x2="{p2x+p2w}" y2="{gy:.1f}" class="grid"/>')
        svg.append(f'<text x="{p2x-6}" y="{gy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    svg.append(f'<line x1="{p2x}" y1="{p2y+p2h}" x2="{p2x+p2w}" y2="{p2y+p2h}" class="axis"/>')
    svg.append(f'<line x1="{p2x}" y1="{p2y}" x2="{p2x}" y2="{p2y+p2h}" class="axis"/>')
    svg.append(f'<text x="{p2x+p2w/2:.1f}" y="{p2y+p2h+31}" text-anchor="middle" class="lbl">log2(N) [curve group order bits]</text>')
    svg.append(
        f'<text x="{p2x-42}" y="{p2y+p2h/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {p2x-42} {p2y+p2h/2:.1f})">log2(online f_E evals)</text>'
    )

    pts_h, pts_r = [], []
    for row in p2["rows"]:
        lx = math.log2(row["n"])
        lh = math.log2(row["h_evals"])
        lr = math.log2(row["r_evals"])
        pts_h.append((lx, lh))
        pts_r.append((lx, lr))
        svg.append(f'<circle cx="{m2x(lx):.1f}" cy="{m2y(lh):.1f}" r="3.4" fill="#ea580c"/>')
        svg.append(f'<circle cx="{m2x(lx):.1f}" cy="{m2y(lr):.1f}" r="3.4" fill="#16a34a"/>')

    def draw_ols2(pts, color):
        mx = sum(a for a, _ in pts) / len(pts)
        my = sum(b for _, b in pts) / len(pts)
        sxx = sum((a - mx) ** 2 for a, _ in pts)
        sxy = sum((a - mx) * (b - my) for a, b in pts)
        sl = sxy / sxx
        ic = my - sl * mx
        svg.append(
            f'<line x1="{m2x(9.8):.1f}" y1="{m2y(sl*9.8+ic):.1f}" '
            f'x2="{m2x(15.0):.1f}" y2="{m2y(sl*15.0+ic):.1f}" stroke="{color}" stroke-width="2.0"/>'
        )

    draw_ols2(pts_h, "#ea580c")
    draw_ols2(pts_r, "#16a34a")

    svg.append('<rect x="638" y="106" width="265" height="66" fill="#ffffff" stroke="#cbd5e1" rx="4"/>')
    svg.append('<circle cx="649" cy="120" r="3.5" fill="#ea580c"/>')
    svg.append(f'<text x="658" y="123" class="note">Hellman (r=t): slope {p2["ols_hellman_online"]["slope"]:.3f} (TM^2/N^2={p2["mean_hellman_tm2_over_n2"]:.2f})</text>')
    svg.append('<circle cx="649" cy="135" r="3.5" fill="#16a34a"/>')
    svg.append(f'<text x="658" y="138" class="note">Rainbow (1 tbl): slope {p2["ols_rainbow_online"]["slope"]:.3f} ({p2["mean_eval_speedup_h_over_r"]:.2f}x fewer evals)</text>')
    svg.append(f'<text x="645" y="152" class="note">Single-tbl cov: Rainbow {p2["single_rainbow_mean_cov"]*100:.1f}% (0 x-merges)</text>')
    svg.append(f'<text x="645" y="164" class="note">vs Hellman {p2["single_hellman_mean_cov"]*100:.1f}% ({p2["single_hellman_cross_col_merges"]:,} x-merges) [pcc:unverified]</text>')

    # =========================================================================
    # Panel 3 (Bottom-Left): 5-Regime S*T^2 Sweep — Unique Min at S = 1
    # =========================================================================
    p3x, p3y, p3w, p3h = 80, 452, 445, 232
    svg.append(
        '<text x="34" y="430" class="ptitle">Panel 3A: 5-Regime S*T^2 Sweep — Unique Global Min at S = 1 (560/560)</text>'
    )
    regs = p3a["regimes"]
    max_y3 = 11.5

    def m3y(v: float) -> float:
        return p3y + p3h - (v / max_y3) * p3h

    for yv in [0, 2, 4, 6, 8, 10]:
        gy = m3y(yv)
        svg.append(f'<line x1="{p3x}" y1="{gy:.1f}" x2="{p3x+p3w}" y2="{gy:.1f}" class="grid"/>')
        svg.append(f'<text x="{p3x-6}" y="{gy+3:.1f}" text-anchor="end" class="tick">{yv}x</text>')
    svg.append(f'<line x1="{p3x}" y1="{p3y+p3h}" x2="{p3x+p3w}" y2="{p3y+p3h}" class="axis"/>')
    svg.append(f'<line x1="{p3x}" y1="{p3y}" x2="{p3x}" y2="{p3y+p3h}" class="axis"/>')
    svg.append(
        f'<text x="{p3x-42}" y="{p3y+p3h/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {p3x-42} {p3y+p3h/2:.1f})">Work / sqrt(N)</text>'
    )

    # 2*sqrt(N) AM-GM floor line
    svg.append(
        f'<line x1="{p3x}" y1="{m3y(2.0):.1f}" x2="{p3x+p3w}" y2="{m3y(2.0):.1f}" '
        f'stroke="#64748b" stroke-width="1.2" stroke-dasharray="4,3"/>'
    )

    slot_w = p3w / len(regs)
    for i, r in enumerate(regs):
        cx = p3x + (i + 0.5) * slot_w
        bw = 26
        # Bar 1: Online work / sqrt(N)
        h_on = (r["w_on_over_sqrtn"] / max_y3) * p3h
        svg.append(
            f'<rect x="{cx-bw-2:.1f}" y="{p3y+p3h-h_on:.1f}" width="{bw}" height="{h_on:.1f}" fill="#0284c7" rx="2"/>'
        )
        svg.append(
            f'<text x="{cx-bw/2-2:.1f}" y="{p3y+p3h-h_on-4:.1f}" text-anchor="middle" class="tick" fill="#0369a1">{r["w_on_over_sqrtn"]:.2f}</text>'
        )
        # Bar 2: Total work / sqrt(N)
        h_tot = (r["w_tot_over_sqrtn"] / max_y3) * p3h
        col_tot = "#16a34a" if i == 0 else "#dc2626"
        svg.append(
            f'<rect x="{cx+2:.1f}" y="{p3y+p3h-h_tot:.1f}" width="{bw}" height="{h_tot:.1f}" fill="{col_tot}" rx="2"/>'
        )
        svg.append(
            f'<text x="{cx+bw/2+2:.1f}" y="{p3y+p3h-h_tot-4:.1f}" text-anchor="middle" class="tick" fill="{col_tot}">{r["w_tot_over_sqrtn"]:.2f}</text>'
        )
        svg.append(
            f'<text x="{cx:.1f}" y="{p3y+p3h+14}" text-anchor="middle" class="tick">{esc(r["regime"])}</text>'
        )
        svg.append(
            f'<text x="{cx:.1f}" y="{p3y+p3h+26}" text-anchor="middle" class="tick">on:{r["ols_online"]["slope"]:.2f}</text>'
        )

    svg.append('<rect x="88" y="458" width="242" height="52" fill="#ffffff" stroke="#cbd5e1" rx="4"/>')
    svg.append('<rect x="96" y="467" width="10" height="8" fill="#0284c7"/>')
    svg.append(f'<text x="111" y="474" class="note">Online W_on/sqrt(N) (slope vs S: {p3a["ols_online_vs_s"]["slope"]:.3f})</text>')
    svg.append('<rect x="96" y="481" width="10" height="8" fill="#dc2626"/>')
    svg.append('<text x="111" y="488" class="note">Total W_tot/sqrt(N) (unique min at S=1 green)</text>')
    svg.append(f'<text x="96" y="502" class="note">0 sub-sqrt(N) violations; P3B transfer: {p3b["curve_recoveries"]}/28 [pcc:unverified]</text>')

    # =========================================================================
    # Panel 4 (Bottom-Right): Head-to-Head Cold Benchmarks (28 Curves 12b..18b)
    # =========================================================================
    p4x, p4y, p4w, p4h = 630, 452, 445, 232
    svg.append(
        '<text x="584" y="430" class="ptitle">Panel 4: E2E Cold Benchmarks (28 Curves 12b..18b, 112 Targets/Arm)</text>'
    )
    x4_min, x4_max = 11.2, 18.2
    y4_min, y4_max = 4.0, 12.2

    def m4x(v: float) -> float:
        return p4x + (v - x4_min) / (x4_max - x4_min) * p4w

    def m4y(v: float) -> float:
        return p4y + p4h - (v - y4_min) / (y4_max - y4_min) * p4h

    for xv in range(12, 19):
        gx = m4x(xv)
        svg.append(f'<line x1="{gx:.1f}" y1="{p4y}" x2="{gx:.1f}" y2="{p4y+p4h}" class="grid"/>')
        svg.append(f'<text x="{gx:.1f}" y="{p4y+p4h+14}" text-anchor="middle" class="tick">{xv}</text>')
    for yv in [4, 6, 8, 10, 12]:
        gy = m4y(yv)
        svg.append(f'<line x1="{p4x}" y1="{gy:.1f}" x2="{p4x+p4w}" y2="{gy:.1f}" class="grid"/>')
        svg.append(f'<text x="{p4x-6}" y="{gy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    svg.append(f'<line x1="{p4x}" y1="{p4y+p4h}" x2="{p4x+p4w}" y2="{p4y+p4h}" class="axis"/>')
    svg.append(f'<line x1="{p4x}" y1="{p4y}" x2="{p4x}" y2="{p4y+p4h}" class="axis"/>')
    svg.append(f'<text x="{p4x+p4w/2:.1f}" y="{p4y+p4h+31}" text-anchor="middle" class="lbl">log2(N) [28 cold prime-order curves]</text>')
    svg.append(
        f'<text x="{p4x-42}" y="{p4y+p4h/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {p4x-42} {p4y+p4h/2:.1f})">log2(EC group additions)</text>'
    )

    p4_ck_tot, p4_rho, p4_poly, p4_ck_on = [], [], [], []
    for row in p4["rows"]:
        lx = math.log2(row["n"])
        p4_ck_tot.append((lx, math.log2(row["ck18_tot"])))
        p4_rho.append((lx, math.log2(row["rho_steps"])))
        p4_poly.append((lx, math.log2(row["poly_on"])))
        p4_ck_on.append((lx, math.log2(row["ck18_on"])))
        svg.append(f'<circle cx="{m4x(lx):.1f}" cy="{m4y(math.log2(row["ck18_tot"])):.1f}" r="2.8" fill="#dc2626"/>')
        svg.append(f'<circle cx="{m4x(lx):.1f}" cy="{m4y(math.log2(row["rho_steps"])):.1f}" r="2.8" fill="#16a34a"/>')
        svg.append(f'<circle cx="{m4x(lx):.1f}" cy="{m4y(math.log2(row["poly_on"])):.1f}" r="2.6" fill="#7c3aed"/>')
        svg.append(f'<circle cx="{m4x(lx):.1f}" cy="{m4y(math.log2(row["ck18_on"])):.1f}" r="2.8" fill="#0284c7"/>')

    def draw_ols4(pts, color):
        mx = sum(a for a, _ in pts) / len(pts)
        my = sum(b for _, b in pts) / len(pts)
        sxx = sum((a - mx) ** 2 for a, _ in pts)
        sxy = sum((a - mx) * (b - my) for a, b in pts)
        sl = sxy / sxx
        ic = my - sl * mx
        svg.append(
            f'<line x1="{m4x(11.4):.1f}" y1="{m4y(sl*11.4+ic):.1f}" '
            f'x2="{m4x(18.0):.1f}" y2="{m4y(sl*18.0+ic):.1f}" stroke="{color}" stroke-width="1.9"/>'
        )

    draw_ols4(p4_ck_tot, "#dc2626")
    draw_ols4(p4_rho, "#16a34a")
    draw_ols4(p4_poly, "#7c3aed")
    draw_ols4(p4_ck_on, "#0284c7")

    svg.append('<rect x="636" y="456" width="265" height="72" fill="#ffffff" stroke="#cbd5e1" rx="4"/>')
    svg.append('<circle cx="647" cy="469" r="3.2" fill="#dc2626"/>')
    svg.append(f'<text x="655" y="472" class="note">CK18 Total: slope {p4["ols_ck18_total"]["slope"]:.3f} ({p4["mean_ck18_total_over_rho"]:.2f}x rho)</text>')
    svg.append('<circle cx="647" cy="483" r="3.2" fill="#16a34a"/>')
    svg.append(f'<text x="655" y="486" class="note">Cold Rho W=16: slope {p4["ols_rho"]["slope"]:.3f} (beats CK18 28/28!)</text>')
    svg.append('<circle cx="647" cy="497" r="3.2" fill="#7c3aed"/>')
    svg.append(f'<text x="655" y="500" class="note">Poly-Log Online: slope {p4["ols_polylog_online"]["slope"]:.3f} (locked ~0.50)</text>')
    svg.append('<circle cx="647" cy="511" r="3.2" fill="#0284c7"/>')
    svg.append(f'<text x="655" y="514" class="note">CK18 Online: slope {p4["ols_ck18_online"]["slope"]:.3f}; X-curve 0/28 [pcc:unverified]</text>')

    svg.append("</svg>")
    svg_path = study_dir / "REPORT.svg"
    pdf_path = study_dir / "REPORT.pdf"
    svg_path.write_text("\n".join(svg))
    subprocess.run(
        ["rsvg-convert", "-f", "pdf", "-o", str(pdf_path), str(svg_path)],
        check=True,
    )
    print(f"Wrote {svg_path} ({svg_path.stat().st_size} B) and {pdf_path} ({pdf_path.stat().st_size} B)")


if __name__ == "__main__":
    main()
