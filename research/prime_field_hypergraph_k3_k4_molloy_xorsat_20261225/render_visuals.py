#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-hypergraph-k3-k4-molloy-xorsat/results.json.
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
    res_path = (
        repo_root
        / "benchmarks"
        / "20261225-prime-hypergraph-k3-k4-molloy-xorsat"
        / "results.json"
    )
    data = json.loads(res_path.read_text())

    p1_rows = data["panel1_rows"]
    p2_rows = data["panel2_rows"]
    p3_rows = data["panel3_rows"]
    p3_sum = data["panel3_summary"]
    p4_rows = data["panel4_rows"]
    p4_sum = data["panel4_summary"]

    W, H = 1120, 770
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.8px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #475569; }
  .ptitle { font-size: 11.8px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .refline { stroke: #64748b; stroke-width: 1.0; stroke-dasharray: 4,3; }
  .tick { font-size: 8.8px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #1e293b; }
  .note { font-size: 8.5px; fill: #334155; }
  .leg { font-size: 8.6px; fill: #1e293b; }
</style>
<rect width="1120" height="770" fill="#ffffff"/>""",
    ]

    # Header
    svg.append(
        '<text x="24" y="27" class="title">Wave 81C: k-Uniform Hypergraph Phase Transitions (k=3 S_4 &amp; k=4 S_5 Prime-Field E(F_p) vs H_k(n,m))</text>'
    )
    svg.append(
        f'<text x="24" y="44" class="subtitle">Molloy 2-Core Jump (c_3=0.81847, c_4=0.77228), Dubois-Mandler F_N-Kernel Birth (c_3*=0.91794, c_4*=0.97677), 28 Curves (12b..18b), 140 Lean 4 Theorems [pcc:unverified]</text>'
    )

    # Panel geometry (2x2)
    panels = [
        (24, 58, 524, 332),
        (572, 58, 524, 332),
        (24, 412, 524, 336),
        (572, 412, 524, 336),
    ]
    for px, py, pw, ph in panels:
        svg.append(
            f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="6" fill="#f8fafc" stroke="#cbd5e1" stroke-width="1"/>'
        )

    def polyline(pts, col, sw=2.0, dash=None):
        pstr = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        d = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(
            f'<polyline fill="none" stroke="{col}" stroke-width="{sw}"{d} points="{pstr}"/>'
        )

    # =========================================================================
    # PANEL A: Control A — Random H_k(n=512, m) First-Order 2-Core Jump
    # =========================================================================
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+20}" class="ptitle">A. Control A: H_k(n=512, m) 2-Core Jump (k = 2, 3, 4)</text>'
    )
    gx0, gy0, gw, gh = px + 54, py + 36, pw - 74, ph - 78
    x_min, x_max = 0.40, 1.10
    y_min, y_max = 0.0, 1.0

    def map_a(rx, vy):
        return (
            gx0 + (rx - x_min) / (x_max - x_min) * gw,
            gy0 + gh - (vy - y_min) / (y_max - y_min) * gh,
        )

    for yt in [0.0, 0.25, 0.50, 0.75, 1.0]:
        _, yy = map_a(x_min, yt)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yt:.2f}</text>')
    for xt in [0.40, 0.50, 0.60, 0.70, 0.80, 0.90, 1.00, 1.10]:
        xx, _ = map_a(xt, 0.0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+13}" text-anchor="middle" class="tick">{xt:.2f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Molloy reference lines
    for rx, lbl, col in [
        (0.50000, "c_2=0.500", "#0284c7"),
        (0.77228, "c_4=0.772", "#dc2626"),
        (0.81847, "c_3=0.818", "#7c3aed"),
    ]:
        xx, _ = map_a(rx, 0.0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" stroke="{col}" stroke-width="1" stroke-dasharray="4,3" stroke-opacity="0.7"/>')
        ly = gy0 + 12 if rx != 0.77228 else gy0 + 24
        svg.append(f'<text x="{xx+3:.1f}" y="{ly}" class="note" style="fill:{col};font-weight:600">{lbl}</text>')

    colors_k = {2: "#0284c7", 3: "#7c3aed", 4: "#dc2626"}
    for k in [2, 3, 4]:
        rows_k = [r for r in p1_rows if r["k"] == k and r["n"] == 512]
        pts = [map_a(r["r"], r["v_core_mean"]) for r in rows_k]
        polyline(pts, colors_k[k], 2.2)
        for x, y in pts[::2]:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.6" fill="{colors_k[k]}"/>')

    # Legend A
    for idx, (k, name) in enumerate([(2, "k=2 (continuous)"), (3, "k=3 (S_4 jump)"), (4, "k=4 (S_5 jump)")]):
        lx = gx0 + 10
        ly = gy0 + 16 + idx * 14
        svg.append(f'<line x1="{lx}" y1="{ly-3}" x2="{lx+16}" y2="{ly-3}" stroke="{colors_k[k]}" stroke-width="2.2"/>')
        svg.append(f'<text x="{lx+20}" y="{ly}" class="leg">{esc(name)}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Edge-to-vertex ratio r = |E| / n</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">2-Core Vertex Fraction |V_core| / n</text>')

    # =========================================================================
    # PANEL B: Control B Planted Clique vs Real E(F_p) & Random H_k Kernel Birth
    # =========================================================================
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+20}" class="ptitle">B. F_N-Kernel Birth: Planted 15% Clique vs Real E(F_p) &amp; H_k</text>'
    )
    gx0, gy0, gw, gh = px + 54, py + 36, pw - 74, ph - 78
    x_min, x_max = 0.15, 1.05

    def map_b(rx, vy):
        return (
            gx0 + (rx - x_min) / (x_max - x_min) * gw,
            gy0 + gh - vy * gh,
        )

    for yt in [0.0, 0.25, 0.50, 0.75, 1.0]:
        _, yy = map_b(x_min, yt)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yt:.2f}</text>')
    for xt in [0.15, 0.30, 0.45, 0.60, 0.75, 0.90, 1.05]:
        xx, _ = map_b(xt, 0.0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+13}" text-anchor="middle" class="tick">{xt:.2f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Reference lines c_3* and c_4*
    for rx, lbl, col in [
        (0.91794, "c_3*=0.918", "#7c3aed"),
        (0.97677, "c_4*=0.977", "#dc2626"),
    ]:
        xx, _ = map_b(rx, 0.0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" stroke="{col}" stroke-width="1" stroke-dasharray="4,3" stroke-opacity="0.75"/>')
        ly = gy0 + 12 if rx < 0.95 else gy0 + 24
        svg.append(f'<text x="{xx-3:.1f}" y="{ly}" text-anchor="end" class="note" style="fill:{col};font-weight:600">{lbl}</text>')

    # Planted clique k=3 (n=256)
    pl3 = [r for r in p2_rows if r["k"] == 3 and r["n"] == 256]
    pts_pl3 = [map_b(r["r"], r["planted_p_ker"]) for r in pl3]
    polyline(pts_pl3, "#ea580c", 2.3)
    for x, y in pts_pl3:
        svg.append(f'<rect x="{x-2.6:.1f}" y="{y-2.6:.1f}" width="5.2" height="5.2" fill="#ea580c"/>')

    # Real E(F_p) k=3 and k=4 vs matched null
    for k, col in [(3, "#7c3aed"), (4, "#dc2626")]:
        rows_k = [r for r in p3_rows if r["k"] == k]
        pts_null = [map_b(r["r"], r["null_p_ker"]) for r in rows_k]
        pts_real = [map_b(r["r"], r["real_p_ker"]) for r in rows_k]
        polyline(pts_null, col, 1.5, dash="5,3")
        polyline(pts_real, col, 2.2)
        for x, y in pts_real[::2]:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.7" fill="{col}"/>')

    # Annotation & Legend B
    ax, ay = map_b(0.32, 0.85)
    svg.append(f'<text x="{ax+4:.1f}" y="{ay:.1f}" class="note" style="fill:#ea580c;font-weight:700">Control B collapse</text>')
    svg.append(f'<text x="{ax+4:.1f}" y="{ay+11:.1f}" class="note" style="fill:#ea580c">r &lt;= 0.30 (&gt;33 sigma)</text>')

    leg_b = [
        ("#ea580c", None, "Planted 15% clique (k=3)"),
        ("#7c3aed", None, "Real E(F_p) S_4 (k=3)"),
        ("#7c3aed", "5,3", "Matched H_3 null"),
        ("#dc2626", None, "Real E(F_p) S_5 (k=4)"),
        ("#dc2626", "5,3", "Matched H_4 null"),
    ]
    for idx, (col, dsh, txt) in enumerate(leg_b):
        lx, ly = gx0 + 115, gy0 + 76 + idx * 13
        da = f' stroke-dasharray="{dsh}"' if dsh else ""
        svg.append(f'<line x1="{lx}" y1="{ly-3}" x2="{lx+16}" y2="{ly-3}" stroke="{col}" stroke-width="2.0"{da}/>')
        svg.append(f'<text x="{lx+20}" y="{ly}" class="leg">{esc(txt)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Edge-to-vertex ratio r = |E| / |B|</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">P(dim ker_F_N &gt; 0)</text>')

    # =========================================================================
    # PANEL C: Core Cold E(F_p) 2-Core Survival vs Matched Random H_k (28 Curves)
    # =========================================================================
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+20}" class="ptitle">C. Core Cold E(F_p) Audit (28 Curves): 2-Core &amp; Rigid SGE Stall</text>'
    )
    gx0, gy0, gw, gh = px + 54, py + 36, pw - 74, ph - 78
    x_min, x_max = 0.65, 1.05

    def map_c(rx, vy):
        return (
            gx0 + (rx - x_min) / (x_max - x_min) * gw,
            gy0 + gh - vy * gh,
        )

    for yt in [0.0, 0.25, 0.50, 0.75, 1.0]:
        _, yy = map_c(x_min, yt)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yt:.2f}</text>')
    for xt in [0.65, 0.75, 0.85, 0.95, 1.05]:
        xx, _ = map_c(xt, 0.0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+13}" text-anchor="middle" class="tick">{xt:.2f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Shaded rigid SGE stall band r in [0.95, 1.02]
    sx1, _ = map_c(0.95, 0.0)
    sx2, _ = map_c(1.02, 0.0)
    svg.append(f'<rect x="{sx1:.1f}" y="{gy0}" width="{sx2-sx1:.1f}" height="{gh}" fill="#fef3c7" fill-opacity="0.55"/>')
    svg.append(f'<text x="{(sx1+sx2)/2:.1f}" y="{gy0+gh-8}" text-anchor="middle" class="note" style="fill:#92400e;font-weight:600">SGE stall</text>')

    for k, col in [(3, "#7c3aed"), (4, "#dc2626")]:
        rows_k = [r for r in p3_rows if r["k"] == k]
        pts_null = [map_c(r["r"], r["null_v_core"]) for r in rows_k]
        pts_real = [map_c(r["r"], r["real_v_core"]) for r in rows_k]
        polyline(pts_null, col, 1.6, dash="5,3")
        polyline(pts_real, col, 2.3)
        for x, y in pts_real:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.6" fill="{col}"/>')

    leg_c = [
        ("#dc2626", None, f"Real E(F_p) S_5 (k=4): r=0.95 v_core={p3_sum['k4_real_v_core_r095']:.3f}"),
        ("#dc2626", "5,3", "Matched H_4 null (Z=-0.05 at r=0.95)"),
        ("#7c3aed", None, f"Real E(F_p) S_4 (k=3): r=0.95 v_core={p3_sum['k3_real_v_core_r095']:.3f}"),
        ("#7c3aed", "5,3", "Matched H_3 null (Z=-0.86 at r=0.95)"),
    ]
    for idx, (col, dsh, txt) in enumerate(leg_c):
        lx, ly = gx0 + 10, gy0 + 16 + idx * 14
        da = f' stroke-dasharray="{dsh}"' if dsh else ""
        svg.append(f'<line x1="{lx}" y1="{ly-3}" x2="{lx+16}" y2="{ly-3}" stroke="{col}" stroke-width="2.1"{da}/>')
        svg.append(f'<text x="{lx+20}" y="{ly}" class="leg">{esc(txt)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Edge-to-vertex ratio r = |E| / |B| (|B| in {{64, 128, 256}})</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">2-Core Survival Fraction |V_core| / |B|</text>')

    # =========================================================================
    # PANEL D: End-to-End Live ECDLP Scaling (12b..18b, 28 Curves)
    # =========================================================================
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+20}" class="ptitle">D. Live ECDLP Scaling (28 Curves, 12b..18b, 100% Verified)</text>'
    )
    gx0, gy0, gw, gh = px + 54, py + 36, pw - 74, ph - 78
    x_min, x_max = 11.0, 18.2
    y_min, y_max = 11.0, 23.0

    def map_d(lx, ly):
        return (
            gx0 + (lx - x_min) / (x_max - x_min) * gw,
            gy0 + gh - (ly - y_min) / (y_max - y_min) * gh,
        )

    for yt in [12, 14, 16, 18, 20, 22]:
        _, yy = map_d(x_min, yt)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yt}</text>')
    for xt in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_d(xt, y_min)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+13}" text-anchor="middle" class="tick">{xt}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    ols = p4_sum["ols_ops30"]
    series_d = [
        ("s3_ic_m2", "s3_total_ops30", "#dc2626", f"S_3 m=2 IC (slope {ols['s3_ic_m2']['slope']:.3f}, 140.9x @18b)"),
        ("s4_ic_m3_mitm", "s4_total_ops30", "#7c3aed", f"S_4 m=3 MITM IC (slope {ols['s4_ic_m3_mitm']['slope']:.3f}, 9.2x @18b)"),
        ("pollard_rho_w16_neg", "rho_ops30_mean", "#059669", f"W=16 <-1>-rho (slope {ols['pollard_rho_w16_neg']['slope']:.3f}, 768 B RAM)"),
    ]
    for key, col_field, col, _ in series_d:
        fit = ols[key]
        p_lo = map_d(11.1, fit["slope"] * 11.1 + fit["intercept"])
        p_hi = map_d(18.0, fit["slope"] * 18.0 + fit["intercept"])
        polyline([p_lo, p_hi], col, 2.1)
        for row in p4_rows:
            lx = math.log2(row["order"])
            ly = math.log2(row[col_field])
            cx, cy = map_d(lx, ly)
            svg.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="2.7" fill="{col}" fill-opacity="0.82"/>')

    for idx, (_, _, col, lbl) in enumerate(series_d):
        lx, ly = gx0 + 10, gy0 + 16 + idx * 14
        svg.append(f'<line x1="{lx}" y1="{ly-3}" x2="{lx+16}" y2="{ly-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{lx+20}" y="{ly}" class="leg">{esc(lbl)}</text>')

    svg.append(
        f'<text x="{gx0+gw-4}" y="{gy0+gh-10}" text-anchor="end" class="note" style="fill:#0f172a;font-weight:600">S_4 &amp; S_3 lose to rho on 28/28 (100%) curves</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Curve order log_2(N)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Total Cost log_2(ops30)</text>')

    svg.append("</svg>\n")
    svg_path = study_dir / "REPORT.svg"
    pdf_path = study_dir / "REPORT.pdf"
    svg_path.write_text("\n".join(svg))
    subprocess.run(
        ["rsvg-convert", "-f", "pdf", "-o", str(pdf_path), str(svg_path)],
        check=True,
    )
    print(
        f"Wrote {svg_path.name} ({svg_path.stat().st_size} B) and {pdf_path.name} ({pdf_path.stat().st_size} B)"
    )


if __name__ == "__main__":
    main()
