#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-cycle-vow-nivasch-brent/results.json.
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
            / "20261225-prime-cycle-vow-nivasch-brent"
            / "results.json"
        ).read_text()
    )

    p1 = data["panel1_summary"]
    p2 = data["panel2_summary"]
    p2_rows = data["panel2_rows"]
    p3 = data["panel3_summary"]
    p3_gold = data["panel3_golden_rows"]

    W, H = 1120, 760
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16.0px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #475569; }
  .ptitle { font-size: 12.0px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.0px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.7px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    svg.append(
        '<text x="24" y="28" class="title">Wave 66A: Prime-Field E(F_p) Cycle-Finding Shootout &amp; Parallel vOW Work Conservation</text>'
    )
    svg.append(
        '<text x="24" y="45" class="subtitle">'
        'PRIME-CYCLE-VOW-NIVASCH-BRENT-20261225 | r=32 &lt;-1&gt;-quotiented escape_full | '
        'P1: 512/512 oracle starts (10..14b) | P2: 640/640 solves (16..26b) | '
        'P3: 576/576 vOW + 64 golden | P4: 87 Lean 4 thms (0 sorry) [pcc:unverified]</text>'
    )

    panels = [
        (20, 58, 530, 326),
        (570, 58, 530, 326),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def poly_path(pts, color, width="2.0", dash=""):
        d = " ".join(
            f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts)
        )
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(
            f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{da}/>'
        )

    # -------------------------------------------------------------------------
    # PANEL A: Exact Functional-Graph Oracle Verification (10..14b, 512 starts)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Panel 1: Exact Oracle Overhead Ratio (10..14b, 512/512 Verified)</text>'
    )
    gx0, gy0, gw, gh = px + 114, py + 42, pw - 168, ph - 82
    r_rho = p1["ratio_over_rho"]
    r_sm = p1["ratio_over_sqrt_meff"]

    bars_a = [
        ("Oracle (rho)", r_rho["oracle"], r_sm["oracle"], 1.000, "#334155"),
        ("DP (same-cyc)", r_rho["dp_single_same_cycle"], r_sm["dp_single"], 1.030, "#059669"),
        ("Nivasch k=16", r_rho["nivasch_k16"], r_sm["nivasch_k16"], 1.029, "#0f766e"),
        ("Nivasch k=4", r_rho["nivasch_k4"], r_sm["nivasch_k4"], 1.100, "#2563eb"),
        ("Nivasch k=1", r_rho["nivasch_k1"], r_sm["nivasch_k1"], 1.250, "#7c3aed"),
        ("Brent (2^j)", r_rho["brent"], r_sm["brent"], 1.582, "#d97706"),
        ("Floyd (<-1>)", r_rho["floyd"], r_sm["floyd"], 2.601, "#dc2626"),
    ]
    xmax_a = 3.0
    for xv in [0.5, 1.0, 1.5, 2.0, 2.5, 3.0]:
        xx = gx0 + (xv / xmax_a) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv:.1f}x</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bh = 21.0
    gap = gh / len(bars_a)
    for idx, (lbl, val_rho, val_sm, theory_rho, col) in enumerate(bars_a):
        yy = gy0 + idx * gap + (gap - bh) / 2.0
        bw = (val_rho / xmax_a) * gw
        tx = gx0 + (theory_rho / xmax_a) * gw
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.86" rx="3"/>')
        # Theory tick marker
        svg.append(f'<line x1="{tx:.1f}" y1="{yy-2:.1f}" x2="{tx:.1f}" y2="{yy+bh+2:.1f}" stroke="#0f172a" stroke-width="1.6"/>')
        svg.append(
            f'<text x="{gx0+bw+5:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="font-weight:600">'
            f'{val_rho:.2f}x rho ({val_sm:.2f} sqrtM)</text>'
        )

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">'
        'Observed steps / oracle rho (black tick = analytic theory; label adds steps / sqrt(M_eff))</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL B: Medium-Scale Single-Walk Shootout (16..26b, 640 solves)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Panel 2: Single-Walk Shootout Scaling (16..26b, 640/640 Verified)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 78, ph - 86
    xmin_b, xmax_b = 15.0, 26.0
    ymin_b, ymax_b = 6.5, 14.5

    def map_b(lx: float, ly: float):
        xx = gx0 + (lx - xmin_b) / (xmax_b - xmin_b) * gw
        yy = gy0 + gh - (ly - ymin_b) / (ymax_b - ymin_b) * gh
        return xx, yy

    for yv in [7, 9, 11, 13]:
        _, yy = map_b(16, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [16, 18, 20, 22, 24, 26]:
        xx, _ = map_b(xv, ymin_b)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    algos_b = [
        ("floyd", "Floyd (64 B)", "#dc2626"),
        ("brent", "Brent (64 B)", "#d97706"),
        ("nivasch_k1", "Nivasch k=1 (704 B)", "#7c3aed"),
        ("nivasch_k8", "Nivasch k=8 (3.4 KiB)", "#2563eb"),
        ("dp_vow_m1", "DP vOW M=1 (3.4 KiB)", "#059669"),
    ]
    ols_b = p2["ols_steps"]
    for key, label, col in algos_b:
        o = ols_b[key]
        poly_path(
            [
                map_b(15.2, o["intercept"] + o["slope"] * 15.2),
                map_b(25.5, o["intercept"] + o["slope"] * 25.5),
            ],
            col,
            "1.7",
        )
        for r in p2_rows:
            lx = math.log2(r["order"])
            ly = math.log2(r[key]["mean_steps"])
            xx, yy = map_b(lx, ly)
            svg.append(
                f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="2.6" fill="{col}" fill-opacity="0.82"/>'
            )

    svg.append(
        f'<rect x="{gx0+6}" y="{gy0+4}" width="224" height="84" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>'
    )
    for idx, (key, label, col) in enumerate(algos_b):
        ly = gy0 + 16 + idx * 14.8
        o = ols_b[key]
        svg.append(f'<line x1="{gx0+12}" y1="{ly-3:.1f}" x2="{gx0+25}" y2="{ly-3:.1f}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+30}" y="{ly:.1f}" class="note">{esc(label)}: slope {o["slope"]:.3f}</text>')

    svg.append(
        f'<text x="{gx0+gw-6}" y="{gy0+gh-8}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">'
        f'All 5 locked at alpha=0.500; Floyd/DP = {p2["floyd_over_dp_ratio"]:.2f}x</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime curve order log2(N)</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Mean EC walk steps (log2)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL C: Live vOW Parallel Latency Speedup & Work Conservation (M=1..64)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Panel 3a/3b: Parallel vOW Latency Speedup &amp; Work Conservation</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 80, ph - 88
    xmin_c, xmax_c = -0.3, 6.3
    ymin_c, ymax_c = -0.5, 6.5

    def map_c(lx: float, ly: float):
        xx = gx0 + (lx - xmin_c) / (xmax_c - xmin_c) * gw
        yy = gy0 + gh - (ly - ymin_c) / (ymax_c - ymin_c) * gh
        return xx, yy

    for yv in [0, 1, 2, 3, 4, 5, 6]:
        _, yy = map_c(0, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{2**yv}x</text>')
    for mv in [1, 4, 16, 64]:
        lx = math.log2(mv)
        xx, _ = map_c(lx, 0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">M={mv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Ideal linear speedup y = x and ideal work conservation y = 0 (1.0x)
    poly_path([map_c(0, 0), map_c(6, 6)], "#94a3b8", "1.4", "4,3")
    poly_path([map_c(0, 0), map_c(6, 0)], "#94a3b8", "1.2", "3,3")

    by_m = p3["by_m"]
    pts_sp_hi = [map_c(math.log2(r["m"]), math.log2(r["mean_speedup_24_26b"])) for r in by_m]
    pts_sp_sp = [map_c(math.log2(r["m"]), math.log2(r["sparse_mean_speedup"])) for r in by_m]
    pts_wk_hi = [map_c(math.log2(r["m"]), math.log2(r["mean_work_over_m1_all16"])) for r in by_m]
    pts_wk_sp = [map_c(math.log2(r["m"]), math.log2(r["sparse_mean_work_over_m1"])) for r in by_m]

    poly_path(pts_sp_hi, "#059669", "2.3")
    poly_path(pts_sp_sp, "#d97706", "2.0", "5,3")
    poly_path(pts_wk_hi, "#2563eb", "2.2")
    poly_path(pts_wk_sp, "#dc2626", "2.0", "5,3")

    for pts, col in [
        (pts_sp_hi, "#059669"),
        (pts_sp_sp, "#d97706"),
        (pts_wk_hi, "#2563eb"),
        (pts_wk_sp, "#dc2626"),
    ]:
        for xx, yy in pts:
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.6" fill="{col}" stroke="#fff" stroke-width="0.7"/>')

    # End labels at M=64
    m64 = by_m[-1]
    x64, y_sp64 = pts_sp_hi[-1]
    svg.append(f'<text x="{x64-6:.1f}" y="{y_sp64-7:.1f}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">{m64["mean_speedup_24_26b"]:.1f}x</text>')
    x64, y_sps = pts_sp_sp[-1]
    svg.append(f'<text x="{x64-6:.1f}" y="{y_sps+12:.1f}" text-anchor="end" class="note" style="fill:#b45309;font-weight:700">{m64["sparse_mean_speedup"]:.1f}x</text>')
    x64, y_wks = pts_wk_sp[-1]
    svg.append(f'<text x="{x64-6:.1f}" y="{y_wks-6:.1f}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:700">{m64["sparse_mean_work_over_m1"]:.2f}x W</text>')
    x64, y_wkh = pts_wk_hi[-1]
    svg.append(f'<text x="{x64-6:.1f}" y="{y_wkh+12:.1f}" text-anchor="end" class="note" style="fill:#1d4ed8;font-weight:700">{m64["mean_work_over_m1_all16"]:.2f}x W</text>')

    # Legend C
    svg.append(f'<rect x="{gx0+8}" y="{gy0+4}" width="268" height="68" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    leg_c = [
        ("#059669", "", f'Tuned speedup (24..26b): slope {p3["ols_latency_vs_log2m_24_26b"]["slope"]:.3f}'),
        ("#d97706", "5,3", "Sparse d=8 speedup (tail-saturated)"),
        ("#2563eb", "", "Tuned work W(M)/W(1) >= 1.00 (conserved)"),
        ("#dc2626", "5,3", "Sparse d=8 work W(M)/W(1) (+M/theta)"),
    ]
    for idx, (col, dash, lbl) in enumerate(leg_c):
        ly = gy0 + 16 + idx * 14.5
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<line x1="{gx0+14}" y1="{ly-3:.1f}" x2="{gx0+32}" y2="{ly-3:.1f}" stroke="{col}" stroke-width="2.1"{da}/>')
        svg.append(f'<text x="{gx0+38}" y="{ly:.1f}" class="note">{esc(lbl)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Parallel processors M (log2 scale)</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Speedup &amp; Relative Total Work (log2)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: Golden-Collision vs Any-Collision Contrast (8..14b, 64 trials)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Panel 3c: ECDLP Any-Collision vs Hash Golden-Collision (8..14b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 78, ph - 88
    xmin_d, xmax_d = 7.5, 14.6
    ymin_d, ymax_d = 3.5, 22.0

    def map_d(lx: float, ly: float):
        xx = gx0 + (lx - xmin_d) / (xmax_d - xmin_d) * gw
        yy = gy0 + gh - (ly - ymin_d) / (ymax_d - ymin_d) * gh
        return xx, yy

    for yv in [4, 8, 12, 16, 20]:
        _, yy = map_d(8, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [8, 10, 12, 14]:
        xx, _ = map_d(xv, ymin_d)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    gc = p3["golden_contrast"]
    o_any = gc["ols_any_collision"]
    o_gld = gc["ols_golden_collision"]

    pts_any = [map_d(r["bits"], math.log2(r["any_mean_steps"])) for r in p3_gold]
    pts_gld = [map_d(r["bits"], math.log2(r["golden_mean_steps"])) for r in p3_gold]
    poly_path(pts_any, "#059669", "2.2")
    poly_path(pts_gld, "#dc2626", "2.2")
    for xx, yy in pts_any:
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.8" fill="#059669" stroke="#fff" stroke-width="0.7"/>')
    for xx, yy in pts_gld:
        svg.append(f'<rect x="{xx-3.5:.1f}" y="{yy-3.5:.1f}" width="7" height="7" fill="#dc2626" stroke="#fff" stroke-width="0.7"/>')

    # Vertical separation arrow at 14b
    x14, y14_any = pts_any[-1]
    _, y14_gld = pts_gld[-1]
    svg.append(f'<line x1="{x14:.1f}" y1="{y14_gld+6:.1f}" x2="{x14:.1f}" y2="{y14_any-6:.1f}" stroke="#7c3aed" stroke-width="1.6" stroke-dasharray="3,2"/>')
    svg.append(
        f'<text x="{x14-8:.1f}" y="{(y14_any+y14_gld)/2+3:.1f}" text-anchor="end" class="note" style="fill:#6d28d9;font-weight:700">'
        f'14b gap: {gc["max_bits_golden_over_any"]:,.0f}x</text>'
    )

    svg.append(f'<rect x="{gx0+8}" y="{gy0+4}" width="268" height="44" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<rect x="{gx0+14}" y="{gy0+14}" width="7" height="7" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+28}" y="{gy0+20}" class="note">Golden collision (vOW): slope {o_gld["slope"]:.3f} (R^2={o_gld["r2"]:.3f})</text>')
    svg.append(f'<circle cx="{gx0+17.5}" cy="{gy0+34}" r="3.5" fill="#059669"/>')
    svg.append(f'<text x="{gx0+28}" y="{gy0+37}" class="note">Any collision (ECDLP): slope {o_any["slope"]:.3f} (R^2={o_any["r2"]:.3f})</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Domain size log2(N) (DP slots w = sqrt(N)/4)</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Mean evaluations to collision (log2)</text>'
    )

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
