#!/usr/bin/env python3
"""Generate publication-grade 4-panel vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-modular-inversion-batch-ic-ceiling/results.json.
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
        (
            repo_root
            / "benchmarks"
            / "20261225-prime-modular-inversion-batch-ic-ceiling"
            / "results.json"
        ).read_text()
    )

    p1 = data["panel1"]
    p2_sum = data["panel2_summary"]
    p2_curves = data["panel2_curves"]
    p3 = data["panel3_crossover"]

    W, H = 1140, 770
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #475569; }
  .ptitle { font-size: 12px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="22" y="27" class="title">Wave 68A: Montgomery u64 REDC &amp; 64-Way Batch-Inverted IC vs Matched Batched Pollard Rho</text>'
    )
    svg.append(
        '<text x="22" y="44" class="subtitle">'
        'PRIME-MODULAR-INVERSION-BATCH-IC-CEILING-20261225 (LEAD-ICP-prime-ic-constant-engineering) | '
        'P1: 100.0% parity (B=64: 9.40x wall) | P2: 352/352 cold solves (12..24b) | '
        'Lean 4: 87 theorems, 0 sorry [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 540, 332),
        (580, 56, 540, 332),
        (20, 408, 540, 342),
        (580, 408, 540, 342),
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
    # PANEL A: Panel 1 Positive Control — B-Way Batch Inversion Cost & Speedup
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Control: B-Way Montgomery Batch Inversion (14..24b)</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 44, pw - 96, ph - 98
    brows = p1["batch_rows"]
    max_ops = 32.0
    max_sp = 10.5

    for yv in [0, 5, 10, 15, 20, 25, 30]:
        yy = gy0 + gh - (yv / max_ops) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0+gw}" y1="{gy0}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    for sv in [0, 2, 4, 6, 8, 10]:
        yy = gy0 + gh - (sv / max_sp) * gh
        svg.append(f'<text x="{gx0+gw+7}" y="{yy+3:.1f}" class="tick" style="fill:#059669">{sv}x</text>')

    slot_w = gw / len(brows)
    sp_pts = []
    for idx, r in enumerate(brows):
        cx = gx0 + (idx + 0.5) * slot_w
        ops = r["ops30_per_inv"]
        bh = (ops / max_ops) * gh
        bw = 46.0
        svg.append(
            f'<rect x="{cx-bw/2:.1f}" y="{gy0+gh-bh:.1f}" width="{bw:.1f}" height="{bh:.1f}" '
            f'fill="#3b82f6" fill-opacity="0.78" rx="3"/>'
        )
        svg.append(
            f'<text x="{cx:.1f}" y="{gy0+gh-bh-5:.1f}" text-anchor="middle" class="note" style="font-weight:600">'
            f'{ops:.2f}</text>'
        )
        svg.append(
            f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">B={r["batch_size"]}</text>'
        )
        sy = gy0 + gh - (r["wall_speedup_vs_naive"] / max_sp) * gh
        sp_pts.append((cx, sy))

    poly_path(sp_pts, "#059669", "2.4")
    for (cx, sy), r in zip(sp_pts, brows):
        svg.append(f'<circle cx="{cx:.1f}" cy="{sy:.1f}" r="4.2" fill="#059669" stroke="#fff" stroke-width="1.2"/>')
        off_x = -8 if r["batch_size"] == 8 else 6
        off_y = -10 if r["batch_size"] != 1 else -9
        anchor = "end" if r["batch_size"] == 8 else "start"
        svg.append(
            f'<text x="{cx+off_x:.1f}" y="{sy+off_y:.1f}" text-anchor="{anchor}" class="note" style="fill:#059669;font-weight:700">'
            f'{r["wall_speedup_vs_naive"]:.2f}x</text>'
        )

    # Legend & labels (placed in open middle-right gap below speedup curve, away from B=1 bar)
    svg.append(f'<rect x="{gx0+142}" y="{gy0+gh-104:.1f}" width="262" height="34" fill="#ffffff" fill-opacity="0.92" stroke="#e2e8f0" rx="3"/>')
    svg.append(f'<rect x="{gx0+150}" y="{gy0+gh-96:.1f}" width="11" height="10" fill="#3b82f6" fill-opacity="0.78" rx="2"/>')
    svg.append(f'<text x="{gx0+166}" y="{gy0+gh-87:.1f}" class="note">Amortized ops30/inv (1/B inv + 3(B-1)/B mul)</text>')
    svg.append(f'<line x1="{gx0+150}" y1="{gy0+gh-77:.1f}" x2="{gx0+161}" y2="{gy0+gh-77:.1f}" stroke="#059669" stroke-width="2.4"/>')
    svg.append(f'<text x="{gx0+166}" y="{gy0+gh-74:.1f}" class="note" style="fill:#059669">Wall speedup vs naive u128 inv (right axis)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Batch width B (100.0% parity across 40,320 inversions) [pcc:unverified]</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Panel 2 Head-to-Head Scaling (ops30 vs log2 N, 12..24b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Head-to-Head Scaling: 5 Solvers on Cold Prime-Order E(F_p)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 42, pw - 80, ph - 94
    xmin, xmax = 11.4, 24.6
    ymin, ymax = 10.0, 20.0

    def map_b(lx: float, ly: float):
        xx = gx0 + (lx - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (ly - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [10, 12, 14, 16, 18, 20]:
        _, yy = map_b(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 14, 16, 18, 20, 22, 24]:
        xx, _ = map_b(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Group by bits for clean trend curves
    by_bits = defaultdict(list)
    for c in p2_curves:
        by_bits[c["bits"]].append(c)

    series = [
        ("naive_ic_m2", "Naive IC m=2 (16+ a=0.672)", "#94a3b8", "4,3"),
        ("engineered_ic_m3", "Eng IC m=3 (16+ a=0.671)", "#dc2626", ""),
        ("engineered_ic_m2", "Eng IC m=2 +1LP/2C (16+ a=0.617)", "#f59e0b", ""),
        ("naive_rho_affine", "Naive Rho W=16 (a=0.483)", "#6366f1", "4,2"),
        ("engineered_rho_batch64_neg", "Eng Rho 64-lane <-1> (16+ fmul=0.452)", "#059669", ""),
    ]
    for sname, slbl, col, dash in series:
        pts = []
        for b in sorted(by_bits):
            cs = [c for c in by_bits[b] if sname in c["solvers"]]
            if not cs:
                continue
            mx = sum(c["log2_n"] for c in cs) / len(cs)
            my = math.log2(sum(c["solvers"][sname]["mean_ops30"] for c in cs) / len(cs))
            pts.append(map_b(mx, my))
        poly_path(pts, col, "2.1", dash)
        for xx, yy in pts:
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.0" fill="{col}"/>')

    # Legend inside panel B (top-left)
    ly = gy0 + 8
    for sname, slbl, col, dash in series:
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<line x1="{gx0+8}" y1="{ly+4}" x2="{gx0+24}" y2="{ly+4}" stroke="{col}" stroke-width="2.1"{da}/>')
        svg.append(f'<text x="{gx0+29}" y="{ly+7}" class="note">{esc(slbl)}</text>')
        ly += 13

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Curve order log_2(N) vs exact total ops30 (all phases charged) [pcc:unverified]</text>')

    # -------------------------------------------------------------------------
    # PANEL C: 20-Bit Shootout Comparison (ops30, wall time, peak RAM)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. 20-Bit Cold Shootout: ops30 Ratio vs Eng Rho + Peak RAM</text>'
    )
    gx0, gy0, gw, gh = px + 132, py + 44, pw - 270, ph - 98
    c20 = by_bits[20]
    def m20(sv, f):
        return sum(c["solvers"][sv][f] for c in c20) / len(c20)

    base_ops = m20("engineered_rho_batch64_neg", "mean_ops30")
    bars = [
        ("Eng Rho 64-lane <-1>", 1.0, m20("engineered_rho_batch64_neg", "max_peak_ram"), m20("engineered_rho_batch64_neg", "mean_wall_us"), "#059669"),
        ("Naive Rho W=16", m20("naive_rho_affine", "mean_ops30") / base_ops, m20("naive_rho_affine", "max_peak_ram"), m20("naive_rho_affine", "mean_wall_us"), "#6366f1"),
        ("Eng IC m=2 (1LP+2C)", m20("engineered_ic_m2", "mean_ops30") / base_ops, m20("engineered_ic_m2", "max_peak_ram"), m20("engineered_ic_m2", "mean_wall_us"), "#f59e0b"),
        ("Eng IC m=3 (T2+2C)", m20("engineered_ic_m3", "mean_ops30") / base_ops, m20("engineered_ic_m3", "max_peak_ram"), m20("engineered_ic_m3", "mean_wall_us"), "#dc2626"),
        ("Naive IC m=2 (Dense)", m20("naive_ic_m2", "mean_ops30") / base_ops, m20("naive_ic_m2", "max_peak_ram"), m20("naive_ic_m2", "mean_wall_us"), "#64748b"),
    ]
    max_log = 2.0  # up to 100x
    for lv, lbl in [(0.0, "1x"), (0.5, "3.2x"), (1.0, "10x"), (1.5, "31.6x"), (2.0, "100x")]:
        xx = gx0 + (lv / max_log) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{lbl}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bh = 25.0
    gap = gh / len(bars)
    for idx, (lbl, ratio, mem_b, wall_us, col) in enumerate(bars):
        yy = gy0 + idx * gap + (gap - bh) / 2.0
        bw = max(6.0, math.log10(max(1.0, ratio)) / max_log * gw)
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.85" rx="3"/>')
        mem_s = f"{mem_b:.0f} B" if mem_b < 1024 else f"{mem_b/1024:.1f} KiB"
        svg.append(
            f'<text x="{gx0+bw+6:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="font-weight:600">'
            f'{ratio:.1f}x ({wall_us:.0f} us, {mem_s})</text>'
        )

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">20b ops30 ratio vs Eng Rho (log10 scale), wall time &amp; peak RAM [pcc:unverified]</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Panel 3 Constant-vs-Exponent Crossover Ceiling (16..256b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Constant-vs-Exponent Ceiling (16..256b): log_2((IC/K) / Rho)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 42, pw - 80, ph - 94
    xmin, xmax = 16.0, 256.0
    ymin, ymax = -20.0, 72.0

    def map_d(b: float, g: float):
        xx = gx0 + (b - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (g - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [-20, -10, 0, 10, 20, 30, 40, 50, 60, 70]:
        _, yy = map_d(16, yv)
        cls = "axis" if yv == 0 else "grid"
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="{cls}"/>')
        sign = "+" if yv > 0 else ""
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{sign}{yv}b</text>')
    for xv in [16, 64, 128, 192, 256]:
        xx, _ = map_d(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Shade "Rho wins" region (y > 0) lightly
    _, y_zero = map_d(16, 0)
    svg.append(
        f'<rect x="{gx0}" y="{gy0}" width="{gw}" height="{y_zero-gy0:.1f}" fill="#fee2e2" fill-opacity="0.28"/>'
    )
    svg.append(
        f'<text x="{gx0+gw-6}" y="{gy0+14}" text-anchor="end" class="note" style="fill:#991b1b;font-weight:700">'
        f'Matched Eng Rho wins (IC loses by 2^(+y))</text>'
    )

    c_rho = p3["c_rho_ops30"]
    c_ic2 = p3["c_ic2_ops30"]
    c_ic3 = p3["c_ic3_ops30"]
    curves_d = [
        ("m=3 (a=3/4), K=1", 0.75, c_ic3, 1.0, "#dc2626", ""),
        ("m=3 (a=3/4), K=10^6 (N0=78b)", 0.75, c_ic3, 1e6, "#dc2626", "5,3"),
        ("m=2 (a=2/3), K=1", 2.0 / 3.0, c_ic2, 1.0, "#d97706", ""),
        ("m=2 (a=2/3), K=10^6 (N0=121b)", 2.0 / 3.0, c_ic2, 1e6, "#d97706", "5,3"),
    ]
    for lbl, alpha, cic, kval, col, dash in curves_d:
        delta = alpha - 0.5
        lr = math.log2(kval * c_rho / cic)
        pts = []
        for b in [16, 32, 64, 96, 128, 160, 192, 224, 256]:
            gap_b = delta * b - lr
            if ymin <= gap_b <= ymax:
                pts.append(map_d(b, gap_b))
        if pts:
            poly_path(pts, col, "2.0", dash)
        # Mark 256b endpoint
        g256 = delta * 256.0 - lr
        x256, y256 = map_d(256.0, g256)
        svg.append(f'<circle cx="{x256:.1f}" cy="{y256:.1f}" r="3.4" fill="{col}"/>')

    # Legend in Panel D (bottom-right)
    lx, ly = gx0 + 8, gy0 + 8
    for lbl, _, _, _, col, dash in curves_d:
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<line x1="{lx}" y1="{ly+4}" x2="{lx+18}" y2="{ly+4}" stroke="{col}" stroke-width="2.0"{da}/>')
        svg.append(f'<text x="{lx+23}" y="{ly+7}" class="note">{esc(lbl)}</text>')
        ly += 13

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Cryptographic curve size log_2(N) (calibrated constants + Lean 4 witnesses) [pcc:unverified]</text>')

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
