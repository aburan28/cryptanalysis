#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-bin-prime-pdp-sat-f4-closure/results.json.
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
        (repo_root / "benchmarks" / "20261225-bin-prime-pdp-sat-f4-closure" / "results.json").read_text()
    )

    p1 = data["panel1_summary"]
    p2 = data["panel2_summary"]
    p3 = data["panel3_summary"]
    cells = data["panel2_cell_summaries"]
    ols_pooled = data["panel2_ols_pooled"]
    fp_bits = data["panel3_by_bits"]

    W, H = 1120, 760
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #4a5568; }
  .ptitle { font-size: 11.8px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9px; fill: #475569; }
  .lbl { font-size: 9.5px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="24" y="27" class="title">Wave 59B: Binary &amp; Prime-Field PDP — CDCL (CaDiCaL, Kissat) vs Groebner F4 (msolve) vs Exact MITM</text>'
    )
    svg.append(
        f'<text x="24" y="44" class="subtitle">Resolves LEAD-ICP-icperf-binary-pdp-solver (H-ICPERF-c9380d) &amp; LEAD-ICB-decomposition-encoding-and-sat | 0 uncensored discrepancies across 506 runs | 80 Lean 4 theorems (0 sorry) [pcc:unverified]</text>'
    )

    # 2x2 Panel cards
    cards = [
        (20, 58, 530, 336, "Panel A: Binary S4 (m=3, n=17, direct) — Wall Time Across All 4 Solvers"),
        (570, 58, 530, 336, "Panel B: S4 (m=3) OLS Scaling Exponent alpha vs Sub-Rho Threshold (0.50)"),
        (20, 408, 530, 336, "Panel C: Encoding Constant-Factor Ceilings (E-Membership &amp; Sm Symmetrisation)"),
        (570, 408, 530, 336, "Panel D: Prime-Field E(F_p) S3 (b=6..10) — Blowup Over Exact MITM"),
    ]
    for x, y, w, h, title in cards:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')
        svg.append(f'<text x="{x+14}" y="{y+22}" class="ptitle">{title}</text>')

    # -------------------------------------------------------------------------
    # PANEL A: S4 (m=3, n=17, direct) log10(wall_ms) vs l in {3, 4, 5}
    # -------------------------------------------------------------------------
    px, py, pw, ph = 20, 58, 530, 336
    gx0, gy0, gw, gh = px + 66, py + 42, pw - 90, ph - 92
    ymin_a, ymax_a = -2.0, 4.2  # 0.01 ms to ~16,000 ms
    def map_xa(lv: float) -> float:
        return gx0 + (lv - 2.7) / (5.3 - 2.7) * gw
    def map_ya(val_ms: float) -> float:
        lg = math.log10(max(val_ms, 0.01))
        return gy0 + gh - (lg - ymin_a) / (ymax_a - ymin_a) * gh

    for p10 in [-2, -1, 0, 1, 2, 3, 4]:
        yy = gy0 + gh - (p10 - ymin_a) / (ymax_a - ymin_a) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        lbl = { -2: "0.01", -1: "0.1", 0: "1", 1: "10", 2: "100", 3: "1k", 4: "10k" }[p10]
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{lbl} ms</text>')
    for lv in [3, 4, 5]:
        xx = map_xa(float(lv))
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">l = {lv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    s4_17_dir = sorted([c for c in cells if c["m"] == 3 and c["n"] == 17 and c["enc"] == "direct"], key=lambda r: r["l"])
    series_a = [
        ("kissat_ms", "#dc2626", "Kissat 4.0.3 (CDCL, >=27.8x F4 at l=5)"),
        ("cadical_ms", "#ea580c", "CaDiCaL 2.1.3 (CDCL, 21.9x F4 at l=5)"),
        ("msolve_ms", "#2563eb", "msolve 0.11.0 (GF(2) F4, d_F4=4)"),
        ("mitm_ms", "#059669", "Exact MITM (beats all 3 on 328/328 cells)"),
    ]
    for key, col, _ in series_a:
        pts = [(map_xa(float(r["l"])), map_ya(r[key])) for r in s4_17_dir]
        d_str = " ".join(f"{'M' if i==0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        svg.append(f'<path d="{d_str}" fill="none" stroke="{col}" stroke-width="2.2"/>')
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.5" fill="{col}"/>')

    # Annotate 21.9x structural gap at l=5
    r5 = s4_17_dir[-1]
    x5 = map_xa(5.0)
    y_cad5 = map_ya(r5["cadical_ms"])
    y_ms5 = map_ya(r5["msolve_ms"])
    svg.append(f'<line x1="{x5+10:.1f}" y1="{y_cad5:.1f}" x2="{x5+10:.1f}" y2="{y_ms5:.1f}" stroke="#0f172a" stroke-width="1.2" stroke-dasharray="2,2"/>')
    svg.append(f'<text x="{x5+14:.1f}" y="{(y_cad5+y_ms5)/2+3:.1f}" class="note" style="font-weight:700">{r5["cadical_over_msolve"]:.1f}x</text>')

    # Legend box Panel A (bottom-left above MITM or top-left)
    svg.append(f'<rect x="{gx0+6}" y="{gy0+4}" width="248" height="58" fill="#ffffff" fill-opacity="0.95" stroke="#cbd5e1" rx="4"/>')
    for idx, (_, col, lbl) in enumerate(series_a):
        ly = gy0 + 16 + idx * 13
        svg.append(f'<line x1="{gx0+12}" y1="{ly}" x2="{gx0+26}" y2="{ly}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+31}" y="{ly+3}" class="note">{esc(lbl)}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Subspace dimension l (S4 UNSAT on GF(2^17), Koblitz + generic)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Mean UNSAT wall time (log scale)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: S4 (m=3) OLS Scaling Exponent alpha across 4 encodings & solvers
    # -------------------------------------------------------------------------
    px, py, pw, ph = 570, 58, 530, 336
    gx0, gy0, gw, gh = px + 62, py + 42, pw - 84, ph - 92
    ymax_b = 4.2
    def map_yb(val: float) -> float:
        return gy0 + gh - (val / ymax_b) * gh

    for yv in [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0]:
        yy = map_yb(yv)
        cls = "grid"
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="{cls}"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.1f}</text>')
    # Sub-rho threshold line at alpha = 0.50
    y_thr = map_yb(0.5)
    svg.append(f'<line x1="{gx0}" y1="{y_thr:.1f}" x2="{gx0+gw}" y2="{y_thr:.1f}" stroke="#dc2626" stroke-width="1.8" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{gx0+gw-4}" y="{y_thr-4:.1f}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:700">Sub-rho threshold: alpha &lt; m/2 - 1 = 0.50</text>')

    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    s4_ols_map = {r["enc"]: r for r in ols_pooled if r["m"] == 3}
    enc_order = [("direct", "direct"), ("sym", "sym"), ("emem", "emem"), ("sym_emem", "sym+emem")]
    bar_metrics = [
        ("cadical_conflicts", "#ea580c", "CaDiCaL conflicts"),
        ("kissat_conflicts", "#dc2626", "Kissat conflicts"),
        ("msolve_peak_cells", "#2563eb", "msolve peak cells"),
        ("mitm_ops", "#059669", "Exact MITM ops"),
    ]
    grp_w = gw / 4.0
    bw = 18.0
    for gi, (ekey, elbl) in enumerate(enc_order):
        rec = s4_ols_map[ekey]
        cx = gx0 + grp_w * (gi + 0.5)
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{elbl}</text>')
        for bi, (mkey, col, _) in enumerate(bar_metrics):
            val = rec[mkey]["slope"]
            bx = cx - 2 * bw + bi * bw + 1
            by = map_yb(min(ymax_b, val))
            bh = (gy0 + gh) - by
            svg.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bw-2:.1f}" height="{bh:.1f}" fill="{col}" opacity="0.88"/>')
            svg.append(f'<text x="{bx+(bw-2)/2:.1f}" y="{by-3:.1f}" text-anchor="middle" style="font-size:7.6px;fill:#1e293b">{val:.2f}</text>')

    svg.append(f'<rect x="{gx0+6}" y="{gy0+4}" width="265" height="32" fill="#ffffff" fill-opacity="0.95" stroke="#cbd5e1" rx="4"/>')
    for bi, (_, col, lbl) in enumerate(bar_metrics):
        rx = gx0 + 12 + (bi % 2) * 130
        ry = gy0 + 15 + (bi // 2) * 13
        svg.append(f'<rect x="{rx}" y="{ry-7}" width="9" height="9" fill="{col}"/>')
        svg.append(f'<text x="{rx+13}" y="{ry+1}" class="note">{lbl}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Encoding variant (EVERY solver &amp; encoding stays strictly &gt;&gt; 0.50)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">OLS exponent alpha in log2(cost) vs l</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Constant-factor reduction ceilings (Measured vs Lean 4 Theoretical Ceiling)
    # -------------------------------------------------------------------------
    px, py, pw, ph = 20, 408, 530, 336
    gx0, gy0, gw, gh = px + 62, py + 42, pw - 84, ph - 92
    # Log2 scale from 1x (0) to 64x (6)
    ymax_c = 6.0
    def map_yc(factor: float) -> float:
        return gy0 + gh - (math.log2(max(factor, 1.0)) / ymax_c) * gh

    for p2v in [0, 1, 2, 3, 4, 5, 6]:
        yy = gy0 + gh - (p2v / ymax_c) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{1<<p2v}x</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bars_c = [
        ("S3 sym", p2["sym_s3_conflict_reduction_geomean"], 2.0, "2! = 2x"),
        ("S3 emem", p2["emem_s3_conflict_reduction_geomean"], 4.0, "2^2 = 4x"),
        ("S4 sym", p2["sym_s4_conflict_reduction_geomean"], 6.0, "3! = 6x"),
        ("S4 emem", p2["emem_s4_conflict_reduction_geomean"], 8.0, "2^3 = 8x"),
        ("S4 sym+emem", p2["sym_emem_s4_conflict_reduction_geomean"], 48.0, "48x"),
    ]
    cw = gw / len(bars_c)
    for idx, (lbl, meas, ceil_v, ceil_lbl) in enumerate(bars_c):
        cx = gx0 + cw * (idx + 0.5)
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{lbl}</text>')
        y_m = map_yc(meas)
        y_c = map_yc(ceil_v)
        # Ceiling bar (light outline)
        svg.append(f'<rect x="{cx-22:.1f}" y="{y_c:.1f}" width="20" height="{gy0+gh-y_c:.1f}" fill="#e2e8f0" stroke="#64748b" stroke-width="1"/>')
        svg.append(f'<text x="{cx-12:.1f}" y="{y_c-3:.1f}" text-anchor="middle" style="font-size:7.8px;fill:#475569">{ceil_lbl}</text>')
        # Measured bar
        svg.append(f'<rect x="{cx+2:.1f}" y="{y_m:.1f}" width="20" height="{gy0+gh-y_m:.1f}" fill="#0284c7"/>')
        svg.append(f'<text x="{cx+12:.1f}" y="{y_m-3:.1f}" text-anchor="middle" style="font-size:8px;font-weight:700;fill:#0369a1">{meas:.2f}x</text>')

    svg.append(f'<rect x="{gx0+6}" y="{gy0+4}" width="278" height="44" fill="#ffffff" fill-opacity="0.95" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<rect x="{gx0+12}" y="{gy0+11}" width="10" height="10" fill="#e2e8f0" stroke="#64748b"/>')
    svg.append(f'<text x="{gx0+27}" y="{gy0+19}" class="note">Lean 4 proved ceiling (2^m, m!, 2^m * m!)</text>')
    svg.append(f'<rect x="{gx0+12}" y="{gy0+26}" width="10" height="10" fill="#0284c7"/>')
    svg.append(f'<text x="{gx0+27}" y="{gy0+34}" class="note">Measured CaDiCaL UNSAT conflict reduction (geomean)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Twist ablation: 24/24 SAT_TWIST_ONLY eliminated, 24/24 SAT_ON_CURVE preserved</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">UNSAT reduction factor (log2 scale)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Prime-Field E(F_p) S3 (b = 6..10) Wall Time & Blowup Over MITM
    # -------------------------------------------------------------------------
    px, py, pw, ph = 570, 408, 530, 336
    gx0, gy0, gw, gh = px + 66, py + 42, pw - 90, ph - 92
    ymin_d, ymax_d = -2.5, 4.0
    def map_xd(bv: float) -> float:
        return gx0 + (bv - 5.7) / (10.3 - 5.7) * gw
    def map_yd(val_ms: float) -> float:
        lg = math.log10(max(val_ms, 0.003))
        return gy0 + gh - (lg - ymin_d) / (ymax_d - ymin_d) * gh

    for p10 in [-2, -1, 0, 1, 2, 3, 4]:
        yy = gy0 + gh - (p10 - ymin_d) / (ymax_d - ymin_d) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        lbl = { -2: "0.01", -1: "0.1", 0: "1", 1: "10", 2: "100", 3: "1k", 4: "10k" }[p10]
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{lbl} ms</text>')
    for r in fp_bits:
        xx = map_xd(float(r["bits"]))
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{r["bits"]}b (|B|={r["fb_size"]})</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    series_d = [
        ("kissat_ms", "#dc2626", f"Bit-blasted Kissat ({p3['b10_kissat_over_mitm']:,.0f}x MITM at 10b)"),
        ("cadical_ms", "#ea580c", f"Bit-blasted CaDiCaL ({p3['b10_cadical_over_mitm']:,.0f}x MITM at 10b)"),
        ("msolve_ms", "#2563eb", f"Native F_p msolve F4 (d=|B|+3, {p3['b10_msolve_over_mitm']:,.0f}x MITM)"),
        ("mitm_ms", "#059669", "Exact hash-table MITM O(|B|) (25/25 parity)"),
    ]
    for key, col, _ in series_d:
        pts = [(map_xd(float(r["bits"])), map_yd(r[key])) for r in fp_bits]
        d_str = " ".join(f"{'M' if i==0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        svg.append(f'<path d="{d_str}" fill="none" stroke="{col}" stroke-width="2.2"/>')
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.4" fill="{col}"/>')

    svg.append(f'<rect x="{gx0+6}" y="{gy0+106}" width="268" height="58" fill="#ffffff" fill-opacity="0.95" stroke="#cbd5e1" rx="4"/>')
    for idx, (_, col, lbl) in enumerate(series_d):
        ly = gy0 + 118 + idx * 13
        svg.append(f'<line x1="{gx0+12}" y1="{ly}" x2="{gx0+26}" y2="{ly}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+31}" y="{ly+3}" class="note">{esc(lbl)}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime-order E(F_p) bit-width b (20/20 Pollard rho verified; transfers_to_F_p = false)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Mean S3 solve time (log scale)</text>')

    svg.append("</svg>\n")
    svg_path = study_dir / "REPORT.svg"
    pdf_path = study_dir / "REPORT.pdf"
    svg_path.write_text("\n".join(svg))
    subprocess.run(["rsvg-convert", "-f", "pdf", "-o", str(pdf_path), str(svg_path)], check=True)
    print(f"Wrote {svg_path.name} ({svg_path.stat().st_size} B) and {pdf_path.name} ({pdf_path.stat().st_size} B)")


if __name__ == "__main__":
    main()
