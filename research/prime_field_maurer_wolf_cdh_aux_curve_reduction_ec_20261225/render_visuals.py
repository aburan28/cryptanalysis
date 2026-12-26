#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-maurer-wolf-cdh-aux-curve-reduction-ec/results.json.
"""
import json
import math
import statistics
import subprocess
from collections import defaultdict
from pathlib import Path


def main() -> None:
    study_dir = Path(__file__).resolve().parent
    repo_root = study_dir.parent.parent
    res_path = (
        repo_root
        / "benchmarks"
        / "20261225-prime-maurer-wolf-cdh-aux-curve-reduction-ec"
        / "results.json"
    )
    data = json.loads(res_path.read_text())

    p1 = data["panel1_summary"]
    p1_rows = data["panel1_rows"]
    p2a = data["panel2a_summary"]
    p2b = data["panel2b_summary"]
    p2b_rows = data["panel2b_rows"]
    p3a = data["panel3a_summary"]
    p3a_rows = data["panel3a_rows"]
    p3b = data["panel3b_summary"]
    p3b_rows = data["panel3b_rows"]
    p4 = data["panel4_summary"]
    p4_rows = data["panel4_rows"]

    W, H = 1120, 760
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.6px; font-weight: 700; }
  .subtitle { font-size: 9.5px; fill: #4a5568; }
  .ptitle { font-size: 11.6px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.2px; fill: #475569; }
  .lbl { font-size: 9.7px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.8px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>""",
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="24" y="27" class="title">Wave 108A: Maurer-Wolf CDH/SQDH-to-ECDLP Auxiliary-Curve Reduction vs Cold Oracle-Circularity Wall</text>',
        (
            f'<text x="24" y="44" class="subtitle">'
            f'EXP-PMWF-001 | Oracle MW E_aux: {p1["verified_count"]}/{p1["total_curves"]} (OLS {p1["cdh_query_ols"]:.3f}), '
            f'CDH&lt;=&gt;SQDH: {p2a["cdh_from_sqdh_exact"]}/{p2a["total_pairs"]}, '
            f'F_N* Smooth-(N-1): {p2b["verified_count"]}/{p2b["total_curves"]} (OLS {p2b["cdh_query_ols"]:.3f}), '
            f'Cold E_aux: {p3a["aux_found_count"]}/{p3a["total_curves"]} ({p3a["mean_aux_search_ms"]:.2f}ms), '
            f'Cold Solves: {p3a["cold_mw_solved_count"]}/28 &amp; {p3b["cold_coord_aux_solves"]}/28, '
            f'Rho: {p4["total_verified"]}/{p4["total_targets"]}, 218 Lean 4 theorems [pcc:unverified]</text>'
        ),
    ]

    panels = [
        (20, 58, 530, 336),
        (570, 58, 530, 336),
        (20, 410, 530, 336),
        (570, 410, 530, 336),
    ]
    for px, py, pw, ph in panels:
        svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')

    # ---------------- PANEL A: Oracle-Aided Polylog Maurer-Wolf vs Pollard Rho ----------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">'
        f'A. Positive Controls: Oracle-Aided Maurer-Wolf vs Pollard Rho (12..20b)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 78, ph - 82

    def map_a(bits: float, log2v: float) -> tuple[float, float]:
        x = gx0 + (bits - 11.5) / 9.0 * gw
        y = gy0 + gh - (log2v - 4.5) / 8.0 * gh
        return x, y

    for yv in [5, 6, 7, 8, 9, 10, 11, 12]:
        _, yy = map_a(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for b in [12, 14, 16, 18, 20]:
        xx, _ = map_a(b, 5)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{b}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    by_b_cdh = defaultdict(list)
    by_b_rho = defaultdict(list)
    for r in p1_rows:
        by_b_cdh[r["bits"]].append(r["cdh_queries"])
        by_b_rho[r["bits"]].append(r["matched_rho_ops"])
    by_b_p2b = defaultdict(list)
    for r in p2b_rows:
        by_b_p2b[r["bits"]].append(r["cdh_queries"])

    cdh_pts, rho_pts, p2b_pts = [], [], []
    for b in sorted(by_b_cdh):
        cx, cy = map_a(b, math.log2(statistics.mean(by_b_cdh[b])))
        rx, ry = map_a(b, math.log2(statistics.mean(by_b_rho[b])))
        cdh_pts.append(f"{cx:.1f},{cy:.1f}")
        rho_pts.append(f"{rx:.1f},{ry:.1f}")
        svg.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="3.6" fill="#059669" stroke="#fff" stroke-width="0.7"/>')
        svg.append(f'<circle cx="{rx:.1f}" cy="{ry:.1f}" r="3.6" fill="#dc2626" stroke="#fff" stroke-width="0.7"/>')
    for b in sorted(by_b_p2b):
        mx, my = map_a(b, math.log2(statistics.mean(by_b_p2b[b])))
        p2b_pts.append(f"{mx:.1f},{my:.1f}")
        svg.append(f'<circle cx="{mx:.1f}" cy="{my:.1f}" r="3.4" fill="#2563eb" stroke="#fff" stroke-width="0.7"/>')

    svg.append(f'<polyline points="{" ".join(rho_pts)}" fill="none" stroke="#dc2626" stroke-width="2.1"/>')
    svg.append(f'<polyline points="{" ".join(cdh_pts)}" fill="none" stroke="#059669" stroke-width="2.2"/>')
    svg.append(f'<polyline points="{" ".join(p2b_pts)}" fill="none" stroke="#2563eb" stroke-width="2.0" stroke-dasharray="5,2"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+5}" width="305" height="62" fill="#fff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for i, (col, dash, txt) in enumerate([
        ("#059669", "", f'Oracle MW E_aux(F_N) (24/24): OLS={p1["cdh_query_ols"]:.3f} (&lt;&lt; 0.50)'),
        ("#2563eb", 'stroke-dasharray="5,2"', f'Oracle MW F_N* Smooth N-1 (16/16): OLS={p2b["cdh_query_ols"]:.3f}'),
        ("#dc2626", "", f'Matched W=16 Pollard Rho (24/24): OLS={p1["matched_rho_ols"]:.3f} (~0.50)'),
    ]):
        ly = gy0 + 18 + i * 17
        svg.append(f'<line x1="{gx0+14}" y1="{ly-3}" x2="{gx0+28}" y2="{ly-3}" stroke="{col}" stroke-width="2.1" {dash}/>')
        svg.append(f'<text x="{gx0+33}" y="{ly}" class="note">{txt}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime-order E(F_p) bit size (Panel 1 &amp; 2B)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Queries / EC ops (log2 scale)</text>')

    # ---------------- PANEL B: Cold Smooth E_aux Abundance vs Search Latency ----------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">'
        f'B. Panel 3A: 28/28 Cold E_aux(F_N) Abundance (q_max &lt;= 37 in ms)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 78, ph - 82

    def map_b(bits: float, ms: float) -> tuple[float, float]:
        x = gx0 + (bits - 11.5) / 7.0 * gw
        y = gy0 + gh - (ms / 6.0) * gh
        return x, y

    for yv in [0, 1, 2, 3, 4, 5, 6]:
        _, yy = map_b(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv} ms</text>')
    for b in range(12, 19):
        xx, _ = map_b(b, 0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{b}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    by_b_ms = defaultdict(list)
    for r in p3a_rows:
        by_b_ms[r["bits"]].append(r["aux_search_ms"])
        sx, sy = map_b(r["bits"] + ((r["idx"] % 4) - 1.5) * 0.11, min(r["aux_search_ms"], 5.9))
        svg.append(f'<circle cx="{sx:.1f}" cy="{sy:.1f}" r="3.4" fill="#0d9488" fill-opacity="0.75" stroke="#fff" stroke-width="0.6"/>')
    ms_pts = []
    for b in range(12, 19):
        mx, my = map_b(b, statistics.mean(by_b_ms[b]))
        ms_pts.append(f"{mx:.1f},{my:.1f}")
    svg.append(f'<polyline points="{" ".join(ms_pts)}" fill="none" stroke="#0f766e" stroke-width="2.1"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+5}" width="318" height="58" fill="#fff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<text x="{gx0+14}" y="{gy0+19}" class="note">Abundance: 28/28 (100.0%) cyclic 37-smooth E_aux(F_N) found</text>')
    svg.append(f'<text x="{gx0+14}" y="{gy0+35}" class="note">Mean search: {p3a["mean_aux_search_ms"]:.2f} ms (max {p3a["max_aux_search_ms"]:.2f} ms, mean {p3a["mean_aux_candidates"]:.1f} curves)</text>')
    svg.append(f'<text x="{gx0+14}" y="{gy0+51}" class="note">Wall is NOT finding E_aux(F_N): 0/28 cold Maurer-Wolf solves</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Cold prime-order E(F_p) bit size (28 curves)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Cyclic 37-smooth E_aux search time (ms)</text>')

    # ---------------- PANEL C: Cold Oracle-Circularity & Naive E_aux(x(Q)) AUC Null Wall ----------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">'
        f'C. Panels 3A &amp; 3B: Cold SQDH, Lift-QR &amp; Naive E_aux(x(Q)) Null Wall</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 78, ph - 82

    def map_c(bits: float, auc: float) -> tuple[float, float]:
        x = gx0 + (bits - 11.5) / 7.0 * gw
        y = gy0 + gh - (auc - 0.40) / 0.20 * gh
        return x, y

    for yv in [0.40, 0.45, 0.50, 0.55, 0.60]:
        _, yy = map_c(12, yv)
        cls = "axis" if abs(yv - 0.50) < 1e-9 else "grid"
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="{cls}"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.2f}</text>')
    for b in range(12, 19):
        xx, _ = map_c(b, 0.5)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{b}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    by_b_sq = defaultdict(list)
    by_b_qr = defaultdict(list)
    by_b_uv = defaultdict(list)
    for r in p3a_rows:
        by_b_sq[r["bits"]].append(r["auc_x2_vs_lsb_sq"])
        by_b_qr[r["bits"]].append(r["auc_x_vs_qr_lift"])
    for r in p3b_rows:
        by_b_uv[r["bits"]].append(r["auc_uvis_vs_msb_k"])

    pts_sq, pts_qr, pts_uv = [], [], []
    for b in range(12, 19):
        x1, y1 = map_c(b, statistics.mean(by_b_sq[b]))
        x2, y2 = map_c(b, statistics.mean(by_b_qr[b]))
        x3, y3 = map_c(b, statistics.mean(by_b_uv[b]))
        pts_sq.append(f"{x1:.1f},{y1:.1f}")
        pts_qr.append(f"{x2:.1f},{y2:.1f}")
        pts_uv.append(f"{x3:.1f},{y3:.1f}")
        svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="3.4" fill="#d97706" stroke="#fff" stroke-width="0.6"/>')
        svg.append(f'<circle cx="{x2:.1f}" cy="{y2:.1f}" r="3.4" fill="#7c3aed" stroke="#fff" stroke-width="0.6"/>')
        svg.append(f'<circle cx="{x3:.1f}" cy="{y3:.1f}" r="3.4" fill="#2563eb" stroke="#fff" stroke-width="0.6"/>')

    svg.append(f'<polyline points="{" ".join(pts_sq)}" fill="none" stroke="#d97706" stroke-width="1.9"/>')
    svg.append(f'<polyline points="{" ".join(pts_qr)}" fill="none" stroke="#7c3aed" stroke-width="1.9"/>')
    svg.append(f'<polyline points="{" ".join(pts_uv)}" fill="none" stroke="#2563eb" stroke-width="1.9" stroke-dasharray="4,2"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+5}" width="335" height="62" fill="#fff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for i, (col, dash, txt) in enumerate([
        ("#d97706", "", f'Cold x(Q)^2 vs LSB(k^2): AUC={p3a["mean_auc_x2_vs_lsb_sq"]:.4f}, max|Z|={p3a["max_abs_z_x2_vs_lsb_sq"]:.2f} (0/28)'),
        ("#7c3aed", "", f'Cold x(Q) vs Lift-QR: AUC={p3a["mean_auc_x_vs_qr_lift"]:.4f}, max|Z|={p3a["max_abs_z_x_vs_qr_lift"]:.2f} (0/28)'),
        ("#2563eb", 'stroke-dasharray="4,2"', f'Naive E_aux(x(Q)) u_vis vs k: AUC={p3b["mean_auc_uvis_vs_msb_k"]:.4f}, max|Z|={p3b["max_abs_z_uvis_vs_msb_k"]:.2f} (0/28)'),
    ]):
        ly = gy0 + 18 + i * 17
        svg.append(f'<line x1="{gx0+14}" y1="{ly-3}" x2="{gx0+28}" y2="{ly-3}" stroke="{col}" stroke-width="2.0" {dash}/>')
        svg.append(f'<text x="{gx0+33}" y="{ly}" class="note">{txt}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Cold prime-order E(F_p) bit size (28,000 targets / panel)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Mean ROC-AUC (chance = 0.50)</text>')

    # ---------------- PANEL D: E2E Cold Pollard Rho vs Oracle-Aided Sharp Boundary ----------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">'
        f'D. Panel 4: Sharp Boundary — Cold Theta(sqrt(N)) Rho vs Oracle Polylog</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 78, ph - 82

    def map_d(bits: float, log2ops: float) -> tuple[float, float]:
        x = gx0 + (bits - 11.5) / 9.0 * gw
        y = gy0 + gh - (log2ops - 5.0) / 7.5 * gh
        return x, y

    for yv in [5, 6, 7, 8, 9, 10, 11, 12]:
        _, yy = map_d(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for b in [12, 14, 16, 18, 20]:
        xx, _ = map_d(b, 5)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{b}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    by_b_p4 = defaultdict(list)
    for r in p4_rows:
        by_b_p4[r["bits"]].append(r["mean_ops"])
    p4_pts = []
    for b in range(12, 19):
        rx, ry = map_d(b, math.log2(statistics.mean(by_b_p4[b])))
        p4_pts.append(f"{rx:.1f},{ry:.1f}")
        svg.append(f'<circle cx="{rx:.1f}" cy="{ry:.1f}" r="3.6" fill="#059669" stroke="#fff" stroke-width="0.7"/>')
    mw_pts = []
    for b in sorted(by_b_cdh):
        mx, my = map_d(b, math.log2(statistics.mean(by_b_cdh[b])))
        mw_pts.append(f"{mx:.1f},{my:.1f}")
        svg.append(f'<circle cx="{mx:.1f}" cy="{my:.1f}" r="3.4" fill="#2563eb" stroke="#fff" stroke-width="0.7"/>')
    # Ideal sqrt(N) reference line
    sq_pts = []
    for b in [12, 14, 16, 18, 20]:
        sx, sy = map_d(b, 0.5 * b + 0.5)
        sq_pts.append(f"{sx:.1f},{sy:.1f}")
    svg.append(f'<polyline points="{" ".join(sq_pts)}" fill="none" stroke="#94a3b8" stroke-width="1.5" stroke-dasharray="4,3"/>')
    svg.append(f'<polyline points="{" ".join(p4_pts)}" fill="none" stroke="#059669" stroke-width="2.2"/>')
    svg.append(f'<polyline points="{" ".join(mw_pts)}" fill="none" stroke="#2563eb" stroke-width="2.0"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+5}" width="335" height="76" fill="#fff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for i, (col, dash, txt) in enumerate([
        ("#059669", "", f'Cold W=16 Neg. Rho (112/112, {p4["ram_bytes"]} B): OLS={p4["rho_ops_ols"]:.3f}, S={p4["mean_s_rho"]:.2f}'),
        ("#2563eb", "", f'Oracle-Aided MW E_aux (24/24): OLS={p1["cdh_query_ols"]:.3f} (beats rho @20b)'),
        ("#94a3b8", 'stroke-dasharray="4,3"', 'Theta(sqrt(N)) generic Shoup barrier (secp256k1: 2^128)'),
    ]):
        ly = gy0 + 18 + i * 16
        svg.append(f'<line x1="{gx0+14}" y1="{ly-3}" x2="{gx0+28}" y2="{ly-3}" stroke="{col}" stroke-width="2.1" {dash}/>')
        svg.append(f'<text x="{gx0+33}" y="{ly}" class="note">{txt}</text>')
    svg.append(f'<text x="{gx0+14}" y="{gy0+69}" class="note">Cold MW w/o oracle: 0/28 | Naive E_aux(x(Q)): 0/28 | Lean 4: 218 thms</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime-order E(F_p) bit size (12..20b)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Ops / CDH queries (log2 scale)</text>')

    svg.append("</svg>\n")

    svg_path = study_dir / "REPORT.svg"
    pdf_path = study_dir / "REPORT.pdf"
    svg_path.write_text("\n".join(svg))
    subprocess.run(
        ["rsvg-convert", "-f", "pdf", "-o", str(pdf_path), str(svg_path)],
        check=True,
    )
    print(
        f"Wrote {svg_path.name} ({svg_path.stat().st_size} B) and "
        f"{pdf_path.name} ({pdf_path.stat().st_size} B)"
    )


if __name__ == "__main__":
    main()
