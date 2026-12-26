#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-hilbert-froberg-regularity-semaev/results.json.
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
            / "20261225-prime-hilbert-froberg-regularity-semaev"
            / "results.json"
        ).read_text()
    )

    p1a = data["panel1a_summary"]
    p1b = data["panel1b_summary"]
    p2 = data["panel2_summary"]
    p2_by_d = data["panel2_by_d"]
    p2_prof_d6 = next(x for x in data["panel2_sample_profiles"] if x["D"] == 6)
    p3a_raw = data["panel3a_raw_by_d"]
    p3a_sym = data["panel3a_sym_by_d"]
    p3b = data["panel3b_summary"]
    p3b_rows = data["panel3b_rows"]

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
        '<text x="24" y="27" class="title">Wave 64B: Prime-Field E(F_p) Semaev Ideals — Exact Hilbert Functions, Fröberg Semi-Regularity &amp; Regularity Barrier</text>'
    )
    svg.append(
        f'<text x="24" y="44" class="subtitle">'
        f'PRIME-HILBERT-FROBERG-REGULARITY-SEMAEV-20261225 | P1A Koszul {p1a["exact_degree_matches"]}/{p1a["total_degrees_checked"]} | '
        f'P1B Controls {p1b["zd_syzygy_detected"]}/{p1b["total_instances"]} | '
        f'P2 S_3 HF Parity {p2["unsat_vs_g22_hf_exact"]}/{p2["total_curve_d_pairs"]} | '
        f'P3B MITM/Rho {p3b["mitm_verified"]}/{p3b["mitm_total"]} | P4 89 Lean 4 Theorems (0 sorry) [pcc:unverified]</text>'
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
    # PANEL A: Exact Affine Macaulay Quotient Dim V_{<= d} & Froberg d_reg (D=6)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Exact Hilbert Profile at D=6: S_3 SAT/UNSAT vs G_22 vs Fröberg</text>'
    )
    gx0, gy0, gw, gh = px + 52, py + 40, pw - 74, ph - 88
    xmin, xmax = 0.0, 14.0
    ymin, ymax = 0.0, 22.0

    def map_a(xv: float, yv: float):
        return (
            gx0 + (xv - xmin) / (xmax - xmin) * gw,
            gy0 + gh - (yv - ymin) / (ymax - ymin) * gh,
        )

    for yv in [0, 5, 10, 15, 20]:
        _, yy = map_a(0, yv)
        svg.append(
            f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>'
        )
        svg.append(
            f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>'
        )
    for xv in range(0, 15, 2):
        xx, _ = map_a(xv, 0)
        svg.append(
            f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>'
        )
        svg.append(
            f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}</text>'
        )
    svg.append(
        f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>'
    )
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    # Vertical dashed line at d_reg = D + 1 = 7
    x_reg, _ = map_a(7, 0)
    svg.append(
        f'<line x1="{x_reg:.1f}" y1="{gy0}" x2="{x_reg:.1f}" y2="{gy0+gh}" stroke="#94a3b8" stroke-width="1.2" stroke-dasharray="4,3"/>'
    )
    svg.append(
        f'<text x="{x_reg+4:.1f}" y="{gy0+14}" class="note">d_reg = D+1 = 7</text>'
    )

    # Froberg cumulative up to d_reg=7
    frob = p2_prof_d6["froberg"]
    frob_cum = []
    acc = 0
    for d in range(8):
        acc += frob[d]
        frob_cum.append(map_a(d, acc))
    uns_pts = [map_a(d, v) for d, v in enumerate(p2_prof_d6["s3_unsat_dim"])]
    sat_pts = [map_a(d, v) for d, v in enumerate(p2_prof_d6["s3_sat_dim"])]
    g22_pts = [map_a(d, v) for d, v in enumerate(p2_prof_d6["g22_dim"])]

    poly_path(g22_pts, "#94a3b8", "4.0")
    poly_path(uns_pts, "#2563eb", "2.1")
    poly_path(sat_pts, "#dc2626", "1.9", "5,3")
    poly_path(frob_cum, "#16a34a", "1.8", "2,2")
    for x, y in uns_pts:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.7" fill="#2563eb"/>')
    for x, y in sat_pts[-2:]:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="#dc2626"/>')

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{gy0+gh+30}" text-anchor="middle" class="lbl">Macaulay degree d</text>'
    )
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Quotient dim V_(&lt;=d)</text>'
    )
    # Legend A
    lx, ly = gx0 + 10, gy0 + 150
    for color, dash, txt, dy in [
        ("#2563eb", "", "S_3 UNSAT (120/120 exact == G_22)", 0),
        ("#dc2626", "5,3", "S_3 SAT (+2 dim at d=2D+2=14)", 14),
        ("#16a34a", "2,2", "Fröberg cumulative (exact to d_reg=7)", 28),
    ]:
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(
            f'<line x1="{lx}" y1="{ly+dy-3}" x2="{lx+18}" y2="{ly+dy-3}" stroke="{color}" stroke-width="2.2"{da}/>'
        )
        svg.append(f'<text x="{lx+24}" y="{ly+dy}" class="note">{esc(txt)}</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Live msolve 0.11.0 F4 Solving Degree d_solv & Peak Cells (m=2)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Live msolve F4 (24 Curves): S_3 &amp; G_22 vs G_4 &amp; Reducible Control</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 80, ph - 88
    xmin, xmax = 3.4, 12.6
    ymin, ymax = 1.2, 3.8  # log10(cells)

    def map_b(xv: float, yv: float):
        return (
            gx0 + (xv - xmin) / (xmax - xmin) * gw,
            gy0 + gh - (yv - ymin) / (ymax - ymin) * gh,
        )

    for p10 in [2, 3]:
        _, yy = map_b(4, p10)
        svg.append(
            f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>'
        )
        svg.append(
            f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">10^{p10}</text>'
        )
    for yv_raw in [50, 200, 500, 2000, 5000]:
        _, yy = map_b(4, math.log10(yv_raw))
        svg.append(
            f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>'
        )
        svg.append(
            f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv_raw}</text>'
        )
    for xv in [4, 6, 8, 10, 12]:
        xx, _ = map_b(xv, ymin)
        svg.append(
            f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>'
        )
        svg.append(
            f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">D={xv}</text>'
        )
    svg.append(
        f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>'
    )
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    s3_cpts = [map_b(r["D"], math.log10(r["s3_mean_cells"])) for r in p2_by_d]
    g22_cpts = [map_b(r["D"], math.log10(r["g22_mean_cells"])) for r in p2_by_d]
    g4_cpts = [map_b(r["D"], math.log10(r["g4_mean_cells"])) for r in p2_by_d]
    # Control 1B G_univ cells at D=6,8,10 (28, 54, 88)
    univ_pts = [map_b(6, math.log10(28)), map_b(8, math.log10(54)), map_b(10, math.log10(88))]

    poly_path(g22_cpts, "#94a3b8", "4.2")
    poly_path(s3_cpts, "#2563eb", "2.2")
    poly_path(g4_cpts, "#7c3aed", "1.9", "5,3")
    poly_path(univ_pts, "#16a34a", "2.0", "3,2")
    for (x, y), r in zip(s3_cpts, p2_by_d):
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="#2563eb"/>')
        svg.append(
            f'<text x="{x:.1f}" y="{y-8:.1f}" text-anchor="middle" class="note">d={r["s3_d_solv_max"]}</text>'
        )
    for x, y in g4_cpts:
        svg.append(f'<rect x="{x-2.8:.1f}" y="{y-2.8:.1f}" width="5.6" height="5.6" fill="#7c3aed"/>')
    for x, y in univ_pts:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.0" fill="#16a34a"/>')

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{gy0+gh+30}" text-anchor="middle" class="lbl">Factor-base degree D = |B| (d_solv = D + 2 exact)</text>'
    )
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Peak msolve F4 cells (log scale)</text>'
    )
    lx, ly = gx0 + 10, gy0 + 14
    for color, dash, txt, dy in [
        ("#2563eb", "", f"S_3 == G_22 (slope {p2['s3_cells_vs_d_ols']['slope']:.3f}, R^2=0.9998)", 0),
        ("#7c3aed", "5,3", f"Dense G_4 (slope {p2['g4_cells_vs_d_ols']['slope']:.3f})", 14),
        ("#16a34a", "3,2", "Control 1B G_univ (d=D, 18x smaller)", 28),
    ]:
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(
            f'<line x1="{lx}" y1="{ly+dy-3}" x2="{lx+18}" y2="{ly+dy-3}" stroke="{color}" stroke-width="2.2"{da}/>'
        )
        svg.append(f'<text x="{lx+24}" y="{ly+dy}" class="note">{esc(txt)}</text>')

    # -------------------------------------------------------------------------
    # PANEL C: S_4 (m=3) Raw vs S_3-Symmetrized d_solv & 6x Quotient Compression
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Panel 3A (S_4, m=3): 6x Symmetry Compression Still Hits d_solv = Omega(|B|)</text>'
    )
    gx0, gy0, gw, gh = px + 52, py + 40, pw - 74, ph - 92
    xmin, xmax = 2.6, 8.4
    ymin, ymax = 0.0, 14.5

    def map_c(xv: float, yv: float):
        return (
            gx0 + (xv - xmin) / (xmax - xmin) * gw,
            gy0 + gh - (yv - ymin) / (ymax - ymin) * gh,
        )

    for yv in [0, 3, 6, 9, 12]:
        _, yy = map_c(3, yv)
        svg.append(
            f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>'
        )
        svg.append(
            f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>'
        )
    for xv in [3, 4, 5, 6, 7, 8]:
        xx, _ = map_c(xv, 0)
        svg.append(
            f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>'
        )
        svg.append(
            f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">D={xv}</text>'
        )
    svg.append(
        f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>'
    )
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    raw_dpts = [map_c(r["D"], r["s4_d_solv"]) for r in p3a_raw]
    sym_dpts = [map_c(r["D"], r["sym_d_solv_max"]) for r in p3a_sym]
    rem_dpts = [map_c(r["D"], r["rem_deg"]) for r in p3a_sym]

    poly_path(raw_dpts, "#dc2626", "2.3")
    poly_path(sym_dpts, "#2563eb", "2.3")
    poly_path(rem_dpts, "#f59e0b", "1.9", "4,3")
    for (x, y), r in zip(raw_dpts, p3a_raw):
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.4" fill="#dc2626"/>')
        svg.append(
            f'<text x="{x:.1f}" y="{y-8:.1f}" text-anchor="middle" class="note">{r["s4_d_solv"]}</text>'
        )
    for (x, y), r in zip(sym_dpts, p3a_sym):
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.4" fill="#2563eb"/>')
        svg.append(
            f'<text x="{x:.1f}" y="{y-8:.1f}" text-anchor="middle" class="note">d={r["sym_d_solv_max"]}</text>'
        )
    for (x, y), r in zip(rem_dpts, p3a_sym):
        svg.append(f'<rect x="{x-2.4:.1f}" y="{y-2.4:.1f}" width="4.8" height="4.8" fill="#f59e0b"/>')

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{gy0+gh+30}" text-anchor="middle" class="lbl">Factor-base degree D = |B| (J_B^sym dim = binom(D,3) exact 6/6)</text>'
    )
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Degree (msolve F4 d_solv / floor)</text>'
    )
    lx, ly = gx0 + 185, gy0 + 14
    for color, dash, txt, dy in [
        ("#dc2626", "", "Raw S_4 == G_444 (24/24 parity, d=12..13)", 0),
        ("#2563eb", "", "S_3-sym I_3^sym (d=D-1 for D>=6: 5,6,7)", 14),
        ("#f59e0b", "4,3", "Lean 4 floor deg(R_j) = D - 2", 28),
    ]:
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(
            f'<line x1="{lx}" y1="{ly+dy-3}" x2="{lx+18}" y2="{ly+dy-3}" stroke="{color}" stroke-width="2.2"{da}/>'
        )
        svg.append(f'<text x="{lx+24}" y="{ly+dy}" class="note">{esc(txt)}</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Macaulay Column Floor Omega(N) vs MITM/BSGS & Pollard Rho O(sqrt(N))
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Panel 3B (12..18b): Balanced Macaulay Columns Omega(N) vs Rho O(sqrt(N))</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 80, ph - 92
    xmin, xmax = 11.2, 18.2  # log2(N)
    ymin, ymax = 5.5, 17.5   # log2(ops or cols)

    def map_d(lxv: float, lyv: float):
        return (
            gx0 + (lxv - xmin) / (xmax - xmin) * gw,
            gy0 + gh - (lyv - ymin) / (ymax - ymin) * gh,
        )

    for yv in [6, 8, 10, 12, 14, 16]:
        _, yy = map_d(12, yv)
        svg.append(
            f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>'
        )
        svg.append(
            f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>'
        )
    for xv in [12, 14, 16, 18]:
        xx, _ = map_d(xv, ymin)
        svg.append(
            f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>'
        )
        svg.append(
            f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">2^{xv}</text>'
        )
    svg.append(
        f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>'
    )
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    rows_sorted = sorted(p3b_rows, key=lambda r: r["order"])
    mac2_pts = [map_d(math.log2(r["order"]), math.log2(r["mac_cols_m2"])) for r in rows_sorted]
    mac3_pts = [map_d(math.log2(r["order"]), math.log2(r["mac_cols_m3"])) for r in rows_sorted]
    rho_pts = [map_d(math.log2(r["order"]), math.log2(r["mean_rho_ops"])) for r in rows_sorted]
    mitm_pts = [map_d(math.log2(r["order"]), math.log2(r["mean_mitm_ops"])) for r in rows_sorted]

    poly_path(mac2_pts, "#dc2626", "2.1")
    poly_path(mac3_pts, "#ea580c", "2.0", "5,3")
    poly_path(rho_pts, "#16a34a", "2.0")
    poly_path(mitm_pts, "#2563eb", "2.0")
    for pts, col in [(mac2_pts, "#dc2626"), (mac3_pts, "#ea580c"), (rho_pts, "#16a34a"), (mitm_pts, "#2563eb")]:
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.5" fill="{col}"/>')

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{gy0+gh+30}" text-anchor="middle" class="lbl">Prime curve order N = #E(F_p) (log2 scale)</text>'
    )
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Macaulay cols / DLP group ops (log2)</text>'
    )
    lx, ly = gx0 + 10, gy0 + 14
    for color, dash, txt, dy in [
        ("#dc2626", "", f"S_3 Macaulay cols >= N/2 (slope {p3b['macaulay_m2_cols_ols']['slope']:.3f})", 0),
        ("#ea580c", "5,3", f"S_4 Macaulay cols >= N/6 (slope {p3b['macaulay_m3_cols_ols']['slope']:.3f})", 14),
        ("#16a34a", "", f"Pollard rho W=16 (64/64, slope {p3b['rho_ops_ols']['slope']:.3f}, 608 B)", 28),
        ("#2563eb", "", f"MITM/BSGS (64/64, slope {p3b['mitm_ops_ols']['slope']:.3f})", 42),
    ]:
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(
            f'<line x1="{lx}" y1="{ly+dy-3}" x2="{lx+18}" y2="{ly+dy-3}" stroke="{color}" stroke-width="2.2"{da}/>'
        )
        svg.append(f'<text x="{lx+24}" y="{ly+dy}" class="note">{esc(txt)}</text>')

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
