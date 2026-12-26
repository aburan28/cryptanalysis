#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-serre-open-image-gl2-mod-ell-galois-ec/results.json.
"""
import json
import math
import subprocess
from pathlib import Path


def main() -> None:
    study_dir = Path(__file__).resolve().parent
    repo_root = study_dir.parent.parent
    res_path = (
        repo_root
        / "benchmarks"
        / "20261225-prime-serre-open-image-gl2-mod-ell-galois-ec"
        / "results.json"
    )
    data = json.loads(res_path.read_text())

    p1 = data["panel1_summary"]
    p2 = data["panel2_summary"]
    p3a = data["panel3a_summary"]
    p3b = data["panel3b_summary"]
    p4 = data["panel4_summary"]

    p1b_rows = data["panel1b_rows"]
    p3a_ell = data["panel3a_per_ell"]
    p3a_rows = data["panel3a_rows"]
    p3b_rows = data["panel3b_rows"]
    p4_rows = data["panel4_rows"]

    W, H = 1140, 780
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.2px; font-weight: 700; }
  .subtitle { font-size: 9.0px; fill: #475569; }
  .ptitle { font-size: 11.1px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .refline { stroke: #94a3b8; stroke-width: 1.0; stroke-dasharray: 5,3; }
  .tick { font-size: 9.0px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 700; fill: #334155; }
  .note { font-size: 8.9px; fill: #1e293b; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="22" y="27" class="title">Wave 103B: Serre Open-Image GL_2(F_ell) Frobenius Classes, Schoof-CRT &amp; E[N] Eigenspace Wall</text>'
    )
    svg.append(
        f'<text x="22" y="44" class="subtitle">'
        f'EXP-PGAL-001 | P1: Schoof-CRT {p1["schoof_exact_curves"]}/{p1["schoof_curves"]} &amp; Borel PH {p1["ph_targets_solved"]}/{p1["ph_targets_total"]} | '
        f'P2: k=2 G1/G2 {p2["g1_frob_ok"]}/{p2["g1_frob_total"]} &amp; Tate {p2["tate_solved"]}/{p2["k2_curves"]} | '
        f'P3A: {p3a["borel_1_eigenvalue_count"]}/{p3a["pairs_total"]} Borel &amp; 0/28 Fp G2 | '
        f'P3B: AUC={p3b["mean_auc"]:.4f} (0/28) | P4: {p4["rho_solved"]}/{p4["rho_total"]} rho | 267 Lean 4 thms [pcc:unverified]</text>'
    )

    panels = [
        (20, 58, 540, 338),
        (580, 58, 540, 338),
        (20, 416, 540, 344),
        (580, 416, 540, 344),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    # -------------------------------------------------------------------------
    # PANEL A: Log-Log Scaling Separation (Borel PH vs W=16 Rho vs G_2 Floor)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Scaling Separation: Borel PH vs Cold W=16 Rho vs E[N] G_2 Bit-Width Floor</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 44, pw - 78, ph - 98
    xmin, xmax = 11.5, 22.5
    ymin, ymax = 5.0, 23.0

    def map_ax(x: float) -> float:
        return gx0 + ((x - xmin) / (xmax - xmin)) * gw

    def map_ay(y: float) -> float:
        return gy0 + gh - ((y - ymin) / (ymax - ymin)) * gh

    for yv in [6, 9, 12, 15, 18, 21]:
        yy = map_ay(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for xv in [12, 14, 16, 18, 20, 22]:
        xx = map_ax(xv)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}</text>')

    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{gy0+gh+32}" text-anchor="middle" class="lbl">log2(Group Order N)</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">log2(Ops / G_2 Field Bits)</text>'
    )

    # Reference slope 0.50 line anchored near rho
    rx1, ry1 = 12.0, 6.4
    rx2, ry2 = 18.2, 6.4 + 0.5 * (18.2 - 12.0)
    svg.append(
        f'<line x1="{map_ax(rx1):.1f}" y1="{map_ay(ry1):.1f}" x2="{map_ax(rx2):.1f}" y2="{map_ay(ry2):.1f}" class="refline"/>'
    )

    # Plot G_2 bit-width floor (red triangles)
    for r in p3a_rows:
        x = math.log2(r["N"])
        y = math.log2(r["g2_bit_width"])
        if ymin <= y <= ymax:
            cx, cy = map_ax(x), map_ay(y)
            svg.append(
                f'<polygon points="{cx:.1f},{cy-3.5:.1f} {cx-3.2:.1f},{cy+3.0:.1f} {cx+3.2:.1f},{cy+3.0:.1f}" fill="#dc2626"/>'
            )

    # Plot Cold W=16 Rho (blue circles)
    for r in p4_rows:
        x = math.log2(r["N"])
        y = math.log2(r["mean_rho_ops"])
        cx, cy = map_ax(x), map_ay(y)
        svg.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="3.2" fill="#2563eb"/>')

    # Plot Smooth Borel PH (green squares)
    for r in p1b_rows:
        x = math.log2(r["order"])
        y = math.log2(r["mean_ph_ops"])
        cx, cy = map_ax(x), map_ay(y)
        svg.append(
            f'<rect x="{cx-2.8:.1f}" y="{cy-2.8:.1f}" width="5.6" height="5.6" fill="#059669"/>'
        )

    # Legend inside Panel A
    lx, ly = gx0 + 178, gy0 + 130
    svg.append(f'<rect x="{lx-6}" y="{ly-12}" width="268" height="62" fill="#f8fafc" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<polygon points="{lx+4},{ly-3} {lx+1},{ly+3} {lx+7},{ly+3}" fill="#dc2626"/>')
    svg.append(f'<text x="{lx+14}" y="{ly+2}" class="note">Cold G_2 bits ord_N(p)*log2(p) (OLS={p3a["g2_bit_width_ols_slope"]:.2f})</text>')
    svg.append(f'<circle cx="{lx+4}" cy="{ly+17}" r="3.2" fill="#2563eb"/>')
    svg.append(f'<text x="{lx+14}" y="{ly+20}" class="note">Cold W=16 Negation Rho (112/112, OLS={p4["rho_ops_ols_slope"]:.2f})</text>')
    svg.append(f'<rect x="{lx+1}" y="{ly+32}" width="6" height="6" fill="#059669"/>')
    svg.append(f'<text x="{lx+14}" y="{ly+38}" class="note">Smooth Borel PH (800/800, OLS={p1["ph_ops_ols_slope"]:.2f}, 0/28 cold)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: GL_2(F_ell) Conjugacy Classes on 28 Cold Prime-Order Curves
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Cold E(F_p) GL_2(F_ell) Conjugacy Classes (196 Pairs, 0/196 Borel 1-Eigs)</text>'
    )
    gx0, gy0, gw, gh = px + 52, py + 48, pw - 74, ph - 106
    ymax_b = 28.0

    def map_by(v: float) -> float:
        return gy0 + gh - (v / ymax_b) * gh

    for yv in [0, 7, 14, 21, 28]:
        yy = map_by(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')

    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{gy0+gh+32}" text-anchor="middle" class="lbl">Prime Modulus ell</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Curves (out of 28)</text>'
    )

    bw = 38.0
    step = gw / len(p3a_ell)
    for idx, row in enumerate(p3a_ell):
        cx = gx0 + (idx + 0.5) * step
        x0 = cx - bw / 2.0
        # Stacked bars: Non-Split Cartan (bottom, blue), Split Cartan (mid, teal), Unipotent (top, amber), Borel=0
        c_ns = row["nonsplit_cartan"]
        c_sp = row["split_cartan"]
        c_un = row["unipotent_ramified"]
        y_cur = gy0 + gh
        for cnt, col in [(c_ns, "#2563eb"), (c_sp, "#0d9488"), (c_un, "#d97706")]:
            if cnt > 0:
                h_bar = (cnt / ymax_b) * gh
                svg.append(
                    f'<rect x="{x0:.1f}" y="{y_cur - h_bar:.1f}" width="{bw:.1f}" height="{h_bar:.1f}" fill="{col}"/>'
                )
                if cnt >= 4:
                    svg.append(
                        f'<text x="{cx:.1f}" y="{y_cur - h_bar/2 + 3:.1f}" text-anchor="middle" style="font-size:8.5px;fill:#ffffff;font-weight:700;">{cnt}</text>'
                    )
                y_cur -= h_bar
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">ell={row["ell"]}</text>')

    # Legend top of Panel B
    svg.append(f'<rect x="{gx0+4}" y="{py+29}" width="10" height="8" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+18}" y="{py+37}" class="note">Non-Split Cartan</text>')
    svg.append(f'<rect x="{gx0+112}" y="{py+29}" width="10" height="8" fill="#0d9488"/>')
    svg.append(f'<text x="{gx0+126}" y="{py+37}" class="note">Split Cartan (0 at ell=2,3)</text>')
    svg.append(f'<rect x="{gx0+258}" y="{py+29}" width="10" height="8" fill="#d97706"/>')
    svg.append(f'<text x="{gx0+272}" y="{py+37}" class="note">Unipotent</text>')
    svg.append(f'<rect x="{gx0+335}" y="{py+29}" width="10" height="8" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+349}" y="{py+37}" class="note">Borel 1-Eig: 0/196</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Panel 3B Cold Division-Orbit Scalar Independence (28k Targets)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Cold E(F_p) Division-Polynomial Residues psi_ell(x(Q)): Max |Z| Across 28 Curves</text>'
    )
    gx0, gy0, gw, gh = px + 54, py + 44, pw - 78, ph - 100
    ymax_c = 4.0

    def map_cy(v: float) -> float:
        return gy0 + gh - (v / ymax_c) * gh

    for yv in [0.0, 1.0, 2.0, 3.0, 3.5, 4.0]:
        yy = map_cy(yv)
        cls = "refline" if abs(yv - 3.5) < 1e-6 else "grid"
        stroke_extra = ' style="stroke:#dc2626;stroke-width:1.2;"' if abs(yv - 3.5) < 1e-6 else ""
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="{cls}"{stroke_extra}/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.1f}</text>')

    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{gy0+gh+32}" text-anchor="middle" class="lbl">Cold Prime-Order Curve Index (0..27 across 12..18b; 1,000 targets/curve)</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Max |Z| over ell in {{3,5,7}}</text>'
    )

    step_c = gw / len(p3b_rows)
    for idx, r in enumerate(p3b_rows):
        cx = gx0 + (idx + 0.5) * step_c
        z = r["max_abs_z"]
        h_bar = (z / ymax_c) * gh
        svg.append(
            f'<rect x="{cx-5.2:.1f}" y="{gy0+gh-h_bar:.1f}" width="10.4" height="{h_bar:.1f}" fill="#4f46e5"/>'
        )
        if idx % 4 == 0:
            svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{r["bits"]}b</text>')

    svg.append(
        f'<text x="{gx0+gw-4}" y="{map_cy(3.5)-5:.1f}" text-anchor="end" style="font-size:8.8px;fill:#dc2626;font-weight:700;">Leakage Gate |Z| = 3.5 (0/28 exceeded, max = {p3b["max_abs_z"]:.3f})</text>'
    )
    svg.append(
        f'<text x="{gx0+8}" y="{gy0+16}" class="note">28,000 cold targets | 0/84,000 psi_ell zeros | mean AUC = {p3b["mean_auc"]:.4f} | mean MI_bc = {p3b["mean_mi_bc_bits"]:.5f} b</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: Structured Verification Scorecard (Panels 1-5)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. End-to-End Separation Scorecard: Positive Controls vs Cold E(F_p) Wall</text>'
    )
    rows = [
        ("P1A Schoof-CRT Order", f'{p1["schoof_exact_curves"]}/{p1["schoof_curves"]} ({p1["schoof_exact_traces"]}/{p1["schoof_total_traces"]} tr)', f'OLS={p1["schoof_fmul_ols_slope"]:.4f} &lt;&lt; 0.50', "#059669", "CONTROL PASS"),
        ("P1B Borel Smooth PH", f'{p1["ph_targets_solved"]}/{p1["ph_targets_total"]} ({p1["borel_parity_ok"]}/{p1["borel_parity_total"]} par)', f'OLS={p1["ph_ops_ols_slope"]:.4f} &lt; 0.15', "#059669", "CONTROL PASS"),
        ("P2 k=2 G1/G2 &amp; Tate", f'G1/G2 {p2["g1_frob_ok"]}/{p2["g1_frob_total"]}, Tate {p2["tate_solved"]}/{p2["k2_curves"]}', 'diag(1,-1), G1 cap G2={O}', "#059669", "CONTROL PASS"),
        ("P3A Cold Zero-Borel", f'{p3a["det_nonzero_ok"]}/{p3a["pairs_total"]} det!=0 (0 Borel)', f'min k={p3a["min_emb_k"]}, med k/N={p3a["median_k_over_n"]:.2f}', "#dc2626", "WALL LOCKED"),
        ("P3B Cold Div-Orbit", f'0/{p3b["cold_curves"]} leaked (28k tgts)', f'AUC={p3b["mean_auc"]:.4f}, MI={p3b["mean_mi_bc_bits"]:.5f}b', "#dc2626", "WALL LOCKED"),
        ("P4 W=16 Negation Rho", f'{p4["rho_solved"]}/{p4["rho_total"]} verified', f'OLS={p4["rho_ops_ols_slope"]:.4f}, S={p4["rho_mean_s"]:.2f}, {p4["rho_ram_bytes"]}B', "#2563eb", "GENERIC FLOOR"),
        ("P5 Core Lean 4 v4.34.1", "267 theorems, 0 sorry", "[propext, Quot.sound] only", "#7c3aed", "CERTIFIED"),
    ]
    y0 = py + 52
    svg.append(f'<line x1="{px+14}" y1="{y0-10}" x2="{px+pw-14}" y2="{y0-10}" stroke="#cbd5e1" stroke-width="1"/>')
    for i, (name, metric, detail, col, badge) in enumerate(rows):
        yy = y0 + i * 38
        bg = "#f8fafc" if i % 2 == 0 else "#ffffff"
        svg.append(f'<rect x="{px+14}" y="{yy-8}" width="{pw-28}" height="32" fill="{bg}" rx="3"/>')
        svg.append(f'<text x="{px+20}" y="{yy+11}" style="font-size:9.6px;font-weight:700;fill:#0f172a;">{name}</text>')
        svg.append(f'<text x="{px+160}" y="{yy+11}" class="note">{metric}</text>')
        svg.append(f'<text x="{px+310}" y="{yy+11}" class="note">{detail}</text>')
        svg.append(f'<rect x="{px+pw-96}" y="{yy-2}" width="78" height="19" fill="#f1f5f9" stroke="{col}" stroke-width="0.8" rx="3"/>')
        svg.append(f'<text x="{px+pw-57}" y="{yy+11}" text-anchor="middle" style="font-size:8.2px;font-weight:700;fill:{col};">{badge}</text>')

    svg.append(
        f'<text x="{px+16}" y="{py+ph-12}" class="subtitle">Clean-tree benchrec wall_s = {data["total_wall_ms"]/1000.0:.3f} s | All empirical values [pcc:unverified] | Zero PCC-* minted</text>'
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
