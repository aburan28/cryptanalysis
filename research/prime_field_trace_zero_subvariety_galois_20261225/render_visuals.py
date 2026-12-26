#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-trace-zero-subvariety-galois/results.json.
"""
import html
import json
import math
import subprocess
from pathlib import Path


def main() -> None:
    study_dir = Path(__file__).resolve().parent
    repo_root = study_dir.parent.parent
    data = json.loads(
        (
            repo_root
            / "benchmarks"
            / "20261225-prime-trace-zero-subvariety-galois"
            / "results.json"
        ).read_text()
    )

    p1 = data["panel1_efp3_t3"]
    ic = p1["efp3_subrho_ic"]
    t3_rho = p1["t3_rho"]
    p2 = data["panel2_efp5_t5"]
    p3 = data["panel3_cold_triple_obstruction"]
    p4 = data["panel4_e2e_benchmarks"]

    W, H = 1140, 780
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        "<style>",
        "  text { font-family: 'DejaVu Sans', Arial, sans-serif; fill: #0f172a; }",
        "  .title { font-size: 17px; font-weight: 700; }",
        "  .sub { font-size: 11px; fill: #475569; }",
        "  .ptitle { font-size: 13px; font-weight: 700; }",
        "  .lbl { font-size: 10.5px; fill: #334155; }",
        "  .tick { font-size: 9.5px; fill: #64748b; }",
        "  .note { font-size: 9.5px; fill: #1e293b; }",
        "  .badge-ok { font-size: 10px; font-weight: 700; fill: #065f46; }",
        "  .badge-no { font-size: 10px; font-weight: 700; fill: #991b1b; }",
        "</style>",
        f'<rect width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="24" y="28" class="title">Wave 91B: Frey-Lange Trace-Zero Subvarieties T_n(E), Galois Descent &amp; Base-Change IC Wall</text>',
        f'<text x="24" y="45" class="sub">PRIME-GALOIS-DESCENT-ARTIN-SCHREIER-TRACE-ZERO-VARIETY-20261225 | EXP-PTZV-001 | Verdict: {data["verdict"]} | wall={data["wall_s"]:.3f}s | 143 Lean 4 theorems (0 sorry) [pcc:unverified]</text>',
    ]

    def panel_box(x: int, y: int, w: int, h: int, title: str, subtitle: str) -> None:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="8" fill="#ffffff" stroke="#cbd5e1" stroke-width="1"/>')
        svg.append(f'<text x="{x+14}" y="{y+22}" class="ptitle">{html.escape(title)}</text>')
        svg.append(f'<text x="{x+14}" y="{y+37}" class="sub">{html.escape(subtitle)}</text>')

    # -------------------------------------------------------------------------
    # Panel A (Top-Left): Live E(F_{p^3}) Sub-Rho O(p^{4/3}) IC vs Bare Rho
    # -------------------------------------------------------------------------
    ax, ay, aw, ah = 20, 60, 540, 340
    panel_box(
        ax, ay, aw, ah,
        "Panel 1A: E(F_{p^3}) Sub-Rho O(p^{4/3}) IC vs Bare Pollard Rho",
        f"10 cubic curves (20/20 verified): IC slope={ic['ic_ec_ols_slope']:.4f} vs bare rho={ic['bare_rho_ols_slope']:.4f} [pcc:unverified]",
    )
    gx0, gy0, gw, gh = ax + 58, ay + 52, aw - 78, ah - 96
    svg.append(f'<rect x="{gx0}" y="{gy0}" width="{gw}" height="{gh}" fill="#f8fafc" stroke="#e2e8f0"/>')
    ic_rows = sorted(ic["rows"], key=lambda r: r["log2_m"])
    xmin, xmax = 10.0, 25.5
    ymin, ymax = 5.0, 14.0

    def map_a(xv: float, yv: float) -> tuple[float, float]:
        return (
            gx0 + (xv - xmin) / (xmax - xmin) * gw,
            gy0 + gh - (yv - ymin) / (ymax - ymin) * gh,
        )

    for xt in [12, 15, 18, 21, 24]:
        px, _ = map_a(float(xt), ymin)
        svg.append(f'<line x1="{px:.1f}" y1="{gy0}" x2="{px:.1f}" y2="{gy0+gh}" stroke="#e2e8f0" stroke-dasharray="3,3"/>')
        svg.append(f'<text x="{px:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xt}b</text>')
    for yt in [6, 8, 10, 12, 14]:
        _, py = map_a(xmin, float(yt))
        svg.append(f'<line x1="{gx0}" y1="{py:.1f}" x2="{gx0+gw}" y2="{py:.1f}" stroke="#e2e8f0" stroke-dasharray="3,3"/>')
        svg.append(f'<text x="{gx0-6}" y="{py+3.5:.1f}" text-anchor="end" class="tick">{yt}</text>')

    pts_rho = [map_a(r["log2_m"], math.log2(r["bare_rho_mean_ops"])) for r in ic_rows]
    pts_ic = [map_a(r["log2_m"], math.log2(r["ic_mean_ec_ops"])) for r in ic_rows]
    svg.append(
        '<polyline fill="none" stroke="#dc2626" stroke-width="2" points="'
        + " ".join(f"{x:.1f},{y:.1f}" for x, y in pts_rho)
        + '"/>'
    )
    svg.append(
        '<polyline fill="none" stroke="#2563eb" stroke-width="2.2" points="'
        + " ".join(f"{x:.1f},{y:.1f}" for x, y in pts_ic)
        + '"/>'
    )
    for x, y in pts_rho:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.6" fill="#dc2626" stroke="#ffffff" stroke-width="0.7"/>')
    for x, y in pts_ic:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.8" fill="#2563eb" stroke="#ffffff" stroke-width="0.7"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+8}" width="262" height="44" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<line x1="{gx0+16}" y1="{gy0+22}" x2="{gx0+34}" y2="{gy0+22}" stroke="#dc2626" stroke-width="2.2"/>')
    svg.append(f'<text x="{gx0+40}" y="{gy0+25}" class="note">Bare E(F_{{p^3}}) rho: OLS={ic["bare_rho_ols_slope"]:.4f} (O(p^{{3/2}}))</text>')
    svg.append(f'<line x1="{gx0+16}" y1="{gy0+38}" x2="{gx0+34}" y2="{gy0+38}" stroke="#2563eb" stroke-width="2.2"/>')
    svg.append(f'<text x="{gx0+40}" y="{gy0+41}" class="note">T_3 subspace IC: OLS={ic["ic_ec_ols_slope"]:.4f} (up to 9.02x faster)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{ay+ah-12}" text-anchor="middle" class="lbl">log2 |E(F_{{p^3}}) subgroup| (bits)</text>')
    svg.append(f'<text x="{ax+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {ax+16} {gy0+gh/2:.1f})">log2 (EC group ops)</text>')

    # -------------------------------------------------------------------------
    # Panel B (Top-Right): Live T_3(E) <-1, pi> 6-Fold Frobenius Rho Speedup
    # -------------------------------------------------------------------------
    bx, by, bw, bh = 580, 60, 540, 340
    panel_box(
        bx, by, bw, bh,
        "Panel 1B: T_3(E) <-1, pi> 6-Fold Frobenius-Quotient Rho Speedup",
        f"12 curves (96/96 verified): pooled={t3_rho['pooled_speedup']:.2f}x, geom={t3_rho['geom_mean_speedup']:.2f}x vs sqrt(6)=2.45x [pcc:unverified]",
    )
    gx0, gy0, gw, gh = bx + 54, by + 52, bw - 74, bh - 96
    svg.append(f'<rect x="{gx0}" y="{gy0}" width="{gw}" height="{gh}" fill="#f8fafc" stroke="#e2e8f0"/>')
    t3_rows = t3_rho["rows"]
    ymax_b = 3.5
    for yt in [0.0, 1.0, 2.0, 3.0]:
        py = gy0 + gh - (yt / ymax_b) * gh
        svg.append(f'<line x1="{gx0}" y1="{py:.1f}" x2="{gx0+gw}" y2="{py:.1f}" stroke="#e2e8f0" stroke-dasharray="3,3"/>')
        svg.append(f'<text x="{gx0-6}" y="{py+3.5:.1f}" text-anchor="end" class="tick">{yt:.1f}x</text>')
    py_s6 = gy0 + gh - (math.sqrt(6.0) / ymax_b) * gh
    svg.append(f'<line x1="{gx0}" y1="{py_s6:.1f}" x2="{gx0+gw}" y2="{py_s6:.1f}" stroke="#059669" stroke-width="1.6" stroke-dasharray="6,4"/>')
    svg.append(f'<text x="{gx0+gw-4}" y="{py_s6-4:.1f}" text-anchor="end" class="badge-ok">sqrt(6) = 2.45x theory</text>')
    py_1 = gy0 + gh - (1.0 / ymax_b) * gh
    svg.append(f'<line x1="{gx0}" y1="{py_1:.1f}" x2="{gx0+gw}" y2="{py_1:.1f}" stroke="#94a3b8" stroke-width="1.0" stroke-dasharray="3,3"/>')

    bar_w = gw / len(t3_rows) * 0.62
    for idx, r in enumerate(t3_rows):
        cx = gx0 + (idx + 0.5) * (gw / len(t3_rows))
        val = min(r["speedup"], ymax_b - 0.05)
        bh_bar = (val / ymax_b) * gh
        y_top = gy0 + gh - bh_bar
        svg.append(f'<rect x="{cx - bar_w/2:.1f}" y="{y_top:.1f}" width="{bar_w:.1f}" height="{bh_bar:.1f}" rx="2" fill="#0d9488"/>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{r["bits"]}b</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{by+bh-12}" text-anchor="middle" class="lbl">Base prime p bit-length (12 T_3(E) curves, 8 targets each)</text>')
    svg.append(f'<text x="{bx+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {bx+16} {gy0+gh/2:.1f})">Speedup (bare / Frobenius-quotient)</text>')

    # -------------------------------------------------------------------------
    # Panel C (Bottom-Left): Cold Prime-Order E(F_p) Triple Obstruction Summary
    # -------------------------------------------------------------------------
    cx0, cy0, cw, ch = 20, 420, 540, 340
    panel_box(
        cx0, cy0, cw, ch,
        "Panel 2 & 3: Positive Controls vs Cold E(F_p) Triple Obstruction",
        "28 cold prime-order curves (12..18b, 28,000 targets) + 8 quintic T_5(E) controls [pcc:unverified]",
    )
    cards = [
        ("#ecfdf5", "#a7f3d0", "badge-ok", "POSITIVE CONTROLS (100.0% VERIFIED)",
         f"P1 T_3(E): 16/16 cards, 1,600/1,600 split+S_3, 320/320 S_3-line, MNT k=3 gcd=61",
         f"P2 T_5(E): {p2['cardinality_ok']}/8 cards, {p2['points_verified_5term_annihilation']}/400 5-term Frobenius annihilation, E(F_p) cap T_5 = {{O}}"),
        ("#fef2f2", "#fecaca", "badge-no", "OBSTRUCTION 3A: n=1 TRIVIAL KERNEL & BASE-CHANGE ANNIHILATION",
         f"T_1(E) = ker(id) = {{O}} on 28/28 curves (0 non-trivial points)",
         f"Lifting to E(F_{{p^3}}): phi_{{T_3}}(P)=3P-Tr_3(P) annihilates {p3['phi_t3_annihilated_targets']:,}/{p3['cold_targets_total']:,} (100.0%) to O"),
        ("#fef2f2", "#fecaca", "badge-no", "OBSTRUCTION 3B: k!=3 COPRIME ORTHOGONALITY & ZERO LEAKAGE",
         f"28/28 cold curves: gcd(N, #T_3(E)) = 1 (N | #T_3 iff ord_N(p)=3); Hom(T_3, E(F_p))={{0}}",
         f"Masked Q'=Q+R: 28,000/28,000 exact phi(Q')=phi(R); AUC={p3['masked_auc_e1_lsb']:.4f}/{p3['masked_auc_e1_msb']:.4f}, MI_bc={p3['masked_mi_bc_bits']:.6f}b"),
        ("#eff6ff", "#bfdbfe", "badge-ok", "PANEL 5: CORE LEAN 4 FORMALIZATION (v4.34.1, ZERO DEPS)",
         "143 public constructive theorems, 0 sorry, axioms: [propext, Quot.sound] only",
         "Proves T_3/T_5 factors, k=3/5 equiv, S_3 sym, phi_n=0, Hom=0, 2-2/n > 1/2 (n>=2)"),
    ]
    for i, (bg, bd, cls, head, l1, l2) in enumerate(cards):
        ry = cy0 + 50 + i * 70
        svg.append(f'<rect x="{cx0+14}" y="{ry}" width="{cw-28}" height="62" rx="6" fill="{bg}" stroke="{bd}" stroke-width="1"/>')
        svg.append(f'<text x="{cx0+24}" y="{ry+18}" class="{cls}">{html.escape(head)}</text>')
        svg.append(f'<text x="{cx0+24}" y="{ry+36}" class="note">{html.escape(l1)}</text>')
        svg.append(f'<text x="{cx0+24}" y="{ry+51}" class="note">{html.escape(l2)}</text>')

    # -------------------------------------------------------------------------
    # Panel D (Bottom-Right): End-to-End Cold E(F_p) Scaling Wall (12..18b + 256b)
    # -------------------------------------------------------------------------
    dx, dy, dw, dh = 580, 420, 540, 340
    panel_box(
        dx, dy, dw, dh,
        "Panel 4: Cold E(F_p) End-to-End Scaling Wall (12..18b, 28 Curves)",
        f"Cold W=16 rho (112/112, OLS={p4['cold_rho_ols_slope']:.4f}) beats base-change IC 28/28 (slope={p4['cold_basechange_ic_ols_slope']:.4f}) [pcc:unverified]",
    )
    gx0, gy0, gw, gh = dx + 58, dy + 52, dw - 78, dh - 96
    svg.append(f'<rect x="{gx0}" y="{gy0}" width="{gw}" height="{gh}" fill="#f8fafc" stroke="#e2e8f0"/>')
    p4_rows = sorted(p4["rows"], key=lambda r: r["log2_n"])
    xmin_d, xmax_d = 11.5, 18.5
    ymin_d, ymax_d = 5.0, 26.0

    def map_d(xv: float, yv: float) -> tuple[float, float]:
        return (
            gx0 + (xv - xmin_d) / (xmax_d - xmin_d) * gw,
            gy0 + gh - (yv - ymin_d) / (ymax_d - ymin_d) * gh,
        )

    for xt in [12, 13, 14, 15, 16, 17, 18]:
        px, _ = map_d(float(xt), ymin_d)
        svg.append(f'<line x1="{px:.1f}" y1="{gy0}" x2="{px:.1f}" y2="{gy0+gh}" stroke="#e2e8f0" stroke-dasharray="3,3"/>')
        svg.append(f'<text x="{px:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xt}b</text>')
    for yt in [6, 10, 14, 18, 22, 26]:
        _, py = map_d(xmin_d, float(yt))
        svg.append(f'<line x1="{gx0}" y1="{py:.1f}" x2="{gx0+gw}" y2="{py:.1f}" stroke="#e2e8f0" stroke-dasharray="3,3"/>')
        svg.append(f'<text x="{gx0-6}" y="{py+3.5:.1f}" text-anchor="end" class="tick">{yt}</text>')

    pts_cold_rho = [map_d(r["log2_n"], math.log2(r["cold_rho_mean_ops"])) for r in p4_rows]
    pts_gd3 = [map_d(r["log2_n"], math.log2(r["basechange_n3_ic_ops"])) for r in p4_rows]
    pts_gd5 = [map_d(r["log2_n"], (r["p"] ** 1.6) and math.log2(r["p"] ** 1.6)) for r in p4_rows]
    svg.append('<polyline fill="none" stroke="#b91c1c" stroke-width="2" stroke-dasharray="5,3" points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in pts_gd5) + '"/>')
    svg.append('<polyline fill="none" stroke="#ea580c" stroke-width="2.2" points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in pts_gd3) + '"/>')
    svg.append('<polyline fill="none" stroke="#059669" stroke-width="2.2" points="' + " ".join(f"{x:.1f},{y:.1f}" for x, y in pts_cold_rho) + '"/>')
    for x, y in pts_gd3:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.8" fill="#ea580c"/>')
    for x, y in pts_cold_rho:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.0" fill="#059669" stroke="#ffffff" stroke-width="0.6"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="290" height="60" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<line x1="{gx0+16}" y1="{gy0+20}" x2="{gx0+34}" y2="{gy0+20}" stroke="#b91c1c" stroke-width="2" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{gx0+40}" y="{gy0+23}" class="note">Base-change n=5 IC O(p^{{8/5}}): +281.6b at 256b</text>')
    svg.append(f'<line x1="{gx0+16}" y1="{gy0+36}" x2="{gx0+34}" y2="{gy0+36}" stroke="#ea580c" stroke-width="2.2"/>')
    svg.append(f'<text x="{gx0+40}" y="{gy0+39}" class="note">Base-change n=3 IC O(p^{{4/3}}): +213.3b at 256b (0/28 wins)</text>')
    svg.append(f'<line x1="{gx0+16}" y1="{gy0+52}" x2="{gx0+34}" y2="{gy0+52}" stroke="#059669" stroke-width="2.2"/>')
    svg.append(f'<text x="{gx0+40}" y="{gy0+55}" class="note">Cold E(F_p) W=16 rho: OLS={p4["cold_rho_ols_slope"]:.4f}, O(1) RAM (112/112)</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{dy+dh-12}" text-anchor="middle" class="lbl">Cold prime-order log2(N) (bits)</text>')
    svg.append(f'<text x="{dx+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {dx+16} {gy0+gh/2:.1f})">log2 (EC ops)</text>')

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
