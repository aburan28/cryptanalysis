#!/usr/bin/env python3
"""Generate publication-grade REPORT.svg and REPORT.pdf (< 64 KiB each) for EXP-PPQD-001."""
import json
import math
import pathlib

BASE = pathlib.Path(__file__).resolve().parent
DATA = json.loads((BASE / "results" / "measurements.json").read_text())


def build_svg() -> str:
    W, H = 980, 440
    s = DATA["summary"]
    p1 = DATA["panel1_curves"]
    p2_e2e = DATA["panel2_e2e_solves"]

    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}">',
        '<style>',
        '  text { font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Helvetica, Arial, sans-serif; fill: #111827; }',
        '  .title { font-size: 14px; font-weight: 700; }',
        '  .sub { font-size: 10.5px; fill: #4b5563; }',
        '  .lbl { font-size: 11.5px; font-weight: 600; }',
        '  .axis { font-size: 9.5px; fill: #374151; }',
        '  .note { font-size: 9px; fill: #4b5563; }',
        '  .grid { stroke: #e5e7eb; stroke-width: 1; }',
        '</style>',
        f'<rect width="{W}" height="{H}" fill="#ffffff"/>',
        '<text x="20" y="25" class="title">EXP-PPQD-001: Ciani Plane-Quartic Diem O(p^{4/3}) Control vs E_1(F_p) ECDLP Obstruction [pcc:unverified]</text>',
        '<text x="20" y="42" class="sub">Left: Panel 1 Positive Control on C_4(F_p) (10..15b, 24 curves) beats Jac(C_4) rho O(p^{3/2}) | Right: Panel 2B Live E_1(F_p) Solves (10..13b, 48/48 verified) lose to W=16 rho O(p^{1/2})</text>',
    ]

    # ---------- LEFT PANEL: Panel 1 (log2 p vs log2 field ops, 10..15b) ----------
    lx0, ly0, lw, lh = 64, 72, 400, 285
    lines.append(f'<rect x="{lx0}" y="{ly0}" width="{lw}" height="{lh}" fill="#f9fafb" stroke="#d1d5db"/>')
    lines.append(f'<text x="{lx0 + lw/2:.1f}" y="{ly0 - 9}" text-anchor="middle" class="lbl">Panel 1: Diem C_4 Control (slope {s["p1_diem_total_ops_slope"]:.2f}) vs Jac(C_4) Rho (1.50)</text>')

    bits1 = [10, 11, 12, 13, 14, 15]
    p1_agg = []
    for b in bits1:
        sub = [r for r in p1 if r["bits"] == b]
        mp = sum(r["p"] for r in sub) / len(sub)
        mdiem = sum(r["diem_total_field_ops"] for r in sub) / len(sub)
        mrel = sum(r["diem_rel_field_ops"] for r in sub) / len(sub)
        mjac = sum(r["jac_rho_field_ops"] for r in sub) / len(sub)
        mrat = sum(r["diem_vs_jac_rho_ratio"] for r in sub) / len(sub)
        p1_agg.append((b, math.log2(mp), math.log2(mdiem), math.log2(mrel), math.log2(mjac), mrat))

    lx_min, lx_max = 9.3, 15.0
    ly_min, ly_max = 19.0, 30.5

    def lmap(x: float, y: float):
        px = lx0 + (x - lx_min) / (lx_max - lx_min) * lw
        py = ly0 + lh - (y - ly_min) / (ly_max - ly_min) * lh
        return px, py

    for yv in [20, 22, 24, 26, 28, 30]:
        _, py = lmap(lx_min, yv)
        lines.append(f'<line x1="{lx0}" y1="{py:.1f}" x2="{lx0+lw}" y2="{py:.1f}" class="grid"/>')
        lines.append(f'<text x="{lx0-6}" y="{py+3:.1f}" text-anchor="end" class="axis">2^{yv}</text>')
    for xv in [10, 11, 12, 13, 14, 15]:
        px, _ = lmap(xv - 0.35, ly_min)
        lines.append(f'<line x1="{px:.1f}" y1="{ly0}" x2="{px:.1f}" y2="{ly0+lh}" class="grid"/>')
        lines.append(f'<text x="{px:.1f}" y="{ly0+lh+14}" text-anchor="middle" class="axis">{xv}b</text>')
    lines.append(f'<text x="{lx0+lw/2:.1f}" y="{ly0+lh+31}" text-anchor="middle" class="axis">Prime field bit-size log2(p)</text>')
    lines.append(f'<text x="18" y="{ly0+lh/2:.1f}" text-anchor="middle" transform="rotate(-90 18 {ly0+lh/2:.1f})" class="axis">Field ops (log2 scale)</text>')

    def polyline(pts, color, dash=""):
        d = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        da = f' stroke-dasharray="{dash}"' if dash else ""
        lines.append(f'<polyline fill="none" stroke="{color}" stroke-width="2.2"{da} points="{d}"/>')
        for x, y in pts:
            lines.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.4" fill="{color}"/>')

    pts_jac = [lmap(x, yj) for (_, x, _, _, yj, _) in p1_agg]
    pts_diem = [lmap(x, yd) for (_, x, yd, _, _, _) in p1_agg]
    pts_rel = [lmap(x, yr) for (_, x, _, yr, _, _) in p1_agg]
    polyline(pts_jac, "#dc2626", "5,3")
    polyline(pts_diem, "#0284c7")
    polyline(pts_rel, "#059669", "2,2")

    # Annotate crossover ratios on left panel
    for b, lx, yd, _, yj, rat in [p1_agg[0], p1_agg[-1]]:
        px, py = lmap(lx, yd)
        dx = 12 if b == 10 else -40
        dy = 15 if b == 10 else 16
        lines.append(f'<text x="{px+dx:.1f}" y="{py+dy:.1f}" class="note" style="fill:#0369a1;font-weight:600">{rat:.2f}x Jac-rho</text>')

    # Left Legend
    lines.append(f'<rect x="{lx0+10}" y="{ly0+10}" width="215" height="62" fill="#ffffff" fill-opacity="0.92" stroke="#e5e7eb" rx="3"/>')
    lines.append(f'<line x1="{lx0+18}" y1="{ly0+24}" x2="{lx0+38}" y2="{ly0+24}" stroke="#dc2626" stroke-width="2.2" stroke-dasharray="5,3"/>')
    lines.append(f'<text x="{lx0+44}" y="{ly0+27}" class="note">Jac(C_4) Pollard rho (O(p^1.50))</text>')
    lines.append(f'<line x1="{lx0+18}" y1="{ly0+41}" x2="{lx0+38}" y2="{ly0+41}" stroke="#0284c7" stroke-width="2.2"/>')
    lines.append(f'<text x="{lx0+44}" y="{ly0+44}" class="note">Diem C_4 total (slope {s["p1_diem_total_ops_slope"]:.3f})</text>')
    lines.append(f'<line x1="{lx0+18}" y1="{ly0+58}" x2="{lx0+38}" y2="{ly0+58}" stroke="#059669" stroke-width="2.2" stroke-dasharray="2,2"/>')
    lines.append(f'<text x="{lx0+44}" y="{ly0+61}" class="note">Diem rel-search only (slope {s["p1_diem_total_lines_slope"]:.3f})</text>')

    # ---------- RIGHT PANEL: Panel 2B (Live E_1(F_p) Solves vs Cold W=16 Rho, 10..13b) ----------
    rx0, ry0, rw, rh = 540, 72, 415, 285
    lines.append(f'<rect x="{rx0}" y="{ry0}" width="{rw}" height="{rh}" fill="#f9fafb" stroke="#d1d5db"/>')
    lines.append(f'<text x="{rx0 + rw/2:.1f}" y="{ry0 - 9}" text-anchor="middle" class="lbl">Panel 2B: E_1(F_p) Ciani 4-Rel Solver ({s["p2_e2e_diem_total_ops_slope"]:.2f}) vs Cold W=16 Rho ({s["p2_e2e_rho_ops_slope"]:.2f})</text>')

    bits2 = [10, 11, 12, 13]
    p2_agg = []
    for b in bits2:
        sub = [r for r in p2_e2e if r["bits"] == b]
        mp = sum(r["p"] for r in sub) / len(sub)
        mtot = sum(r["diem_total_field_ops"] for r in sub) / len(sub)
        mrel = sum(r["diem_rel_field_ops"] for r in sub) / len(sub)
        mrho = sum(r["rho_field_ops"] for r in sub) / len(sub)
        mrat = sum(r["ops_ratio_diem_over_rho"] for r in sub) / len(sub)
        p2_agg.append((b, math.log2(mp), math.log2(mtot), math.log2(mrel), math.log2(mrho), mrat))

    rx_min, rx_max = 9.3, 13.0
    ry_min, ry_max = 8.5, 26.5

    def rmap(x: float, y: float):
        px = rx0 + (x - rx_min) / (rx_max - rx_min) * rw
        py = ry0 + rh - (y - ry_min) / (ry_max - ry_min) * rh
        return px, py

    for yv in [10, 14, 18, 22, 26]:
        _, py = rmap(rx_min, yv)
        lines.append(f'<line x1="{rx0}" y1="{py:.1f}" x2="{rx0+rw}" y2="{py:.1f}" class="grid"/>')
        lines.append(f'<text x="{rx0-6}" y="{py+3:.1f}" text-anchor="end" class="axis">2^{yv}</text>')
    for xv in [10, 11, 12, 13]:
        px, _ = rmap(xv - 0.35, ry_min)
        lines.append(f'<line x1="{px:.1f}" y1="{ry0}" x2="{px:.1f}" y2="{ry0+rh}" class="grid"/>')
        lines.append(f'<text x="{px:.1f}" y="{ry0+rh+14}" text-anchor="middle" class="axis">{xv}b</text>')
    lines.append(f'<text x="{rx0+rw/2:.1f}" y="{ry0+rh+31}" text-anchor="middle" class="axis">Prime field bit-size log2(p)</text>')

    pts_e1_tot = [rmap(x, yt) for (_, x, yt, _, _, _) in p2_agg]
    pts_e1_rel = [rmap(x, yr) for (_, x, _, yr, _, _) in p2_agg]
    pts_e1_rho = [rmap(x, yrh) for (_, x, _, _, yrh, _) in p2_agg]
    # Theoretical free-LA Omega(p) reference anchored at 2*p*30 field ops
    pts_free_la = [rmap(x, x + math.log2(60.0)) for (_, x, _, _, _, _) in p2_agg]

    polyline(pts_e1_tot, "#dc2626")
    polyline(pts_e1_rel, "#f59e0b", "4,3")
    polyline(pts_free_la, "#6b7280", "2,3")
    polyline(pts_e1_rho, "#10b981")

    # Annotate widening loss gap at 10b and 13b
    for b, rx, yt, _, yrh, rat in [p2_agg[0], p2_agg[-1]]:
        px, py_top = rmap(rx, yt)
        _, py_bot = rmap(rx, yrh)
        py_mid = 0.5 * (py_top + py_bot)
        lines.append(f'<line x1="{px:.1f}" y1="{py_top+5:.1f}" x2="{px:.1f}" y2="{py_bot-5:.1f}" stroke="#9ca3af" stroke-width="1" stroke-dasharray="2,2"/>')
        tx = px + 6 if b == 10 else px - 74
        lines.append(f'<text x="{tx:.1f}" y="{py_mid:.1f}" class="note" style="fill:#b91c1c;font-weight:700">{rat:,.0f}x loss</text>')

    # Right Legend
    lines.append(f'<rect x="{rx0+10}" y="{ry0+10}" width="235" height="76" fill="#ffffff" fill-opacity="0.92" stroke="#e5e7eb" rx="3"/>')
    lines.append(f'<line x1="{rx0+18}" y1="{ry0+23}" x2="{rx0+38}" y2="{ry0+23}" stroke="#dc2626" stroke-width="2.2"/>')
    lines.append(f'<text x="{rx0+44}" y="{ry0+26}" class="note">Ciani E_1 total (slope {s["p2_e2e_diem_total_ops_slope"]:.3f})</text>')
    lines.append(f'<line x1="{rx0+18}" y1="{ry0+39}" x2="{rx0+38}" y2="{ry0+39}" stroke="#f59e0b" stroke-width="2.2" stroke-dasharray="4,3"/>')
    lines.append(f'<text x="{rx0+44}" y="{ry0+42}" class="note">Ciani rel-only (slope {s["p2_e2e_diem_rel_ops_slope"]:.3f})</text>')
    lines.append(f'<line x1="{rx0+18}" y1="{ry0+55}" x2="{rx0+38}" y2="{ry0+55}" stroke="#6b7280" stroke-width="2.2" stroke-dasharray="2,3"/>')
    lines.append(f'<text x="{rx0+44}" y="{ry0+58}" class="note">Free-LA floor Omega(p) (slope 1.00)</text>')
    lines.append(f'<line x1="{rx0+18}" y1="{ry0+71}" x2="{rx0+38}" y2="{ry0+71}" stroke="#10b981" stroke-width="2.2"/>')
    lines.append(f'<text x="{rx0+44}" y="{ry0+74}" class="note">Cold W=16 E_1 rho (slope {s["p2_e2e_rho_ops_slope"]:.3f})</text>')

    # Bottom verification footer strip
    lines.append('<rect x="20" y="396" width="935" height="32" fill="#f3f4f6" stroke="#d1d5db" rx="4"/>')
    lines.append(
        f'<text x="487.5" y="416" text-anchor="middle" class="note" style="font-weight:600;fill:#1f2937">'
        f'Verified [pcc:unverified]: 24/24 smooth Ciani | 18,432/18,432 3-quotient pushforwards | '
        f'48/48 E_1 solves | 4,000/4,000 S_4=0 (19/4,000 ctrl) | 30,720/30,720 orth | 0 cross-rank mod r_1 | 91 Lean 4 thms (0 sorry)'
        f'</text>'
    )
    lines.append('</svg>')
    return "\n".join(lines)


def build_minimal_pdf() -> bytes:
    s = DATA["summary"]
    p1 = DATA["panel1_curves"]
    p2_e2e = DATA["panel2_e2e_solves"]

    def esc(txt: str) -> str:
        return txt.replace("\\", "\\\\").replace("(", "\\(").replace(")", "\\)")

    rows = [
        ("B", 12, "EXP-PPQD-001: Smooth Plane-Quartic Diem O(p^{4/3}) Cover & Ciani 3-Quotient Audit [pcc:unverified]"),
        ("R", 8.5, f"Wave 67A | Study: PRIME-PLANE-QUARTIC-DIEM-COVER-20261225 | Clean-tree benchrec wall: {DATA['wall_s']:.3f}s | Verdict: OBSTRUCTION CONFIRMED"),
        ("B", 10, "1. Panel 1: Smooth Ciani Construction, 3-Quotient Pushforward & Diem O(p^{4/3}) Positive Control [pcc:unverified]"),
        ("R", 8.5, f"24/24 verified smooth Ciani quartics (10..15b, 0 singular F_p-bar pts); 186,914/186,914 C_4(F_p) pts map validly onto E_1,E_2,E_3."),
        ("R", 8.5, f"18,432/18,432 (6,144 lines x 3 quotients, 100%) satisfy exact canonical pushforward pi_i(P1)+pi_i(P2)+pi_i(P3)+pi_i(P4) = O_{{E_i}}."),
        ("R", 8.5, f"Diem C_4 OLS slopes: lines/rel={s['p1_diem_lines_per_rel_slope']:.4f} (R^2={s['p1_diem_lines_per_rel_r2']:.4f}, th 0.667), "
                   f"total lines={s['p1_diem_total_lines_slope']:.4f}, LA={s['p1_diem_la_ops_slope']:.4f}, total={s['p1_diem_total_ops_slope']:.4f}."),
        ("R", 8.5, f"Diem/Jac(C_4)-rho ratio drops monotonically 1.1238x (10b) -> 0.8620x (11b) -> 0.7614x (12b) -> 0.6645x (13b) -> 0.6070x (14b) -> 0.5330x (15b) (slope {s['p1_diem_vs_jac_rho_ratio_slope']:.4f})."),
        ("B", 10, "2. Panel 2: Splitting Audit (10..14b) & Live Cold E_1(F_p) 4-Relation Solver vs W=16 Pollard Rho (10..13b) [pcc:unverified]"),
        ("R", 8.5, f"x_smallest (20 curves): mean lift={s['p2_x_smallest_mean_lift_fraction']:.4f}, pooled enrichment={s['p2_x_smallest_pooled_enrichment']:.4f} (Z={s['p2_x_smallest_pooled_z']:+.2f}), "
                   f"involution lines trivial={s['p2_x_smallest_involution_trivial_ok']}/{s['p2_x_smallest_involution_total']}."),
        ("R", 8.5, f"c4_preimage_dense (20 curves): mean lift=1.0000, pooled enrichment={s['p2_c4_dense_pooled_enrichment']:.4f}, "
                   f"involution lines trivial={s['p2_c4_dense_involution_trivial_ok']}/{s['p2_c4_dense_involution_total']} (exact 1/(2M_E-1) rate)."),
        ("R", 8.5, f"Live cold E_1 solves (48/48 Diem + 48/48 rho verified [k_rec]G==Q): Diem total slope={s['p2_e2e_diem_total_ops_slope']:.4f} "
                   f"(rel={s['p2_e2e_diem_rel_ops_slope']:.4f}, LA={s['p2_e2e_diem_la_ops_slope']:.4f}) vs rho={s['p2_e2e_rho_ops_slope']:.4f} (vs r1: {s['p2_e2e_rho_ops_slope_vs_r1']:.4f})."),
    ]
    for b in [10, 11, 12, 13]:
        sub = [r for r in p2_e2e if r["bits"] == b]
        mp = sum(r["p"] for r in sub) / len(sub)
        mr1 = sum(r["r1"] for r in sub) / len(sub)
        mtot = sum(r["diem_total_field_ops"] for r in sub) / len(sub)
        mrho = sum(r["rho_field_ops"] for r in sub) / len(sub)
        mrat = sum(r["ops_ratio_diem_over_rho"] for r in sub) / len(sub)
        mw = sum(r["wall_ratio_diem_over_rho"] for r in sub) / len(sub)
        rows.append((
            "R", 8.5,
            f"  {b}b (mean p={mp:.0f}, r1={mr1:.0f}): Diem={mtot:,.0f} ops vs W=16 rho={mrho:,.0f} ops => {mrat:,.1f}x ops loss ({mw:,.1f}x wall loss)."
        ))
    rows.extend([
        ("B", 10, "3. Panel 3: Exact Semaev S_4 = 0 Subvariety Inclusion & 3-Quotient Coprime Orthogonality (20 curves) [pcc:unverified]"),
        ("R", 8.5, f"Semaev S_4(x1,x2,x3,x4)==0 mod p: {s['p3_s4_relations_zero']}/{s['p3_s4_relations_tested']} (100.00%) Ciani 4-relations vs "
                   f"{s['p3_s4_controls_zero']}/{s['p3_s4_controls_tested']} ({100.0*s['p3_s4_controls_zero']/s['p3_s4_controls_tested']:.2f}%) random 4-tuples."),
        ("R", 8.5, f"3-quotient pullback-pushforward annihilation: {s['p3_orth_checks_ok']}/{s['p3_orth_checks_total']} (100.00%); coprime E_2,E_3 rank gain mod r_1 = {s['p3_rank_gain_mod_r1_sum']}/20 curves."),
        ("B", 10, "4. Lean 4 Formalization (91 Constructive Theorems, 0 sorry, 0 custom axioms) & Conclusion [pcc:unverified]"),
        ("R", 8.5, "Core Lean 4 (v4.34.1) proves exact Ciani smoothness, Weierstrass cubic isomorphism, 4-point pushforward linearity,"),
        ("R", 8.5, "coprime 3-quotient zero cross-rank, AM-GM Diem Omega(p^{4/3}) vs Jac(C_4) O(p^{3/2}) and E_1 O(p^{1/2}) (Omega(p^{5/6}) loss),"),
        ("R", 8.5, "free-LA Omega(p) floor, and Semaev S_4 resultant inclusion (dim((P^2)^v) = 2 < 3 = dim(S_4=0)). Zero PCC-* IDs minted."),
    ])

    stream_lines = ["BT"]
    y = 752.0
    for font_tag, size, text in rows:
        font = "/F2" if font_tag == "B" else "/F1"
        stream_lines.append(f"{font} {size} Tf")
        stream_lines.append(f"1 0 0 1 38 {y:.1f} Tm ({esc(text)}) Tj")
        y -= size + 6.5
    stream_lines.append("ET")
    stream = "\n".join(stream_lines).encode("latin-1", errors="replace")

    objs = [
        b"1 0 obj\n<< /Type /Catalog /Pages 2 0 R >>\nendobj\n",
        b"2 0 obj\n<< /Type /Pages /Kids [3 0 R] /Count 1 >>\nendobj\n",
        b"3 0 obj\n<< /Type /Page /Parent 2 0 R /MediaBox [0 0 612 792] /Resources << /Font << /F1 4 0 R /F2 5 0 R >> >> /Contents 6 0 R >>\nendobj\n",
        b"4 0 obj\n<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>\nendobj\n",
        b"5 0 obj\n<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Bold >>\nendobj\n",
        f"6 0 obj\n<< /Length {len(stream)} >>\nstream\n".encode() + stream + b"\nendstream\nendobj\n",
    ]
    out = bytearray(b"%PDF-1.4\n")
    offsets = [0]
    for obj in objs:
        offsets.append(len(out))
        out.extend(obj)
    xref_pos = len(out)
    out.extend(f"xref\n0 {len(objs)+1}\n0000000000 65535 f \n".encode())
    for off in offsets[1:]:
        out.extend(f"{off:010d} 00000 n \n".encode())
    out.extend(f"trailer\n<< /Size {len(objs)+1} /Root 1 0 R >>\nstartxref\n{xref_pos}\n%%EOF\n".encode())
    return bytes(out)


def main() -> None:
    svg = build_svg()
    (BASE / "REPORT.svg").write_text(svg)
    pdf = build_minimal_pdf()
    (BASE / "REPORT.pdf").write_bytes(pdf)
    print(f"Wrote REPORT.svg ({len(svg)} bytes) and REPORT.pdf ({len(pdf)} bytes)")


if __name__ == "__main__":
    main()
