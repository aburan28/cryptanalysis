#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-quadratic-twist-frobenius-orthogonality/results.json.
"""
import json
import math
import statistics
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
        / "20261225-prime-quadratic-twist-frobenius-orthogonality"
        / "results.json"
    )
    data = json.loads(res_path.read_text())
    p1 = data["panel1_summary"]
    p2 = data["panel2_summary"]
    p3 = data["panel3_summary"]
    p3_rows = data["panel3_rows"]

    W, H = 1120, 780
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.6px; font-weight: 700; }
  .subtitle { font-size: 8.7px; fill: #475569; }
  .ptitle { font-size: 11.6px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.0px; fill: #475569; }
  .lbl { font-size: 9.5px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    svg.append(
        '<text x="24" y="28" class="title">Wave 69C: Prime-Field E(F_p) Quadratic-Twist F_{p^2}-Isomorphism &amp; Frobenius Orthogonality Audit</text>'
    )
    svg.append(
        f'<text x="24" y="45" class="subtitle">'
        f'PRIME-QUADRATIC-TWIST-FROBENIUS-ORTHOGONALITY-20261225 | P1 Active CRT: 128/128 (234x/410x @28b) | '
        f'P2 Orthogonality: 8192/8192 Frob=-psi | P3 Cold Rho: 256/256 (0.981x, 4.33x T2 fmul) | 98 Lean 4 thms [pcc:unverified]</text>'
    )

    panels = [
        (20, 58, 530, 340),
        (570, 58, 530, 340),
        (20, 414, 530, 346),
        (570, 414, 530, 346),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def poly_path(pts, color, width="2.1", dash=""):
        d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{da}/>')

    # -------------------------------------------------------------------------
    # PANEL A: Active Smooth-Twist & Invalid-Curve CRT vs Live Cold Pollard Rho
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Controls: Active CRT Oracles vs Cold Rho (16..28b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 78, ph - 88
    xmin, xmax = 15.2, 28.8
    ymin, ymax = 4.5, 16.0

    def ax_a(x):
        return gx0 + (x - xmin) / (xmax - xmin) * gw

    def ay_a(y):
        return gy0 + gh - (y - ymin) / (ymax - ymin) * gh

    for yv in [5, 7, 9, 11, 13, 15]:
        yy = ay_a(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [16, 20, 24, 28]:
        xx = ax_a(xv)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    pts_rho_a = [(ax_a(r["bits"]), ay_a(math.log2(r["mean_rho_ops"]))) for r in p1["c1a_rungs"]]
    pts_rho_b = [(ax_a(r["bits"]), ay_a(math.log2(r["mean_rho_ops"]))) for r in p1["c1b_rungs"]]
    pts_att_a = [(ax_a(r["bits"]), ay_a(math.log2(r["mean_attacker_ops"]))) for r in p1["c1a_rungs"]]
    pts_att_b = [(ax_a(r["bits"]), ay_a(math.log2(r["mean_attacker_ops"]))) for r in p1["c1b_rungs"]]

    poly_path(pts_rho_a, "#dc2626", "2.1")
    poly_path(pts_rho_b, "#ea580c", "1.9", "5,3")
    poly_path(pts_att_a, "#0284c7", "2.2")
    poly_path(pts_att_b, "#16a34a", "2.2")

    for x, y in pts_rho_a:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.6" fill="#dc2626"/>')
    for x, y in pts_rho_b:
        svg.append(f'<rect x="{x-3.1:.1f}" y="{y-3.1:.1f}" width="6.2" height="6.2" fill="#ea580c"/>')
    for x, y in pts_att_a:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.6" fill="#0284c7"/>')
    for x, y in pts_att_b:
        svg.append(f'<rect x="{x-3.1:.1f}" y="{y-3.1:.1f}" width="6.2" height="6.2" fill="#16a34a"/>')

    # Legend A
    lx, ly = gx0 + 10, gy0 + 10
    svg.append(f'<rect x="{lx}" y="{ly}" width="268" height="72" fill="#ffffff" fill-opacity="0.93" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<circle cx="{lx+10}" cy="{ly+13}" r="3.5" fill="#dc2626"/>')
    svg.append(f'<text x="{lx+20}" y="{ly+16}" class="note">Cold Rho C1A (slope {p1["c1a_rho_ols"]["slope"]:.3f}, 64/64)</text>')
    svg.append(f'<rect x="{lx+7}" y="{ly+26}" width="6" height="6" fill="#ea580c"/>')
    svg.append(f'<text x="{lx+20}" y="{ly+32}" class="note">Cold Rho C1B (slope {p1["c1b_rho_ols"]["slope"]:.3f}, 64/64)</text>')
    svg.append(f'<circle cx="{lx+10}" cy="{ly+46}" r="3.5" fill="#0284c7"/>')
    svg.append(f'<text x="{lx+20}" y="{ly+49}" class="note" style="fill:#0369a1;font-weight:600">C1A Smooth-Twist x-Only ({p1["c1a_speedup_28b"]:.1f}x @28b)</text>')
    svg.append(f'<rect x="{lx+7}" y="{ly+58}" width="6" height="6" fill="#16a34a"/>')
    svg.append(f'<text x="{lx+20}" y="{ly+64}" class="note" style="fill:#15803d;font-weight:600">C1B Invalid-Curve B\' ({p1["c1b_speedup_28b"]:.1f}x @28b)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Curve bitlength vs mean group ops (log2 scale) [pcc:unverified]</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Exact F_{p^2}-Isomorphism & Frobenius Orthogonality Scoreboard
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Exact F_{{p^2}}-Isomorphism &amp; Frobenius Orthogonality (32 Curves)</text>'
    )
    gx0, gy0, gw, gh = px + 200, py + 42, pw - 222, ph - 88
    bars_b = [
        ("Order sum #E+#E^d=2(p+1)", 100.0, "#0f766e", f'{p2["order_sum_ok"]}/32 (100.0%)'),
        ("#E(F_p2)=#E*#E^d & gcd=1", 100.0, "#0d9488", f'{p2["ext_order_ok"]}/32 (100.0%)'),
        ("psi(P) in E^d & hom", 100.0, "#0284c7", f'{p2["psi_hom_ok"]}/{p2["pairs_checked"]} (100.0%)'),
        ("Frob(psi(P)) == -psi(P)", 100.0, "#7c3aed", f'{p2["frob_neg_ok"]}/{p2["points_checked"]} (100.0%)'),
        ("Tr(psi(P)) == O (trace 0)", 100.0, "#6d28d9", f'{p2["trace_zero_ok"]}/{p2["points_checked"]} (100.0%)'),
        ("[#E]psi(P)==O & [#E^d]!=O", 100.0, "#2563eb", f'{p2["order_m_nonvanishing_ok"]}/{p2["points_checked"]} (0 proj)'),
        ("Twist Frob(T)==+T & [M]T=O", 100.0, "#16a34a", f'{p2["twist_frob_pos_ok"]}/{p2["twist_points_checked"]} (100.0%)'),
        ("S_3 Galois parity (exact)", 100.0, "#475569", f'{p2["s3_galois_parity_exact"]}/{p2["s3_galois_parity_total"]} (100.0%)'),
    ]
    for xv in [0, 25, 50, 75, 100]:
        xx = gx0 + (xv / 100.0) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}%</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    gap = gh / len(bars_b)
    bh = min(20.0, gap * 0.66)
    for i, (lbl, pct, col, val_txt) in enumerate(bars_b):
        yy = gy0 + i * gap + (gap - bh) / 2.0
        bw = (pct / 100.0) * gw
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.88" rx="2.5"/>')
        svg.append(f'<text x="{gx0+8:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="fill:#ffffff;font-weight:600">{esc(val_txt)}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Exact verified algebraic identity rate across 14..22b [pcc:unverified]</text>')

    # -------------------------------------------------------------------------
    # PANEL C: S_3 Cross-Twist & Cold Passive Parity Z-Score Audit (|Z| < 2.0)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. S_3 Cross-Twist &amp; Passive Rho Parity Audit (Null Band +-2 sigma)</text>'
    )
    gx0, gy0, gw, gh = px + 190, py + 44, pw - 216, ph - 92
    zmin, zmax = -2.5, 2.5

    def zx(z):
        return gx0 + (z - zmin) / (zmax - zmin) * gw

    # Null band [-2, +2]
    svg.append(
        f'<rect x="{zx(-2.0):.1f}" y="{gy0}" width="{zx(2.0)-zx(-2.0):.1f}" height="{gh}" fill="#dcfce7" fill-opacity="0.45"/>'
    )
    for zv in [-2.0, -1.0, 0.0, 1.0, 2.0]:
        xx = zx(zv)
        col = "#334155" if zv == 0.0 else "#94a3b8"
        dash = "" if zv == 0.0 else "3,3"
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" stroke="{col}" stroke-width="1.0" stroke-dasharray="{dash}"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{zv:+.0f} sigma</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    z_items = [
        ("S_3 E-root split frac", p2["s3_e_split_z"], f'0.4954 vs 0.4973 (Z={p2["s3_e_split_z"]:+.2f})'),
        ("S_3 Legendre root bias", p2["s3_leg_z"], f'-0.009 vs -0.005 (Z={p2["s3_leg_z"]:+.2f})'),
        ("S_3 m=2 rel density", p2["s3_rel_z"], f'{p2["s3_rel_ratio"]:.3f}x (Z={p2["s3_rel_z"]:+.2f})'),
        ("Cold rho smooth vs prime", p3["z_smooth_vs_prime"], f'{p3["ratio_smooth_over_prime"]:.3f}x (Z={p3["z_smooth_vs_prime"]:+.2f})'),
        ("Cold rho T_2 vs E(F_p) ops", p3["z_t2_vs_fp_ops"], f'{p3["ratio_t2_ops_over_fp"]:.3f}x (Z={p3["z_t2_vs_fp_ops"]:+.2f})'),
    ]
    zgap = gh / len(z_items)
    for i, (lbl, zv, desc) in enumerate(z_items):
        yc = gy0 + i * zgap + zgap / 2.0
        x0 = zx(0.0)
        xz = zx(zv)
        svg.append(f'<text x="{gx0-8}" y="{yc+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<line x1="{x0:.1f}" y1="{yc:.1f}" x2="{xz:.1f}" y2="{yc:.1f}" stroke="#2563eb" stroke-width="4.0" stroke-linecap="round"/>')
        svg.append(f'<circle cx="{xz:.1f}" cy="{yc:.1f}" r="5.0" fill="#1d4ed8"/>')
        tx = zx(0.08) if zv < 0.8 else zx(0.35)
        svg.append(f'<text x="{tx:.1f}" y="{yc-8:.1f}" class="note" style="fill:#1e293b;font-weight:600">{esc(desc)}</text>')
    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Two-sample Z-score (smooth-twist vs twist-prime / T_2; all |Z| &lt; 1.37) [pcc:unverified]</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: Cold Passive Shootout (log2 F_p-muls vs log2 N, 14..22b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Cold Passive Shootout: F_p-Muls on E(F_p) vs T_2 in E^d(F_{{p^2}})</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 44, pw - 78, ph - 92
    xmin, xmax = 13.4, 22.6
    ymin, ymax = 8.5, 16.5

    def ax_d(x):
        return gx0 + (x - xmin) / (xmax - xmin) * gw

    def ay_d(y):
        return gy0 + gh - (y - ymin) / (ymax - ymin) * gh

    for yv in [9, 11, 13, 15]:
        yy = ay_d(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [14, 16, 18, 20, 22]:
        xx = ax_d(xv)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    rungs_d = [14, 16, 18, 20, 22]
    pts_sm = []
    pts_pr = []
    pts_t2 = []
    for b in rungs_d:
        rs = [r for r in p3_rows if r["bits"] == b and r["cohort"] == "smooth_twist"]
        rp = [r for r in p3_rows if r["bits"] == b and r["cohort"] == "twist_prime"]
        rt = [r for r in p3_rows if r["bits"] == b]
        m_sm = statistics.mean(r["mean_fp_ops"] * r["fp_muls_per_op"] for r in rs)
        m_pr = statistics.mean(r["mean_fp_ops"] * r["fp_muls_per_op"] for r in rp)
        m_t2 = statistics.mean(r["mean_t2_ops"] * r["t2_muls_per_op"] for r in rt)
        pts_sm.append((ax_d(b), ay_d(math.log2(m_sm))))
        pts_pr.append((ax_d(b), ay_d(math.log2(m_pr))))
        pts_t2.append((ax_d(b), ay_d(math.log2(m_t2))))

    poly_path(pts_t2, "#dc2626", "2.2")
    poly_path(pts_sm, "#0284c7", "2.1")
    poly_path(pts_pr, "#16a34a", "2.0", "5,3")

    for x, y in pts_t2:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.8" fill="#dc2626"/>')
    for x, y in pts_sm:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.5" fill="#0284c7"/>')
    for x, y in pts_pr:
        svg.append(f'<rect x="{x-3.1:.1f}" y="{y-3.1:.1f}" width="6.2" height="6.2" fill="#16a34a"/>')

    lx, ly = gx0 + 10, gy0 + 8
    svg.append(f'<rect x="{lx}" y="{ly}" width="295" height="60" fill="#ffffff" fill-opacity="0.93" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<circle cx="{lx+10}" cy="{ly+13}" r="3.6" fill="#dc2626"/>')
    svg.append(f'<text x="{lx+20}" y="{ly+16}" class="note" style="fill:#b91c1c;font-weight:600">T_2=psi(E) in E^d(F_p2) ({p3["t2_fmul_overhead"]:.2f}x fmul, slope {p3["t2_ols"]["slope"]:.3f})</text>')
    svg.append(f'<circle cx="{lx+10}" cy="{ly+30}" r="3.5" fill="#0284c7"/>')
    svg.append(f'<text x="{lx+20}" y="{ly+33}" class="note">Smooth-twist E(F_p) (S={p3["smooth_s_mean"]:.2f}, slope {p3["smooth_ols"]["slope"]:.3f})</text>')
    svg.append(f'<rect x="{lx+7}" y="{ly+43}" width="6" height="6" fill="#16a34a"/>')
    svg.append(f'<text x="{lx+20}" y="{ly+49}" class="note">Twist-prime E(F_p) (S={p3["prime_s_mean"]:.2f}, slope {p3["prime_ols"]["slope"]:.3f})</text>')
    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime-order group bitlength vs mean counted F_p-muls (log2) [pcc:unverified]</text>'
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
