#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-fiber-product-shared-x/results.json.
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
    data = json.loads(
        (repo_root / "benchmarks" / "20261225-prime-fiber-product-shared-x" / "results.json").read_text()
    )

    p1 = data["panel1_pairs"]
    p2 = data["panel2_pairs"]
    p3 = data["panel3_pairs"]
    p1s = data["panel1_summary"]
    p2s = data["panel2_summary"]
    p3s = data["panel3_summary"]

    W, H = 1120, 760
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16.5px; font-weight: 700; }
  .subtitle { font-size: 9.0px; fill: #4a5568; }
  .ptitle { font-size: 12px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.2px; fill: #475569; }
  .lbl { font-size: 9.8px; font-weight: 600; fill: #334155; }
  .note { font-size: 9px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="24" y="28" class="title">Wave 51B: Prime-Field Fiber Products C = E x_{P^1} E_aux &amp; Shared-x Weak-Curve Relation Transfer</text>'
    )
    svg.append(
        f'<text x="24" y="45" class="subtitle">'
        f'PRIME-FIBER-PRODUCT-SHARED-X-20261225 | 32 pairs (16 anomalous + 16 supersingular k=2, 12..18b), '
        f'{p2s["total_shared_x_points_audited"]} SSA/MOV points, 64k E_aux rels, 32k Jac(H) 4-divisors, '
        f'{p3s["total_rho_verified"]}/{p3s["total_rho_targets"]} W=16 rho, 70 Lean 4 theorems [pcc:unverified]</text>'
    )

    panels = [
        (20, 58, 530, 326),
        (570, 58, 530, 326),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    # -------------------------------------------------------------------------
    # PANEL A: Shared-x Density |X_shared|/p -> 0.2500 & Exact Kani-Rosen V4
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Exact Kani-Rosen V4 Fiber Product &amp; Shared-x Density |X_shared|/p</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 42, pw - 82, ph - 96
    ymin, ymax = 0.22, 0.28

    def map_a(b: float, v: float):
        xx = gx0 + (b - 11.5) / (18.5 - 11.5) * gw
        yy = gy0 + gh - (v - ymin) / (ymax - ymin) * gh
        return xx, yy

    for tv in [0.22, 0.23, 0.24, 0.25, 0.26, 0.27, 0.28]:
        _, yy = map_a(12, tv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{tv:.2f}</text>')
    for b in range(12, 19):
        xx, _ = map_a(b, ymin)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{b}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # 0.25 theoretical reference line
    _, y25 = map_a(12, 0.25)
    svg.append(
        f'<line x1="{gx0}" y1="{y25:.1f}" x2="{gx0+gw}" y2="{y25:.1f}" stroke="#0f172a" stroke-width="1.3" stroke-dasharray="5,4"/>'
    )
    svg.append(
        f'<text x="{gx0+gw-4}" y="{y25-5:.1f}" text-anchor="end" class="note" style="font-weight:700">1/4 = 0.2500 (mean {p1s["mean_shared_x_density"]:.4f})</text>'
    )

    for idx, r in enumerate(p1):
        jitter = ((idx % 3) - 1) * 0.14
        xx, yy = map_a(r["bits"] + jitter, r["shared_x_density"])
        if r["family"] == "anomalous":
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="4.0" fill="#2563eb" fill-opacity="0.82" stroke="#1e3a8a" stroke-width="0.7"/>')
        else:
            svg.append(f'<rect x="{xx-3.6:.1f}" y="{yy-3.6:.1f}" width="7.2" height="7.2" fill="#d97706" fill-opacity="0.82" stroke="#92400e" stroke-width="0.7"/>')

    # Legend + Kani-Rosen exact badge
    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="250" height="44" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<circle cx="{gx0+20}" cy="{gy0+20}" r="4" fill="#2563eb" stroke="#1e3a8a" stroke-width="0.7"/>')
    svg.append(f'<text x="{gx0+30}" y="{gy0+23}" class="note">Anomalous E_aux (16 pairs, SSA 100%)</text>')
    svg.append(f'<rect x="{gx0+16.5}" y="{gy0+32.5}" width="7" height="7" fill="#d97706" stroke="#92400e" stroke-width="0.7"/>')
    svg.append(f'<text x="{gx0+30}" y="{gy0+39}" class="note">Supersingular k=2 (16 pairs, MOV 100%)</text>')
    svg.append(f'<rect x="{gx0+8}" y="{gy0+gh-28}" width="335" height="22" fill="#ecfdf5" stroke="#6ee7b7" rx="4"/>')
    svg.append(
        f'<text x="{gx0+16}" y="{gy0+gh-13}" class="note" style="fill:#065f46;font-weight:700">'
        f'Kani-Rosen exact: {p1s["kani_rosen_exact_count"]}/32 (#C~ + 2(p+1) == #E + #E_aux + #H)</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bit-length b</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">|X_shared| / p</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL B: Cross-Quotient MI |Z| vs Isomorphic Positive Controls (log scale)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Cross-Quotient MI |Z|-Score vs Isomorphic Positive Controls</text>'
    )
    gx0, gy0, gw, gh = px + 62, py + 42, pw - 86, ph - 96

    # Bar chart on log10(Z + 1) scale comparing 4 categories:
    anom_z = [abs(m["z"]) for r in p2 if r["family"] == "anomalous" for m in r["mi"]]
    ss_z = [abs(m["z"]) for r in p2 if r["family"] == "supersingular" for m in r["mi"]]
    pos_sx = [r["pos_same_x_z8"] for r in p2]
    pos_wu = [r["pos_weier_z8"] for r in p2]

    cats = [
        ("Anomalous\nE_aux (mean)", statistics.mean(anom_z), "#3b82f6"),
        ("Supersing.\nE_aux (mean)", statistics.mean(ss_z), "#f59e0b"),
        ("Max |Z|\n(128 tests)", max(anom_z + ss_z), "#64748b"),
        ("Pos Ctrl:\niso_same_x", statistics.mean(pos_sx), "#10b981"),
        ("Pos Ctrl:\niso_weier_u", statistics.mean(pos_wu), "#059669"),
    ]
    y_log_max = 3.0  # 10^3 = 1000 sigma

    def map_b_y(z: float) -> float:
        lv = math.log10(max(z, 0.0) + 1.0)
        return gy0 + gh - (lv / y_log_max) * gh

    for zv in [0, 1, 5, 10, 100, 500, 1000]:
        yy = map_b_y(zv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{zv}σ</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # 100 sigma calibration threshold line
    y100 = map_b_y(100.0)
    svg.append(
        f'<line x1="{gx0}" y1="{y100:.1f}" x2="{gx0+gw}" y2="{y100:.1f}" stroke="#059669" stroke-width="1.1" stroke-dasharray="4,4"/>'
    )
    svg.append(f'<text x="{gx0+6}" y="{y100-4:.1f}" class="note" style="fill:#047857;font-weight:700">100σ calibration gate (min pos = {min(pos_sx + pos_wu):.1f}σ)</text>')

    bw = 54
    gap = (gw - len(cats) * bw) / (len(cats) + 1)
    for i, (label, val, col) in enumerate(cats):
        bx = gx0 + gap + i * (bw + gap)
        by = map_b_y(val)
        bh = gy0 + gh - by
        svg.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bw}" height="{bh:.1f}" fill="{col}" fill-opacity="0.86" rx="3"/>')
        svg.append(f'<text x="{bx+bw/2:.1f}" y="{by-5:.1f}" text-anchor="middle" class="note" style="font-weight:700">{val:.1f}σ</text>')
        lines = label.split("\n")
        for li, ln in enumerate(lines):
            svg.append(f'<text x="{bx+bw/2:.1f}" y="{gy0+gh+13+li*11}" text-anchor="middle" class="tick">{esc(ln)}</text>')

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="note">'
        f'Pearson max |r| = {p2s["max_abs_pearson_r"]:.4f} | Circular max = {p2s["max_circular_corr"]:.4f} | Both pos controls 100.0% transfer</text>'
    )
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">MI Z-score (log10(Z+1))</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL C: Relation-Coincidence Transfer Audit (E_aux, Vieta-QR, Jac(H))
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Relation-Transfer Hits: E_aux (64k), Vieta-QR Control (64k), Jac(H) (32k)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 42, pw - 82, ph - 102
    ymax_c = 100.0

    def map_c_y(v: float) -> float:
        return gy0 + gh - (v / ymax_c) * gh

    for tv in [0, 20, 40, 60, 80, 100]:
        yy = map_c_y(tv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{tv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bars_c = [
        ("Naive 4/N\n(uncoupled)", p2s["total_aux_relations_expected_4n"], "#94a3b8"),
        ("Vieta 8/N\n(exact null)", p2s["total_aux_relations_expected_vieta_8n"], "#64748b"),
        ("Vieta-QR\nCtrl (no aux)", float(p2s["total_vieta_qr_ctrl_hits"]), "#0ea5e9"),
        ("E_aux 3-rels\nObserved", float(p2s["total_aux_relations_transferred"]), "#2563eb"),
        ("Jac(H) 4-div\nRand 8/N", p2s["total_jac_h_divisors_expected"], "#cbd5e1"),
        ("Jac(H) 4-div\nObserved", float(p2s["total_jac_h_divisors_transferred"]), "#dc2626"),
    ]
    bw_c = 50
    gap_c = (gw - len(bars_c) * bw_c) / (len(bars_c) + 1)
    for i, (label, val, col) in enumerate(bars_c):
        bx = gx0 + gap_c + i * (bw_c + gap_c)
        by = map_c_y(val)
        bh = max(gy0 + gh - by, 2.0)
        svg.append(f'<rect x="{bx:.1f}" y="{gy0+gh-bh:.1f}" width="{bw_c}" height="{bh:.1f}" fill="{col}" fill-opacity="0.88" rx="3"/>')
        vtxt = f"{val:.1f}" if abs(val - round(val)) > 1e-6 else f"{int(round(val))}"
        svg.append(f'<text x="{bx+bw_c/2:.1f}" y="{gy0+gh-bh-5:.1f}" text-anchor="middle" class="note" style="font-weight:700">{vtxt}</text>')
        for li, ln in enumerate(label.split("\n")):
            svg.append(f'<text x="{bx+bw_c/2:.1f}" y="{gy0+gh+13+li*11}" text-anchor="middle" class="tick">{esc(ln)}</text>')

    # Callout boxes for the two exact discoveries
    svg.append(f'<rect x="{gx0+6}" y="{gy0+4}" width="436" height="34" fill="#fef2f2" stroke="#fca5a5" rx="4"/>')
    svg.append(
        f'<text x="{gx0+12}" y="{gy0+17}" class="note" style="font-size:8.3px;fill:#991b1b;font-weight:700">'
        f'Discoveries: (1) E_aux 68 vs Vieta-QR 60 (1.13x, pure x1+x2+x3=lam^2 artifact)</text>'
    )
    svg.append(
        f'<text x="{gx0+12}" y="{gy0+31}" class="note" style="font-size:8.3px;fill:#991b1b;font-weight:700">'
        f'(2) Jac(H) 4-divisors: 0/32,000 hits (exact algebraic impossibility via F_p[x]/(f1)=F_p^3)</text>'
    )
    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Harvested relation family &amp; null baseline</text>'
    )
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Total E(F_p) Transfer Hits</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: Shared-x Sieve F_C vs Unfiltered F_E vs Matched W=16 Pollard Rho
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. E2E Cost (log2 Group Ops): F_C Shared-x vs F_E vs W=16 Pollard Rho</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 42, pw - 82, ph - 102
    ymin_d, ymax_d = 6.5, 13.5

    def map_d(b: float, log2_ops: float):
        xx = gx0 + (b - 11.6) / (18.4 - 11.6) * gw
        yy = gy0 + gh - (log2_ops - ymin_d) / (ymax_d - ymin_d) * gh
        return xx, yy

    for tv in [7, 8, 9, 10, 11, 12, 13]:
        _, yy = map_d(12, tv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{tv}</text>')
    for b in range(12, 19):
        xx, _ = map_d(b, ymin_d)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{b}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bits_list = sorted({r["bits"] for r in p3})
    pts_c, pts_e, pts_r = [], [], []
    for b in bits_list:
        rows = [r for r in p3 if r["bits"] == b]
        mc = statistics.mean(r["e2e_c_ops"] for r in rows)
        me = statistics.mean(r["e2e_e_ops"] for r in rows)
        mr = statistics.mean(r["rho_mean_ops"] for r in rows)
        pts_c.append(map_d(b, math.log2(mc)))
        pts_e.append(map_d(b, math.log2(me)))
        pts_r.append(map_d(b, math.log2(mr)))

    def draw_series(pts, color, dash=""):
        pstr = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<polyline fill="none" stroke="{color}" stroke-width="2.2"{da} points="{pstr}"/>')
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.4" fill="{color}"/>')

    draw_series(pts_c, "#dc2626")
    draw_series(pts_e, "#d97706", "5,3")
    draw_series(pts_r, "#059669")

    # Endpoint annotations at 18b
    r18_rows = [r for r in p3 if r["bits"] == 18]
    c18 = statistics.mean(r["e2e_c_ops"] for r in r18_rows)
    e18 = statistics.mean(r["e2e_e_ops"] for r in r18_rows)
    r18 = statistics.mean(r["rho_mean_ops"] for r in r18_rows)
    svg.append(f'<text x="{pts_c[-1][0]+2:.1f}" y="{pts_c[-1][1]-9:.1f}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:700">{c18:.0f} ({c18/r18:.1f}x rho)</text>')
    svg.append(f'<text x="{pts_e[-1][0]+2:.1f}" y="{pts_e[-1][1]+16:.1f}" text-anchor="end" class="note" style="fill:#b45309;font-weight:700">{e18:.0f} ({e18/r18:.1f}x rho)</text>')
    svg.append(f'<text x="{pts_r[-1][0]+2:.1f}" y="{pts_r[-1][1]+16:.1f}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">{r18:.0f} (slope {p3s["rho_log_slope"]:.3f})</text>')

    # Legend + 1/2^m smoothness inset
    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="318" height="68" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<line x1="{gx0+16}" y1="{gy0+19}" x2="{gx0+34}" y2="{gy0+19}" stroke="#dc2626" stroke-width="2.2"/>')
    svg.append(f'<text x="{gx0+40}" y="{gy0+22}" class="note">Shared-x F_C m=2 E2E (tpr penalty {p3s["mean_e2e_trials_per_rel_ratio_c_over_e"]:.2f}x)</text>')
    svg.append(f'<line x1="{gx0+16}" y1="{gy0+34}" x2="{gx0+34}" y2="{gy0+34}" stroke="#d97706" stroke-width="2.2" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{gx0+40}" y="{gy0+37}" class="note">Unfiltered F_E m=2 E2E (ops30 = {p3s["e2e_e_ops30"]/1e6:.2f}M)</text>')
    svg.append(f'<line x1="{gx0+16}" y1="{gy0+49}" x2="{gx0+34}" y2="{gy0+49}" stroke="#059669" stroke-width="2.2"/>')
    svg.append(f'<text x="{gx0+40}" y="{gy0+52}" class="note">Matched W=16 Pollard rho (128/128, ops30 = {p3s["rho_ops30"]/1e3:.1f}k)</text>')
    svg.append(
        f'<text x="{gx0+16}" y="{gy0+67}" class="note" style="fill:#475569;font-weight:600">'
        f'F_C/F_E hit ratios: m=1 {p3s["mean_m1_hit_ratio_c_over_e"]:.3f}, m=2 {p3s["mean_m2_hit_ratio_c_over_e"]:.3f}, m=3 {p3s["mean_m3_hit_ratio_c_over_e"]:.3f}</text>'
    )

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Prime bit-length b</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Total Group Operations (log2)</text>'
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
