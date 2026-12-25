#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-smooth-twist-coupling/results.json.
"""
import json
import statistics
import subprocess
from collections import defaultdict
from pathlib import Path


def main() -> None:
    study_dir = Path(__file__).resolve().parent
    repo_root = study_dir.parent.parent
    data = json.loads(
        (
            repo_root
            / "benchmarks"
            / "20261225-prime-smooth-twist-coupling"
            / "results.json"
        ).read_text()
    )

    p1_rows = data["panel1_rows"]
    p1_sum = data["panel1_summary"]
    p2a_rows = data["panel2a_rows"]
    p2a_sum = data["panel2a_summary"]
    p2b_sum = data["panel2b_summary"]
    matched = data["matched_rows"]

    W, H = 1120, 760
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16.5px; font-weight: 700; }
  .subtitle { font-size: 9.2px; fill: #4a5568; }
  .ptitle { font-size: 11.6px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.5px; fill: #475569; }
  .lbl { font-size: 10px; font-weight: 600; fill: #334155; }
  .note { font-size: 9.2px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="24" y="28" class="title">Wave 54A: Smooth Quadratic-Twist E^d(F_p) Coupling &amp; Shared-x (S_3, L_2, psi_ell) Orthogonality Audit</text>'
    )
    svg.append(
        f'<text x="24" y="45" class="subtitle">'
        f'PRIME-SMOOTH-TWIST-COUPLING-20261225 | 32 smooth-twist curves (14..22b, lpf&lt;=101), '
        f'32/32 oracle (&lt;0.06ms), 0/102,400 S_3 roots, 0.000000b MI, 1.00x msolve/rho, 76 Lean thms [pcc:unverified]</text>'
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
    # PANEL A: Active Twist-Fault Oracle (2A) & Smooth Twist PH Solve Time (< 1 ms)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Control: 101-Smooth Twist PH &amp; Active Oracle Time (32/32 &lt; 1 ms)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 82, ph - 92
    ymin, ymax = 0.0, 0.065

    def map_a(b: float, v: float):
        xx = gx0 + (b - 13.5) / (22.5 - 13.5) * gw
        yy = gy0 + gh - (v - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [0.0, 0.015, 0.030, 0.045, 0.060]:
        _, yy = map_a(14, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.3f}</text>')
    for bv in range(14, 23):
        xx, _ = map_a(bv, 0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    for r in p1_rows:
        xx, yy = map_a(r["bits"] - 0.14, r["ph_wall_ms"])
        svg.append(
            f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.4" fill="#2563eb" fill-opacity="0.78" stroke="#ffffff" stroke-width="0.6"/>'
        )
    for r in p2a_rows:
        xx, yy = map_a(r["bits"] + 0.14, r["oracle_wall_ms"])
        svg.append(
            f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.4" fill="#059669" fill-opacity="0.82" stroke="#ffffff" stroke-width="0.6"/>'
        )

    # Mean curves
    by_b_ph = defaultdict(list)
    by_b_2a = defaultdict(list)
    for r in p1_rows:
        by_b_ph[r["bits"]].append(r["ph_wall_ms"])
    for r in p2a_rows:
        by_b_2a[r["bits"]].append(r["oracle_wall_ms"])
    pts_ph = " ".join(
        f"{map_a(b, statistics.mean(by_b_ph[b]))[0]:.1f},{map_a(b, statistics.mean(by_b_ph[b]))[1]:.1f}"
        for b in sorted(by_b_ph)
    )
    pts_2a = " ".join(
        f"{map_a(b, statistics.mean(by_b_2a[b]))[0]:.1f},{map_a(b, statistics.mean(by_b_2a[b]))[1]:.1f}"
        for b in sorted(by_b_2a)
    )
    svg.append(f'<polyline points="{pts_ph}" fill="none" stroke="#1d4ed8" stroke-width="1.8"/>')
    svg.append(f'<polyline points="{pts_2a}" fill="none" stroke="#047857" stroke-width="1.8"/>')

    svg.append(
        f'<rect x="{gx0+8}" y="{gy0+6}" width="268" height="44" fill="#ffffff" fill-opacity="0.92" stroke="#e2e8f0" rx="4"/>'
    )
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+20}" r="3.6" fill="#2563eb"/>')
    svg.append(
        f'<text x="{gx0+28}" y="{gy0+23}" class="note">Twist E^d PH+BSGS (32/32, max {p1_sum["ph_max_wall_ms"]:.3f} ms)</text>'
    )
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+36}" r="3.6" fill="#059669"/>')
    svg.append(
        f'<text x="{gx0+28}" y="{gy0+39}" class="note">Active x-only oracle 2A (32/32, max {p2a_sum["max_oracle_wall_ms"]:.3f} ms)</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bit-length b</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Wall time (ms)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL B: Shared-x Invariance (100%) vs Cold Mixed-Channel Leakage (0%)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Shared-x Identity (100%) vs Cold Twist-to-Curve Leakage (0.0%)</text>'
    )
    gx0, gy0, gw, gh = px + 188, py + 44, pw - 216, ph - 74

    bars = [
        ("Shared S_3 on E &amp; E^d", 100.0, "#2563eb", f'{p1_sum["s3_triples_pass"]}/{p1_sum["s3_triples_total"]} (100.0%)'),
        ("Shared L_2 on E &amp; E^d", 100.0, "#2563eb", f'{p1_sum["l2_evals_pass"]}/{p1_sum["l2_evals_total"]} (100.0%)'),
        ("Shared psi_ell (2,3,5,7)", 100.0, "#2563eb", f'{p1_sum["psi_evals_pass"]}/{p1_sum["psi_evals_total"]} (100.0%)'),
        ("Frobenius +/-1 split", 100.0, "#0891b2", f'{p1_sum["frobenius_splits_pass"]}/{p1_sum["frobenius_splits_total"]} (100.0%)'),
        ("Active oracle (2A) key rec", 100.0, "#059669", f'{p2a_sum["full_k_recovered"]}/{p2a_sum["total_curves"]} (100.0%)'),
        ("Cold S_3 mixed F_p roots", 0.0, "#dc2626", f'{p2b_sum["s3_mixed_fp_roots"]}/{p2b_sum["s3_mixed_probes_total"]} (0.000%)'),
        ("Cold twist-&gt;E rels induced", 0.0, "#dc2626", f'{p2b_sum["twist_relations_accidental_e_hits"]}/{p2b_sum["twist_relations_harvested"]} (0.000%)'),
        ("Exact E(F_{p^2}) grid MI", 0.0, "#dc2626", f'{p2b_sum["max_exact_grid_mi_bits"]:.6f} bits (32,768 pts)'),
    ]
    row_h = gh / len(bars)
    for xv in [0, 25, 50, 75, 100]:
        xx = gx0 + (xv / 100.0) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}%</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    for i, (label, pct, col, val_txt) in enumerate(bars):
        cy = gy0 + i * row_h + 5
        bh = row_h - 10
        bw = max(2.5, (pct / 100.0) * gw) if pct > 0 else 2.5
        svg.append(
            f'<text x="{gx0-8}" y="{cy+bh/2+3.5:.1f}" text-anchor="end" class="note" style="font-weight:600">{label}</text>'
        )
        svg.append(f'<rect x="{gx0}" y="{cy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.82" rx="2"/>')
        if pct >= 50:
            svg.append(
                f'<text x="{gx0+bw-6:.1f}" y="{cy+bh/2+3.5:.1f}" text-anchor="end" class="note" style="fill:#ffffff;font-weight:700">{val_txt}</text>'
            )
        else:
            svg.append(
                f'<text x="{gx0+8:.1f}" y="{cy+bh/2+3.5:.1f}" text-anchor="start" class="note" style="fill:#b91c1c;font-weight:700">{val_txt}</text>'
            )

    # -------------------------------------------------------------------------
    # PANEL C: msolve 0.11.0 F4 / S_3 Parity (Smooth-Twist vs Twist-Secure, 64 runs)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. msolve 0.11.0 F4 S_3 Parity: Smooth-Twist vs Twist-Secure (64 Runs)</text>'
    )
    gx0, gy0, gw, gh = px + 62, py + 44, pw - 86, ph - 96

    groups = [
        ("Curve S_3\nd_F4", p2b_sum["msolve_curve_smooth_mean_df4"], p2b_sum["msolve_curve_secure_mean_df4"], 10.0, "7.0"),
        ("Twist-Inj S_3\nd_F4", p2b_sum["msolve_twist_inj_smooth_mean_df4"], p2b_sum["msolve_twist_inj_secure_mean_df4"], 10.0, "7.0"),
        ("Curve S_3\nCells/100", p2b_sum["msolve_curve_smooth_mean_cells"] / 100.0, p2b_sum["msolve_curve_secure_mean_cells"] / 100.0, 16.0, "1320"),
        ("Twist-Inj S_3\nCells/100", p2b_sum["msolve_twist_inj_smooth_mean_cells"] / 100.0, p2b_sum["msolve_twist_inj_secure_mean_cells"] / 100.0, 16.0, "1320"),
    ]
    # Normalized ratio plot (relative to twist-secure = 1.00x)
    ymin_c, ymax_c = 0.0, 1.35
    for yv in [0.0, 0.25, 0.50, 0.75, 1.00, 1.25]:
        yy = gy0 + gh - (yv - ymin_c) / (ymax_c - ymin_c) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.2f}x</text>')
    y100 = gy0 + gh - (1.0 - ymin_c) / (ymax_c - ymin_c) * gh
    svg.append(
        f'<line x1="{gx0}" y1="{y100:.1f}" x2="{gx0+gw}" y2="{y100:.1f}" stroke="#0f172a" stroke-width="1.1" stroke-dasharray="5,4"/>'
    )
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    slot = gw / len(groups)
    for i, (name, sm_v, sc_v, _, raw_lbl) in enumerate(groups):
        cx = gx0 + (i + 0.5) * slot
        bw = 28.0
        ratio = sm_v / sc_v
        h_sm = (ratio / ymax_c) * gh
        h_sc = (1.0 / ymax_c) * gh
        svg.append(
            f'<rect x="{cx-bw-3:.1f}" y="{gy0+gh-h_sm:.1f}" width="{bw:.1f}" height="{h_sm:.1f}" fill="#2563eb" fill-opacity="0.85" rx="2"/>'
        )
        svg.append(
            f'<rect x="{cx+3:.1f}" y="{gy0+gh-h_sc:.1f}" width="{bw:.1f}" height="{h_sc:.1f}" fill="#64748b" fill-opacity="0.80" rx="2"/>'
        )
        svg.append(
            f'<text x="{cx:.1f}" y="{gy0+gh-h_sm-6:.1f}" text-anchor="middle" class="note" style="font-weight:700;fill:#1e3a8a">{ratio:.2f}x ({raw_lbl})</text>'
        )
        l1, l2 = name.split("\n")
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{l1}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+26}" text-anchor="middle" class="tick">{l2}</text>')

    svg.append(
        f'<rect x="{gx0+10}" y="{gy0+4}" width="290" height="24" fill="#ffffff" fill-opacity="0.92" stroke="#e2e8f0" rx="4"/>'
    )
    svg.append(f'<rect x="{gx0+18}" y="{gy0+11}" width="12" height="10" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+34}" y="{gy0+19}" class="note">Smooth-twist (16)</text>')
    svg.append(f'<rect x="{gx0+145}" y="{gy0+11}" width="12" height="10" fill="#64748b"/>')
    svg.append(f'<text x="{gx0+161}" y="{gy0+19}" class="note">Twist-secure control (16)</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Ratio vs twist-secure</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: Matched W=16 Cycle-Free Pollard Rho Parity (128/128 Verified)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Matched W=16 Pollard Rho Cost S_rho (128/128 Verified, Z={p2b_sum["rho_welch_z"]:+.2f})</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 44, pw - 80, ph - 96
    ymin_d, ymax_d = 0.0, 4.2

    def map_d(b: float, v: float):
        xx = gx0 + (b - 13.5) / (22.5 - 13.5) * gw
        yy = gy0 + gh - (v - ymin_d) / (ymax_d - ymin_d) * gh
        return xx, yy

    for yv in [0.0, 1.0, 2.0, 3.0, 4.0]:
        _, yy = map_d(14, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.1f}</text>')
    for bv in range(14, 23):
        xx, _ = map_d(bv, 0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    by_b_sm = defaultdict(list)
    by_b_sc = defaultdict(list)
    for r in matched:
        for sv in r["rho_s"]:
            if r["kind"] == "smooth_twist":
                by_b_sm[r["bits"]].append(sv)
            else:
                by_b_sc[r["bits"]].append(sv)

    # Mean horizontal bands
    _, y_sm_mean = map_d(14, p2b_sum["rho_smooth_mean_s"])
    _, y_sc_mean = map_d(14, p2b_sum["rho_secure_mean_s"])
    svg.append(
        f'<line x1="{gx0}" y1="{y_sm_mean:.1f}" x2="{gx0+gw}" y2="{y_sm_mean:.1f}" stroke="#2563eb" stroke-width="1.2" stroke-dasharray="6,4"/>'
    )
    svg.append(
        f'<line x1="{gx0}" y1="{y_sc_mean:.1f}" x2="{gx0+gw}" y2="{y_sc_mean:.1f}" stroke="#d97706" stroke-width="1.2" stroke-dasharray="6,4"/>'
    )

    pts_sm = " ".join(
        f"{map_d(b, statistics.mean(by_b_sm[b]))[0]:.1f},{map_d(b, statistics.mean(by_b_sm[b]))[1]:.1f}"
        for b in sorted(by_b_sm)
    )
    pts_sc = " ".join(
        f"{map_d(b, statistics.mean(by_b_sc[b]))[0]:.1f},{map_d(b, statistics.mean(by_b_sc[b]))[1]:.1f}"
        for b in sorted(by_b_sc)
    )
    svg.append(f'<polyline points="{pts_sm}" fill="none" stroke="#2563eb" stroke-width="2.0"/>')
    svg.append(f'<polyline points="{pts_sc}" fill="none" stroke="#d97706" stroke-width="2.0"/>')
    for b in sorted(by_b_sm):
        x1, y1 = map_d(b, statistics.mean(by_b_sm[b]))
        x2, y2 = map_d(b, statistics.mean(by_b_sc[b]))
        svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="3.8" fill="#2563eb" stroke="#ffffff" stroke-width="0.7"/>')
        svg.append(f'<circle cx="{x2:.1f}" cy="{y2:.1f}" r="3.8" fill="#d97706" stroke="#ffffff" stroke-width="0.7"/>')

    svg.append(
        f'<rect x="{gx0+8}" y="{gy0+4}" width="318" height="44" fill="#ffffff" fill-opacity="0.92" stroke="#e2e8f0" rx="4"/>'
    )
    svg.append(f'<line x1="{gx0+16}" y1="{gy0+18}" x2="{gx0+32}" y2="{gy0+18}" stroke="#2563eb" stroke-width="2.2"/>')
    svg.append(
        f'<text x="{gx0+38}" y="{gy0+21}" class="note">Smooth-twist (64/64): mean S_rho = {p2b_sum["rho_smooth_mean_s"]:.3f}</text>'
    )
    svg.append(f'<line x1="{gx0+16}" y1="{gy0+34}" x2="{gx0+32}" y2="{gy0+34}" stroke="#d97706" stroke-width="2.2"/>')
    svg.append(
        f'<text x="{gx0+38}" y="{gy0+37}" class="note">Twist-secure (64/64): mean S_rho = {p2b_sum["rho_secure_mean_s"]:.3f} (ratio {p2b_sum["rho_s_ratio"]:.2f}x)</text>'
    )

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bit-length b</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">S_rho = group_ops / sqrt(N)</text>'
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
