#!/usr/bin/env python3
"""Generate publication-grade 4-panel vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-bin-prime-orbit-flat-decomp-audit/results.json.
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
            / "20261225-bin-prime-orbit-flat-decomp-audit"
            / "results.json"
        ).read_text()
    )

    p1s = data["panel1_summary"]
    p1a = data["panel1a_coverage_rows"]
    p1b = data["panel1b_sat_vs_mitm_rows"]
    p2s = data["panel2_summary"]
    p2a = data["panel2a_unsound_tau_rows"]
    p2c_rho = data["panel2c_rho_rows"]
    p3s = data["panel3_summary"]
    p3_rows = data["panel3_fp_rows"]

    W, H = 1140, 780
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #16202a; }
  .title { font-size: 15.5px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #4a5568; }
  .ptitle { font-size: 11.4px; font-weight: 700; fill: #0f172a; }
  .lbl { font-size: 9.2px; fill: #334155; }
  .tick { font-size: 8.6px; fill: #475569; }
  .note { font-size: 8.4px; fill: #1e293b; }
  .badge { font-size: 8.3px; font-weight: 700; fill: #ffffff; }
</style>
<rect width="100%" height="100%" fill="#ffffff"/>""",
    ]

    # Header banner
    svg.append(
        '<text x="24" y="28" class="title">Wave 59D: Binary Affine-2-Flat / Orbit Bases, Frobenius Symmetry, &amp; Prime-Field Aut(E) Ceiling</text>'
    )
    svg.append(
        f'<text x="24" y="45" class="subtitle">EXP-BPOF-001 (BIN-PRIME-ORBIT-FLAT-DECOMP-AUDIT-20261225) | Closes LEAD-ICB-kic-golden-base-exact-decomp &amp; LEAD-ICB-frobenius-search-symmetry | 484/484 [k]G==Q, 108/108 cadical 2.1.3, 86 Lean 4 thms [pcc:unverified]</text>'
    )

    # Panel geometry (2x2)
    panels = [
        (22, 60, 540, 340),
        (578, 60, 540, 340),
        (22, 418, 540, 340),
        (578, 418, 540, 340),
    ]
    for px, py, pw, ph in panels:
        svg.append(
            f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="7" fill="#f8fafc" stroke="#cbd5e1" stroke-width="1"/>'
        )

    # -----------------------------------------------------------------------
    # PANEL A (Top-Left): Binary m=2 & m=3 Coverage Z-Scores + SAT/MITM Ratio
    # -----------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+12}" y="{py+20}" class="ptitle">A. Binary Coverage Null (m=2, 3) &amp; Live cadical 2.1.3 vs MITM</text>'
    )
    gx0, gy0, gw, gh = px + 54, py + 36, 300, 232
    svg.append(f'<rect x="{gx0}" y="{gy0}" width="{gw}" height="{gh}" fill="#ffffff" stroke="#e2e8f0"/>')
    # Null band [-2, +2] on Z in [-3, +3]
    def zy(z: float) -> float:
        return gy0 + gh * (3.0 - z) / 6.0

    svg.append(
        f'<rect x="{gx0}" y="{zy(2.0):.1f}" width="{gw}" height="{zy(-2.0)-zy(2.0):.1f}" fill="#dcfce7" fill-opacity="0.55"/>'
    )
    for zt in [-3, -2, -1, 0, 1, 2, 3]:
        yy = zy(zt)
        col = "#94a3b8" if zt == 0 else "#e2e8f0"
        dash = "" if zt == 0 else ' stroke-dasharray="3,3"'
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="{col}"{dash}/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{zt:+d}</text>')

    colors = {"sub": "#2563eb", "flat": "#dc2626", "canon": "#059669"}
    for i, r in enumerate(p1a):
        cx = gx0 + (i + 0.5) * (gw / len(p1a))
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">n={r["n"]}</text>')
        pts = [
            (-12, r["z_sub_m2"], colors["sub"], "circle"),
            (-4, r["z_flat_m2"], colors["flat"], "circle"),
            (4, r["z_canon_m2"], colors["canon"], "circle"),
            (-12, r["z_sub_m3"], colors["sub"], "rect"),
            (-4, r["z_flat_m3"], colors["flat"], "rect"),
            (4, r["z_canon_m3"], colors["canon"], "rect"),
        ]
        for dx, zv, col, shape in pts:
            yy = zy(max(-2.9, min(2.9, zv)))
            if shape == "circle":
                svg.append(f'<circle cx="{cx+dx:.1f}" cy="{yy:.1f}" r="3.6" fill="{col}"/>')
            else:
                svg.append(f'<rect x="{cx+dx-3:.1f}" y="{yy-3:.1f}" width="6" height="6" fill="none" stroke="{col}" stroke-width="1.6"/>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{gy0+gh+30}" text-anchor="middle" class="lbl">Koblitz degree n (mean |Z|: m=2 {p1s["m2_mean_abs_z"]:.2f}, m=3 {p1s["m3_mean_abs_z"]:.2f})</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Z-score vs 16x random null</text>')

    # Inset: SAT / MITM slowdown bars on right side of Panel A
    ix, iy, iw, ih = gx0 + gw + 18, gy0, 152, gh
    svg.append(f'<rect x="{ix}" y="{iy}" width="{iw}" height="{ih}" fill="#ffffff" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<text x="{ix+iw/2:.1f}" y="{iy+16}" text-anchor="middle" class="note" font-weight="700">cadical / MITM Ratio</text>')
    svg.append(f'<text x="{ix+iw/2:.1f}" y="{iy+29}" text-anchor="middle" class="tick">36/36 parity, 0 timeouts</text>')
    sat_meds = []
    for n_val in [13, 17, 19]:
        rs = sorted(r["sat_over_mitm"] for r in p1b if r["n"] == n_val)
        sat_meds.append((n_val, rs[len(rs) // 2]))
    max_log = 5.0
    for idx, (nv, med) in enumerate(sat_meds):
        by = iy + 48 + idx * 42
        bw = (math.log10(med) / max_log) * (iw - 26)
        svg.append(f'<text x="{ix+10}" y="{by-3}" class="tick">n={nv}: {med:,.0f}x slower</text>')
        svg.append(f'<rect x="{ix+10}" y="{by}" width="{bw:.1f}" height="16" rx="2" fill="#dc2626" fill-opacity="0.85"/>')
    # Legend inside inset bottom
    svg.append(f'<circle cx="{ix+14}" cy="{iy+186}" r="3.4" fill="#2563eb"/><text x="{ix+22}" y="{iy+189}" class="tick">Subspace V</text>')
    svg.append(f'<circle cx="{ix+14}" cy="{iy+201}" r="3.4" fill="#dc2626"/><text x="{ix+22}" y="{iy+204}" class="tick">Pure 2-Flats</text>')
    svg.append(f'<circle cx="{ix+14}" cy="{iy+216}" r="3.4" fill="#059669"/><text x="{ix+22}" y="{iy+219}" class="tick">tau-Canon (o=m2, []=m3)</text>')

    # -----------------------------------------------------------------------
    # PANEL B (Top-Right): Unsound Fixed-Target tau-Breaking False UNSAT Rate
    # -----------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+12}" y="{py+20}" class="ptitle">B. Frobenius Symmetry Audit: False UNSAT &amp; Proposition T</text>'
    )
    gx0, gy0, gw, gh = px + 54, py + 36, 464, 232
    svg.append(f'<rect x="{gx0}" y="{gy0}" width="{gw}" height="{gh}" fill="#ffffff" stroke="#e2e8f0"/>')
    for pct in [0, 25, 50, 75, 100]:
        yy = gy0 + gh * (1.0 - pct / 100.0)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="#e2e8f0"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{pct}%</text>')

    for i, r in enumerate(p2a):
        cx = gx0 + (i + 0.5) * (gw / len(p2a))
        exh_r = r["exh_false_unsat_rate"] * 100.0
        eh = gh * exh_r / 100.0
        svg.append(
            f'<rect x="{cx-24:.1f}" y="{gy0+gh-eh:.1f}" width="21" height="{eh:.1f}" fill="#dc2626" rx="2"/>'
        )
        svg.append(
            f'<text x="{cx-13.5:.1f}" y="{gy0+gh-eh-4:.1f}" text-anchor="middle" class="tick">{exh_r:.0f}%</text>'
        )
        if r["cadical_planted"] > 0:
            sat_r = r["cadical_false_unsat_rate"] * 100.0
            sh = gh * sat_r / 100.0
            svg.append(
                f'<rect x="{cx+2:.1f}" y="{gy0+gh-sh:.1f}" width="21" height="{sh:.1f}" fill="#f59e0b" rx="2"/>'
            )
            svg.append(
                f'<text x="{cx+12.5:.1f}" y="{gy0+gh-sh-4:.1f}" text-anchor="middle" class="tick">{sat_r:.0f}%</text>'
            )
        else:
            svg.append(
                f'<text x="{cx+12.5:.1f}" y="{gy0+gh-6:.1f}" text-anchor="middle" class="tick" fill="#94a3b8">exh</text>'
            )
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">n={r["n"]}</text>')

    # Info callout box in lower-right open space? Put clean legend at top-left below title
    svg.append(f'<rect x="{gx0+8}" y="{gy0+gh-58}" width="265" height="50" fill="#ffffff" fill-opacity="0.94" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<rect x="{gx0+14}" y="{gy0+gh-49}" width="11" height="9" fill="#dc2626"/><text x="{gx0+30}" y="{gy0+gh-41}" class="note">Exhaustive false UNSAT: {p2s["exh_broken_false_unsat"]}/{p2s["exh_planted_total"]} ({p2s["exh_false_unsat_rate"]*100:.1f}%)</text>')
    svg.append(f'<rect x="{gx0+14}" y="{gy0+gh-35}" width="11" height="9" fill="#f59e0b"/><text x="{gx0+30}" y="{gy0+gh-27}" class="note">Live cadical false UNSAT: {p2s["cadical_broken_false_unsat"]}/{p2s["cadical_planted_total"]} ({p2s["cadical_false_unsat_rate"]*100:.1f}%)</text>')
    svg.append(f'<text x="{gx0+14}" y="{gy0+gh-14}" class="tick">Unfiltered: 0% false UNSAT | Prop T: 25,856/25,856 (1.00x cost)</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{gy0+gh+30}" text-anchor="middle" class="lbl">Koblitz degree n (non-tau-invariant 6-dim subspace V)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">False UNSAT rate on planted SAT</text>')

    # -----------------------------------------------------------------------
    # PANEL C (Bottom-Left): Koblitz <-1, tau> Rho Speedup vs sqrt(2n) + LA
    # -----------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+12}" y="{py+20}" class="ptitle">C. Binary Positive Controls: sqrt(2n) Koblitz Rho &amp; n-fold LA</text>'
    )
    gx0, gy0, gw, gh = px + 54, py + 36, 464, 232
    svg.append(f'<rect x="{gx0}" y="{gy0}" width="{gw}" height="{gh}" fill="#ffffff" stroke="#e2e8f0"/>')
    ymax = 10.0
    for yt in [0, 2, 4, 6, 8, 10]:
        yy = gy0 + gh * (1.0 - yt / ymax)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="#e2e8f0"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yt}x</text>')

    def nx_pos(n_val: int) -> float:
        return gx0 + 36 + (n_val - 13) / 16.0 * (gw - 72)

    # Theoretical sqrt(2n) curve
    th_pts = []
    for nv in range(13, 30):
        x = nx_pos(nv)
        y = gy0 + gh * (1.0 - math.sqrt(2.0 * nv) / ymax)
        th_pts.append((x, y))
    path_th = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(th_pts))
    svg.append(f'<path d="{path_th}" fill="none" stroke="#0f766e" stroke-width="2.2" stroke-dasharray="6,4"/>')

    # Empirical Koblitz rho speedup points + connecting line
    emp_pts = []
    for r in p2c_rho:
        x = nx_pos(r["n"])
        y = gy0 + gh * (1.0 - r["empirical_speedup"] / ymax)
        emp_pts.append((x, y, r))
    path_emp = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y, _) in enumerate(emp_pts))
    svg.append(f'<path d="{path_emp}" fill="none" stroke="#2563eb" stroke-width="2.2"/>')
    for x, y, r in emp_pts:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4.5" fill="#2563eb" stroke="#ffffff" stroke-width="1.2"/>')
        svg.append(f'<text x="{x:.1f}" y="{y-8:.1f}" text-anchor="middle" class="tick">{r["empirical_speedup"]:.2f}x</text>')
        svg.append(f'<text x="{x:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">n={r["n"]}</text>')

    # Legend box in clean bottom-right region
    svg.append(f'<rect x="{gx0+185}" y="{gy0+gh-70}" width="270" height="62" fill="#ffffff" fill-opacity="0.95" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<line x1="{gx0+193}" y1="{gy0+gh-55}" x2="{gx0+213}" y2="{gy0+gh-55}" stroke="#2563eb" stroke-width="2.2"/><text x="{gx0+219}" y="{gy0+gh-52}" class="note">Measured &lt;-1,tau&gt;-rho (80/80 [k]G==Q)</text>')
    svg.append(f'<line x1="{gx0+193}" y1="{gy0+gh-40}" x2="{gx0+213}" y2="{gy0+gh-40}" stroke="#0f766e" stroke-width="2.2" stroke-dasharray="5,3"/><text x="{gx0+219}" y="{gy0+gh-37}" class="note">Exact theory sqrt(2n) (5.10x..7.62x)</text>')
    svg.append(f'<text x="{gx0+193}" y="{gy0+gh-20}" class="tick">tau-orbit LA: exact 13x/17x/19x col compress (36/36)</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{gy0+gh+30}" text-anchor="middle" class="lbl">Koblitz degree n (rho beats IC on 5/5 degrees)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Plain / Quotiented Rho Speedup</text>')

    # -----------------------------------------------------------------------
    # PANEL D (Bottom-Right): Prime-Field E(F_p) Aut(E) Ceiling (24 Curves)
    # -----------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+12}" y="{py+20}" class="ptitle">D. Prime-Field E(F_p) Analog (24 Curves, 12..18b): Aut(E) Ceiling</text>'
    )
    gx0, gy0, gw, gh = px + 54, py + 36, 464, 232
    svg.append(f'<rect x="{gx0}" y="{gy0}" width="{gw}" height="{gh}" fill="#ffffff" stroke="#e2e8f0"/>')
    ymax_d = 3.5
    for yt in [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5]:
        yy = gy0 + gh * (1.0 - yt / ymax_d)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="#e2e8f0"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yt:.1f}x</text>')

    # Exact sqrt(6) ceiling line
    y_ceil = gy0 + gh * (1.0 - math.sqrt(6.0) / ymax_d)
    svg.append(
        f'<line x1="{gx0}" y1="{y_ceil:.1f}" x2="{gx0+gw}" y2="{y_ceil:.1f}" stroke="#dc2626" stroke-width="1.8" stroke-dasharray="6,4"/>'
    )
    svg.append(
        f'<text x="{gx0+gw-6}" y="{y_ceil-5:.1f}" text-anchor="end" class="note" fill="#dc2626">Hard ceiling sqrt(6) = 2.449x (|Aut| &lt;= 6)</text>'
    )

    fams = [
        ("Generic (|Aut|=2)", p3s["mean_speedup_generic"], math.sqrt(2.0), "1x LA", "#64748b"),
        ("j=1728 (|Aut|=4)", p3s["mean_speedup_j1728"], math.sqrt(4.0), "2x LA", "#d97706"),
        ("j=0 (|Aut|=6)", p3s["mean_speedup_j0"], math.sqrt(6.0), "3x LA", "#2563eb"),
    ]
    for i, (label, obs, theo, la_lbl, col) in enumerate(fams):
        cx = gx0 + (i + 0.5) * (gw / 3.0)
        h_obs = gh * obs / ymax_d
        h_th = gh * theo / ymax_d
        svg.append(f'<rect x="{cx-36:.1f}" y="{gy0+gh-h_obs:.1f}" width="32" height="{h_obs:.1f}" fill="{col}" rx="3"/>')
        svg.append(f'<text x="{cx-20:.1f}" y="{gy0+gh-h_obs-4:.1f}" text-anchor="middle" class="tick">{obs:.2f}x</text>')
        svg.append(f'<rect x="{cx+4:.1f}" y="{gy0+gh-h_th:.1f}" width="32" height="{h_th:.1f}" fill="{col}" fill-opacity="0.30" stroke="{col}" stroke-width="1.4" rx="3"/>')
        svg.append(f'<text x="{cx+20:.1f}" y="{gy0+gh-h_th-4:.1f}" text-anchor="middle" class="tick">{theo:.2f}x</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{esc(label)}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+26}" text-anchor="middle" class="tick" fill="#475569">{la_lbl}</text>')

    svg.append(f'<rect x="{gx0+10}" y="{gy0+8}" width="232" height="44" fill="#ffffff" fill-opacity="0.94" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<text x="{gx0+16}" y="{gy0+22}" class="note">Solid = Measured (96/96 rho) | Shaded = sqrt(|Aut|)</text>')
    svg.append(f'<text x="{gx0+16}" y="{gy0+36}" class="tick">AP/Canon |Z|={p3s["mean_abs_z_ap"]:.2f}/{p3s["mean_abs_z_canon"]:.2f} | 96/96 IC | 0 sub-rho</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Aut(E)-Quotiented Rho Speedup</text>')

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
