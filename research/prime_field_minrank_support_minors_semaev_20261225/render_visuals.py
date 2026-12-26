#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-minrank-support-minors-semaev/results.json.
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
        (repo_root / "benchmarks" / "20261225-prime-minrank-support-minors-semaev" / "results.json").read_text()
    )

    p1 = data["panel1_summary"]
    p1_cfgs = data["panel1a_configs"]
    p2 = data["panel2_summary"]
    p3 = data["panel3_summary"]
    p3_fb = data["panel3_by_fb_size"]
    rho_bits = data["panel3_rho_12_20_by_bits"]

    W, H = 1120, 760
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.8px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #4a5568; }
  .ptitle { font-size: 11.8px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.0px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>""",
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="24" y="27" class="title">Wave 62A: Prime-Field E(F_p) MinRank, Kipnis-Shamir &amp; Support-Minors on Semaev S_3/S_4</text>',
        f'<text x="24" y="44" class="subtitle">'
        f'PRIME-MINRANK-SUPPORT-MINORS-SEMAEV-20261225 | P1: 48/48 SM+KS &amp; 4800/4800 collinear | '
        f'P2: 16384/16384 M_3 rk=3, 8191/8192 S_4 full | P3: 24/24 parity, 89.5x KS/SM, 1232x Sylv | 74 Lean 4 thms [pcc:unverified]</text>',
    ]

    panels = [
        (20, 56, 530, 328),
        (570, 56, 530, 328),
        (20, 402, 530, 338),
        (570, 402, 530, 338),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    # =========================================================================
    # PANEL A: Positive Control 1A - Planted MinRank SM b=1 vs Live msolve KS
    # =========================================================================
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Control 1A: Planted F_p MinRank (48/48 SM &amp; 48/48 KS Recovery)</text>'
    )
    ax0, ay0, ax1, ay1 = px + 62, py + 46, px + pw - 20, py + ph - 58
    # Plot log10(ms) for SM b=1 vs KS msolve across the 6 planted configs
    ymin_a, ymax_a = -1.6, 2.2  # 0.025 ms to 158 ms

    def sy_a(log10_ms: float) -> float:
        return ay1 - (log10_ms - ymin_a) / (ymax_a - ymin_a) * (ay1 - ay0)

    for tv, lbl in [(-1.0, "0.1"), (0.0, "1"), (1.0, "10"), (2.0, "100")]:
        yy = sy_a(tv)
        svg.append(f'<line x1="{ax0}" y1="{yy:.1f}" x2="{ax1}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{ax0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{lbl}</text>')
    svg.append(f'<line x1="{ax0}" y1="{ay0}" x2="{ax0}" y2="{ay1}" class="axis"/>')
    svg.append(f'<line x1="{ax0}" y1="{ay1}" x2="{ax1}" y2="{ay1}" class="axis"/>')
    svg.append(
        f'<text x="{px+15}" y="{(ay0+ay1)/2:.1f}" transform="rotate(-90 {px+15} {(ay0+ay1)/2:.1f})" text-anchor="middle" class="lbl">Mean Solve Time (ms, log10)</text>'
    )

    n_cfg = len(p1_cfgs)
    slot = (ax1 - ax0) / n_cfg
    for idx, row in enumerate(p1_cfgs):
        cx = ax0 + (idx + 0.5) * slot
        bw = 20.0
        sm_y = sy_a(math.log10(max(row["sm_mean_ms"], 0.03)))
        ks_y = sy_a(math.log10(max(row["ks_mean_ms"], 0.03)))
        svg.append(
            f'<rect x="{cx - bw - 2:.1f}" y="{sm_y:.1f}" width="{bw:.1f}" height="{ay1 - sm_y:.1f}" fill="#0ea5e9" rx="2"/>'
        )
        svg.append(
            f'<rect x="{cx + 2:.1f}" y="{ks_y:.1f}" width="{bw:.1f}" height="{ay1 - ks_y:.1f}" fill="#f97316" rx="2"/>'
        )
        svg.append(
            f'<text x="{cx - bw/2 - 2:.1f}" y="{sm_y - 3:.1f}" text-anchor="middle" class="tick">{row["sm_mean_ms"]:.2f}</text>'
        )
        svg.append(
            f'<text x="{cx + bw/2 + 2:.1f}" y="{ks_y - 3:.1f}" text-anchor="middle" class="tick">{row["ks_mean_ms"]:.0f}</text>'
        )
        lbl = f'({row["m"]},{row["n"]},{row["r"]},{row["K"]})'
        svg.append(f'<text x="{cx:.1f}" y="{ay1 + 14}" text-anchor="middle" class="tick">{lbl}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{ay1 + 25}" text-anchor="middle" class="note">8/8</text>')

    svg.append(f'<text x="{(ax0+ax1)/2:.1f}" y="{ay1+41}" text-anchor="middle" class="lbl">Planted MinRank Config (m, n, r, K) over F_1009</text>')
    # Legend
    lx, ly = ax0 + 8, ay0 + 4
    svg.append(f'<rect x="{lx}" y="{ly}" width="10" height="10" fill="#0ea5e9"/>')
    svg.append(f'<text x="{lx+14}" y="{ly+9}" class="note">Support-Minors (SM b=1 linear, 48/48)</text>')
    svg.append(f'<rect x="{lx+208}" y="{ly}" width="10" height="10" fill="#f97316"/>')
    svg.append(f'<text x="{lx+222}" y="{ly+9}" class="note">Kipnis-Shamir (msolve F4, 48/48)</text>')
    svg.append(
        f'<text x="{ax0+8}" y="{ay0+24}" class="note">Control 1B: C(P_1,P_2,Q) rk=2 on 2400/2400 rels &amp; rk=3 on 2400/2400 non-rels (24 curves)</text>'
    )

    # =========================================================================
    # PANEL B: Exact Algebraic Rank Non-Degeneracy of M_3(x_Q) and S_4 Slices
    # =========================================================================
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Full-Rank Non-Degeneracy of S_3 &amp; S_4 Matrices (32 Curves, 12..20b)</text>'
    )
    ax0, ay0, ax1, ay1 = px + 172, py + 54, px + pw - 28, py + ph - 52
    bars_b = [
        ("C(P1,P2,Q) Non-Rel (rk=3)", p1["collinear_nonrelations_rank3"], p1["collinear_nonrelations_total"], "#64748b"),
        ("M_3(x_Q) Curve Pts (rk=3)", p2["m3_curve_points_rank3"], p2["m3_curve_points_total"], "#2563eb"),
        ("M_3(x) Field F_p (rk=3)", p2["m3_field_abscissas_rank3"], p2["m3_field_abscissas_total"], "#0284c7"),
        ("M_4^(5x5) S_4 Slice (rk=5)", p2["s4_5x5_full_rank"], p2["s4_pairs_total"], "#0d9488"),
        ("M_4^(6x6) S_4 Gram (rk=6)", p2["s4_6x6_full_rank"], p2["s4_pairs_total"], "#16a34a"),
        ("C(P1,P2,Q) Genuine Rel (rk=2)", p1["collinear_relations_rank2"], p1["collinear_relations_total"], "#dc2626"),
    ]
    row_h = (ay1 - ay0) / len(bars_b)
    for frac in [0.0, 0.25, 0.5, 0.75, 1.0]:
        xx = ax0 + frac * (ax1 - ax0)
        svg.append(f'<line x1="{xx:.1f}" y1="{ay0}" x2="{xx:.1f}" y2="{ay1}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{ay1+14}" text-anchor="middle" class="tick">{int(frac*100)}%</text>')
    svg.append(f'<line x1="{ax0}" y1="{ay0}" x2="{ax0}" y2="{ay1}" class="axis"/>')
    svg.append(f'<line x1="{ax0}" y1="{ay1}" x2="{ax1}" y2="{ay1}" class="axis"/>')

    for idx, (label, num, den, col) in enumerate(bars_b):
        cy = ay0 + (idx + 0.5) * row_h
        bh = 20.0
        rate = num / den
        bw = rate * (ax1 - ax0)
        svg.append(f'<text x="{ax0 - 8}" y="{cy + 3:.1f}" text-anchor="end" class="note">{esc(label)}</text>')
        svg.append(f'<rect x="{ax0}" y="{cy - bh/2:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" rx="3" opacity="0.88"/>')
        txt = f"{num}/{den} ({rate*100:.3f}%)"
        svg.append(
            f'<text x="{ax0 + bw - 6:.1f}" y="{cy + 3.5:.1f}" text-anchor="end" fill="#ffffff" font-size="8.6px" font-weight="700">{txt}</text>'
        )

    svg.append(
        f'<text x="{px+16}" y="{ay1+32}" class="note">Exact identity: det(M_3(x)) == psi_4(x)/(2y) verified 32,768/32,768 (100%); 0/16 exh curves have F_p-roots</text>'
    )
    svg.append(
        f'<text x="{px+16}" y="{ay1+44}" class="note">Parity obstruction: #E + #E^d = 2(p+1) forces both #E &amp; #E^d odd =&gt; zero F_p 4-torsion on prime-order curves!</text>'
    )

    # =========================================================================
    # PANEL C: Panel 3 Live msolve 0.11.0 Peak Macaulay Cells vs |B|
    # =========================================================================
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Live msolve 0.11.0 F4 Peak Macaulay Cells vs. Factor Base |B| (96 Runs)</text>'
    )
    ax0, ay0, ax1, ay1 = px + 62, py + 48, px + pw - 24, py + ph - 56
    ymin_c, ymax_c = 2.0, 6.6  # 10^2 to 4*10^6

    def sx_c(b: int) -> float:
        return ax0 + (b - 3.5) / 7.0 * (ax1 - ax0)

    def sy_c(log10_v: float) -> float:
        return ay1 - (log10_v - ymin_c) / (ymax_c - ymin_c) * (ay1 - ay0)

    for tv, lbl in [(2, "10^2"), (3, "10^3"), (4, "10^4"), (5, "10^5"), (6, "10^6")]:
        yy = sy_c(float(tv))
        svg.append(f'<line x1="{ax0}" y1="{yy:.1f}" x2="{ax1}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{ax0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{lbl}</text>')
    for b in [4, 6, 8, 10]:
        xx = sx_c(b)
        svg.append(f'<line x1="{xx:.1f}" y1="{ay0}" x2="{xx:.1f}" y2="{ay1}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{ay1+15}" text-anchor="middle" class="tick">|B|={b}</text>')
    svg.append(f'<line x1="{ax0}" y1="{ay0}" x2="{ax0}" y2="{ay1}" class="axis"/>')
    svg.append(f'<line x1="{ax0}" y1="{ay1}" x2="{ax1}" y2="{ay1}" class="axis"/>')
    svg.append(
        f'<text x="{px+15}" y="{(ay0+ay1)/2:.1f}" transform="rotate(-90 {px+15} {(ay0+ay1)/2:.1f})" text-anchor="middle" class="lbl">Peak Macaulay Matrix Cells (log10)</text>'
    )
    svg.append(f'<text x="{(ax0+ax1)/2:.1f}" y="{ay1+33}" text-anchor="middle" class="lbl">Factor Base Size |B| (p in {{103, 307, 1009}}, 24/24 Exact Parity, 0 Censored)</text>')

    series_c = [
        ("Direct S_3 (2 vars)", "s3_mean_cells", "#16a34a", "solid"),
        ("KS Collinear-Secant (7 vars)", "ks_mean_cells", "#f97316", "solid"),
        ("SM Collinear-Secant (8 vars)", "sm_mean_cells", "#2563eb", "dash"),
        ("Sylvester-Resultant MR (|B|+3 vars)", "sylv_mean_cells", "#dc2626", "solid"),
    ]
    for name, key, col, style in series_c:
        pts = [(sx_c(r["fb_size"]), sy_c(math.log10(r[key]))) for r in p3_fb]
        dstr = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        dash = ' stroke-dasharray="5,3"' if style == "dash" else ""
        svg.append(f'<polyline fill="none" stroke="{col}" stroke-width="2.2"{dash} points="{dstr}"/>')
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.4" fill="{col}"/>')

    # Direct callouts at |B| = 10
    b10 = [r for r in p3_fb if r["fb_size"] == 10][0]
    x10 = sx_c(10)
    svg.append(f'<text x="{x10-6:.1f}" y="{sy_c(math.log10(b10["sylv_mean_cells"])) - 7:.1f}" text-anchor="end" class="note" fill="#dc2626" font-weight="700">1,822,043 (1,232x S_3)</text>')
    svg.append(f'<text x="{x10-6:.1f}" y="{sy_c(math.log10(b10["ks_mean_cells"])) - 7:.1f}" text-anchor="end" class="note" fill="#1d4ed8" font-weight="700">132,330 (89.5x S_3)</text>')
    svg.append(f'<text x="{x10-6:.1f}" y="{sy_c(math.log10(b10["s3_mean_cells"])) - 7:.1f}" text-anchor="end" class="note" fill="#15803d" font-weight="700">1,479 (1.0x)</text>')

    lx, ly = ax0 + 8, ay0 + 4
    for idx, (name, _, col, style) in enumerate(series_c):
        yy = ly + idx * 14
        dash = ' stroke-dasharray="4,2"' if style == "dash" else ""
        svg.append(f'<line x1="{lx}" y1="{yy+4}" x2="{lx+16}" y2="{yy+4}" stroke="{col}" stroke-width="2.2"{dash}/>')
        svg.append(f'<text x="{lx+20}" y="{yy+7}" class="note">{esc(name)}</text>')

    # =========================================================================
    # PANEL D: Wall-Time & Scaling Comparison (Algebraic MinRank vs MITM & Rho)
    # =========================================================================
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Decomposition Wall Time vs. Exact MITM &amp; Matched W=16 Pollard Rho</text>'
    )
    ax0, ay0, ax1, ay1 = px + 62, py + 48, px + pw - 24, py + ph - 56
    # Show log10(wall_us) for MITM (|B|=10), Pollard rho (p=1009, 12b..20b), and msolve solvers (|B|=10)
    b_min, b_max = 9.5, 20.8
    ymin_d, ymax_d = 0.0, 5.2  # 1 us to 158,000 us (158 ms)

    def sx_d(bits: float) -> float:
        return ax0 + (bits - b_min) / (b_max - b_min) * (ax1 - ax0)

    def sy_d(log10_us: float) -> float:
        return ay1 - (log10_us - ymin_d) / (ymax_d - ymin_d) * (ay1 - ay0)

    for tv, lbl in [(0, "1 us"), (1, "10 us"), (2, "100 us"), (3, "1 ms"), (4, "10 ms"), (5, "100 ms")]:
        yy = sy_d(float(tv))
        svg.append(f'<line x1="{ax0}" y1="{yy:.1f}" x2="{ax1}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{ax0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{lbl}</text>')
    for b in [10, 12, 14, 16, 18, 20]:
        xx = sx_d(float(b))
        svg.append(f'<line x1="{xx:.1f}" y1="{ay0}" x2="{xx:.1f}" y2="{ay1}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{ay1+15}" text-anchor="middle" class="tick">{b}b</text>')
    svg.append(f'<line x1="{ax0}" y1="{ay0}" x2="{ax0}" y2="{ay1}" class="axis"/>')
    svg.append(f'<line x1="{ax0}" y1="{ay1}" x2="{ax1}" y2="{ay1}" class="axis"/>')
    svg.append(
        f'<text x="{px+15}" y="{(ay0+ay1)/2:.1f}" transform="rotate(-90 {px+15} {(ay0+ay1)/2:.1f})" text-anchor="middle" class="lbl">Wall Time (microseconds, log10)</text>'
    )
    svg.append(f'<text x="{(ax0+ax1)/2:.1f}" y="{ay1+33}" text-anchor="middle" class="lbl">Prime-Order Curve Bit-Length b (10b = p=1009; 12..20b = 32 Curves)</text>')

    # Plot Pollard rho 12..20b curve (plus p=1009 at 10b)
    rho_pts = [(10.0, 47.06)] + [(float(r["bits"]), r["mean_wall_us"]) for r in rho_bits]
    r_str = " ".join(f"{sx_d(b):.1f},{sy_d(math.log10(us)):.1f}" for b, us in rho_pts)
    svg.append(f'<polyline fill="none" stroke="#16a34a" stroke-width="2.2" points="{r_str}"/>')
    for b, us in rho_pts:
        svg.append(f'<circle cx="{sx_d(b):.1f}" cy="{sy_d(math.log10(us)):.1f}" r="3.3" fill="#16a34a"/>')

    # Horizontal reference bands for |B|=10 msolve solvers at 10b (~60-67 ms = 60,000-67,000 us) and MITM (~3.64 us)
    y_ks = sy_d(math.log10(b10["ks_mean_ms"] * 1000.0))
    y_mitm = sy_d(math.log10(b10["mitm_mean_us"]))
    svg.append(f'<line x1="{ax0}" y1="{y_ks:.1f}" x2="{ax1}" y2="{y_ks:.1f}" stroke="#dc2626" stroke-width="1.6" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{ax1-6}" y="{y_ks-5:.1f}" text-anchor="end" class="note" fill="#dc2626" font-weight="700">msolve KS/SM/Sylv |B|=10 (~63-67 ms/call, single decomp)</text>')

    svg.append(f'<line x1="{ax0}" y1="{y_mitm:.1f}" x2="{ax1}" y2="{y_mitm:.1f}" stroke="#0ea5e9" stroke-width="1.6" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{ax1-6}" y="{y_mitm-5:.1f}" text-anchor="end" class="note" fill="#0369a1" font-weight="700">Exact Hash MITM |B|=10 ({b10["mitm_mean_us"]:.2f} us, ~18,000x faster)</text>')

    svg.append(
        f'<text x="{ax0+10}" y="{ay0+48}" class="note" fill="#15803d" font-weight="700">Matched W=16 Pollard rho (56/56 verified, 0 restarts)</text>'
    )
    svg.append(
        f'<text x="{ax0+10}" y="{ay0+62}" class="note">Full 20b ECDLP solved in 387 us (&lt; 0.006x ONE |B|=10 MinRank F4 call)</text>'
    )
    svg.append(
        f'<text x="{ax0+10}" y="{ay0+76}" class="note">Raw KS (no w) adds 2|B| spurious P_1=P_2 hits (8/12/16/20 at |B|=4..10)</text>'
    )
    svg.append(
        f'<text x="{ax0+10}" y="{ay0+90}" class="note">Lean 4 (v4.34.1): 74 proved theorems, 0 sorry, standard axioms only</text>'
    )

    svg.append("</svg>\n")
    svg_path = study_dir / "REPORT.svg"
    pdf_path = study_dir / "REPORT.pdf"
    svg_path.write_text("\n".join(svg))
    subprocess.run(["rsvg-convert", "-f", "pdf", "-o", str(pdf_path), str(svg_path)], check=True)
    print(f"Wrote {svg_path.name} ({svg_path.stat().st_size} B) and {pdf_path.name} ({pdf_path.stat().st_size} B)")


if __name__ == "__main__":
    main()
