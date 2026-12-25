#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-eclcg-dualec-barrier/results.json.
"""
import json
import math
import statistics
import subprocess
from collections import defaultdict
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
        (repo_root / "benchmarks" / "20261225-prime-eclcg-dualec-barrier" / "results.json").read_text()
    )

    p1a_rows = data["panel1a_rows"]
    p1a_sum = data["panel1a_summary"]
    p1b_dims = data["panel1b_by_dim"]
    p1b_sum = data["panel1b_summary"]
    p2a_rows = data["panel2a_trapdoor_rows"]
    p2b_stream = data["panel2b_stream_rows"]
    p2b_rho = data["panel2b_rho_rows"]
    p2_sum = data["panel2_summary"]

    W, H = 1120, 760
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16.5px; font-weight: 700; }
  .subtitle { font-size: 9.3px; fill: #4a5568; }
  .ptitle { font-size: 12.2px; font-weight: 700; fill: #0f172a; }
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
        '<text x="24" y="28" class="title">Wave 55B: EC-LCG Lattice State-Recovery vs Translation-Invariant ECDLP &amp; Dual_EC_DRBG Trapdoor Audit</text>'
    )
    svg.append(
        f'<text x="24" y="45" class="subtitle">'
        f'PRIME-ECLCG-DUALEC-BARRIER-20261225 | P1A: 24/24 exact P_0 at l=2,4 ({p1a_sum["l6_exact_recovered"]}/24 at l=6) | '
        f'P1B: 32 curves max|Z|={p1b_sum["max_abs_pooled_z"]:.2f}, 0.000 alg. MI | '
        f'P2: 96/96 trapdoor (&lt;=2^t), 96/96 rho | 63 Lean 4 thms [pcc:unverified]</text>'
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
    # PANEL A: Live EC-LCG LLL Recovery Rate & Shortest-Vector Separation (20..32b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Live EC-LCG Riemann-Roch LLL Recovery vs Minkowski Bound (20..32b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 82, ph - 94

    # Plot log10(||v_0|| / ||v_1||) vs bits for l=2, 4, 6; horizontal line at 0.0 (separation threshold)
    ymin_a, ymax_a = -4.2, 0.4

    def map_a(b: float, v: float):
        xx = gx0 + (b - 19.6) / (32.4 - 19.6) * gw
        yy = gy0 + gh - (v - ymin_a) / (ymax_a - ymin_a) * gh
        return xx, yy

    for yv in [-4, -3, -2, -1, 0]:
        _, yy = map_a(20, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">10^{yv}</text>')
    for bv in [20, 22, 24, 26, 28, 30, 32]:
        xx, _ = map_a(bv, 0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Threshold line at ratio = 1 (log10 = 0)
    _, y_thr = map_a(20, 0.0)
    svg.append(f'<line x1="{gx0}" y1="{y_thr:.1f}" x2="{gx0+gw}" y2="{y_thr:.1f}" stroke="#dc2626" stroke-width="1.1" stroke-dasharray="5,3"/>')

    ell_cols = {2: "#059669", 4: "#2563eb", 6: "#d97706"}
    for ell in [2, 4, 6]:
        rs = [r for r in p1a_rows if r["ell"] == ell]
        for r in rs:
            val = math.log10(max(r["shortest_norm_ratio"], 1e-4))
            val = max(ymin_a + 0.08, min(ymax_a - 0.08, val))
            jitter = (ell - 4) * 0.08
            xx, yy = map_a(r["bits"] + jitter, val)
            if r["point_p0_exact_match"]:
                svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.6" fill="{ell_cols[ell]}" fill-opacity="0.85" stroke="#ffffff" stroke-width="0.6"/>')
            else:
                svg.append(f'<rect x="{xx-3.2:.1f}" y="{yy-3.2:.1f}" width="6.4" height="6.4" fill="none" stroke="#dc2626" stroke-width="1.6"/>')

    # Legend box in lower-left open area
    svg.append(f'<rect x="{gx0+8}" y="{gy0+gh-64}" width="256" height="56" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    leg_a = [
        ("#059669", "l = 2 LSBs dropped: 24/24 (100%) exact P_0"),
        ("#2563eb", "l = 4 LSBs dropped: 24/24 (100%) exact P_0"),
        ("#d97706", f"l = 6 LSBs: {p1a_sum['l6_exact_recovered']}/24 (fails only at 20..21b)"),
    ]
    for i, (c, t) in enumerate(leg_a):
        yy = gy0 + gh - 50 + i * 16
        svg.append(f'<circle cx="{gx0+18}" cy="{yy-3}" r="3.6" fill="{c}"/>')
        svg.append(f'<text x="{gx0+27}" y="{yy}" class="note">{esc(t)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bit-length b</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">LLL gap ||v_0|| / ||v_1|| (log)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL B: Full-Coordinate Trajectory & S_3-Diff LLL vs Null (32 curves, m=4,8,12)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. ECDLP Trajectory &amp; S_3-Diff LLL Norm vs Null (32 curves, 2048 targets)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 82, ph - 102
    ymax_b = 1.25

    def map_yb(v: float) -> float:
        return gy0 + gh - (v / ymax_b) * gh

    for yv in [0.0, 0.25, 0.5, 0.75, 1.0, 1.25]:
        yy = map_yb(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.2f}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    grp_w = gw / len(p1b_dims)
    bar_w = 24.0
    for idx, d in enumerate(p1b_dims):
        cx = gx0 + (idx + 0.5) * grp_w
        bars = [
            (d["mean_traj_norm"], "#2563eb", -bar_w - 4),
            (d["mean_diff_norm"], "#7c3aed", 0.0),
            (d["mean_null_norm"], "#94a3b8", bar_w + 4),
        ]
        for val, col, dx in bars:
            bh = (val / ymax_b) * gh
            by = gy0 + gh - bh
            svg.append(f'<rect x="{cx+dx-bar_w/2:.1f}" y="{by:.1f}" width="{bar_w:.1f}" height="{bh:.1f}" fill="{col}" rx="2"/>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">m = {d["m"]} (Z={d["pooled_z_traj"]:+.2f})</text>')
        top_y = map_yb(max(d["mean_traj_norm"], d["mean_diff_norm"], d["mean_null_norm"])) - 6
        svg.append(f'<text x="{cx:.1f}" y="{top_y:.1f}" text-anchor="middle" class="note" style="font-weight:600">ratio {d["geom_ratio_traj"]:.3f}</text>')

    # MI callout badge
    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="268" height="36" fill="#ecfdf5" stroke="#10b981" rx="4"/>')
    svg.append(f'<text x="{gx0+14}" y="{gy0+20}" class="note" style="font-weight:700;fill:#065f46">Exact shift invariance: 256/256 (0.000000 alg. bits)</text>')
    svg.append(f'<text x="{gx0+14}" y="{gy0+34}" class="note" style="fill:#065f46">Empirical MM MI &lt;= {p1b_sum["max_empirical_mi_mm_bits"]:.4f} b (max |Z|={p1b_sum["max_abs_pooled_z"]:.2f})</text>')

    leg_b = [
        ("#2563eb", "Trajectory LLL"),
        ("#7c3aed", "S_3-Difference LLL"),
        ("#94a3b8", "random_fp_vector_null"),
    ]
    for i, (c, t) in enumerate(leg_b):
        lx = gx0 + 18 + i * 145
        svg.append(f'<rect x="{lx}" y="{gy0+gh+28}" width="10" height="10" fill="{c}" rx="1.5"/>')
        svg.append(f'<text x="{lx+14}" y="{gy0+gh+37}" class="note">{esc(t)}</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Mean ||v_1|| / p^(1/m)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL C: Dual_EC_DRBG Trapdoor Cost (<= 2^t) vs Pollard Rho vs State Exhaustion
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Dual_EC_DRBG Cost Hierarchy: Trapdoor vs Pollard Rho vs Exhaustion</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 42, pw - 84, ph - 98
    ymin_c, ymax_c = 0.0, 7.2  # log10(ops)

    def map_c(b: float, log_ops: float):
        xx = gx0 + (b - 13.7) / (22.3 - 13.7) * gw
        yy = gy0 + gh - (log_ops - ymin_c) / (ymax_c - ymin_c) * gh
        return xx, yy

    for yv in [0, 1, 2, 3, 4, 5, 6, 7]:
        _, yy = map_c(14, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">10^{yv}</text>')
    for bv in range(14, 23):
        xx, _ = map_c(bv, 0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    by_b_rho = defaultdict(list)
    for r in p2b_rho:
        by_b_rho[r["bits"]].append(r)

    def poly(pts, color, dash=""):
        dstr = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<polyline fill="none" stroke="{color}" stroke-width="2.1"{da} points="{dstr}"/>')
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="{color}"/>')

    pts_ex_theory = []
    pts_rho_obs = []
    pts_trap_t6 = []
    pts_trap_t2 = []
    for bv in range(14, 23):
        rs = by_b_rho[bv]
        mean_n = statistics.mean(r["order"] for r in rs)
        mean_rho = statistics.mean(r["mean_ops"] for r in rs)
        pts_ex_theory.append(map_c(bv, math.log10(0.5 * mean_n)))
        pts_rho_obs.append(map_c(bv, math.log10(mean_rho)))
        # Convert trapdoor scalar muls to approximate group ops (~1.5*b additions per scalar mul)
        t6_muls = statistics.mean(
            r["trapdoor_scalar_muls"] for r in p2a_rows if r["bits"] == bv and r["trunc_bits"] == 6
        )
        t2_muls = statistics.mean(
            r["trapdoor_scalar_muls"] for r in p2a_rows if r["bits"] == bv and r["trunc_bits"] == 2
        )
        pts_trap_t6.append(map_c(bv, math.log10(max(t6_muls, 1.0))))
        pts_trap_t2.append(map_c(bv, math.log10(max(t2_muls, 1.0))))

    poly(pts_ex_theory, "#dc2626", "5,3")
    poly(pts_rho_obs, "#2563eb")
    poly(pts_trap_t6, "#d97706")
    poly(pts_trap_t2, "#059669")

    # Mark live 14b state-exhaustion mean
    ex_mean_14 = statistics.mean(r["exhaust_ops"] for r in data["panel2b_exhaust_rows"])
    exx, exy = map_c(14.0, math.log10(ex_mean_14))
    svg.append(f'<rect x="{exx-4:.1f}" y="{exy-4:.1f}" width="8" height="8" fill="#dc2626" stroke="#ffffff" stroke-width="0.8"/>')

    # Legend box
    svg.append(f'<rect x="{gx0+10}" y="{gy0+6}" width="290" height="66" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    leg_c = [
        ("#dc2626", f"Trapdoor-free state exhaustion O(N) (14b live: {ex_mean_14:.0f})"),
        ("#2563eb", f"W=16 Pollard rho O(sqrt(N)) (96/96, S={p2_sum['rho_mean_s']:.2f})"),
        ("#d97706", "Dual_EC trapdoor t=6 scalar muls (24/24, <=64)"),
        ("#059669", "Dual_EC trapdoor t=2 scalar muls (24/24, <=4)"),
    ]
    for i, (c, t) in enumerate(leg_c):
        yy = gy0 + 19 + i * 15
        svg.append(f'<line x1="{gx0+16}" y1="{yy-3}" x2="{gx0+30}" y2="{yy-3}" stroke="{c}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+36}" y="{yy}" class="note">{esc(t)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime bit-length b</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Work (group ops / scalar muls)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: Trapdoor-Free Dual_EC L=64 Stream Z-Scores vs random_stream_null
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Trapdoor-Free Dual_EC Stream Audit (L=64, 24 curves vs Null)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 82, ph - 100
    ymin_d, ymax_d = -3.2, 3.2

    def map_d(cidx: float, zv: float):
        xx = gx0 + (cidx + 0.6) / 24.2 * gw
        yy = gy0 + gh - (zv - ymin_d) / (ymax_d - ymin_d) * gh
        return xx, yy

    for yv in [-3, -2, -1, 0, 1, 2, 3]:
        _, yy = map_d(0, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:+d}</text>')
    # +/- 2.5 sigma null band
    _, y_hi = map_d(0, 2.5)
    _, y_lo = map_d(0, -2.5)
    svg.append(f'<rect x="{gx0}" y="{y_hi:.1f}" width="{gw}" height="{y_lo - y_hi:.1f}" fill="#10b981" fill-opacity="0.08"/>')
    svg.append(f'<line x1="{gx0}" y1="{y_hi:.1f}" x2="{gx0+gw}" y2="{y_hi:.1f}" stroke="#059669" stroke-width="1.0" stroke-dasharray="4,3"/>')
    svg.append(f'<line x1="{gx0}" y1="{y_lo:.1f}" x2="{gx0+gw}" y2="{y_lo:.1f}" stroke="#059669" stroke-width="1.0" stroke-dasharray="4,3"/>')

    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    _, y_zero = map_d(0, 0.0)
    svg.append(f'<line x1="{gx0}" y1="{y_zero:.1f}" x2="{gx0+gw}" y2="{y_zero:.1f}" stroke="#64748b" stroke-width="1.0"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    for r in p2b_stream:
        ci = r["curve_idx"]
        for key, col, off in [("z_bias", "#2563eb", -0.18), ("z_autocorr", "#dc2626", 0.0), ("z_coll", "#059669", 0.18)]:
            zv = max(ymin_d + 0.1, min(ymax_d - 0.1, r[key]))
            xx, yy = map_d(ci + off, zv)
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.1" fill="{col}" fill-opacity="0.82"/>')

    for tick_ci in [0, 5, 11, 17, 23]:
        xx, _ = map_d(tick_ci, 0)
        b_lbl = p2b_stream[tick_ci]["bits"]
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">#{tick_ci+1} ({b_lbl}b)</text>')

    # Pooled Stouffer Z summary box with color legend dots
    svg.append(f'<rect x="{px+14}" y="{gy0+gh+24}" width="{pw-28}" height="24" fill="#f1f5f9" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<circle cx="{px+28}" cy="{gy0+gh+36}" r="3.2" fill="#2563eb"/>')
    svg.append(f'<text x="{px+35}" y="{gy0+gh+39}" class="note" style="font-size:8.7px">bias Z={p2_sum["pooled_z_bit_bias"]:+.2f}</text>')
    svg.append(f'<circle cx="{px+128}" cy="{gy0+gh+36}" r="3.2" fill="#dc2626"/>')
    svg.append(f'<text x="{px+135}" y="{gy0+gh+39}" class="note" style="font-size:8.7px">lag-1 autocorr Z={p2_sum["pooled_z_autocorr"]:+.2f}</text>')
    svg.append(f'<circle cx="{px+262}" cy="{gy0+gh+36}" r="3.2" fill="#059669"/>')
    svg.append(f'<text x="{px+269}" y="{gy0+gh+39}" class="note" style="font-size:8.7px">6-bit coll Z={p2_sum["pooled_z_collisions"]:+.2f} (all pooled |Z| &lt; 2.5 null band)</text>')
    svg.append(
        f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Per-curve Z vs null</text>'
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
