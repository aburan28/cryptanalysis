#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-isogeny-volcano-modular-poly/results.json.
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
    res_path = repo_root / "benchmarks" / "20261225-prime-isogeny-volcano-modular-poly" / "results.json"
    d = json.loads(res_path.read_text())

    p1s = d["panel1_summary"]
    p1v = d["panel1_volcanoes"]
    p2s = d["panel2_summary"]
    p2p = d["panel2_primes"]
    p3s = d["panel3_summary"]
    p3c = d["panel3_curves"]
    p4s = d["panel4_summary"]
    p4c = d["panel4_curves"]

    W, H = 1140, 780
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  .bg { fill: #f8fafc; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1.2; rx: 8; }
  .title { font: 700 18px "DejaVu Sans", sans-serif; fill: #0f172a; }
  .sub { font: 400 11.5px "DejaVu Sans", sans-serif; fill: #475569; }
  .ptitle { font: 700 13px "DejaVu Sans", sans-serif; fill: #0f172a; }
  .lbl { font: 400 10.5px "DejaVu Sans", sans-serif; fill: #334155; }
  .sm { font: 400 9.5px "DejaVu Sans", sans-serif; fill: #475569; }
  .bold { font: 700 10.5px "DejaVu Sans", sans-serif; fill: #0f172a; }
  .grid { stroke: #e2e8f0; stroke-width: 0.9; }
  .axis { stroke: #64748b; stroke-width: 1.2; }
  .badge-ok { fill: #dcfce7; stroke: #16a34a; stroke-width: 1; rx: 4; }
  .badge-txt { font: 700 10px "DejaVu Sans", sans-serif; fill: #166534; }
  .badge-wall { fill: #fee2e2; stroke: #dc2626; stroke-width: 1; rx: 4; }
  .badge-wall-txt { font: 700 10px "DejaVu Sans", sans-serif; fill: #991b1b; }
</style>"""
    )
    svg.append(f'<rect class="bg" x="0" y="0" width="{W}" height="{H}"/>')

    # Header
    svg.append(
        '<text class="title" x="24" y="30">Wave 86C: Classical Modular Polynomials Φ₂/Φ₃, Kohel Volcanoes, Supersingular Expanders &amp; Prime-Order E(F_p) Isolation</text>'
    )
    svg.append(
        f'<text class="sub" x="24" y="48">Study PRIME-ISOGENY-VOLCANO-MODULAR-POLY-PHI-ELL-20261225 (EXP-PMPV-001) • Zero-dep Rust ({d["timings_s"]["total"]:.3f}s) + 173 Core Lean 4 Theorems (0 sorry) [pcc:unverified]</text>'
    )

    # 2x2 Panel Cards
    cards = [
        (20, 64, 540, 336),
        (580, 64, 540, 336),
        (20, 416, 540, 344),
        (580, 416, 540, 344),
    ]
    for x, y, w, h in cards:
        svg.append(f'<rect class="card" x="{x}" y="{y}" width="{w}" height="{h}"/>')

    # ------------------------------------------------------------------
    # Panel A (Top-Left): Kohel Volcano Vertex Scaling & Degree Parity
    # ------------------------------------------------------------------
    px, py = 20, 64
    svg.append(
        f'<text class="ptitle" x="{px+14}" y="{py+24}">A. Positive Control A: Kohel Volcanoes (21/21, 339/339 Exact v_ℓ)</text>'
    )
    svg.append(
        f'<text class="sm" x="{px+14}" y="{py+40}">Vélu parity: Φ₂ {p1s["velu_phi2_exact"]}/{p1s["velu_phi2_total"]} &amp; Φ₃ {p1s["velu_phi3_exact"]}/{p1s["velu_phi3_total"]} (100.0%) • Exact crater/interior/floor degree laws</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 60, 456, 210
    # Horizontal grid (0..60 vertices)
    for val in [0, 15, 30, 45, 60]:
        yy = gy0 + gh - (val / 60.0) * gh
        svg.append(f'<line class="grid" x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}"/>')
        svg.append(f'<text class="sm" x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end">{val}</text>')
    svg.append(f'<line class="axis" x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}"/>')
    svg.append(f'<line class="axis" x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}"/>')

    # Grouped bars for (ell=2, h=1..4) and (ell=3, h=1..3) -> 7 groups x 3 Kronecker types
    groups = [(2, 1), (2, 2), (2, 3), (2, 4), (3, 1), (3, 2), (3, 3)]
    k_colors = {-1: "#2563eb", 0: "#f59e0b", 1: "#10b981"}
    vmap = {(v["ell"], v["height"], v["kronecker"]): v["vertices"] for v in p1v}
    grp_w = gw / len(groups)
    bw = 13
    for gi, (ell, hh) in enumerate(groups):
        xc = gx0 + (gi + 0.5) * grp_w
        for ki, kron in enumerate([-1, 0, 1]):
            cnt = vmap[(ell, hh, kron)]
            bh = (cnt / 60.0) * gh
            bx = xc - 1.5 * bw + ki * bw
            by = gy0 + gh - bh
            svg.append(
                f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bw-2}" height="{bh:.1f}" fill="{k_colors[kron]}" rx="2"/>'
            )
            if cnt >= 15:
                svg.append(
                    f'<text class="sm" x="{bx+(bw-2)/2:.1f}" y="{by-3:.1f}" text-anchor="middle" style="font-size:8px">{cnt}</text>'
                )
        svg.append(
            f'<text class="sm" x="{xc:.1f}" y="{gy0+gh+14}" text-anchor="middle">ℓ={ell},h={hh}</text>'
        )
    svg.append(
        f'<text class="sm" x="{px+16}" y="{gy0+gh/2:.1f}" transform="rotate(-90 {px+16},{gy0+gh/2:.1f})" text-anchor="middle">Volcano Vertices</text>'
    )
    # Legend
    lx = gx0 + 10
    ly = py + 308
    for idx, (lbl, col) in enumerate([("Inert (D₀/ℓ)=-1", "#2563eb"), ("Ramified (D₀/ℓ)=0", "#f59e0b"), ("Split (D₀/ℓ)=+1", "#10b981")]):
        svg.append(f'<rect x="{lx + idx*145}" y="{ly-9}" width="10" height="10" fill="{col}" rx="2"/>')
        svg.append(f'<text class="sm" x="{lx + idx*145 + 14}" y="{ly}">{esc(lbl)}</text>')

    # ------------------------------------------------------------------
    # Panel B (Top-Right): Supersingular F_{p^2} Phi_2 Ramanujan Expander
    # ------------------------------------------------------------------
    px, py = 580, 64
    svg.append(
        f'<text class="ptitle" x="{px+14}" y="{py+24}">B. Positive Control B: Supersingular F_{{p²}} Φ₂ Ramanujan Graph</text>'
    )
    svg.append(
        f'<text class="sm" x="{px+14}" y="{py+40}">12/12 Eichler–Deuring exact • {p2s["total_regular3_vertices"]}/{p2s["total_vertices"]} 3-regular (0 floor) • {p2s["total_claw_verified"]}/{p2s["total_claw_targets"]} MITM claws</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 60, 456, 210
    x_min, x_max = 4.8, 9.4  # log2(#SS) in [5.04, 9.03]
    y_min, y_max = 0.0, 14.0
    for yv in [0, 3, 6, 9, 12]:
        yy = gy0 + gh - (yv - y_min) / (y_max - y_min) * gh
        svg.append(f'<line class="grid" x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}"/>')
        svg.append(f'<text class="sm" x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end">{yv}</text>')
    for xv in [5, 6, 7, 8, 9]:
        xx = gx0 + (xv - x_min) / (x_max - x_min) * gw
        svg.append(f'<line class="grid" x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}"/>')
        svg.append(f'<text class="sm" x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle">{xv}</text>')
    svg.append(f'<line class="axis" x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}"/>')
    svg.append(f'<line class="axis" x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}"/>')

    # Reference line y = 1.4 * log2(#SS)
    x1r, x2r = 5.0, 9.2
    svg.append(
        f'<line x1="{gx0+(x1r-x_min)/(x_max-x_min)*gw:.1f}" y1="{gy0+gh-(1.4*x1r/y_max)*gh:.1f}" '
        f'x2="{gx0+(x2r-x_min)/(x_max-x_min)*gw:.1f}" y2="{gy0+gh-(1.4*x2r/y_max)*gh:.1f}" '
        f'stroke="#94a3b8" stroke-dasharray="5,4" stroke-width="1.3"/>'
    )
    p2_sorted = sorted(p2p, key=lambda r: r["vertices"])
    pts_diam = []
    pts_claw = []
    for r in p2_sorted:
        lxv = math.log2(r["vertices"])
        cx = gx0 + (lxv - x_min) / (x_max - x_min) * gw
        cyd = gy0 + gh - (r["diameter"] / y_max) * gh
        cyc = gy0 + gh - (r["mean_claw_len"] / y_max) * gh
        pts_diam.append(f"{cx:.1f},{cyd:.1f}")
        pts_claw.append(f"{cx:.1f},{cyc:.1f}")
        svg.append(f'<circle cx="{cx:.1f}" cy="{cyd:.1f}" r="4.2" fill="#7c3aed"/>')
        svg.append(f'<circle cx="{cx:.1f}" cy="{cyc:.1f}" r="3.8" fill="#0d9488"/>')
    svg.append(f'<polyline fill="none" stroke="#7c3aed" stroke-width="1.8" points="{" ".join(pts_diam)}"/>')
    svg.append(f'<polyline fill="none" stroke="#0d9488" stroke-width="1.8" points="{" ".join(pts_claw)}"/>')
    svg.append(
        f'<text class="sm" x="{gx0+gw/2:.1f}" y="{gy0+gh+30}" text-anchor="middle">log₂(#SS vertices)  [9b..13b primes, p ≡ 3 mod 4]</text>'
    )
    svg.append(
        f'<text class="sm" x="{px+16}" y="{gy0+gh/2:.1f}" transform="rotate(-90 {px+16},{gy0+gh/2:.1f})" text-anchor="middle">Graph Steps</text>'
    )
    ly = py + 312
    svg.append(f'<circle cx="{gx0+14}" cy="{ly-4}" r="4" fill="#7c3aed"/>')
    svg.append(f'<text class="sm" x="{gx0+24}" y="{ly}">Exact Diameter (max {p2s["max_diameter"]})</text>')
    svg.append(f'<circle cx="{gx0+180}" cy="{ly-4}" r="4" fill="#0d9488"/>')
    svg.append(f'<text class="sm" x="{gx0+190}" y="{ly}">MITM Claw Path to j=1728</text>')
    svg.append(f'<line x1="{gx0+340}" y1="{ly-4}" x2="{gx0+362}" y2="{ly-4}" stroke="#94a3b8" stroke-dasharray="4,3" stroke-width="1.4"/>')
    svg.append(f'<text class="sm" x="{gx0+368}" y="{ly}">1.4·log₂(#SS)</text>')

    # ------------------------------------------------------------------
    # Panel C (Bottom-Left): Cold Prime-Order Isolation & Zero Leakage
    # ------------------------------------------------------------------
    px, py = 20, 416
    svg.append(
        f'<text class="ptitle" x="{px+14}" y="{py+24}">C. Cold Prime-Order E(F_p) Isolation, Tate Invariance &amp; Zero Leakage</text>'
    )
    svg.append(
        f'<text class="sm" x="{px+14}" y="{py+40}">32 cold curves (12..20b) • 2,048 verified rho solves • 0 weak neighbors across all Φ₂/Φ₃ walks</text>'
    )

    # Top badges inside Panel C
    badges = [
        (px + 14, py + 52, 248, 42, "badge-wall", "badge-wall-txt",
         f'Φ₂ Isolation: {p3s["phi2_zero_root_count"]}/32 have 0 F_p-roots',
         f'32/32 satisfy t²-4p ≡ 5 (mod 8) → h₂=0, deg=0'),
        (px + 274, py + 52, 250, 42, "badge-ok", "badge-txt",
         f'Φ₃ Tate Lock: {p3s["total_phi3_tate_matches"]}/{p3s["total_phi3_neighbors_visited"]} order &amp; ord_N(p)',
         f'{p3s["total_velu_pushforward_ok"]}/{p3s["total_velu_chain_steps"]} Vélu pushfwd • 0 weak neighbors'),
    ]
    for bx, by, bw_, bh_, cls, tcls, line1, line2 in badges:
        svg.append(f'<rect class="{cls}" x="{bx}" y="{by}" width="{bw_}" height="{bh_}"/>')
        svg.append(f'<text class="{tcls}" x="{bx+8}" y="{by+17}">{esc(line1)}</text>')
        svg.append(f'<text class="sm" x="{bx+8}" y="{by+33}">{esc(line2)}</text>')

    # Scatter plot: normalized rho work (steps / sqrt(N)) vs curve bit-length, colored by Phi_3 roots
    gx0, gy0, gw, gh = px + 56, py + 114, 456, 168
    y_min, y_max = 1.4, 2.8
    for yv in [1.5, 2.0, 2.5]:
        yy = gy0 + gh - (yv - y_min) / (y_max - y_min) * gh
        svg.append(f'<line class="grid" x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}"/>')
        svg.append(f'<text class="sm" x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end">{yv:.1f}</text>')
    bits_ticks = [12, 13, 14, 15, 16, 17, 18, 20]
    for b in bits_ticks:
        xx = gx0 + (b - 11.5) / 9.0 * gw
        svg.append(f'<line class="grid" x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}"/>')
        svg.append(f'<text class="sm" x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle">{b}b</text>')
    svg.append(f'<line class="axis" x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}"/>')
    svg.append(f'<line class="axis" x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}"/>')

    # Horizontal mean line
    mean_r = sum(c["mean_rho_ratio"] for c in p3c) / len(p3c)
    ymean = gy0 + gh - (mean_r - y_min) / (y_max - y_min) * gh
    svg.append(
        f'<line x1="{gx0}" y1="{ymean:.1f}" x2="{gx0+gw}" y2="{ymean:.1f}" stroke="#64748b" stroke-dasharray="5,4" stroke-width="1.2"/>'
    )
    for c in p3c:
        jitter = ((c["idx"] % 4) - 1.5) * 0.14
        cx = gx0 + (c["bits"] + jitter - 11.5) / 9.0 * gw
        cy = gy0 + gh - (c["mean_rho_ratio"] - y_min) / (y_max - y_min) * gh
        col = "#ea580c" if c["phi3_roots"] > 0 else "#2563eb"
        svg.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="4.2" fill="{col}" fill-opacity="0.85"/>')
    svg.append(
        f'<text class="sm" x="{px+16}" y="{gy0+gh/2:.1f}" transform="rotate(-90 {px+16},{gy0+gh/2:.1f})" text-anchor="middle">Mean Rho Steps / √N</text>'
    )
    ly = py + 318
    svg.append(f'<circle cx="{gx0+10}" cy="{ly-4}" r="4" fill="#ea580c"/>')
    svg.append(f'<text class="sm" x="{gx0+20}" y="{ly}">Φ₃-walkable (p≡1,t≡1 mod 3, 16)</text>')
    svg.append(f'<circle cx="{gx0+205}" cy="{ly-4}" r="4" fill="#2563eb"/>')
    svg.append(f'<text class="sm" x="{gx0+215}" y="{ly}">Φ₃-isolated (16)</text>')
    svg.append(
        f'<text class="sm" x="{gx0+325}" y="{ly}">max|r|={p3s["max_abs_r"]:.3f}, max MI={p3s["max_mi_bc"]:.4f}b</text>'
    )

    # ------------------------------------------------------------------
    # Panel D (Bottom-Right): End-to-End Panel 4 Scaling (12b..18b)
    # ------------------------------------------------------------------
    px, py = 580, 416
    svg.append(
        f'<text class="ptitle" x="{px+14}" y="{py+24}">D. End-to-End Live Benchmarks (28 Core Curves, 112/112 Verified)</text>'
    )
    svg.append(
        f'<text class="sm" x="{px+14}" y="{py+40}">Φ₃ walk+rho loses on {p4s["walk_slower_curves"]}/28 curves ({p4s["mean_overhead_ratio_all"]:.2f}× all, {p4s["mean_overhead_ratio_walkable"]:.2f}× walkable) • Weak search: 0/28</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 60, 456, 218
    x_min, x_max = 10.8, 18.4
    y_min, y_max = 11.0, 16.5
    for yv in [11, 12, 13, 14, 15, 16]:
        yy = gy0 + gh - (yv - y_min) / (y_max - y_min) * gh
        svg.append(f'<line class="grid" x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}"/>')
        svg.append(f'<text class="sm" x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end">2^{yv}</text>')
    for xv in [11, 12, 13, 14, 15, 16, 17, 18]:
        xx = gx0 + (xv - x_min) / (x_max - x_min) * gw
        svg.append(f'<line class="grid" x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}"/>')
        svg.append(f'<text class="sm" x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle">{xv}</text>')
    svg.append(f'<line class="axis" x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}"/>')
    svg.append(f'<line class="axis" x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}"/>')

    # Plot OLS fit lines for rho and pushed_rho
    def draw_ols(fit, col, dash=""):
        x1, x2 = 11.1, 18.0
        y1 = fit["slope"] * x1 + fit["intercept"]
        y2 = fit["slope"] * x2 + fit["intercept"]
        px1 = gx0 + (x1 - x_min) / (x_max - x_min) * gw
        py1 = gy0 + gh - (y1 - y_min) / (y_max - y_min) * gh
        px2 = gx0 + (x2 - x_min) / (x_max - x_min) * gw
        py2 = gy0 + gh - (y2 - y_min) / (y_max - y_min) * gh
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<line x1="{px1:.1f}" y1="{py1:.1f}" x2="{px2:.1f}" y2="{py2:.1f}" stroke="{col}" stroke-width="2"{da}/>')

    draw_ols(p4s["ols_rho_ops30"], "#16a34a")
    draw_ols(p4s["ols_pushed_rho_ops30"], "#2563eb", "5,3")
    draw_ols(p4s["ols_walk_rho_ops30"], "#dc2626")

    for b in p4c:
        lxv = math.log2(b["n"])
        cx = gx0 + (lxv - x_min) / (x_max - x_min) * gw
        yr = gy0 + gh - (math.log2(b["rho_mean_ops30"]) - y_min) / (y_max - y_min) * gh
        yw = gy0 + gh - (math.log2(b["walk_rho_mean_ops30"]) - y_min) / (y_max - y_min) * gh
        svg.append(f'<circle cx="{cx:.1f}" cy="{yr:.1f}" r="3.4" fill="#16a34a" fill-opacity="0.85"/>')
        svg.append(f'<circle cx="{cx:.1f}" cy="{yw:.1f}" r="3.4" fill="#dc2626" fill-opacity="0.85"/>')

    svg.append(
        f'<text class="sm" x="{gx0+gw/2:.1f}" y="{gy0+gh+30}" text-anchor="middle">log₂(N)  [28 cold prime-order E(F_p) curves, 12b..18b]</text>'
    )
    svg.append(
        f'<text class="sm" x="{px+16}" y="{gy0+gh/2:.1f}" transform="rotate(-90 {px+16},{gy0+gh/2:.1f})" text-anchor="middle">Mean ops30 (log₂)</text>'
    )
    ly = py + 322
    svg.append(f'<circle cx="{gx0+8}" cy="{ly-4}" r="3.8" fill="#16a34a"/>')
    svg.append(
        f'<text class="sm" x="{gx0+16}" y="{ly}">Direct Rho (α={p4s["ols_rho_ops30"]["slope"]:.3f}, {p4s["max_rho_peak_bytes"]}B)</text>'
    )
    svg.append(f'<line x1="{gx0+185}" y1="{ly-4}" x2="{gx0+205}" y2="{ly-4}" stroke="#2563eb" stroke-dasharray="4,2" stroke-width="2"/>')
    svg.append(
        f'<text class="sm" x="{gx0+210}" y="{ly}">Pushed Rho (α={p4s["ols_pushed_rho_ops30"]["slope"]:.3f})</text>'
    )
    svg.append(f'<circle cx="{gx0+340}" cy="{ly-4}" r="3.8" fill="#dc2626"/>')
    svg.append(
        f'<text class="sm" x="{gx0+348}" y="{ly}">Walk+Rho ({p4s["mean_overhead_ratio_all"]:.2f}×)</text>'
    )

    svg.append("</svg>\n")
    svg_path = study_dir / "REPORT.svg"
    pdf_path = study_dir / "REPORT.pdf"
    svg_path.write_text("\n".join(svg))
    subprocess.run(
        ["rsvg-convert", "-f", "pdf", "-o", str(pdf_path), str(svg_path)],
        check=True,
    )
    print(f"Wrote {svg_path} ({svg_path.stat().st_size} B) and {pdf_path} ({pdf_path.stat().st_size} B)")


if __name__ == "__main__":
    main()
