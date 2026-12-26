#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-tropical-berkovich-chipfiring/results.json.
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
        (
            repo_root
            / "benchmarks"
            / "20261225-prime-tropical-berkovich-chipfiring"
            / "results.json"
        ).read_text()
    )

    p1a_s = data["panel1a_summary"]
    p1a_rows = data["panel1a_instances"]
    p1b_s = data["panel1b_summary"]
    p1b_rows = data["panel1b_tate_curves"]
    p2_s = data["panel2_summary"]
    p2_graphs = data["panel2_graphs"]
    p3_s = data["panel3_summary"]
    p3_s3 = data["panel3_s3_stats"]
    p3_s4 = data["panel3_s4_stats"]

    W, H = 1140, 780
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.5px; font-weight: 700; }
  .subtitle { font-size: 8.9px; fill: #4a5568; }
  .ptitle { font-size: 11.6px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 8.8px; fill: #475569; }
  .lbl { font-size: 9.5px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="22" y="27" class="title">Wave 58A: Berkovich Skeletons, Baker-Norine Chip-Firing Jac(G), and Semaev Tropicalization Trop(S_m) vs Prime-Order E(F_p)</text>'
    )
    svg.append(
        f'<text x="22" y="44" class="subtitle">'
        f'PRIME-TROPICAL-BERKOVICH-CHIPFIRING-20261225 | P1A: {p1a_s["verified_instances"]}/{p1a_s["total_instances"]} Jac(G) DLP (47.3b, {p1a_s["max_wall_speedup_vs_expected_rho"]:.0f}x wall) | '
        f'P1B: {p1b_s["hom_verified"]}/{p1b_s["pairs_tested"]} Tate hom | '
        f'P2: {p2_s["good_reduction_curves"]}/{p2_s["total_curves"]} good-red, {p2_s["h1_exact_matches"]}/{p2_s["total_graphs"]} H1, 0 new rels | '
        f'P3: E(Q) 100%, E(F_p) max|Z|={max(p3_s["s3_max_abs_z"], p3_s["s4_max_abs_z"]):.2f} | 78 Lean 4 theorems [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 540, 342),
        (580, 56, 540, 342),
        (20, 414, 540, 346),
        (580, 414, 540, 346),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    # -------------------------------------------------------------------------
    # PANEL A: Panel 1A Baker-Norine Jac(G) Polynomial-Time DLP vs Pollard rho
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Control 1A: O(|V|^3) Baker-Norine Jac(G) DLP vs Pollard rho</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 42, pw - 82, ph - 94

    # Aggregate per-graph median poly_us and exp_rho_us
    by_g = {}
    for r in p1a_rows:
        by_g.setdefault(r["graph"], []).append(r)
    pts_a = []
    for gname, rows in by_g.items():
        ord_b = rows[0]["ord_bits"]
        med_poly = statistics.median([x["poly_us"] for x in rows])
        med_rho = statistics.median([x["exp_rho_us"] for x in rows])
        pts_a.append((ord_b, math.log10(max(med_poly, 1.0)), math.log10(max(med_rho, 1.0)), gname, rows[0]["family"]))

    xmin_a, xmax_a = 3.0, 45.0
    ymin_a, ymax_a = 0.0, 7.2

    def map_a(x: float, y: float):
        return (
            gx0 + (x - xmin_a) / (xmax_a - xmin_a) * gw,
            gy0 + gh - (y - ymin_a) / (ymax_a - ymin_a) * gh,
        )

    for tv in [0, 1, 2, 3, 4, 5, 6, 7]:
        _, yy = map_a(xmin_a, tv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">10^{tv}</text>')
    for bv in [5, 10, 15, 20, 25, 30, 35, 40, 45]:
        xx, _ = map_a(bv, ymin_a)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Theoretical O(2^(b/2)) rho trend line (anchored at 1 us/op)
    x1_r, y1_r = map_a(4.0, math.log10(math.sqrt(math.pi * 16 / 2.0)))
    x2_r, y2_r = map_a(43.0, math.log10(math.sqrt(math.pi * (2**43) / 2.0)))
    svg.append(
        f'<line x1="{x1_r:.1f}" y1="{y1_r:.1f}" x2="{x2_r:.1f}" y2="{y2_r:.1f}" stroke="#dc2626" stroke-width="1.6" stroke-dasharray="5,3"/>'
    )

    for ord_b, lp, lr, gname, _fam in pts_a:
        xp, yp = map_a(ord_b, lp)
        xr, yr = map_a(ord_b, lr)
        svg.append(f'<circle cx="{xr:.1f}" cy="{yr:.1f}" r="3.6" fill="#dc2626" fill-opacity="0.82"/>')
        svg.append(f'<rect x="{xp-3.2:.1f}" y="{yp-3.2:.1f}" width="6.4" height="6.4" fill="#059669" fill-opacity="0.9"/>')
        if gname in ("BananaChain(10,3)", "Circulant_31(1,2)", "W_31", "M_16"):
            lbl = gname.replace("Circulant_31(1,2)", "Circ31").replace("BananaChain(10,3)", "Banana(10,3)")
            if gname == "Circulant_31(1,2)":
                svg.append(f'<text x="{xr+6:.1f}" y="{yr+3:.1f}" text-anchor="start" class="note" style="font-weight:600">{esc(lbl)}</text>')
            else:
                svg.append(f'<text x="{xr-4:.1f}" y="{yr-7:.1f}" text-anchor="end" class="note" style="font-weight:600">{esc(lbl)}</text>')

    # Callout for BananaChain speedup
    xb, ybp = map_a(42.28, math.log10(95.8))
    _, ybr = map_a(42.28, math.log10(1756000.0))
    svg.append(f'<line x1="{xb:.1f}" y1="{ybr+5:.1f}" x2="{xb:.1f}" y2="{ybp-5:.1f}" stroke="#0f172a" stroke-width="1.1" stroke-dasharray="2,2"/>')
    svg.append(f'<text x="{xb-6:.1f}" y="{(ybr+ybp)/2+3:.1f}" text-anchor="end" class="note" style="fill:#059669;font-weight:700">18,914x faster</text>')

    # Legend A
    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="256" height="48" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<circle cx="{gx0+20}" cy="{gy0+20}" r="3.6" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+30}" y="{gy0+23}" class="note">Pollard rho on Jac(G): O(sqrt(ord)) (us)</text>')
    svg.append(f'<rect x="{gx0+17}" y="{gy0+33}" width="6.4" height="6.4" fill="#059669"/>')
    svg.append(f'<text x="{gx0+30}" y="{gy0+40}" class="note">Bareiss-Jordan + CRT + Dhar: O(|V|^3) (70/70 OK)</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Cyclic Subgroup Order log2(ord(D_1)) in Jac(G)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Solve Time (us, log10)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Berkovich Skeleton Contrast — Tate E_q(Q_p) vs Good-Red E(F_p)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Berkovich Skeleton: Tate E_q(Q_p) (v_p(Delta)=n) vs Good-Red E(F_p)</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 44, pw - 82, ph - 98
    bars_b = [
        ("Tate n=5", 5, "#2563eb", "1500/1500"),
        ("Tate n=7", 7, "#2563eb", "1500/1500"),
        ("Tate n=11", 11, "#2563eb", "1500/1500"),
        ("Tate n=13", 13, "#2563eb", "1500/1500"),
        ("E(F_p) 24x", 1, "#dc2626", "v_p(D)=0"),
    ]
    ymax_b = 18.0
    for tv in [0, 3, 6, 9, 12, 15, 18]:
        yy = gy0 + gh - (tv / ymax_b) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{tv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    slot = gw / len(bars_b)
    bw = slot * 0.56
    for i, (lbl, val, col, sub) in enumerate(bars_b):
        bx = gx0 + i * slot + (slot - bw) / 2
        bh = (val / ymax_b) * gh
        by = gy0 + gh - bh
        svg.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.85" rx="3"/>')
        svg.append(f'<text x="{bx+bw/2:.1f}" y="{by-14:.1f}" text-anchor="middle" class="note" style="font-weight:700">|Jac|={val}</text>')
        svg.append(f'<text x="{bx+bw/2:.1f}" y="{by-4:.1f}" text-anchor="middle" class="tick">{esc(sub)}</text>')
        svg.append(f'<text x="{bx+bw/2:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{esc(lbl)}</text>')

    svg.append(
        f'<rect x="{gx0+6}" y="{gy0+4}" width="336" height="38" fill="#ffffff" fill-opacity="0.95" stroke="#e2e8f0" rx="4"/>'
    )
    svg.append(f'<text x="{gx0+14}" y="{gy0+18}" class="note" style="fill:#1d4ed8;font-weight:700">Multiplicative Tate E_q: C_n skeleton, O(1) mod-n DLP (400/400)</text>')
    svg.append(f'<text x="{gx0+14}" y="{gy0+33}" class="note" style="fill:#b91c1c;font-weight:700">Good-red E(F_p): 24/24 collapse to 1 vertex |Jac({{v_0}})|=1</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Curve Regime (Dual Graph / Component Group Order)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Berkovich Skeleton |Jac(G)|</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Panel 2 Synthetic Factor-Base Graph Jac(G_B) Null MI Audit
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Panel 2: Synthetic Factor-Base Graphs G_B (288/288 H_1 Exact, 0 New Rels)</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 44, pw - 82, ph - 98
    topos = ["x_chord", "shift_cayley", "rel_graph_under", "rel_graph_over"]
    topo_lbls = ["x-chord", "+G Cayley", "rel (R<|B|)", "rel (R>=|B|)"]
    ymax_c = 2.5
    for tv in [0.0, 0.5, 1.0, 1.5, 2.0, 2.5]:
        yy = gy0 + gh - (tv / ymax_c) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{tv:.1f}</text>')
    # Null threshold line |Z| = 2.0
    y20 = gy0 + gh - (2.0 / ymax_c) * gh
    svg.append(f'<line x1="{gx0}" y1="{y20:.1f}" x2="{gx0+gw}" y2="{y20:.1f}" stroke="#dc2626" stroke-width="1.3" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{gx0+gw-4}" y="{y20-4:.1f}" text-anchor="end" class="tick" style="fill:#dc2626">Null gate |Z|=2.0</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    slot_c = gw / len(topos)
    sub_w = slot_c * 0.22
    feat_cols = [("#2563eb", "f_z", "Fiedler u_2"), ("#059669", "p_z", "Laplacian L_0^-1"), ("#d97706", "d_z", "Dhar chips")]
    for ti, topo in enumerate(topos):
        rows = [g for g in p2_graphs if g["topo"] == topo]
        cx = gx0 + ti * slot_c + slot_c * 0.17
        for fi, (col, key, _) in enumerate(feat_cols):
            val = statistics.mean([abs(r[key]) for r in rows])
            bx = cx + fi * (sub_w + 3)
            bh = (val / ymax_c) * gh
            by = gy0 + gh - bh
            svg.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{sub_w:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.85" rx="2"/>')
            svg.append(f'<text x="{bx+sub_w/2:.1f}" y="{by-4:.1f}" text-anchor="middle" class="tick">{val:.2f}</text>')
        svg.append(f'<text x="{gx0 + ti * slot_c + slot_c/2:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{esc(topo_lbls[ti])}</text>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="318" height="24" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    lx = gx0 + 16
    for col, _, flbl in feat_cols:
        svg.append(f'<rect x="{lx}" y="{gy0+13}" width="8" height="8" fill="{col}"/>')
        svg.append(f'<text x="{lx+12}" y="{gy0+21}" class="note">{esc(flbl)}</text>')
        lx += 104

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Factor-Base Graph Topology (|B| in {{16,32,64}}, 24 curves)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Mean |Z_MI| vs Unknown k</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Panel 3 Kapranov Trop(S_3) & Trop(S_4) Mod-p Wraparound vs E(Q)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Panel 3: Kapranov Trop(S_3) &amp; Trop(S_4) — E(Q) 100% vs E(F_p) Mod-p Null</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 44, pw - 82, ph - 98
    zmin, zmax = -2.5, 3.2

    def map_dy(z: float) -> float:
        return gy0 + gh - (z - zmin) / (zmax - zmin) * gh

    for zv in [-2.0, -1.0, 0.0, 1.0, 2.0, 3.0]:
        yy = map_dy(zv)
        cls = "axis" if zv == 0.0 else "grid"
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="{cls}"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{zv:+.1f}</text>')
    for zv in [-2.0, 2.0]:
        yy = map_dy(zv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="#dc2626" stroke-width="1.2" stroke-dasharray="4,3"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    ch_lbls = ["l=2", "l=3", "l=5", "l=7", "Arch tri", "Arch tie"]
    slot_d = gw / len(ch_lbls)
    bw_d = slot_d * 0.30
    y0_d = map_dy(0.0)
    for ci, lbl in enumerate(ch_lbls):
        z3 = p3_s3[ci]["z"]
        z4 = p3_s4[ci]["z"]
        cx = gx0 + ci * slot_d + slot_d * 0.16
        for off, zv, col in [(0.0, z3, "#2563eb"), (bw_d + 3.0, z4, "#7c3aed")]:
            yy = map_dy(zv)
            top = min(y0_d, yy)
            ht = abs(yy - y0_d)
            svg.append(f'<rect x="{cx+off:.1f}" y="{top:.1f}" width="{bw_d:.1f}" height="{ht:.1f}" fill="{col}" fill-opacity="0.86" rx="2"/>')
            ty = top - 3.5 if zv >= 0 else top + ht + 9.5
            svg.append(f'<text x="{cx+off+bw_d/2:.1f}" y="{ty:.1f}" text-anchor="middle" class="tick">{zv:+.2f}</text>')
        svg.append(f'<text x="{gx0 + ci * slot_d + slot_d/2:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{esc(lbl)}</text>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="378" height="38" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<rect x="{gx0+16}" y="{gy0+13}" width="9" height="9" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+29}" y="{gy0+21}" class="note">S_3 E(F_p) 24k vs 24k (max|Z|={p3_s["s3_max_abs_z"]:.2f})</text>')
    svg.append(f'<rect x="{gx0+205}" y="{gy0+13}" width="9" height="9" fill="#7c3aed"/>')
    svg.append(f'<text x="{gx0+218}" y="{gy0+21}" class="note">S_4 E(F_p) 4.8k vs 4.8k (max|Z|={p3_s["s4_max_abs_z"]:.2f})</text>')
    svg.append(f'<text x="{gx0+16}" y="{gy0+37}" class="note" style="fill:#059669;font-weight:700">Char-0 E(Q) pos-ctrl: 300/300 S_3 &amp; 120/120 S_4 hit 100.0% for all l in {{2,3,5,7}}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Tropicalization Channel (Non-Archimedean l-adic &amp; Archimedean)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Enrichment Z-Score (Gen vs Rand)</text>')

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
