#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-hgj-representation-schroeppel-shamir/results.json.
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
            / "20261225-prime-hgj-representation-schroeppel-shamir"
            / "results.json"
        ).read_text()
    )

    p1a_rows = data["panel1a_rows"]
    p1a_sum = data["panel1a_summary"]
    p1b_rows = data["panel1b_rows"]
    p1b_sum = data["panel1b_summary"]
    p2a_sum = data["panel2a_summary"]
    p3_rows = data["panel3_rows"]
    p3_sum = data["panel3_summary"]

    W, H = 1140, 780
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.8px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #475569; }
  .ptitle { font-size: 11.8px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.0px; fill: #475569; }
  .lbl { font-size: 9.5px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="22" y="27" class="title">Wave 68C: HGJ Representation Technique, Wagner 4-List, &amp; Schroeppel-Shamir vs Cold Prime-Order E(F_p)</text>'
    )
    svg.append(
        '<text x="22" y="44" class="subtitle">'
        'PRIME-HGJ-REPRESENTATION-SCHROEPPEL-SHAMIR-20261225 | P1: 126/126 mod-sum + 60/60 low-HW E(F_p) | '
        'P2: 49,152 4-tuples (24 curves) + 254,432 NAFs | P3: 288/288 SS/BSGS/Rho | 96 Lean 4 thms (0 sorry) [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 540, 342),
        (580, 56, 540, 342),
        (20, 416, 540, 344),
        (580, 416, 540, 344),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def poly_path(pts, color, width="1.9", dash=""):
        d = " ".join(
            f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts)
        )
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(
            f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{da}/>'
        )

    # =========================================================================
    # PANEL A: Positive Controls (P1A Subset-Sum + P1B Low-HW E(F_p))
    # =========================================================================
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">A. Positive Controls: HGJ/Wagner Subset-Sum &amp; Low-HW E(F_p) Beat 2^(b/2)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 38, pw - 76, ph - 92
    xmin, xmax = 15.2, 32.8
    ymin, ymax = 3.5, 17.5

    def map_a(lx: float, ly: float):
        xx = gx0 + (lx - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (ly - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [4, 6, 8, 10, 12, 14, 16]:
        _, yy = map_a(16, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [16, 20, 24, 28, 32]:
        xx, _ = map_a(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # P1A bit means (16..28b)
    for key, col, dash in [
        ("mitm_ops", "#dc2626", "4,3"),
        ("hgj_ops", "#059669", ""),
        ("wagner_ops", "#0284c7", ""),
    ]:
        pts = []
        for b in sorted(set(r["bits"] for r in p1a_rows)):
            sub = [r[key] for r in p1a_rows if r["bits"] == b]
            pts.append(map_a(b, math.log2(sum(sub) / len(sub))))
        poly_path(pts, col, "2.0", dash)
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.0" fill="{col}"/>')

    # P1B bit means (16..32b)
    for key, col, dash in [
        ("rho_gops", "#7c3aed", "4,3"),
        ("h4_bal_gops", "#ea580c", ""),
        ("h2_gops", "#d97706", "2,2"),
    ]:
        pts = []
        for b in sorted(set(r["bits"] for r in p1b_rows)):
            sub = [r[key] for r in p1b_rows if r["bits"] == b]
            pts.append(map_a(b, math.log2(sum(sub) / len(sub))))
        poly_path(pts, col, "2.0", dash)
        for x, y in pts:
            svg.append(f'<rect x="{x-2.8:.1f}" y="{y-2.8:.1f}" width="5.6" height="5.6" fill="{col}"/>')

    # Legend A
    lx, ly = gx0 + 8, gy0 + 10
    leg_a = [
        ("#dc2626", f"P1A MITM-2 (slope {p1a_sum['mitm_ops_ols']['slope']:.3f})"),
        ("#059669", f"P1A HGJ-4 (slope {p1a_sum['hgj_ops_ols']['slope']:.3f}, {p1a_sum['bits_28_hgj_speedup_vs_mitm']:.1f}x @28b)"),
        ("#0284c7", f"P1A Wagner-4 (slope {p1a_sum['wagner_ops_ols']['slope']:.3f}, {p1a_sum['bits_28_wagner_speedup_vs_mitm']:.1f}x @28b)"),
        ("#7c3aed", f"P1B Rho W=16 (slope {p1b_sum['rho_gops_ols']['slope']:.3f})"),
        ("#ea580c", f"P1B Low-HW h=4 (slope {p1b_sum['h4_bal_gops_ols']['slope']:.3f}, {p1b_sum['bits_32_speedup_h4_bal_vs_rho']:.0f}x @32b)"),
        ("#d97706", f"P1B Low-HW h=2 (slope {p1b_sum['h2_gops_ols']['slope']:.3f}, {p1b_sum['bits_32_speedup_h2_vs_rho']:.0f}x @32b)"),
    ]
    svg.append(f'<rect x="{lx-4}" y="{ly-7}" width="248" height="82" fill="#ffffff" fill-opacity="0.90" stroke="#e2e8f0" rx="4"/>')
    for idx, (col, txt) in enumerate(leg_a):
        yy = ly + idx * 12.6
        svg.append(f'<line x1="{lx}" y1="{yy:.1f}" x2="{lx+14}" y2="{yy:.1f}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{lx+19}" y="{yy+3:.1f}" class="note">{esc(txt)}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Problem bit-length b (log2 operations / group ops vs b)</text>')

    # =========================================================================
    # PANEL B: Non-Homomorphic Intermediate-Bit Barrier (MI: Z/2^bZ vs E(F_p))
    # =========================================================================
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">B. Non-Homomorphic Intermediate-Bit Barrier (49,152 4-Tuples, 24 Curves)</text>'
    )
    gx0, gy0, gw, gh = px + 62, py + 42, pw - 84, ph - 96

    # Plot MI in bits for r in {2, 3, 4}: Z/2^bZ vs E(F_p) x_lsb, y_lsb, x_msb
    groups = [
        ("r = 2 (4 buckets)", 2),
        ("r = 3 (8 buckets)", 3),
        ("r = 4 (16 buckets)", 4),
    ]
    ymax_b = 4.4

    def map_b_y(v: float) -> float:
        return gy0 + gh - (v / ymax_b) * gh

    for yv in [0, 1, 2, 3, 4]:
        yy = map_b_y(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}.0 b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    gw_slot = gw / len(groups)
    bw = 26.0
    for gi, (glabel, rb) in enumerate(groups):
        cx = gx0 + gi * gw_slot + gw_slot / 2.0
        cells_r = [c for c in p2a_sum["cells"] if c["r_bits"] == rb]
        zmod_mi = cells_r[0]["zmod_mi_bits"]
        ec_x = next(c for c in cells_r if c["filter"] == "x_lsb")
        ec_y = next(c for c in cells_r if c["filter"] == "y_lsb")
        ec_m = next(c for c in cells_r if c["filter"] == "x_msb")

        bars = [
            (zmod_mi, "#059669", f"{zmod_mi:.2f}b"),
            (ec_x["ec_mi_corrected_bits"], "#dc2626", f"{ec_x['ec_mi_corrected_bits']:.4f}"),
            (ec_y["ec_mi_corrected_bits"], "#ea580c", f"{ec_y['ec_mi_corrected_bits']:.4f}"),
            (ec_m["ec_mi_corrected_bits"], "#2563eb", f"{ec_m['ec_mi_corrected_bits']:.4f}"),
        ]
        start_x = cx - 2 * bw - 4.5
        for bi, (val, col, txt) in enumerate(bars):
            bx = start_x + bi * (bw + 3)
            by = map_b_y(val)
            bh_val = max(2.5, (gy0 + gh) - by)
            svg.append(
                f'<rect x="{bx:.1f}" y="{gy0+gh-bh_val:.1f}" width="{bw:.1f}" height="{bh_val:.1f}" fill="{col}" fill-opacity="0.88" rx="2"/>'
            )
            if bi == 0:
                svg.append(
                    f'<text x="{bx+bw/2:.1f}" y="{gy0+gh-bh_val-4:.1f}" text-anchor="middle" class="note" style="font-weight:700">{txt}</text>'
                )
        svg.append(
            f'<text x="{cx+16:.1f}" y="{gy0+gh-10:.1f}" text-anchor="middle" class="note" style="fill:#dc2626;font-weight:600">E(F_p) MI ~ 0.000b</text>'
        )
        svg.append(
            f'<text x="{cx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick">{glabel}</text>'
        )

    svg.append(
        f'<rect x="{gx0+10}" y="{gy0+6}" width="268" height="58" fill="#ffffff" fill-opacity="0.92" stroke="#e2e8f0" rx="4"/>'
    )
    svg.append(f'<rect x="{gx0+18}" y="{gy0+14}" width="10" height="10" fill="#059669"/>')
    svg.append(f'<text x="{gx0+33}" y="{gy0+22}" class="note">Z/2^b Z additive control (100.0% hits, 2^r-fold win)</text>')
    svg.append(f'<rect x="{gx0+18}" y="{gy0+30}" width="10" height="10" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+33}" y="{gy0+38}" class="note">E(F_p) x_lsb / y_lsb / x_msb (max |Z| = {p2a_sum["max_abs_z_ec"]:.2f})</text>')
    svg.append(f'<text x="{gx0+18}" y="{gy0+54}" class="note" style="font-weight:600">legendre_parity (r=2): Z={next(c["ec_z_score"] for c in p2a_sum["cells"] if c["filter"]=="legendre_parity"):+.2f}, MI=0.0003b</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Intermediate filter width r (Mutual Information I(f(P1+P2); f(P3+P4)) in bits)</text>')

    # =========================================================================
    # PANEL C: Panel 3 Peak RAM Scaling (12..20b) — O(N^(1/4)) RAM Compression
    # =========================================================================
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">C. Panel 3 Peak RAM Scaling (12..20b): Schroeppel-Shamir Cuts RAM to O(N^(1/4))</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 38, pw - 78, ph - 92
    xmin_c, xmax_c = 11.6, 20.4
    ymin_c, ymax_c = 8.0, 15.2

    def map_c(lx: float, ly: float):
        xx = gx0 + (lx - xmin_c) / (xmax_c - xmin_c) * gw
        yy = gy0 + gh - (ly - ymin_c) / (ymax_c - ymin_c) * gh
        return xx, yy

    for yv in [8, 9, 10, 11, 12, 13, 14, 15]:
        _, yy = map_c(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        lbl_b = f"{(1<<yv)}B" if yv < 10 else f"{(1<<(yv-10))}K"
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{lbl_b}</text>')
    for xv in [12, 14, 16, 18, 20]:
        xx, _ = map_c(xv, ymin_c)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    for key, col, dash in [
        ("bsgs_ram_bytes", "#2563eb", ""),
        ("ss_zmod_ram_bytes", "#d97706", "4,3"),
        ("ss_ec_ram_bytes", "#dc2626", ""),
        ("rho_ram_bytes", "#059669", ""),
    ]:
        pts = []
        for b in sorted(set(r["bits"] for r in p3_rows)):
            sub = [r[key] for r in p3_rows if r["bits"] == b]
            pts.append(map_c(b, math.log2(sum(sub) / len(sub))))
        poly_path(pts, col, "2.1", dash)
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.0" fill="{col}"/>')

    lx, ly = gx0 + 8, gy0 + 10
    leg_c = [
        ("#2563eb", f"2-list BSGS RAM (slope {p3_sum['bsgs_ram_ols']['slope']:.3f}, 20.4 KB @20b)"),
        ("#d97706", f"4-list SS Z/NZ min-heap RAM (slope {p3_sum['ss_zmod_ram_ols']['slope']:.3f}, 4.3 KB)"),
        ("#dc2626", f"4-list SS E(F_p) bucket RAM (slope {p3_sum['ss_ec_ram_ols']['slope']:.3f}, 3.8 KB)"),
        ("#059669", f"O(1)-RAM W=16 Pollard rho (slope 0.000, {p3_sum['max_rho_ram_bytes']} B)"),
    ]
    svg.append(f'<rect x="{lx-4}" y="{ly-7}" width="268" height="58" fill="#ffffff" fill-opacity="0.92" stroke="#e2e8f0" rx="4"/>')
    for idx, (col, txt) in enumerate(leg_c):
        yy = ly + idx * 13.0
        svg.append(f'<line x1="{lx}" y1="{yy:.1f}" x2="{lx+14}" y2="{yy:.1f}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{lx+19}" y="{yy+3:.1f}" class="note">{esc(txt)}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Curve bit-length b (Peak working-set RAM in bytes, log2 scale)</text>')

    # =========================================================================
    # PANEL D: Panel 3 Total Ops Scaling (12..20b) — Locked >= Omega(sqrt(N))
    # =========================================================================
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">D. Panel 3 Total Ops Scaling (12..20b): Schroeppel-Shamir Never Breaks sqrt(N)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 38, pw - 78, ph - 92
    ymin_d, ymax_d = 5.5, 15.8

    def map_d(lx: float, ly: float):
        xx = gx0 + (lx - xmin_c) / (xmax_c - xmin_c) * gw
        yy = gy0 + gh - (ly - ymin_d) / (ymax_d - ymin_d) * gh
        return xx, yy

    for yv in [6, 8, 10, 12, 14]:
        _, yy = map_d(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 14, 16, 18, 20]:
        xx, _ = map_d(xv, ymin_d)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    for key, col, dash in [
        ("ss_ec_mean_gops", "#dc2626", ""),
        ("ss_zmod_mean_ops", "#d97706", "4,3"),
        ("rho_mean_gops", "#059669", ""),
        ("bsgs_mean_gops", "#2563eb", ""),
    ]:
        pts = []
        for b in sorted(set(r["bits"] for r in p3_rows)):
            sub = [r[key] for r in p3_rows if r["bits"] == b]
            pts.append(map_d(b, math.log2(sum(sub) / len(sub))))
        poly_path(pts, col, "2.1", dash)
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.0" fill="{col}"/>')

    lx, ly = gx0 + 8, gy0 + 10
    leg_d = [
        ("#dc2626", f"4-list SS E(F_p) gops (slope {p3_sum['ss_ec_gops_ols']['slope']:.3f}, 11.5x > rho @20b)"),
        ("#d97706", f"4-list SS Z/NZ min-heap ops (slope {p3_sum['ss_zmod_ops_ols']['slope']:.3f} >= 0.50)"),
        ("#059669", f"O(1)-RAM W=16 Pollard rho gops (slope {p3_sum['rho_gops_ols']['slope']:.3f})"),
        ("#2563eb", f"2-list BSGS gops (slope {p3_sum['bsgs_gops_ols']['slope']:.3f})"),
    ]
    svg.append(f'<rect x="{lx-4}" y="{ly-7}" width="276" height="58" fill="#ffffff" fill-opacity="0.92" stroke="#e2e8f0" rx="4"/>')
    for idx, (col, txt) in enumerate(leg_d):
        yy = ly + idx * 13.0
        svg.append(f'<line x1="{lx}" y1="{yy:.1f}" x2="{lx+14}" y2="{yy:.1f}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{lx+19}" y="{yy+3:.1f}" class="note">{esc(txt)}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Curve bit-length b (log2 group operations / heap ops, 72 targets/solver)</text>')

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
