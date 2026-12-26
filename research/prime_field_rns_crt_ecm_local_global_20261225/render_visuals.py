#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-rns-crt-ecm-local-global/results.json.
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
    res_path = repo_root / "benchmarks" / "20261225-prime-rns-crt-ecm-local-global" / "results.json"
    data = json.loads(res_path.read_text())

    p1_rows = data["panel1_rows"]
    p1_sum = data["panel1_summary"]
    p2_rows = data["panel2_rows"]
    p2_sum = data["panel2_summary"]
    p3_sum = data["panel3_summary"]
    p4_rows = data["panel4_rows"]
    p4_sum = data["panel4_summary"]

    W, H = 1120, 760
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16.0px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #475569; }
  .ptitle { font-size: 12.0px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.0px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.7px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    svg.append(
        '<text x="22" y="27" class="title">Wave 84B: RNS/CRT Ring Splitting &amp; Lenstra ECM vs Prime-Field E(F_p) Omega(sqrt(p)) Wall</text>'
    )
    svg.append(
        '<text x="22" y="44" class="subtitle">'
        'PRIME-CHINESE-REMAINDER-RNS-ECM-LOCAL-GLOBAL-EC-20261225 | P1: 24/24 ECM (24..44b) | '
        'P2: 24/24 E(Z/MZ) CRT-split (21..33b) | P3-P4: 28 E(F_p) curves, 112/112 RNS parity | '
        'P5: 173 Lean 4 theorems (0 sorry) [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 530, 328),
        (570, 56, 530, 328),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def poly_path(pts, color, width="2.0", dash=""):
        d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{da}/>')

    # -------------------------------------------------------------------------
    # PANEL A: Positive Control A — Lenstra ECM vs Odd Trial Division (24..44b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Pos. Control A: Lenstra ECM vs Trial Div. (24..44b Composites)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 80, ph - 88
    xmin, xmax = 23.0, 45.0
    ymin, ymax = 4.0, 21.5

    def map_a(lx: float, ly: float):
        return (
            gx0 + (lx - xmin) / (xmax - xmin) * gw,
            gy0 + gh - (ly - ymin) / (ymax - ymin) * gh,
        )

    for yv in [5, 8, 11, 14, 17, 20]:
        _, yy = map_a(24, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [24, 28, 32, 36, 40, 44]:
        xx, _ = map_a(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    ecm_ols = p1_sum["ecm_ops_ols"]
    td_ols = p1_sum["td_ops_ols"]
    poly_path(
        [map_a(23.5, ecm_ols["intercept"] + ecm_ols["slope"] * 23.5),
         map_a(44.5, ecm_ols["intercept"] + ecm_ols["slope"] * 44.5)],
        "#059669", "1.9", "5,3"
    )
    poly_path(
        [map_a(23.5, td_ols["intercept"] + td_ols["slope"] * 23.5),
         map_a(44.5, td_ols["intercept"] + td_ols["slope"] * 44.5)],
        "#dc2626", "1.9", "5,3"
    )
    for r in p1_rows:
        lm = math.log2(r["modulus"])
        x1, y1 = map_a(lm, math.log2(r["ecm_group_ops"]))
        x2, y2 = map_a(lm, math.log2(r["td_ops"]))
        svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="3.4" fill="#059669" fill-opacity="0.85"/>')
        svg.append(f'<rect x="{x2-2.8:.1f}" y="{y2-2.8:.1f}" width="5.6" height="5.6" fill="#dc2626" fill-opacity="0.82"/>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Composite modulus size log_2(M) [24..44 bits]</text>')
    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="224" height="48" fill="#ffffff" fill-opacity="0.93" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+20}" r="3.5" fill="#059669"/>')
    svg.append(f'<text x="{gx0+27}" y="{gy0+23}" class="note">Lenstra ECM: slope {ecm_ols["slope"]:.4f} (bal {p1_sum["balanced_ecm_ops_ols"]["slope"]:.4f})</text>')
    svg.append(f'<rect x="{gx0+15}" y="{gy0+32}" width="6" height="6" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+27}" y="{gy0+39}" class="note">Trial Div: slope {td_ols["slope"]:.4f} (44b: {p1_sum["mean_44b_td_over_ecm_ops"]:.0f}x slower)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Positive Control B — Multi-Prime E(Z/MZ) CRT-Split vs Unsplit Rho
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Pos. Control B: E(Z/MZ) CRT-Split vs Unsplit Rho (21..33b)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 80, ph - 88
    xmin, xmax = 19.0, 32.5
    ymin, ymax = 4.0, 18.0

    def map_b(lx: float, ly: float):
        return (
            gx0 + (lx - xmin) / (xmax - xmin) * gw,
            gy0 + gh - (ly - ymin) / (ymax - ymin) * gh,
        )

    for yv in [4, 6, 8, 10, 12, 14, 16, 18]:
        _, yy = map_b(20, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [20, 23, 26, 29, 32]:
        xx, _ = map_b(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    crt_ols = p2_sum["crt_ops_ols"]
    uns_ols = p2_sum["unsplit_ops_ols"]
    poly_path(
        [map_b(19.5, crt_ols["intercept"] + crt_ols["slope"] * 19.5),
         map_b(31.8, crt_ols["intercept"] + crt_ols["slope"] * 31.8)],
        "#0284c7", "1.9", "5,3"
    )
    poly_path(
        [map_b(19.5, uns_ols["intercept"] + uns_ols["slope"] * 19.5),
         map_b(31.8, uns_ols["intercept"] + uns_ols["slope"] * 31.8)],
        "#dc2626", "1.9", "5,3"
    )
    for r in p2_rows:
        x1, y1 = map_b(r["m_bits"], math.log2(r["crt_group_ops"]))
        x2, y2 = map_b(r["m_bits"], math.log2(r["unsplit_group_ops"]))
        svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="3.4" fill="#0284c7" fill-opacity="0.88"/>')
        svg.append(f'<rect x="{x2-2.8:.1f}" y="{y2-2.8:.1f}" width="5.6" height="5.6" fill="#dc2626" fill-opacity="0.82"/>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">3-Prime composite log_2(M = q1*q2*q3) [24/24 verified]</text>')
    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="238" height="48" fill="#ffffff" fill-opacity="0.93" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+20}" r="3.5" fill="#0284c7"/>')
    svg.append(f'<text x="{gx0+27}" y="{gy0+23}" class="note">CRT-Split Rho: slope {crt_ols["slope"]:.4f} (~1/6 = 0.167)</text>')
    svg.append(f'<rect x="{gx0+15}" y="{gy0+32}" width="6" height="6" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+27}" y="{gy0+39}" class="note">Unsplit E(Z/MZ): slope {uns_ols["slope"]:.4f} (up to {p2_sum["max_speedup_ops"]:.0f}x)</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Cold Prime-Field E(F_p) Rigidity & Auxiliary-Modulus Non-Commutativity
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Prime-Field E(F_p) Rigidity &amp; Aux-Modulus q != p Wall (28 Curves)</text>'
    )
    gx0, gy0, gw, gh = px + 148, py + 44, pw - 196, ph - 92
    bars_c = [
        ("P1 Composite ECM", 100.0, "#059669", "24/24 factored"),
        ("P3A Prime F_p ECM", 0.0, "#dc2626", f"0/{p3_sum['total_ecm_sweep_group_ops']:,} splits"),
        ("P3B Naive mod q Fail", p3_sum["naive_violation_rate"] * 100.0, "#d97706", f"{p3_sum['naive_violation_rate']*100:.2f}% (th. {p3_sum['theoretical_naive_violation_rate']*100:.2f}%)"),
        ("P3B CRT Lift AUC", p3_sum["auc_half_split"] * 100.0, "#2563eb", f"AUC {p3_sum['auc_half_split']:.4f} (null 0.50)"),
        ("P3B CRT Lift Recovery", 0.0, "#7c3aed", "0/28 recovered (MI_bc=0)"),
    ]
    for xv in [0, 25, 50, 75, 100]:
        xx = gx0 + (xv / 100.0) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}%</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bh = 25.0
    gap = gh / len(bars_c)
    for idx, (lbl, pct, col, ann) in enumerate(bars_c):
        yy = gy0 + idx * gap + (gap - bh) / 2.0
        bw = max(3.0, (pct / 100.0) * gw)
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.86" rx="3"/>')
        tx = gx0 + bw + 6.0 if pct < 65 else gx0 + 8.0
        tcol = "#334155" if pct < 65 else "#ffffff"
        svg.append(f'<text x="{tx:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="font-weight:600;fill:{tcol}">{esc(ann)}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Zero-divisor split rate, curve failure rate, and local-global AUC</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Panel 4 — Native F_p vs 4-Prime Garner RNS W=16 Rho (12..18b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Panel 4: Native F_p vs 4-Prime RNS Rho (112/112 Verified)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 42, pw - 80, ph - 90
    xmin, xmax = 11.4, 18.6
    ymin, ymax = 5.0, 17.5

    def map_d(lx: float, ly: float):
        return (
            gx0 + (lx - xmin) / (xmax - xmin) * gw,
            gy0 + gh - (ly - ymin) / (ymax - ymin) * gh,
        )

    for yv in [6, 8, 10, 12, 14, 16]:
        _, yy = map_d(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_d(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    pts_gops = []
    pts_fp_fmul = []
    pts_rns_fmul = []
    for b in range(12, 19):
        rs = [r for r in p4_rows if r["bits"] == b]
        pts_gops.append(map_d(b, math.log2(statistics.mean(r["mean_fp_group_ops"] for r in rs))))
        pts_fp_fmul.append(map_d(b, math.log2(statistics.mean(r["mean_fp_fmul"] for r in rs))))
        pts_rns_fmul.append(map_d(b, math.log2(statistics.mean(r["mean_rns_fmul"] for r in rs))))

    poly_path(pts_rns_fmul, "#dc2626", "2.2")
    poly_path(pts_fp_fmul, "#2563eb", "2.2")
    poly_path(pts_gops, "#059669", "2.2", "4,3")
    for x, y in pts_rns_fmul:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.5" fill="#dc2626"/>')
    for x, y in pts_fp_fmul:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.5" fill="#2563eb"/>')
    for x, y in pts_gops:
        svg.append(f'<rect x="{x-3.0:.1f}" y="{y-3.0:.1f}" width="6.0" height="6.0" fill="#059669"/>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Cold prime-order E(F_p) bit length (1.0000x group-op parity)</text>')
    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="268" height="62" fill="#ffffff" fill-opacity="0.93" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+20}" r="3.5" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+27}" y="{gy0+23}" class="note">RNS fmul ({p4_sum["global_fmul_overhead_ratio"]:.2f}x native, wall {p4_sum["global_wall_overhead_ratio"]:.2f}x)</text>')
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+36}" r="3.5" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+27}" y="{gy0+39}" class="note">Native F_p fmul (slope {p4_sum["fp_ops_ols"]["slope"]:.4f})</text>')
    svg.append(f'<rect x="{gx0+15}" y="{gy0+49}" width="6" height="6" fill="#059669"/>')
    svg.append(f'<text x="{gx0+27}" y="{gy0+55}" class="note">Group ops: 1.0000x exact parity (112/112)</text>')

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
