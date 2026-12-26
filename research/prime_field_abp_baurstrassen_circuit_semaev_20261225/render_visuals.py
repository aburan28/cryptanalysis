#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-abp-baurstrassen-circuit-semaev/results.json.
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
    res_path = (
        repo_root
        / "benchmarks"
        / "20261225-prime-abp-baurstrassen-circuit-semaev"
        / "results.json"
    )
    data = json.loads(res_path.read_text())
    p1 = data["panel1"]
    p2 = data["panel2"]
    p3 = data["panel3"]

    W, H = 1120, 770
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.8px; font-weight: 700; }
  .subtitle { font-size: 9.0px; fill: #475569; }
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

    svg.append(
        '<text x="24" y="27" class="title">Wave 67B: Prime-Field E(F_p) Arithmetic Circuits, ABPs, Baur-Strassen AD &amp; Paterson-Stockmeyer Semaev Audit</text>'
    )
    svg.append(
        '<text x="24" y="44" class="subtitle">'
        'PRIME-ABP-BAURSTRASSEN-CIRCUIT-SEMAEV-20261225 | P1: O(log k) psi_k + Baur-Strassen (&lt;=2.57x) + Smart rk=2 | '
        'P2: 100% Nisan/Phi_B/ADE | P3: 192/192 solves + 90 Lean 4 thms (0 sorry) [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 530, 336),
        (570, 56, 530, 336),
        (20, 412, 530, 338),
        (570, 412, 530, 338),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def poly_path(pts, color, width="2.0", dash=""):
        d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{da}/>')

    # =========================================================================
    # PANEL A: O(log k) psi_k SLP Size vs Exponential Polynomial Degree
    # =========================================================================
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">A. Positive Control: O(log k) psi_k SLP vs Exponential Degree (k up to 2^20)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 80, ph - 88
    xmin, xmax = 1.0, 21.0
    ymin, ymax = 0.0, 40.0

    def map_a(lx: float, ly: float):
        return (
            gx0 + (lx - xmin) / (xmax - xmin) * gw,
            gy0 + gh - (ly - ymin) / (ymax - ymin) * gh,
        )

    for yv in [0, 10, 20, 30, 40]:
        _, yy = map_a(1.0, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [2, 6, 10, 14, 18, 20]:
        xx, _ = map_a(xv, 0.0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">2^{xv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    psi_rows = p1["psi_k_scaling_rows"]
    pts_deg, pts_fwd, pts_comb = [], [], []
    for r in psi_rows:
        lx = r["log2_k"]
        pts_deg.append(map_a(lx, math.log2(max(1, r["poly_deg"]))))
        pts_fwd.append(map_a(lx, math.log2(max(1, r["fwd_non_scalar_muls"]))))
        pts_comb.append(
            map_a(lx, math.log2(max(1, r["fwd_non_scalar_muls"] + r["rev_non_scalar_muls"])))
        )
    poly_path(pts_deg, "#dc2626", "2.2")
    poly_path(pts_fwd, "#2563eb", "2.2")
    poly_path(pts_comb, "#059669", "1.9", "5,3")
    for x, y in pts_deg:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="#dc2626"/>')
    for x, y in pts_fwd:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="#2563eb"/>')
    for x, y in pts_comb:
        svg.append(f'<rect x="{x-2.8:.1f}" y="{y-2.8:.1f}" width="5.6" height="5.6" fill="#059669"/>')

    # Legend A
    lx0, ly0 = gx0 + 10, gy0 + 10
    svg.append(f'<rect x="{lx0}" y="{ly0}" width="256" height="60" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<line x1="{lx0+8}" y1="{ly0+14}" x2="{lx0+26}" y2="{ly0+14}" stroke="#dc2626" stroke-width="2.2"/>')
    svg.append(f'<text x="{lx0+32}" y="{ly0+17}" class="note">deg(psi_k) = (k^2-1)/2 (5.5e11 at 2^20)</text>')
    svg.append(f'<line x1="{lx0+8}" y1="{ly0+31}" x2="{lx0+26}" y2="{ly0+31}" stroke="#2563eb" stroke-width="2.2"/>')
    svg.append(f'<text x="{lx0+32}" y="{ly0+34}" class="note">Forward SLP non-scalar muls (761 at 2^20)</text>')
    svg.append(f'<line x1="{lx0+8}" y1="{ly0+48}" x2="{lx0+26}" y2="{ly0+48}" stroke="#059669" stroke-width="1.9" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{lx0+32}" y="{ly0+51}" class="note">Baur-Strassen (f, f\') muls (&lt;=2.45x fwd)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Scalar k (log2 scale) — 120/120 psi_k + 4,800/4,800 S_3 exact</text>')

    # =========================================================================
    # PANEL B: Nisan-Wigderson Rank & Batch Semaev Phi_B Saturation (M = 128)
    # =========================================================================
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">B. Nisan F_p-Rank Audit (M=128) &amp; Batch Semaev Phi_B Saturation</text>'
    )
    gx0, gy0, gw, gh = px + 148, py + 42, pw - 196, ph - 88
    bars_b = [
        ("Additive (F_p, +)", 2.0, "#059669"),
        ("Mult F_p* Homomorph.", 2.0, "#059669"),
        ("Smart Anom. (#E=p)", 2.0, "#10b981"),
        ("Fixed-x3 S_3(x1,x2)", 3.0, "#0d9488"),
        ("Phi_B |B|=8 (ceil 17)", 17.0, "#2563eb"),
        ("Phi_B |B|=32 (ceil 65)", 65.0, "#1d4ed8"),
        ("Phi_B |B|=64 (ceil 128)", 128.0, "#1e3a8a"),
        ("Cold E(F_p) H_split", 128.0, "#dc2626"),
        ("Cold E(F_p) H_hankel", 128.0, "#dc2626"),
        ("Cold E(F_p) Z_B macro", 128.0, "#b91c1c"),
    ]
    for xv in [0, 32, 64, 96, 128]:
        xx = gx0 + xv / 128.0 * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bh = 16.5
    gap = gh / len(bars_b)
    for idx, (lbl, val, col) in enumerate(bars_b):
        yy = gy0 + idx * gap + (gap - bh) / 2.0
        bw = max(4.0, val / 128.0 * gw)
        svg.append(f'<text x="{gx0-7}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.88" rx="2.5"/>')
        svg.append(f'<text x="{gx0+bw+5:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="font-weight:600">{int(val)}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Exact F_p-rank (16 curves, 10..16b; ADE cold 25/25 vs ctrl 8-9)</text>')

    # =========================================================================
    # PANEL C: Paterson-Stockmeyer O(sqrt(d)) Non-Scalar Reduction on Phi_B
    # =========================================================================
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">C. Paterson-Stockmeyer O(sqrt(d)) Non-Scalar Evaluation of Batch Phi_B</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 80, ph - 88
    xmin_c, xmax_c = 2.6, 9.4
    ymin_c, ymax_c = 1.5, 9.6

    def map_c(lx: float, ly: float):
        return (
            gx0 + (lx - xmin_c) / (xmax_c - xmin_c) * gw,
            gy0 + gh - (ly - ymin_c) / (ymax_c - ymin_c) * gh,
        )

    for yv in [2, 4, 6, 8, 9]:
        _, yy = map_c(3.0, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{1<<yv}</text>')
    for xv in [3, 4, 5, 6, 7, 8, 9]:
        xx, _ = map_c(xv, 2.0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{1<<xv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    ps_rows = p3["ps_bench_rows"]
    pts_h, pts_tot, pts_ps = [], [], []
    for r in ps_rows:
        ld = math.log2(r["poly_deg"])
        pts_h.append(map_c(ld, math.log2(r["horner_non_scalar_muls"])))
        pts_tot.append(map_c(ld, math.log2(r["ps_total_muls"])))
        pts_ps.append(map_c(ld, math.log2(r["ps_non_scalar_muls"])))
    poly_path(pts_tot, "#94a3b8", "1.7", "4,3")
    poly_path(pts_h, "#dc2626", "2.2")
    poly_path(pts_ps, "#059669", "2.4")
    for x, y in pts_h:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="#dc2626"/>')
    for x, y in pts_ps:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.4" fill="#059669"/>')

    # Annotate 11.64x speedup at d=512
    x512, y512_h = pts_h[-1]
    _, y512_p = pts_ps[-1]
    svg.append(f'<line x1="{x512-10:.1f}" y1="{y512_h+4:.1f}" x2="{x512-10:.1f}" y2="{y512_p-4:.1f}" stroke="#059669" stroke-width="1.3" stroke-dasharray="2,2"/>')
    svg.append(f'<text x="{x512-16:.1f}" y="{(y512_h+y512_p)/2+20:.1f}" text-anchor="end" class="note" style="font-weight:700;fill:#047857">11.64x fewer non-scalar</text>')

    lx0, ly0 = gx0 + 10, gy0 + 10
    svg.append(f'<rect x="{lx0}" y="{ly0}" width="246" height="58" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<line x1="{lx0+8}" y1="{ly0+14}" x2="{lx0+26}" y2="{ly0+14}" stroke="#dc2626" stroke-width="2.2"/>')
    svg.append(f'<text x="{lx0+32}" y="{ly0+17}" class="note">Horner non-scalar muls (d = 512)</text>')
    svg.append(f'<line x1="{lx0+8}" y1="{ly0+31}" x2="{lx0+26}" y2="{ly0+31}" stroke="#94a3b8" stroke-width="1.7" stroke-dasharray="4,3"/>')
    svg.append(f'<text x="{lx0+32}" y="{ly0+34}" class="note">PS total muls (scalar + non-scalar = 534)</text>')
    svg.append(f'<line x1="{lx0+8}" y1="{ly0+48}" x2="{lx0+26}" y2="{ly0+48}" stroke="#059669" stroke-width="2.4"/>')
    svg.append(f'<text x="{lx0+32}" y="{ly0+51}" class="note">PS non-scalar muls (2 sqrt(d) = 44)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Batch Phi_B degree d = 2|B| (100% exact parity, 256/256 Hensel)</text>')

    # =========================================================================
    # PANEL D: Live 64/64 Cold E(F_p) Scaling — PS Batch Semaev vs Pollard Rho
    # =========================================================================
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">D. Live 64/64 Cold E(F_p) Solves (12..18b): PS Semaev vs Pollard Rho</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 80, ph - 88
    xmin_d, xmax_d = 10.8, 18.4
    ymin_d, ymax_d = 7.0, 21.5

    def map_d(lx: float, ly: float):
        return (
            gx0 + (lx - xmin_d) / (xmax_d - xmin_d) * gw,
            gy0 + gh - (ly - ymin_d) / (ymax_d - ymin_d) * gh,
        )

    for yv in [8, 11, 14, 17, 20]:
        _, yy = map_d(12.0, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 14, 16, 18]:
        xx, _ = map_d(xv, 8.0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">2^{xv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    c_rows = sorted(p3["curve_rows"], key=lambda r: r["n"])
    series_d = [
        ("n23_mean_ops30", "#dc2626", "", f'PS-Semaev N^(2/3) ops30 (slope {p3["ols_n23_ops30"]["slope"]:.3f}, 36.1x)'),
        ("n25_mean_ops30", "#ea580c", "", f'PS-Semaev N^(2/5) ops30 (slope {p3["ols_n25_ops30"]["slope"]:.3f}, 11.8x)'),
        ("n25_mean_opt_ns_la", "#7c3aed", "5,3", f'Optimistic PS+LA B^2+ns (slope {p3["ols_n25_opt_ns_la"]["slope"]:.3f} ~ 4/5)'),
        ("rho_mean_ops30", "#059669", "", f'Pollard rho W=16 ops30 (slope {p3["ols_rho_ops30"]["slope"]:.3f}, 896 B)'),
        ("n23_mean_opt_ns", "#2563eb", "3,3", f'Optimistic PS B+ns (slope {p3["ols_n23_opt_ns"]["slope"]:.3f})'),
    ]
    for key, col, dash, _ in series_d:
        pts = [map_d(math.log2(r["n"]), math.log2(r[key])) for r in c_rows]
        poly_path(pts, col, "1.9", dash)
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.6" fill="{col}"/>')

    lx0, ly0 = gx0 + 8, gy0 + 6
    svg.append(f'<rect x="{lx0}" y="{ly0}" width="292" height="86" fill="#ffffff" fill-opacity="0.93" stroke="#cbd5e1" rx="4"/>')
    for idx, (_, col, dash, lbl) in enumerate(series_d):
        yy = ly0 + 13 + idx * 15.5
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<line x1="{lx0+7}" y1="{yy:.1f}" x2="{lx0+24}" y2="{yy:.1f}" stroke="{col}" stroke-width="2.0"{da}/>')
        svg.append(f'<text x="{lx0+29}" y="{yy+3:.1f}" class="note">{esc(lbl)}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime group order N (log2 scale) — rho wins 16/16 curves</text>')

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
