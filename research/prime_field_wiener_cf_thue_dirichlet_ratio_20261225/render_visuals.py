#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-wiener-cf-thue-dirichlet-ratio/results.json.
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
        / "20261225-prime-wiener-cf-thue-dirichlet-ratio"
        / "results.json"
    )
    data = json.loads(res_path.read_text())

    p1 = data["panel1_summary"]
    p2 = data["panel2_summary"]
    p3 = data["panel3_summary"]
    p4 = data["panel4_summary"]

    W, H = 1120, 760
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.6px; font-weight: 700; }
  .subtitle { font-size: 9.5px; fill: #475569; }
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
        '<text x="22" y="27" class="title">Wave 93B: Wiener CF &amp; Small-Rational EC Breaks vs Cold E(F_p) Thue-Dirichlet Farey Wall</text>'
    )
    svg.append(
        '<text x="22" y="44" class="subtitle">'
        'PRIME-WIENER-CONTINUED-FRACTION-THUE-DIRICHLET-RATIO-EC-20261225 | P1: 24/24 Wiener RSA (0/24 cliff) | '
        'P2: 96/96 Small-Rat EC O(N^{1/4}) | P3-P4: 28,000 cold keys &amp; 112/112 rho | '
        'P5: 227 Lean 4 theorems (0 sorry) [pcc:unverified]</text>'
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
        d = " ".join(
            f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts)
        )
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(
            f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{da}/>'
        )

    # -------------------------------------------------------------------------
    # PANEL A: Positive Control A — Wiener O(log M) CF vs Odd Trial Factoring (24..60b)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Pos. Control A: Wiener CF vs Trial Div. (24..60b RSA)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 80, ph - 88
    xmin, xmax = 22.0, 62.0
    ymin, ymax = 0.0, 31.0

    def map_a(lx: float, ly: float):
        return (
            gx0 + (lx - xmin) / (xmax - xmin) * gw,
            gy0 + gh - (ly - ymin) / (ymax - ymin) * gh,
        )

    for yv in [0, 5, 10, 15, 20, 25, 30]:
        _, yy = map_a(24, yv)
        svg.append(
            f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>'
        )
        svg.append(
            f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>'
        )
    for xv in [24, 32, 40, 48, 56, 60]:
        xx, _ = map_a(xv, ymin)
        svg.append(
            f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>'
        )
        svg.append(
            f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>'
        )
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(
        f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>'
    )

    cf_ols = p1["wiener_cf_steps_ols"]
    td_ols = p1["td_steps_ols"]
    poly_path(
        [
            map_a(23.0, cf_ols["intercept"] + cf_ols["slope"] * 23.0),
            map_a(60.5, cf_ols["intercept"] + cf_ols["slope"] * 60.5),
        ],
        "#059669",
        "1.9",
        "5,3",
    )
    poly_path(
        [
            map_a(23.0, td_ols["intercept"] + td_ols["slope"] * 23.0),
            map_a(60.5, td_ols["intercept"] + td_ols["slope"] * 60.5),
        ],
        "#dc2626",
        "1.9",
        "5,3",
    )
    for r in p1["rows"]:
        lm = math.log2(r["m"])
        x1, y1 = map_a(lm, math.log2(max(1, r["wiener_cf_steps"])))
        x2, y2 = map_a(lm, math.log2(max(1, r["td_steps"])))
        svg.append(
            f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="3.4" fill="#059669" fill-opacity="0.88"/>'
        )
        svg.append(
            f'<rect x="{x2-2.7:.1f}" y="{y2-2.7:.1f}" width="5.4" height="5.4" fill="#dc2626" fill-opacity="0.82"/>'
        )

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Balanced RSA modulus log_2(M) [24/24 small-d; 0/24 cliff]</text>'
    )
    svg.append(
        f'<rect x="{gx0+8}" y="{gy0+6}" width="256" height="48" fill="#ffffff" fill-opacity="0.93" stroke="#cbd5e1" rx="4"/>'
    )
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+20}" r="3.5" fill="#059669"/>')
    svg.append(
        f'<text x="{gx0+27}" y="{gy0+23}" class="note">Wiener CF: slope {cf_ols["slope"]:.4f} (O(log M), 24/24)</text>'
    )
    svg.append(f'<rect x="{gx0+15}" y="{gy0+32}" width="6" height="6" fill="#dc2626"/>')
    svg.append(
        f'<text x="{gx0+27}" y="{gy0+39}" class="note">Trial Div: slope {td_ols["slope"]:.4f} (60b: {p1["mean_60b_speedup"]/1e6:.1f}Mx slower)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL B: Positive Control B — Small-Rational EC O(N^{1/4}) vs W=16 Neg Rho
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Pos. Control B: Small-Rational EC BSGS vs Rho (12..22b)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 80, ph - 88
    xmin, xmax = 11.2, 22.8
    ymin, ymax = 2.0, 15.0

    def map_b(lx: float, ly: float):
        return (
            gx0 + (lx - xmin) / (xmax - xmin) * gw,
            gy0 + gh - (ly - ymin) / (ymax - ymin) * gh,
        )

    for yv in [2, 4, 6, 8, 10, 12, 14]:
        _, yy = map_b(12, yv)
        svg.append(
            f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>'
        )
        svg.append(
            f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>'
        )
    for xv in [12, 14, 16, 18, 20, 22]:
        xx, _ = map_b(xv, ymin)
        svg.append(
            f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>'
        )
        svg.append(
            f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>'
        )
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(
        f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>'
    )

    pts_bsgs = []
    pts_rho = []
    for t in p2["tiers"]:
        pts_bsgs.append(map_b(t["bits"], math.log2(t["mean_bsgs_ops"])))
        pts_rho.append(map_b(t["bits"], math.log2(t["mean_rho_ops"])))
    poly_path(pts_rho, "#dc2626", "2.1")
    poly_path(pts_bsgs, "#0284c7", "2.1")
    for x, y in pts_rho:
        svg.append(f'<rect x="{x-3.0:.1f}" y="{y-3.0:.1f}" width="6.0" height="6.0" fill="#dc2626"/>')
    for x, y in pts_bsgs:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.8" fill="#0284c7"/>')

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime-order E(F_p) bits [96/96 faulty rational targets]</text>'
    )
    svg.append(
        f'<rect x="{gx0+8}" y="{gy0+6}" width="256" height="48" fill="#ffffff" fill-opacity="0.93" stroke="#cbd5e1" rx="4"/>'
    )
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+20}" r="3.5" fill="#0284c7"/>')
    svg.append(
        f'<text x="{gx0+27}" y="{gy0+23}" class="note">Rational BSGS: slope {p2["bsgs_ops_ols"]["slope"]:.4f} (~0.25, 96/96)</text>'
    )
    svg.append(f'<rect x="{gx0+15}" y="{gy0+32}" width="6" height="6" fill="#dc2626"/>')
    svg.append(
        f'<text x="{gx0+27}" y="{gy0+39}" class="note">W=16 Neg Rho: slope {p2["rho_ops_ols"]["slope"]:.4f} (22b: {p2["speedup_22b_mean"]:.1f}x slower)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL C: Cold E(F_p) Thue-Dirichlet Farey Collapse O(N^{-1/2}) (28,000 Keys)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Cold E(F_p) N^{{1/4}} Farey-Box Collapse O(N^{{-1/2}}) (28k Keys)</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 42, pw - 82, ph - 90
    xmin, xmax = 11.4, 18.6
    ymin, ymax = -9.5, -5.0

    def map_c(lx: float, ly: float):
        return (
            gx0 + (lx - xmin) / (xmax - xmin) * gw,
            gy0 + gh - (ly - ymin) / (ymax - ymin) * gh,
        )

    for yv in [-9, -8, -7, -6, -5]:
        _, yy = map_c(12, yv)
        svg.append(
            f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>'
        )
        svg.append(
            f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>'
        )
    for xv in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_c(xv, ymin)
        svg.append(
            f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>'
        )
        svg.append(
            f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>'
        )
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(
        f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>'
    )

    pts_emp = []
    pts_theo = []
    for t in p3["tiers"]:
        pts_emp.append(map_c(t["bits"], math.log2(max(1e-6, t["n14_box_rate"]))))
        pts_theo.append(map_c(t["bits"], math.log2(t["theoretical_farey_n14_rate"])))
    poly_path(pts_theo, "#64748b", "2.0", "5,3")
    poly_path(pts_emp, "#7c3aed", "2.2")
    for x, y in pts_emp:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.8" fill="#7c3aed"/>')

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Cold curve bit length [Thue bound 28,000/28,000; 18b rate 0.275%]</text>'
    )
    svg.append(
        f'<rect x="{gx0+146}" y="{gy0+6}" width="234" height="58" fill="#ffffff" fill-opacity="0.94" stroke="#cbd5e1" rx="4"/>'
    )
    svg.append(f'<circle cx="{gx0+156}" cy="{gy0+20}" r="3.5" fill="#7c3aed"/>')
    svg.append(
        f'<text x="{gx0+165}" y="{gy0+23}" class="note">Empirical N^{{1/4}}-box hit rate</text>'
    )
    svg.append(
        f'<line x1="{gx0+151}" y1="{gy0+35}" x2="{gx0+162}" y2="{gy0+35}" stroke="#64748b" stroke-width="2" stroke-dasharray="3,2"/>'
    )
    svg.append(
        f'<text x="{gx0+165}" y="{gy0+38}" class="note">Theory: (12/pi^2)/sqrt(N)</text>'
    )
    svg.append(
        f'<text x="{gx0+153}" y="{gy0+54}" class="note">Median B_50/sqrt(N)={p3["median_norm_radius"]:.4f} (slope {p3["b50_ols"]["slope"]:.4f})</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL D: Panel 4 — 5-Arm Live Summary (Success Rate & Scaling Wall)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Panel 4: Live 5-Arm Recovery Rate &amp; Cold Omega(sqrt(N)) Wall</text>'
    )
    gx0, gy0, gw, gh = px + 162, py + 44, pw - 190, ph - 92
    bars_d = [
        ("P1 Wiener RSA (d<M^1/4)", 100.0, "#059669", f"24/24 (slope {cf_ols['slope']:.3f})"),
        ("P1 Wiener Cliff (d>M^.35)", 0.0, "#dc2626", "0/24 recovered"),
        ("P2 Small-Rat EC BSGS", 100.0, "#0284c7", f"96/96 (slope {p2['bsgs_ops_ols']['slope']:.3f})"),
        ("P4 Cold W=16 Neg Rho", 100.0, "#0f766e", f"112/112 (slope {p4['rho_ops_ols']['slope']:.3f})"),
        ("P4 Cold CF x(Q)/p Probe", 0.0, "#d97706", f"0/28 (AUC {p3['auc_len_half']:.4f})"),
        ("P4 Cold N^{1/4} Rat-BSGS", 0.0, "#7c3aed", "0/28 (Farey collapse)"),
    ]
    for xv in [0, 25, 50, 75, 100]:
        xx = gx0 + (xv / 100.0) * gw
        svg.append(
            f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>'
        )
        svg.append(
            f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}%</text>'
        )
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(
        f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>'
    )

    bh = 22.0
    gap = gh / len(bars_d)
    for idx, (lbl, pct, col, ann) in enumerate(bars_d):
        yy = gy0 + idx * gap + (gap - bh) / 2.0
        bw = max(3.0, (pct / 100.0) * gw)
        svg.append(
            f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>'
        )
        svg.append(
            f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.88" rx="3"/>'
        )
        tx = gx0 + bw + 6.0 if pct < 60 else gx0 + 8.0
        tcol = "#334155" if pct < 60 else "#ffffff"
        svg.append(
            f'<text x="{tx:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="font-weight:600;fill:{tcol}">{esc(ann)}</text>'
        )
    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Verified key-recovery rate across live controls and cold probes</text>'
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
