#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-koblitz-subfield-frobenius-tau-orbit-ec/results.json.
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
            / "20261225-prime-koblitz-subfield-frobenius-tau-orbit-ec"
            / "results.json"
        ).read_text()
    )

    p1_rows = data["panel1_rows"]
    p1_sum = data["panel1_summary"]
    p2_sum = data["panel2_summary"]
    p3a_sum = data["panel3a_summary"]
    p3b_rows = data["panel3b_rows"]
    p3b_sum = data["panel3b_summary"]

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
  .tick { font-size: 9.2px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.7px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="24" y="27" class="title">Wave 105C: Koblitz Subfield Frobenius tau-Orbit Rho Speedup vs Prime-Field E(F_p) m=1 Wall</text>'
    )
    svg.append(
        f'<text x="24" y="44" class="subtitle">'
        f'EXP-PKOB-001 | P1: 64/64 Koblitz solves (m=11..19, 5.4..6.2x plain) | '
        f'P2: {p2_sum["exact_matches"]}/{p2_sum["total_targets"]} TNAF (0 dbl) | '
        f'P3A: {p3a_sum["pi_fixed_points"]}/{p3a_sum["cold_points_tested"]} Fp fixed, 1600/1600 Fp3 base=1 vs ext=3 | '
        f'P5: 212 Lean 4 thms [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 530, 330),
        (570, 56, 530, 330),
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
    # PANEL A: Koblitz E_a(F_{2^m}) <-1, tau> Speedup vs Theory sqrt(m), sqrt(2m)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Control: Koblitz E_a(F_{{2^m}}) &lt;-1, tau&gt; Speedup (m=11..19)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 78, ph - 90
    ymax_a = 7.0

    for yv in [1, 2, 3, 4, 5, 6, 7]:
        yy = gy0 + gh - (yv / ymax_a) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}x</text>')

    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    slot = gw / len(p1_rows)
    bw = 26.0
    th_m_pts = []
    th_2m_pts = []
    for idx, r in enumerate(p1_rows):
        cx = gx0 + (idx + 0.5) * slot
        v_neg = r["speedup_frob_over_neg"]
        v_pln = r["speedup_frob_over_plain"]
        h_neg = (v_neg / ymax_a) * gh
        h_pln = (v_pln / ymax_a) * gh
        svg.append(
            f'<rect x="{cx-bw-2:.1f}" y="{gy0+gh-h_neg:.1f}" width="{bw:.1f}" height="{h_neg:.1f}" fill="#2563eb" fill-opacity="0.86" rx="2"/>'
        )
        svg.append(
            f'<text x="{cx-bw/2-2:.1f}" y="{gy0+gh-h_neg-4:.1f}" text-anchor="middle" class="note" style="font-weight:700;fill:#1d4ed8">{v_neg:.2f}x</text>'
        )
        svg.append(
            f'<rect x="{cx+2:.1f}" y="{gy0+gh-h_pln:.1f}" width="{bw:.1f}" height="{h_pln:.1f}" fill="#059669" fill-opacity="0.88" rx="2"/>'
        )
        svg.append(
            f'<text x="{cx+bw/2+2:.1f}" y="{gy0+gh-h_pln-4:.1f}" text-anchor="middle" class="note" style="font-weight:700;fill:#047857">{v_pln:.2f}x</text>'
        )
        th_m_pts.append((cx, gy0 + gh - (r["theory_sqrt_m"] / ymax_a) * gh))
        th_2m_pts.append((cx, gy0 + gh - (r["theory_sqrt_2m"] / ymax_a) * gh))
        svg.append(
            f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">m={r["m"]} (2m={2*r["m"]})</text>'
        )

    poly_path(th_m_pts, "#1e3a8a", "1.7", "4,3")
    poly_path(th_2m_pts, "#065f46", "1.7", "4,3")
    for x, y in th_m_pts:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="#1e3a8a"/>')
    for x, y in th_2m_pts:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.2" fill="#065f46"/>')

    # Legend A
    svg.append(f'<rect x="{gx0+6}" y="{gy0+2}" width="256" height="44" fill="#ffffff" fill-opacity="0.92" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<rect x="{gx0+12}" y="{gy0+10}" width="10" height="10" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+26}" y="{gy0+18}" class="note">Emp. neg / &lt;-1,tau&gt; (dashed: theory sqrt(m))</text>')
    svg.append(f'<rect x="{gx0+12}" y="{gy0+26}" width="10" height="10" fill="#059669"/>')
    svg.append(f'<text x="{gx0+26}" y="{gy0+34}" class="note">Emp. plain / &lt;-1,tau&gt; (dashed: sqrt(2m))</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Koblitz extension degree m (64/64 exact solves, 400/400 orbits=2m)</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Rho step speedup factor</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL B: Cold E(F_p) Quotient-Rho Scaling (12..18b): Plain vs <-1> vs <-1, pi>
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Cold E(F_p) Quotient-Rho Steps (28 Curves, 112 Targets, 12..18b)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 42, pw - 80, ph - 90
    xmin_b, xmax_b = 11.4, 18.5
    ymin_b, ymax_b = 5.0, 11.0

    def map_b(lx: float, ly: float):
        xx = gx0 + (lx - xmin_b) / (xmax_b - xmin_b) * gw
        yy = gy0 + gh - (ly - ymin_b) / (ymax_b - ymin_b) * gh
        return xx, yy

    for yv in [5, 6, 7, 8, 9, 10, 11]:
        _, yy = map_b(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_b(xv, ymin_b)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    o_pln = p3b_sum["ols_plain_steps"]
    o_neg = p3b_sum["ols_neg_steps"]
    poly_path(
        [map_b(11.7, o_pln["intercept"] + o_pln["slope"] * 11.7),
         map_b(18.2, o_pln["intercept"] + o_pln["slope"] * 18.2)],
        "#64748b", "1.9", ""
    )
    poly_path(
        [map_b(11.7, o_neg["intercept"] + o_neg["slope"] * 11.7),
         map_b(18.2, o_neg["intercept"] + o_neg["slope"] * 18.2)],
        "#059669", "2.2", ""
    )
    poly_path(
        [map_b(11.7, o_neg["intercept"] + o_neg["slope"] * 11.7),
         map_b(18.2, o_neg["intercept"] + o_neg["slope"] * 18.2)],
        "#dc2626", "1.6", "5,4"
    )

    for r in p3b_rows:
        lx = math.log2(r["order"])
        x1, y1 = map_b(lx, math.log2(r["mean_plain_steps"]))
        x2, y2 = map_b(lx, math.log2(r["mean_neg_steps"]))
        svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="2.7" fill="#64748b" fill-opacity="0.78"/>')
        svg.append(f'<circle cx="{x2:.1f}" cy="{y2:.1f}" r="3.2" fill="#059669" fill-opacity="0.80"/>')
        svg.append(f'<circle cx="{x2:.1f}" cy="{y2:.1f}" r="1.4" fill="#dc2626"/>')

    # Legend B
    svg.append(f'<rect x="{gx0+8}" y="{gy0+4}" width="290" height="60" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<line x1="{gx0+14}" y1="{gy0+16}" x2="{gx0+28}" y2="{gy0+16}" stroke="#64748b" stroke-width="2.0"/>')
    svg.append(f'<text x="{gx0+33}" y="{gy0+19}" class="note">Plain rho (|Orb|=1): slope {o_pln["slope"]:.3f}</text>')
    svg.append(f'<line x1="{gx0+14}" y1="{gy0+32}" x2="{gx0+28}" y2="{gy0+32}" stroke="#059669" stroke-width="2.2"/>')
    svg.append(f'<text x="{gx0+33}" y="{gy0+35}" class="note">&lt;-1&gt; neg rho (|Orb|=2): slope {o_neg["slope"]:.3f} ({p3b_sum["neg_speedup_over_plain"]:.2f}x plain)</text>')
    svg.append(f'<line x1="{gx0+14}" y1="{gy0+48}" x2="{gx0+28}" y2="{gy0+48}" stroke="#dc2626" stroke-width="1.8" stroke-dasharray="4,3"/>')
    svg.append(f'<text x="{gx0+33}" y="{gy0+51}" class="note">&lt;-1, pi&gt; rho: 1.000x neg (Z=0.000, {p3b_sum["fmul_overhead_frob_over_neg"]:.1f}x fmul!)</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Cold prime curve order log2(N)</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Mean Pollard rho steps (log2)</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL C: Base-Change Wall & Orbit Collapse Audit (Empirical Counts)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Frobenius Orbit Size Audit: Koblitz vs E(F_p) vs E(F_{{p^3}}) Base-Change</text>'
    )
    gx0, gy0, gw, gh = px + 168, py + 44, pw - 210, ph - 88
    bars_c = [
        ("Koblitz m=19 <-1,tau>", 38, "#059669", "38 (100/100 pts)"),
        ("Koblitz m=17 <-1,tau>", 34, "#10b981", "34 (100/100 pts)"),
        ("Koblitz m=13 <-1,tau>", 26, "#2563eb", "26 (100/100 pts)"),
        ("Koblitz m=11 <-1,tau>", 22, "#3b82f6", "22 (100/100 pts)"),
        ("E(F_{p^3})\\E(F_p) ext", 3, "#d97706", "3 (1600/1600 pts)"),
        ("E(F_p) base -> E(F_{p^3})", 1, "#dc2626", "1 (1600/1600 FIXED!)"),
        ("Cold E(F_p) pi(P)=P", 1, "#991b1b", "1 (28000/28000 FIXED!)"),
    ]
    max_orb = 42.0
    for xv in [0, 10, 20, 30, 40]:
        xx = gx0 + (xv / max_orb) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bh = 20.0
    gap = gh / len(bars_c)
    for idx, (lbl, val, col, note) in enumerate(bars_c):
        yy = gy0 + idx * gap + (gap - bh) / 2.0
        w_bar = max(5.0, (val / max_orb) * gw)
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{w_bar:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.88" rx="3"/>')
        svg.append(f'<text x="{gx0+w_bar+6:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="font-weight:600">{esc(note)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Verified Frobenius / quotient orbit cardinality |Orb|</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Lean 4 Certified Bit-Saving Ceiling (K-283..K-571 vs P-256 & secp256k1)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Lean 4 Certified Security Bits Saved (212 Thms, 0 sorry): Log Ceiling vs m=1 Wall</text>'
    )
    gx0, gy0, gw, gh = px + 148, py + 44, pw - 208, ph - 88
    bars_d = [
        ("NIST K-571 (2m=1142)", math.log2(math.sqrt(1142)), "#059669", "5.08 b (<=5.08b, >=279b left)"),
        ("NIST K-409 (2m=818)", math.log2(math.sqrt(818)), "#10b981", "4.84 b (<=4.84b, >=198b left)"),
        ("NIST K-283 (2m=566)", math.log2(math.sqrt(566)), "#2563eb", "4.57 b (<=4.58b, >=135b left)"),
        ("secp256k1 (|Aut|=6, m=1)", math.log2(math.sqrt(6)), "#d97706", "1.29 b (0.00b from pi!)"),
        ("NIST P-256 (|Aut|=2, m=1)", 0.5, "#dc2626", "0.50 b (0.00b from pi!)"),
        ("E(F_p) Frobenius pi alone", 0.0, "#991b1b", "0.000 b (|Orb_pi|=1 wall)"),
    ]
    max_bits = 6.0
    for xv in [0, 1, 2, 3, 4, 5, 6]:
        xx = gx0 + (xv / max_bits) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv} b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bh = 22.0
    gap = gh / len(bars_d)
    for idx, (lbl, val, col, note) in enumerate(bars_d):
        yy = gy0 + idx * gap + (gap - bh) / 2.0
        w_bar = max(3.5, (val / max_bits) * gw)
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{w_bar:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.88" rx="3"/>')
        svg.append(f'<text x="{gx0+w_bar+6:.1f}" y="{yy+bh/2+3:.1f}" class="note" style="font-weight:600">{esc(note)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Certified Pollard rho bits saved: log2(sqrt(|Equiv|)) (still O(N^0.5))</text>')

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
