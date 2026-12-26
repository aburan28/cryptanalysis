#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-velusqrt-biquadratic-resultant/results.json.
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
            / "20261225-prime-velusqrt-biquadratic-resultant"
            / "results.json"
        ).read_text()
    )

    p1_sum = data["panel1_summary"]
    p1_rows = data["panel1_rows"]
    p2_sum = data["panel2_summary"]
    p2_curves = data["panel2_curves"]
    p2c_curves = data["panel2c_curves"]
    p3_sum = data["panel3_summary"]
    p3_oracle = data["panel3_oracle_ceiling"]

    W, H = 1140, 770
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #475569; }
  .ptitle { font-size: 12px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9px; fill: #475569; }
  .lbl { font-size: 9.5px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    svg.append(
        '<text x="22" y="27" class="title">Wave 65D: Prime-Field E(F_p) VeluSqrt Biquadratic Resultant vs Cold Factor-Base Compression &amp; Oracle Ceiling</text>'
    )
    svg.append(
        '<text x="22" y="44" class="subtitle">'
        'PRIME-VELUSQRT-BIQUADRATIC-RESULTANT-20261225 | P1: 1400/1400 VeluSqrt==Classic (ell=13..769) | '
        'P2: 24 curves (12..18b), 480/480 B_AP parity, 64/64 cold solves | '
        'P3: O(sqrt(|B|)) oracle ceiling | P4: 84 Lean 4 theorems (0 sorry) [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 540, 332),
        (580, 56, 540, 332),
        (20, 406, 540, 344),
        (580, 406, 540, 344),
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
    # PANEL A: Positive Control - VeluSqrt vs Classical Velu (ell = 13..769)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Control: Live VeluSqrt vs Classical Velu (ell = 13..769)</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 42, pw - 82, ph - 92
    xmin, xmax = 3.4, 9.9
    ymin, ymax = 5.0, 12.5

    def map_a(lx, ly):
        return (
            gx0 + (lx - xmin) / (xmax - xmin) * gw,
            gy0 + gh - (ly - ymin) / (ymax - ymin) * gh,
        )

    for yv in [6, 7, 8, 9, 10, 11, 12]:
        _, yy = map_a(xmin, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for ell_tick in [13, 29, 53, 101, 197, 389, 769]:
        xx, _ = map_a(math.log2(ell_tick), ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{ell_tick}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    pts_cl = [map_a(math.log2(r["ell"]), math.log2(r["classic_fmul"])) for r in p1_rows]
    pts_sq = [map_a(math.log2(r["ell"]), math.log2(r["velusqrt_fmul"])) for r in p1_rows]
    poly_path(pts_cl, "#dc2626", "2.1")
    poly_path(pts_sq, "#059669", "2.1")
    for x, y in pts_cl:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.5" fill="#dc2626"/>')
    for x, y in pts_sq:
        svg.append(f'<rect x="{x-3.2:.1f}" y="{y-3.2:.1f}" width="6.4" height="6.4" fill="#059669"/>')

    cl_s = p1_sum["ols_classic_fmul"]["slope"]
    sq_s = p1_sum["ols_velusqrt_fmul"]["slope"]
    sq_o = p1_sum["ols_velusqrt_ops30"]["slope"]
    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="246" height="54" fill="#ffffff" fill-opacity="0.92" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+20}" r="3.5" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+27}" y="{gy0+23}" class="note">Classical Velu (fmul OLS {cl_s:.3f})</text>')
    svg.append(f'<rect x="{gx0+14.8}" y="{gy0+32}" width="6.4" height="6.4" fill="#059669"/>')
    svg.append(f'<text x="{gx0+27}" y="{gy0+38}" class="note">VeluSqrt (fmul {sq_s:.3f}, ops30 {sq_o:.3f})</text>')
    svg.append(f'<text x="{gx0+16}" y="{gy0+52}" class="note" style="fill:#047857;font-weight:600">1400/1400 exact eq; 2.02x fmul win at ell=769</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime isogeny degree ell (log2 scale)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Field multiplications (fmul)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Structured B_AP vs Cold B_x Additive Cover Ratio (24 Curves)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Structured B_AP vs Cold x-Interval B_x Compression (24 Curves)</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 42, pw - 82, ph - 92
    xmin, xmax = 11.6, 18.4
    ymin, ymax = 0.0, 1.08

    def map_b(bx, by):
        return (
            gx0 + (bx - xmin) / (xmax - xmin) * gw,
            gy0 + gh - (by - ymin) / (ymax - ymin) * gh,
        )

    for yv in [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]:
        _, yy = map_b(xmin, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.1f}</text>')
    for xv in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_b(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Group means per bit length
    by_bits = {}
    for r in p2_curves:
        by_bits.setdefault(r["bits"], []).append(r)
    bits_sorted = sorted(by_bits.keys())
    ap_pts = [map_b(b, sum(r["ap_cover_ratio"] for r in by_bits[b]) / len(by_bits[b])) for b in bits_sorted]
    bx_pts = [map_b(b, sum(r["bx_cover_ratio"] for r in by_bits[b]) / len(by_bits[b])) for b in bits_sorted]
    ov_pts = [map_b(b, sum(r["bx_overlap_frac"] for r in by_bits[b]) / len(by_bits[b])) for b in bits_sorted]

    poly_path(bx_pts, "#dc2626", "2.2")
    poly_path(ap_pts, "#059669", "2.2")
    poly_path(ov_pts, "#2563eb", "1.8", "4,3")
    for r in p2_curves:
        x1, y1 = map_b(r["bits"], r["bx_cover_ratio"])
        svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="2.7" fill="#dc2626" fill-opacity="0.75"/>')
        x2, y2 = map_b(r["bits"], r["ap_cover_ratio"])
        svg.append(f'<rect x="{x2-2.6:.1f}" y="{y2-2.6:.1f}" width="5.2" height="5.2" fill="#059669"/>')
        x3, y3 = map_b(r["bits"], r["bx_overlap_frac"])
        svg.append(f'<circle cx="{x3:.1f}" cy="{y3:.1f}" r="2.2" fill="#2563eb" fill-opacity="0.7"/>')

    svg.append(f'<rect x="{gx0+145}" y="{gy0+82}" width="290" height="62" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<circle cx="{gx0+156}" cy="{gy0+96}" r="3.2" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+165}" y="{gy0+99}" class="note">Cold B_x cover cost / |B_x| (mean {p2_sum["bx_mean_cover_ratio"]:.3f}, Sidon E={p2_sum["bx_mean_energy_ratio"]:.2f})</text>')
    svg.append(f'<rect x="{gx0+153}" y="{gy0+108}" width="6" height="6" fill="#059669"/>')
    svg.append(f'<text x="{gx0+165}" y="{gy0+114}" class="note">Structured B_AP cover = 2/sqrt(m) (0.125 at 18b, 87.5%)</text>')
    svg.append(f'<circle cx="{gx0+156}" cy="{gy0+127}" r="2.6" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+165}" y="{gy0+130}" class="note">Cold B_x max shift overlap M_x/|B_x| (0.018 at 18b)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime-order E(F_p) bit-length (m = 36..256)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Normalized cover cost / overlap</text>')

    # -------------------------------------------------------------------------
    # PANEL C: 64/64 Cold ECDLP Solves (poly_resultant_bsgs vs hash vs rho)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Cold ECDLP Solves (64/64 Verified, 12..18b): Resultant BSGS vs Baselines</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 42, pw - 82, ph - 92
    xmin, xmax = 11.4, 18.4
    ymin, ymax = 10.5, 21.0

    def map_c(lx, ly):
        return (
            gx0 + (lx - xmin) / (xmax - xmin) * gw,
            gy0 + gh - (ly - ymin) / (ymax - ymin) * gh,
        )

    for yv in [11, 13, 15, 17, 19, 21]:
        _, yy = map_c(xmin, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_c(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    ols_p = p2_sum["ols_ops30"]["poly_resultant_bsgs"]
    ols_h = p2_sum["ols_ops30"]["hash_bsgs"]
    ols_r = p2_sum["ols_ops30"]["pollard_rho_w16"]

    poly_path([map_c(11.6, ols_p["intercept"] + ols_p["slope"] * 11.6), map_c(18.1, ols_p["intercept"] + ols_p["slope"] * 18.1)], "#dc2626", "1.9", "5,3")
    poly_path([map_c(11.6, ols_r["intercept"] + ols_r["slope"] * 11.6), map_c(18.1, ols_r["intercept"] + ols_r["slope"] * 18.1)], "#2563eb", "1.9", "5,3")
    poly_path([map_c(11.6, ols_h["intercept"] + ols_h["slope"] * 11.6), map_c(18.1, ols_h["intercept"] + ols_h["slope"] * 18.1)], "#059669", "1.9", "5,3")

    for r in p2c_curves:
        ln = math.log2(r["order"])
        xp, yp = map_c(ln, math.log2(r["poly_mean_ops30"]))
        xr, yr = map_c(ln, math.log2(r["rho_mean_ops30"]))
        xh, yh = map_c(ln, math.log2(r["hash_mean_ops30"]))
        svg.append(f'<circle cx="{xp:.1f}" cy="{yp:.1f}" r="3.3" fill="#dc2626"/>')
        svg.append(f'<rect x="{xr-2.8:.1f}" y="{yr-2.8:.1f}" width="5.6" height="5.6" fill="#2563eb"/>')
        svg.append(f'<circle cx="{xh:.1f}" cy="{yh:.1f}" r="3.0" fill="#059669"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="276" height="62" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+20}" r="3.3" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+27}" y="{gy0+23}" class="note">poly_resultant_bsgs (slope {ols_p["slope"]:.3f}, 47.0x hash @18b)</text>')
    svg.append(f'<rect x="{gx0+15}" y="{gy0+31}" width="5.8" height="5.8" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+27}" y="{gy0+37}" class="note">pollard_rho_w16 (slope {ols_r["slope"]:.3f}, 608 B O(1) RAM)</text>')
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+50}" r="3.0" fill="#059669"/>')
    svg.append(f'<text x="{gx0+27}" y="{gy0+53}" class="note">hash_bsgs (slope {ols_h["slope"]:.3f}, 64/64 wins vs poly)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Group order log2(N)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Total cost ops30 = fmul + 30*finv</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Hypothetical O(sqrt(|B|))-Oracle Ceiling (N = 2^16 .. 2^256)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Hypothetical Free O(sqrt(|B|))-Oracle Ceiling (2^16 .. 2^256)</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 42, pw - 82, ph - 92
    xmin, xmax = 12.0, 264.0
    ymin, ymax = 0.0, 220.0

    def map_d(bx, by):
        return (
            gx0 + (bx - xmin) / (xmax - xmin) * gw,
            gy0 + gh - (by - ymin) / (ymax - ymin) * gh,
        )

    for yv in [0, 40, 80, 120, 160, 200]:
        _, yy = map_d(xmin, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [16, 64, 128, 192, 256]:
        xx, _ = map_d(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    series = [
        ("log2_m2_quad_la", "#dc2626", "", "m=2, B^2 LA: N^(4/5) (+77.3b @256b)"),
        ("log2_m2_linear_la", "#d97706", "", "m=2, B LA: N^(2/3) (+43.0b @256b)"),
        ("log2_m3_magic_sqrt_quad_la", "#7c3aed", "5,3", "m=3 magic sqrt(B), B^2 LA: N^(4/7) (+19.4b)"),
        ("log2_rho", "#059669", "", "Pollard rho baseline: N^(1/2) (2^128.3)"),
    ]
    for key, col, dash, _ in series:
        pts = [map_d(r["bits"], r[key]) for r in p3_oracle]
        poly_path(pts, col, "2.1", dash)
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="2.6" fill="{col}"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="268" height="72" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (_, col, _, label) in enumerate(series):
        yy = gy0 + 20 + idx * 15
        svg.append(f'<circle cx="{gx0+18}" cy="{yy-3}" r="3.0" fill="{col}"/>')
        svg.append(f'<text x="{gx0+27}" y="{yy}" class="note">{esc(label)}</text>')
    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">'
        f'Curve bit-length log2(N) (live m=2 cal {p3_sum["m2_median_emp_over_theory"]:.3f}x, m=3 {p3_sum["m3_median_emp_over_theory"]:.3f}x)</text>'
    )
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Optimal total work log2(W*)</text>')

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
