#!/usr/bin/env python3
"""Render compact 4-panel vector REPORT.svg and REPORT.pdf (< 64 KiB each) for Wave 106A."""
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
        / "20261225-prime-wiedemann-krylov-sparse-la-relation-ec"
        / "results.json"
    )
    d = json.loads(res_path.read_text())

    p1_sum = d["panel1_summary"]
    p1_dim = d["panel1_by_dim"]
    p2_sum = d["panel2_summary"]
    p2_grps = d["panel2_groups"]
    p3a_sum = d["panel3a_summary"]
    p3a_bits = d["panel3a_by_bit"]
    p3b_sum = d["panel3b_summary"]

    # Group Panel 2 by bit-length
    p2_by_b = {}
    for r in p2_grps:
        p2_by_b.setdefault(r["q_bits"], []).append(r)
    p2_bits = []
    for b in sorted(p2_by_b):
        rows = p2_by_b[b]
        n = len(rows)
        p2_bits.append(
            {
                "bits": b,
                "mean_la": sum(r["wiedemann_fmuls"] for r in rows) / n,
                "mean_ic": sum(r["ic_total_mod_ops"] for r in rows) / n,
                "mean_rho": sum(r["rho_mean_ops"] for r in rows) / n,
            }
        )

    W, H = 1220, 820
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        "<style>",
        "  text { font-family: DejaVu Sans, Liberation Sans, Arial, sans-serif; fill: #0f172a; }",
        "  .title { font-size: 17px; font-weight: 700; }",
        "  .sub { font-size: 11.5px; fill: #475569; }",
        "  .ptitle { font-size: 13px; font-weight: 700; fill: #0f172a; }",
        "  .lbl { font-size: 10.5px; fill: #334155; }",
        "  .tick { font-size: 9.5px; fill: #475569; }",
        "  .note { font-size: 9.5px; fill: #1e293b; }",
        "  .grid { stroke: #e2e8f0; stroke-width: 1; }",
        "  .axis { stroke: #334155; stroke-width: 1.4; }",
        "</style>",
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="24" y="28" class="title">Wave 106A: Sparse Wiedemann Krylov LA vs Cold Relation-Finding Bottleneck on Prime-Field E(F_p)</text>',
        (
            '<text x="24" y="46" class="sub">'
            'EXP-PWIE-001 | Zero-dep Rust (0.065s) + 252 Core Lean 4 theorems (0 sorry) | '
            'Wiedemann LA is already sub-rho (OLS 0.376); 100% of E(F_p) obstruction is relation finding [pcc:unverified]'
            "</text>"
        ),
    ]

    panels = [
        (20, 60, 580, 355),
        (620, 60, 580, 355),
        (20, 435, 580, 365),
        (620, 435, 580, 365),
    ]
    for px, py, pw, ph in panels:
        svg.append(
            f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" rx="8" fill="#ffffff" stroke="#cbd5e1" stroke-width="1.2"/>'
        )

    def poly(pts, color, width=2.2, dash=""):
        d_attr = f' stroke-dasharray="{dash}"' if dash else ""
        pstr = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        svg.append(
            f'<polyline fill="none" stroke="{color}" stroke-width="{width}"{d_attr} points="{pstr}"/>'
        )
        for x, y in pts:
            svg.append(
                f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.4" fill="{color}" stroke="#ffffff" stroke-width="0.9"/>'
            )

    # =========================================================================
    # PANEL A: Sparse Wiedemann O(w*B^2) vs Dense O(B^3) GE (B in 16..128)
    # =========================================================================
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Control A: Live Sparse Wiedemann vs Dense GE [24/24 Verified]</text>'
    )
    gx0, gy0, gw, gh = px + 62, py + 38, pw - 84, ph - 82

    def map_a(dim, fmuls):
        lx = (math.log2(dim) - 4.0) / 3.0  # 16=2^4 to 128=2^7
        ly = (math.log10(max(fmuls, 1.0)) - 3.0) / 3.0  # 1e3 to 1e6
        return gx0 + lx * gw, gy0 + gh - ly * gh

    for lv in [3, 4, 5, 6]:
        yv = gy0 + gh - ((lv - 3.0) / 3.0) * gh
        svg.append(f'<line x1="{gx0}" y1="{yv:.1f}" x2="{gx0+gw}" y2="{yv:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yv+3:.1f}" text-anchor="end" class="tick">1e{lv}</text>')
    for r in p1_dim:
        xv, _ = map_a(r["dim"], 1e3)
        svg.append(f'<line x1="{xv:.1f}" y1="{gy0}" x2="{xv:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xv:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">B={r["dim"]}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    pts_dense = [map_a(r["dim"], r["mean_dense_fmuls"]) for r in p1_dim]
    pts_wie = [map_a(r["dim"], r["mean_wiedemann_fmuls"]) for r in p1_dim]
    poly(pts_dense, "#dc2626", 2.3)
    poly(pts_wie, "#059669", 2.4)

    x128, y128_w = pts_wie[-1]
    _, y128_d = pts_dense[-1]
    svg.append(
        f'<text x="{x128-6:.1f}" y="{y128_d-7:.1f}" text-anchor="end" class="note" style="fill:#dc2626;font-weight:700">700.8k fmuls (131 KiB)</text>'
    )
    svg.append(
        f'<text x="{x128-6:.1f}" y="{y128_w+16:.1f}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">229.9k (3.05x faster, 8.0x RAM)</text>'
    )

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="286" height="44" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    leg_a = [
        ("#dc2626", f"Dense GE O(B^3) (OLS {p1_sum['ols_dense_slope']:.3f}, R^2={p1_sum['ols_dense_r2']:.5f})"),
        ("#059669", f"Sparse Wiedemann O(w*B^2) (OLS {p1_sum['ols_wiedemann_slope']:.3f}, R^2={p1_sum['ols_wiedemann_r2']:.5f})"),
    ]
    for idx, (col, txt) in enumerate(leg_a):
        ly = gy0 + 19 + idx * 17
        svg.append(f'<line x1="{gx0+14}" y1="{ly}" x2="{gx0+28}" y2="{ly}" stroke="{col}" stroke-width="2.3"/>')
        svg.append(f'<text x="{gx0+33}" y="{ly+3}" class="note">{esc(txt)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Matrix dimension B (log2 scale; weight w = 4 over 60-bit primes)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Field multiplications (log10)</text>')

    # =========================================================================
    # PANEL B: Positive Control B — Live Sub-Rho F_p^* IC Powered by Wiedemann
    # =========================================================================
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Positive Control B: Live Sub-Rho F_p* IC via Wiedemann [16/16 Verified]</text>'
    )
    gx0, gy0, gw, gh = px + 62, py + 38, pw - 84, ph - 82

    def map_b(b, ops):
        lx = (b - 14.0) / 8.0
        ly = (math.log10(max(ops, 100.0)) - 2.0) / 2.0  # 1e2 to 1e4
        return gx0 + lx * gw, gy0 + gh - ly * gh

    for lv in [2.0, 2.5, 3.0, 3.5, 4.0]:
        yv = gy0 + gh - ((lv - 2.0) / 2.0) * gh
        svg.append(f'<line x1="{gx0}" y1="{yv:.1f}" x2="{gx0+gw}" y2="{yv:.1f}" class="grid"/>')
        val = int(round(10 ** lv))
        svg.append(f'<text x="{gx0-6}" y="{yv+3:.1f}" text-anchor="end" class="tick">{val:,}</text>')
    for r in p2_bits:
        xv, _ = map_b(r["bits"], 100)
        svg.append(f'<line x1="{xv:.1f}" y1="{gy0}" x2="{xv:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xv:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{r["bits"]}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    pts_p2_rho = [map_b(r["bits"], r["mean_rho"]) for r in p2_bits]
    pts_p2_ic = [map_b(r["bits"], r["mean_ic"]) for r in p2_bits]
    pts_p2_la = [map_b(r["bits"], r["mean_la"]) for r in p2_bits]
    poly(pts_p2_rho, "#dc2626", 2.3)
    poly(pts_p2_ic, "#2563eb", 2.4)
    poly(pts_p2_la, "#059669", 2.0, "5,3")

    x22, y22_r = pts_p2_rho[-1]
    _, y22_ic = pts_p2_ic[-1]
    svg.append(f'<text x="{x22-6:.1f}" y="{y22_r-7:.1f}" text-anchor="end" class="note" style="fill:#dc2626;font-weight:700">Rho: 3,795 ops</text>')
    svg.append(f'<text x="{x22-6:.1f}" y="{y22_ic+16:.1f}" text-anchor="end" class="note" style="fill:#1d4ed8;font-weight:700">IC: 3,278 (1.16x faster @ 22b)</text>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="290" height="58" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    leg_b = [
        ("#dc2626", f"F_p* W=16 Pollard rho 64/64 (OLS {p2_sum['ols_fp_star_rho_slope']:.3f})"),
        ("#2563eb", f"F_p* IC total mod ops 16/16 (OLS {p2_sum['ols_ic_total_mod_slope']:.3f} << 0.50)"),
        ("#059669", f"F_p* Live Wiedemann LA (OLS {p2_sum['ols_wiedemann_la_slope']:.3f})"),
    ]
    for idx, (col, txt) in enumerate(leg_b):
        ly = gy0 + 18 + idx * 16
        svg.append(f'<line x1="{gx0+14}" y1="{ly}" x2="{gx0+28}" y2="{ly}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+33}" y="{ly+3}" class="note">{esc(txt)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Subgroup order bit-length log2(q) (safe primes p = 2q + 1, crossover at 20b)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Modular ops / fmuls (log10)</text>')

    # =========================================================================
    # PANEL C: Cold E(F_p) Bottleneck Separation (12..18b, 28 curves, 112 rho)
    # =========================================================================
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Cold E(F_p) Bottleneck Separation: LA (0.38) vs Rho (0.50) vs Rel (0.64-0.84)</text>'
    )
    gx0, gy0, gw, gh = px + 62, py + 38, pw - 84, ph - 82

    def map_c(b, ops):
        lx = (b - 12.0) / 6.0
        ly = (math.log10(max(ops, 10.0)) - 1.4) / 3.4  # ~25 to ~63k
        return gx0 + lx * gw, gy0 + gh - ly * gh

    for lv in [1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5]:
        yv = gy0 + gh - ((lv - 1.4) / 3.4) * gh
        svg.append(f'<line x1="{gx0}" y1="{yv:.1f}" x2="{gx0+gw}" y2="{yv:.1f}" class="grid"/>')
        val = int(round(10 ** lv))
        svg.append(f'<text x="{gx0-6}" y="{yv+3:.1f}" text-anchor="end" class="tick">{val:,}</text>')
    for r in p3a_bits:
        xv, _ = map_c(r["bits"], 100)
        svg.append(f'<line x1="{xv:.1f}" y1="{gy0}" x2="{xv:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xv:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{r["bits"]}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    pts_m4f = [map_c(r["bits"], r["mean_m4_forced_ec_ops"]) for r in p3a_bits]
    pts_m4o = [map_c(r["bits"], r["mean_m4_opt_ec_ops"]) for r in p3a_bits]
    pts_m3 = [map_c(r["bits"], r["mean_m3_ec_ops"]) for r in p3a_bits]
    pts_rho = [map_c(r["bits"], r["mean_rho_ec_ops"]) for r in p3a_bits]
    pts_la = [map_c(r["bits"], r["mean_la_ec_equiv"]) for r in p3a_bits]

    poly(pts_m4f, "#991b1b", 2.3)
    poly(pts_m4o, "#ea580c", 2.1)
    poly(pts_m3, "#d97706", 2.0, "5,3")
    poly(pts_rho, "#2563eb", 2.4)
    poly(pts_la, "#059669", 2.3)

    x18, y18_f = pts_m4f[-1]
    _, y18_o = pts_m4o[-1]
    _, y18_r = pts_rho[-1]
    _, y18_l = pts_la[-1]
    svg.append(f'<text x="{x18-6:.1f}" y="{y18_f-6:.1f}" text-anchor="end" class="note" style="fill:#991b1b;font-weight:700">47.3x rho / 151x LA</text>')
    svg.append(f'<text x="{x18-6:.1f}" y="{y18_o-6:.1f}" text-anchor="end" class="note" style="fill:#c2410c;font-weight:700">11.5x rho (m=3: 8.8x)</text>')
    svg.append(f'<text x="{x18-6:.1f}" y="{y18_r-7:.1f}" text-anchor="end" class="note" style="fill:#1d4ed8;font-weight:700">Rho: 597 ops (O(1) RAM)</text>')
    svg.append(f'<text x="{x18-6:.1f}" y="{y18_l+15:.1f}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">LA only: 187 EC-eq (3.2x &lt; rho)</text>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="295" height="84" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    leg_c = [
        ("#991b1b", f"Cold m=4 2+2 MITM @ B=N^(1/5) (OLS {p3a_sum['ols_m4_forced_slope']:.3f})"),
        ("#ea580c", f"Cold m=4 2+2 MITM @ B=N^(1/3) (OLS {p3a_sum['ols_m4_opt_slope']:.3f})"),
        ("#d97706", f"Cold m=3 MITM @ B=N^(1/3) (OLS {p3a_sum['ols_m3_slope']:.3f})"),
        ("#2563eb", f"W=16 Negation Pollard rho 112/112 (OLS {p3a_sum['ols_rho_slope']:.3f})"),
        ("#059669", f"Live Wiedemann LA @ B=N^(1/5) (OLS {p3a_sum['ols_la_m4_slope']:.3f} < 0.50)"),
    ]
    for idx, (col, txt) in enumerate(leg_c):
        ly = gy0 + 18 + idx * 15
        svg.append(f'<line x1="{gx0+14}" y1="{ly}" x2="{gx0+28}" y2="{ly}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+33}" y="{ly+3}" class="note">{esc(txt)}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Cold prime-order E(F_p) bit-length (28/28 cold curves lose to rho; 16/16 P3B full rank B-1)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">EC group ops / EC-equiv (log10)</text>')

    # =========================================================================
    # PANEL D: Lean-Certified secp256k1 Bit-Cost Architecture (252 Theorems)
    # =========================================================================
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Core Lean 4 Certified secp256k1 (2^256) Cost Wall [252 Theorems, 0 sorry]</text>'
    )
    gx0, gy0, gw, gh = px + 165, py + 44, pw - 195, ph - 102

    bars = [
        ("Wiedemann LA (m=4, B=2^52)", 106, "#059669", "2^106 (-22b vs rho)"),
        ("Pollard rho (O(1) RAM)", 128, "#2563eb", "2^128 (baseline)"),
        ("3+1 MITM (W^5 >= N^3)", 154, "#7c3aed", "> 2^153 (+25b, 2^154 RAM)"),
        ("m=3/4 2+2 MITM (AM-GM)", 171, "#ea580c", "> 2^171 (+43b vs rho)"),
        ("m=4 MITM forced B=2^52", 204, "#dc2626", ">= 2^204 (+76b / +98b LA)"),
    ]
    max_bits = 220.0
    for lv in [0, 50, 100, 128, 150, 200]:
        xv = gx0 + (lv / max_bits) * gw
        cls = "axis" if lv == 128 else "grid"
        dash = ' stroke-dasharray="4,3"' if lv == 128 else ""
        svg.append(f'<line x1="{xv:.1f}" y1="{gy0}" x2="{xv:.1f}" y2="{gy0+gh}" class="{cls}"{dash}/>')
        svg.append(f'<text x="{xv:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">2^{lv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')

    row_h = gh / len(bars)
    for idx, (label, bits_val, col, tag) in enumerate(bars):
        by = gy0 + idx * row_h + 10
        bh = row_h - 20
        bw = (bits_val / max_bits) * gw
        svg.append(f'<rect x="{gx0}" y="{by:.1f}" width="{bw:.1f}" height="{bh:.1f}" rx="4" fill="{col}" fill-opacity="0.88"/>')
        svg.append(f'<text x="{gx0-8}" y="{by+bh/2+4:.1f}" text-anchor="end" class="note">{esc(label)}</text>')
        tx = gx0 + bw + 6 if bits_val < 160 else gx0 + bw - 6
        anch = "start" if bits_val < 160 else "end"
        tfill = "#0f172a" if bits_val < 160 else "#ffffff"
        svg.append(f'<text x="{tx:.1f}" y="{by+bh/2+4:.1f}" text-anchor="{anch}" class="note" style="fill:{tfill};font-weight:700">{esc(tag)}</text>')

    svg.append(
        f'<rect x="{px+20}" y="{py+ph-44}" width="{pw-40}" height="32" rx="4" fill="#f1f5f9" stroke="#cbd5e1"/>'
    )
    svg.append(
        f'<text x="{px+pw/2:.1f}" y="{py+ph-24}" text-anchor="middle" class="note">'
        f'Panel 3B Full-Rank Audit: {p3b_sum["full_rank_count"]}/{p3b_sum["total_curves"]} exact rank B-1 &amp; '
        f'{p3b_sum["all_fb_logs_verified_count"]}/{p3b_sum["total_curves"]} live Wiedemann dlog recoveries | '
        f'Lean 4: 4(B^2+N/B)^3 &gt;= 27N^2, W^(2k-1) &gt;= N^k'
        "</text>"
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
        f"Wrote {svg_path.name} ({svg_path.stat().st_size} B) and "
        f"{pdf_path.name} ({pdf_path.stat().st_size} B)"
    )


if __name__ == "__main__":
    main()
