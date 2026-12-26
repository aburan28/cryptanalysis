#!/usr/bin/env python3
"""Render publication-grade 4-panel REPORT.svg and REPORT.pdf (< 64 KiB each) for Wave 94C."""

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
        / "20261225-prime-verheul-distortion-weil-degen"
        / "results.json"
    )
    d = json.loads(res_path.read_text())
    p1 = d["panel1"]
    p2 = d["panel2"]
    p3a = d["panel3a"]
    p3b = d["panel3b"]
    p3c = d["panel3c"]
    p4 = d["panel4"]

    W, H = 1220, 820
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        "<style>",
        "  text { font-family: 'DejaVu Sans', Arial, Helvetica, sans-serif; fill: #18202c; }",
        "  .title { font-size: 16px; font-weight: 700; }",
        "  .sub { font-size: 11px; fill: #4a5568; }",
        "  .ptitle { font-size: 13px; font-weight: 700; fill: #1a202c; }",
        "  .lbl { font-size: 10.5px; fill: #2d3748; }",
        "  .note { font-size: 10px; fill: #2d3748; }",
        "  .tick { font-size: 9.5px; fill: #4a5568; }",
        "  .grid { stroke: #e2e8f0; stroke-width: 1; }",
        "  .axis { stroke: #4a5568; stroke-width: 1.2; }",
        "</style>",
        f'<rect width="{W}" height="{H}" fill="#ffffff"/>',
        '<text x="24" y="28" class="title">Wave 94C: Prime-Field Weil/Tate Self-Pairing Degeneracy &amp; Verheul Distortion-Map Non-Existence Wall</text>',
        '<text x="24" y="45" class="sub">PRIME-WEIL-PAIRING-VERHEUL-DISTORTION-NONEXISTENCE-EC-20261225 (EXP-PWPD-001) &#8226; Zero-dep Rust + 208-theorem Core Lean 4 (0 sorry) [pcc:unverified]</text>',
    ]

    boxes = [
        (24, 62, 574, 355),   # Panel A
        (622, 62, 574, 355),  # Panel B
        (24, 438, 574, 358),  # Panel C
        (622, 438, 574, 358), # Panel D
    ]
    for bx, by, bw, bh in boxes:
        svg.append(
            f'<rect x="{bx}" y="{by}" width="{bw}" height="{bh}" rx="6" fill="#f8fafc" stroke="#cbd5e1" stroke-width="1"/>'
        )

    # =========================================================================
    # Panel A: Supersingular k=2 T_2(F_p) Z[i] IC (Sub-Rho) vs Matched Pollard Rho
    # =========================================================================
    ax, ay, aw, ah = boxes[0]
    svg.append(f'<text x="{ax+14}" y="{ay+22}" class="ptitle">A. Supersingular k=2 Distortion MOV Sub-Rho Control vs Cold W=16 Rho</text>')
    svg.append(
        f'<text x="{ax+14}" y="{ay+38}" class="sub">'
        f'T_2(F_p) Z[i] IC OLS={p1["t2_ic_trials_ols"]["slope"]:.3f} (total={p1["t2_ic_total_work_ols"]["slope"]:.3f}) &lt;&lt; 0.50 '
        f'| Cold Rho OLS={p4["cold_rho_w16_ols"]["slope"]:.3f} [pcc:unverified]</text>'
    )
    gx0, gy0, gw, gh = ax + 56, ay + 54, aw - 78, ah - 102
    x_min, x_max = 11.0, 20.5
    y_min, y_max = 5.0, 11.5

    def map_a(xv: float, yv: float) -> tuple[float, float]:
        px = gx0 + (xv - x_min) / (x_max - x_min) * gw
        py = gy0 + gh - (yv - y_min) / (y_max - y_min) * gh
        return px, py

    for xt in [12, 14, 16, 18, 20]:
        px, _ = map_a(xt, y_min)
        svg.append(f'<line x1="{px:.1f}" y1="{gy0}" x2="{px:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{px:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xt}b</text>')
    for yt in [6, 7, 8, 9, 10, 11]:
        _, py = map_a(x_min, yt)
        svg.append(f'<line x1="{gx0}" y1="{py:.1f}" x2="{gx0+gw}" y2="{py:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{py+3:.1f}" text-anchor="end" class="tick">{yt}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{gy0+gh+30}" text-anchor="middle" class="lbl">Subgroup Bit-Length log2(N)</text>')
    svg.append(f'<text x="{ax+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" transform="rotate(-90 {ax+16} {gy0+gh/2:.1f})" class="lbl">log2(Work: Trials or Steps)</text>')

    # Plot OLS fit lines
    for fit, color, dash in [
        (p1["t2_ic_trials_ols"], "#059669", ""),
        (p1["matched_rho_ols"], "#2563eb", "5,3"),
        (p4["cold_rho_w16_ols"], "#dc2626", "2,2"),
    ]:
        x1, x2 = 11.4, 19.6
        y1 = fit["slope"] * x1 + fit["intercept"]
        y2 = fit["slope"] * x2 + fit["intercept"]
        p1x, p1y = map_a(x1, max(y_min, min(y_max, y1)))
        p2x, p2y = map_a(x2, max(y_min, min(y_max, y2)))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<line x1="{p1x:.1f}" y1="{p1y:.1f}" x2="{p2x:.1f}" y2="{p2y:.1f}" stroke="{color}" stroke-width="2"{da}/>')

    for r in p1["curves"]:
        lx = math.log2(r["n"])
        px, py_ic = map_a(lx, math.log2(r["mean_ic_trials"]))
        _, py_rho = map_a(lx, math.log2(r["mean_rho_steps"]))
        svg.append(f'<circle cx="{px:.1f}" cy="{py_ic:.1f}" r="4.0" fill="#059669" stroke="#ffffff" stroke-width="0.8"/>')
        svg.append(f'<rect x="{px-3:.1f}" y="{py_rho-3:.1f}" width="6" height="6" fill="#2563eb" opacity="0.85"/>')
    for r in p4["cold_rho_curves"]:
        lx = math.log2(r["n"])
        px, py_c = map_a(lx, math.log2(r["mean_rho_steps"]))
        svg.append(f'<polygon points="{px:.1f},{py_c-3.5:.1f} {px-3.2:.1f},{py_c+2.8:.1f} {px+3.2:.1f},{py_c+2.8:.1f}" fill="#dc2626" opacity="0.8"/>')

    # Legend A
    lx0, ly0 = gx0 + 10, gy0 + 12
    svg.append(f'<rect x="{lx0-4}" y="{ly0-10}" width="262" height="58" rx="4" fill="#ffffff" fill-opacity="0.92" stroke="#e2e8f0"/>')
    svg.append(f'<circle cx="{lx0+6}" cy="{ly0}" r="3.5" fill="#059669"/><text x="{lx0+15}" y="{ly0+3}" class="note">SS k=2 T_2(F_p) IC (slope {p1["t2_ic_trials_ols"]["slope"]:.3f}, 64/64)</text>')
    svg.append(f'<rect x="{lx0+3}" y="{ly0+13}" width="6" height="6" fill="#2563eb"/><text x="{lx0+15}" y="{ly0+19}" class="note">SS k=2 Matched W=16 Rho (slope {p1["matched_rho_ols"]["slope"]:.3f})</text>')
    svg.append(f'<polygon points="{lx0+6},{ly0+30} {lx0+3},{ly0+36} {lx0+9},{ly0+36}" fill="#dc2626"/><text x="{lx0+15}" y="{ly0+36}" class="note">Cold Ordinary W=16 Rho (slope {p4["cold_rho_w16_ols"]["slope"]:.3f}, 112/112)</text>')

    # =========================================================================
    # Panel B: Cold Ordinary Embedding Degree k = ord_N(p) vs Sub-Group Order N
    # =========================================================================
    bx, by, bw, bh = boxes[1]
    svg.append(f'<text x="{bx+14}" y="{by+22}" class="ptitle">B. Cold Ordinary Embedding Degree k = ord_N(p) vs Supersingular k=2</text>')
    svg.append(
        f'<text x="{bx+14}" y="{by+38}" class="sub">'
        f'0/28 k=2, 0/28 k=3 &#8226; OLS slope={p3a["embedding_k_ols"]["slope"]:.3f}, median k/N={p3a["median_k_over_n"]:.3f} [pcc:unverified]</text>'
    )
    gx1, gy1, gw1, gh1 = bx + 56, by + 54, bw - 78, bh - 102
    bx_min, bx_max = 11.0, 18.6
    by_min, by_max = 0.0, 19.0

    def map_b(xv: float, yv: float) -> tuple[float, float]:
        px = gx1 + (xv - bx_min) / (bx_max - bx_min) * gw1
        py = gy1 + gh1 - (yv - by_min) / (by_max - by_min) * gh1
        return px, py

    for xt in [12, 14, 16, 18]:
        px, _ = map_b(xt, by_min)
        svg.append(f'<line x1="{px:.1f}" y1="{gy1}" x2="{px:.1f}" y2="{gy1+gh1}" class="grid"/>')
        svg.append(f'<text x="{px:.1f}" y="{gy1+gh1+14}" text-anchor="middle" class="tick">{xt}b</text>')
    for yt in [0, 4, 8, 12, 16]:
        _, py = map_b(bx_min, yt)
        svg.append(f'<line x1="{gx1}" y1="{py:.1f}" x2="{gx1+gw1}" y2="{py:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx1-6}" y="{py+3:.1f}" text-anchor="end" class="tick">{yt}</text>')
    svg.append(f'<line x1="{gx1}" y1="{gy1+gh1}" x2="{gx1+gw1}" y2="{gy1+gh1}" class="axis"/>')
    svg.append(f'<line x1="{gx1}" y1="{gy1}" x2="{gx1}" y2="{gy1+gh1}" class="axis"/>')
    svg.append(f'<text x="{gx1+gw1/2:.1f}" y="{gy1+gh1+30}" text-anchor="middle" class="lbl">Subgroup Bit-Length log2(N)</text>')
    svg.append(f'<text x="{bx+16}" y="{gy1+gh1/2:.1f}" text-anchor="middle" transform="rotate(-90 {bx+16} {gy1+gh1/2:.1f})" class="lbl">log2(Embedding Degree k)</text>')

    # Reference lines: k = N, k = 2 (supersingular), k = 3 (MNT)
    rx1, ry1 = map_b(11.2, 11.2)
    rx2, ry2 = map_b(18.2, 18.2)
    svg.append(f'<line x1="{rx1:.1f}" y1="{ry1:.1f}" x2="{rx2:.1f}" y2="{ry2:.1f}" stroke="#64748b" stroke-width="1.4" stroke-dasharray="4,3"/>')
    _, py_k2 = map_b(bx_min, 1.0)
    svg.append(f'<line x1="{gx1}" y1="{py_k2:.1f}" x2="{gx1+gw1}" y2="{py_k2:.1f}" stroke="#059669" stroke-width="1.8" stroke-dasharray="6,3"/>')
    svg.append(f'<text x="{gx1+gw1-4}" y="{py_k2-4:.1f}" text-anchor="end" class="note" style="fill:#059669">Supersingular k=2 (log2 k = 1.0; IMPOSSIBLE for ordinary N&gt;2sqrt(p))</text>')

    fam_colors = {"j0": "#dc2626", "j1728": "#7c3aed", "generic": "#ea580c"}
    for r in p3c["curves"]:
        px, py = map_b(math.log2(r["n"]), math.log2(max(1, r["k"])))
        svg.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="4.0" fill="{fam_colors[r["family"]]}" stroke="#ffffff" stroke-width="0.8"/>')

    # Legend B
    lx1, ly1 = gx1 + 10, gy1 + 12
    svg.append(f'<rect x="{lx1-4}" y="{ly1-10}" width="210" height="58" rx="4" fill="#ffffff" fill-opacity="0.92" stroke="#e2e8f0"/>')
    svg.append(f'<circle cx="{lx1+6}" cy="{ly1}" r="3.5" fill="#dc2626"/><text x="{lx1+15}" y="{ly1+3}" class="note">Cold j=0 GLV (10 curves, 0/10 k=2)</text>')
    svg.append(f'<circle cx="{lx1+6}" cy="{ly1+16}" r="3.5" fill="#7c3aed"/><text x="{lx1+15}" y="{ly1+19}" class="note">Cold j=1728 GLV (10 curves, 0/10 k=2)</text>')
    svg.append(f'<circle cx="{lx1+6}" cy="{ly1+32}" r="3.5" fill="#ea580c"/><text x="{lx1+15}" y="{ly1+35}" class="note">Cold Generic (8 curves, 0/8 k=2)</text>')

    # =========================================================================
    # Panel C: Type-1 vs Type-3 vs Verheul Self-Pairing & Distortion Matrix
    # =========================================================================
    cx, cy, cw, ch = boxes[2]
    svg.append(f'<text x="{cx+14}" y="{cy+22}" class="ptitle">C. Verheul Self-Pairing Collapse &amp; Distortion Non-Existence Rates</text>')
    svg.append(
        f'<text x="{cx+14}" y="{cy+38}" class="sub">'
        f'Same algebraic map psi=(-x,sqrt(-1)*y): 100% distortion on SS p=3 mod 4 vs 0% on Ord p=1 mod 4 [pcc:unverified]</text>'
    )
    bars = [
        ("SS k=2: e_N(G, psi(G)) != 1 (Distortion)", 100.0, "16/16 (1,600/1,600)", "#059669"),
        ("SS k=2: e_N(G, [k]G) != 1 (No Distortion)", 0.0, "0/1,600 (100% == 1)", "#64748b"),
        ("Ord k=3: Type-3 e_N(G_1, G_2) != 1", 100.0, "12/12 (1,200/1,200)", "#2563eb"),
        ("Ord k=3: Verheul e_N(G_1, phi(G_1)) != 1", 0.0, "0/1,200 (600 j=0 GLV)", "#dc2626"),
        ("Cold Ord: e_N(G, phi(G)) != 1 (28k pts)", 0.0, "0/28,000 (100% == 1)", "#dc2626"),
        ("Cold Ord: F_{p^2} Distortion Maps Found", 0.0, "0/28 (116 auts, rank-1)", "#7c3aed"),
        ("Cold Ord: Miller Unreduced Leak (MI/0.1b)", min(100.0, p3b["unreduced_miller_mi_bc_bits"] / 0.1 * 100.0), f'MI_bc={p3b["unreduced_miller_mi_bc_bits"]:.6f}b', "#ea580c"),
    ]
    by_cur = cy + 60
    bar_x = cx + 258
    bar_w = 210
    for label, pct, val_txt, col in bars:
        svg.append(f'<text x="{bar_x-8}" y="{by_cur+13}" text-anchor="end" class="note">{esc(label)}</text>')
        svg.append(f'<rect x="{bar_x}" y="{by_cur+1}" width="{bar_w}" height="17" rx="3" fill="#e2e8f0"/>')
        fw = max(2.0, bar_w * (pct / 100.0)) if pct > 0 else 2.0
        svg.append(f'<rect x="{bar_x}" y="{by_cur+1}" width="{fw:.1f}" height="17" rx="3" fill="{col}"/>')
        svg.append(f'<text x="{bar_x+bar_w+7}" y="{by_cur+13}" class="note" style="font-weight:700;fill:{col}">{esc(val_txt)}</text>')
        by_cur += 40

    # =========================================================================
    # Panel D: Four Certified Obstruction & Formalization Summary Cards
    # =========================================================================
    dx, dy, dw, dh = boxes[3]
    svg.append(f'<text x="{dx+14}" y="{dy+22}" class="ptitle">D. Certified Obstruction Summary, secp256k1 &amp; Core Lean 4 Wall</text>')
    svg.append(f'<text x="{dx+14}" y="{dy+38}" class="sub">All empirical figures [pcc:unverified]; 208 constructive Lean 4 theorems (0 sorry, [propext, Quot.sound])</text>')
    cards = [
        (
            "1. Panel 1 (SS k=2 Positive Control A — Live MOV Collapse)",
            f'1,600/1,600 alternation & anti-commutation; 16/16 order-N Weil & Tate; 1,600/1,600 bilinear.',
            f'64/64 T_2(F_p) Z[i] IC solves: OLS={p1["t2_ic_trials_ols"]["slope"]:.4f} (total {p1["t2_ic_total_work_ols"]["slope"]:.4f}) << 0.50; {p1["speedup_20b_rho_over_ic_trials"]:.2f}x at 20b.',
            "#059669",
        ),
        (
            "2. Panel 2 (Ord k=3 Type-3 Control B + Verheul Collapse)",
            "12/12 ordinary k=3 (6 MNT + 6 j=0 GLV): 1,200/1,200 Type-3 e_N(G_1,G_2)!=1 exact bilinear.",
            "Simultaneously 1,200/1,200 Verheul collapse e_N(G_1, phi(G_1))==1 (incl. 600/600 j=0 GLV).",
            "#2563eb",
        ),
        (
            "3. Panel 3 & 4 (Cold Ordinary Double Wall + Live secp256k1)",
            f'28 cold curves: 0/28 k=2/3, 0/28 F_p2 distortion (28/28 rank-1), AUC={p3b["unreduced_miller_auc_lsb"]:.4f}/{p3b["unreduced_miller_auc_hi"]:.4f}, MI={p3b["unreduced_miller_mi_bc_bits"]:.6f}b.',
            f'Cold W=16 rho: 112/112 (OLS={p4["cold_rho_w16_ols"]["slope"]:.4f}); probes 0/28 & 0/28; secp256k1 live [lambda]G==phi(G) & k!=1..1000.',
            "#dc2626",
        ),
        (
            "4. Panel 5 (Zero-Dep Core Lean 4 v4.34.1 — 208 Theorems)",
            "Proves Bilinear Alternation, Verheul Commutation & Contrapositive, Ordinary k=2 Hasse Wall (p>=17),",
            "E(F_p2)[N] Rank-1 Wall (p>=37), MNT k=3 identity, and 256-bit secp256k1 6*(2^126)^2 < N (0 sorry).",
            "#7c3aed",
        ),
    ]
    cy_card = dy + 54
    ch_card = 66
    for title_c, l1, l2, accent in cards:
        svg.append(f'<rect x="{dx+14}" y="{cy_card}" width="{dw-28}" height="{ch_card}" rx="5" fill="#ffffff" stroke="#e2e8f0"/>')
        svg.append(f'<rect x="{dx+14}" y="{cy_card}" width="5" height="{ch_card}" rx="2" fill="{accent}"/>')
        svg.append(f'<text x="{dx+28}" y="{cy_card+18}" class="lbl" style="font-weight:700;fill:{accent}">{esc(title_c)}</text>')
        svg.append(f'<text x="{dx+28}" y="{cy_card+36}" class="note">{esc(l1)}</text>')
        svg.append(f'<text x="{dx+28}" y="{cy_card+52}" class="note">{esc(l2)}</text>')
        cy_card += ch_card + 10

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
