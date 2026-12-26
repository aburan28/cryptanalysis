#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-formal-group-padic-filtration/results.json.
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
            / "20261225-prime-formal-group-padic-filtration"
            / "results.json"
        ).read_text()
    )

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
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="24" y="28" class="title">Wave 86B: Elliptic Formal Group E_hat(p Z_p) &amp; p-Adic Filtration — Anomalous Collapse vs Ordinary OTP Wall</text>'
    )
    svg.append(
        f'<text x="24" y="45" class="subtitle">'
        f'PRIME-FORMAL-GROUP-P-ADIC-FILTRATION-HENSEL-20261225 | P1: 24/24 anomalous (12..26b, 2400/2400 add, 240/240 lifts) | '
        f'P2-P4: 28 ordinary (12..18b, 28k targets, 224 rho) | P5: 158 Lean 4 theorems (0 sorry) [pcc:unverified]</text>'
    )

    panels = [
        (20, 58, 530, 326),
        (570, 58, 530, 326),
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
    # PANEL A: Positive Control A — Anomalous Smart O(log p) vs Matched W=16 Rho
    # -------------------------------------------------------------------------
    ax0, ay0, aw, ah = 78, 96, 450, 228
    svg.append(
        '<text x="34" y="80" class="ptitle">A. Anomalous (#E = p) Smart Formal Log vs Matched W=16 Rho (12..26b)</text>'
    )
    x_min, x_max = 11.2, 26.5
    y_min, y_max = 10.0, 20.5

    def map_a(x, y):
        px = ax0 + (x - x_min) / (x_max - x_min) * aw
        py = ay0 + ah - (y - y_min) / (y_max - y_min) * ah
        return px, py

    for xt in [12, 14, 16, 18, 20, 22, 24, 26]:
        px, _ = map_a(xt, y_min)
        svg.append(f'<line x1="{px:.1f}" y1="{ay0}" x2="{px:.1f}" y2="{ay0+ah}" class="grid"/>')
        svg.append(f'<text x="{px:.1f}" y="{ay0+ah+14}" text-anchor="middle" class="tick">{xt}</text>')
    for yt in [10, 12, 14, 16, 18, 20]:
        _, py = map_a(x_min, yt)
        svg.append(f'<line x1="{ax0}" y1="{py:.1f}" x2="{ax0+aw}" y2="{py:.1f}" class="grid"/>')
        svg.append(f'<text x="{ax0-6}" y="{py+3:.1f}" text-anchor="end" class="tick">2^{yt}</text>')

    svg.append(f'<line x1="{ax0}" y1="{ay0+ah}" x2="{ax0+aw}" y2="{ay0+ah}" class="axis"/>')
    svg.append(f'<line x1="{ax0}" y1="{ay0}" x2="{ax0}" y2="{ay0+ah}" class="axis"/>')
    svg.append(f'<text x="{ax0+aw/2:.1f}" y="{ay0+ah+30}" text-anchor="middle" class="lbl">log2(p)  (24 anomalous CM curves, #E(F_p) = p)</text>')
    svg.append(f'<text x="{ax0-44}" y="{ay0+ah/2:.1f}" text-anchor="middle" transform="rotate(-90,{ax0-44},{ay0+ah/2:.1f})" class="lbl">ops30 (log2 scale)</text>')

    # Fit lines
    s_ols = p1_sum["smart_ops30_ols"]
    r_ols = p1_sum["rho_ops30_ols"]
    poly_path([map_a(11.5, s_ols["intercept"] + s_ols["slope"] * 11.5), map_a(26.0, s_ols["intercept"] + s_ols["slope"] * 26.0)], "#059669", "2.0")
    poly_path([map_a(11.5, r_ols["intercept"] + r_ols["slope"] * 11.5), map_a(26.0, r_ols["intercept"] + r_ols["slope"] * 26.0)], "#dc2626", "1.8", "5,3")

    for row in p1_rows:
        lp = math.log2(row["p"])
        px, py = map_a(lp, math.log2(row["smart_ops30"]))
        svg.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="3.4" fill="#059669"/>')
        px2, py2 = map_a(lp, math.log2(row["rho_ops30"]))
        svg.append(f'<rect x="{px2-3:.1f}" y="{py2-3:.1f}" width="6" height="6" fill="#dc2626" opacity="0.85"/>')

    # Legend A
    svg.append(f'<rect x="{ax0+8}" y="{ay0+6}" width="268" height="44" fill="#ffffff" fill-opacity="0.93" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<circle cx="{ax0+20}" cy="{ay0+20}" r="3.4" fill="#059669"/>')
    svg.append(f'<text x="{ax0+30}" y="{ay0+23}" class="note">Smart formal log: slope {s_ols["slope"]:.4f} (24/24, 240/240 lifts)</text>')
    svg.append(f'<rect x="{ax0+17}" y="{ay0+33}" width="6" height="6" fill="#dc2626"/>')
    svg.append(f'<text x="{ax0+30}" y="{ay0+39}" class="note">Matched W=16 rho: slope {r_ols["slope"]:.4f} (24..26b: {p1_sum["mean_speedup_24_26b"]:.1f}x)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Information Leakage — Controls (AUC=1.0) vs Cold Ordinary OTP (AUC~0.5)
    # -------------------------------------------------------------------------
    bx0, by0, bw, bh = 636, 96, 444, 228
    svg.append(
        '<text x="584" y="80" class="ptitle">B. Formal-Log Information Leakage: Controls vs Cold Ordinary OTP</text>'
    )
    bars = [
        ("Anom Ctrl", p1_sum["control_auc"], p1_sum["control_mi_bc"], "#059669"),
        ("Zero-Off Ctrl", p2_sum["control_auc"], p2_sum["control_mi_bc"], "#0284c7"),
        ("Cold p^2 (28k)", p3_sum["cold_auc_p2"], p3_sum["cold_mi_bc_p2"], "#dc2626"),
        ("Cold p^3 d2", p3_sum["cold_auc_d2"], p3_sum["cold_mi_bc_d2"], "#ea580c"),
        ("Cold p^4 d3", p3_sum["cold_auc_d3"], p3_sum["cold_mi_bc_d3"], "#7c3aed"),
    ]
    for yt in [0.0, 0.25, 0.50, 0.75, 1.0]:
        py = by0 + bh - yt * bh
        svg.append(f'<line x1="{bx0}" y1="{py:.1f}" x2="{bx0+bw}" y2="{py:.1f}" class="grid"/>')
        svg.append(f'<text x="{bx0-6}" y="{py+3:.1f}" text-anchor="end" class="tick">{yt:.2f}</text>')
    # Reference 0.50 random AUC line
    py_half = by0 + bh - 0.5 * bh
    svg.append(f'<line x1="{bx0}" y1="{py_half:.1f}" x2="{bx0+bw}" y2="{py_half:.1f}" stroke="#64748b" stroke-width="1.0" stroke-dasharray="4,3"/>')

    svg.append(f'<line x1="{bx0}" y1="{by0+bh}" x2="{bx0+bw}" y2="{by0+bh}" class="axis"/>')
    svg.append(f'<line x1="{bx0}" y1="{by0}" x2="{bx0}" y2="{by0+bh}" class="axis"/>')
    svg.append(f'<text x="{bx0-40}" y="{by0+bh/2:.1f}" text-anchor="middle" transform="rotate(-90,{bx0-40},{by0+bh/2:.1f})" class="lbl">ROC AUC &amp; MI_bc (bits)</text>')

    slot = bw / len(bars)
    for i, (label, auc_v, mi_v, col) in enumerate(bars):
        cx = bx0 + (i + 0.5) * slot
        w_bar = 26
        h_auc = auc_v * bh
        h_mi = max(2.0, mi_v * bh)
        svg.append(f'<rect x="{cx - w_bar - 2:.1f}" y="{by0 + bh - h_auc:.1f}" width="{w_bar}" height="{h_auc:.1f}" fill="{col}" opacity="0.88" rx="2"/>')
        svg.append(f'<rect x="{cx + 2:.1f}" y="{by0 + bh - h_mi:.1f}" width="{w_bar}" height="{h_mi:.1f}" fill="{col}" opacity="0.40" stroke="{col}" stroke-width="1" rx="2"/>')
        svg.append(f'<text x="{cx - w_bar/2 - 2:.1f}" y="{by0 + bh - h_auc - 4:.1f}" text-anchor="middle" class="tick">{auc_v:.3f}</text>')
        svg.append(f'<text x="{cx + w_bar/2 + 2:.1f}" y="{by0 + bh - h_mi - 4:.1f}" text-anchor="middle" class="tick">{mi_v:.4f}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{by0+bh+14}" text-anchor="middle" class="tick">{esc(label)}</text>')

    svg.append(f'<text x="{bx0+bw/2:.1f}" y="{by0+bh+30}" text-anchor="middle" class="lbl">Left solid bar: ROC AUC (0.500 = null) | Right light bar: MI_bc bits (0.000 = null)</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Panel 4 Head-to-Head Ordinary Curves (12..18b): Zero-Off vs Cold/Lifted Rho
    # -------------------------------------------------------------------------
    cx0, cy0, cw, ch = 78, 444, 450, 234
    svg.append(
        '<text x="34" y="426" class="ptitle">C. Ordinary E(F_p) Scaling (12..18b): Zero-Offset vs Cold &amp; Lifted Rho</text>'
    )
    cx_min, cx_max = 11.4, 18.6
    cy_min, cy_max = 10.5, 17.5

    def map_c(x, y):
        px = cx0 + (x - cx_min) / (cx_max - cx_min) * cw
        py = cy0 + ch - (y - cy_min) / (cy_max - cy_min) * ch
        return px, py

    for xt in [12, 13, 14, 15, 16, 17, 18]:
        px, _ = map_c(xt, cy_min)
        svg.append(f'<line x1="{px:.1f}" y1="{cy0}" x2="{px:.1f}" y2="{cy0+ch}" class="grid"/>')
        svg.append(f'<text x="{px:.1f}" y="{cy0+ch+14}" text-anchor="middle" class="tick">{xt}</text>')
    for yt in [11, 12, 13, 14, 15, 16, 17]:
        _, py = map_c(cx_min, yt)
        svg.append(f'<line x1="{cx0}" y1="{py:.1f}" x2="{cx0+cw}" y2="{py:.1f}" class="grid"/>')
        svg.append(f'<text x="{cx0-6}" y="{py+3:.1f}" text-anchor="end" class="tick">2^{yt}</text>')

    svg.append(f'<line x1="{cx0}" y1="{cy0+ch}" x2="{cx0+cw}" y2="{cy0+ch}" class="axis"/>')
    svg.append(f'<line x1="{cx0}" y1="{cy0}" x2="{cx0}" y2="{cy0+ch}" class="axis"/>')
    svg.append(f'<text x="{cx0+cw/2:.1f}" y="{cy0+ch+30}" text-anchor="middle" class="lbl">log2(N)  (28 ordinary prime-order E(F_p) curves, gcd(N, p) = 1)</text>')
    svg.append(f'<text x="{cx0-44}" y="{cy0+ch/2:.1f}" text-anchor="middle" transform="rotate(-90,{cx0-44},{cy0+ch/2:.1f})" class="lbl">ops30 (log2 scale)</text>')

    zo_ols = p2_sum["zero_offset_ops30_ols"]
    cr_ols = p4_sum["cold_rho_ops30_ols"]
    lr_ols = p4_sum["lifted_rho_ops30_ols"]

    poly_path([map_c(11.6, zo_ols["intercept"] + zo_ols["slope"] * 11.6), map_c(18.3, zo_ols["intercept"] + zo_ols["slope"] * 18.3)], "#0284c7", "2.0")
    poly_path([map_c(11.6, cr_ols["intercept"] + cr_ols["slope"] * 11.6), map_c(18.3, cr_ols["intercept"] + cr_ols["slope"] * 18.3)], "#16a34a", "2.0")
    poly_path([map_c(11.6, lr_ols["intercept"] + lr_ols["slope"] * 11.6), map_c(18.3, lr_ols["intercept"] + lr_ols["slope"] * 18.3)], "#dc2626", "1.9", "5,3")

    for r2, r4 in zip(p2_rows, p4_rows):
        ln = math.log2(r4["order"])
        px, py = map_c(ln, math.log2(r2["zo_ops30"]))
        svg.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="3.0" fill="#0284c7"/>')
        px2, py2 = map_c(ln, math.log2(r4["cold_rho_ops30"]))
        svg.append(f'<circle cx="{px2:.1f}" cy="{py2:.1f}" r="3.0" fill="#16a34a"/>')
        px3, py3 = map_c(ln, math.log2(r4["lifted_rho_ops30"]))
        svg.append(f'<rect x="{px3-2.6:.1f}" y="{py3-2.6:.1f}" width="5.2" height="5.2" fill="#dc2626"/>')

    svg.append(f'<rect x="{cx0+8}" y="{cy0+6}" width="290" height="58" fill="#ffffff" fill-opacity="0.93" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<rect x="{cx0+17}" y="{cy0+15}" width="6" height="6" fill="#dc2626"/>')
    svg.append(f'<text x="{cx0+30}" y="{cy0+21}" class="note">padic_lifted_rho_w16: slope {lr_ols["slope"]:.4f} ({p4_sum["mean_ops_overhead"]:.2f}x overhead)</text>')
    svg.append(f'<circle cx="{cx0+20}" cy="{cy0+34}" r="3.1" fill="#16a34a"/>')
    svg.append(f'<text x="{cx0+30}" y="{cy0+37}" class="note">cold_pollard_rho_w16_neg: slope {cr_ols["slope"]:.4f} (112/112)</text>')
    svg.append(f'<circle cx="{cx0+20}" cy="{cy0+50}" r="3.1" fill="#0284c7"/>')
    svg.append(f'<text x="{cx0+30}" y="{cy0+53}" class="note">planted_zero_offset_log: slope {zo_ols["slope"]:.4f} (28/28, U=O)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Exact Mechanism & Audit Scorecard
    # -------------------------------------------------------------------------
    dx0, dy0 = 590, 440
    svg.append(
        '<text x="584" y="426" class="ptitle">D. Algebraic Dichotomy &amp; Formal Verification Scorecard</text>'
    )
    cards = [
        ("#ecfdf5", "#059669", "Anomalous (#E = p): p^2 Cancellation -> O(log p) Collapse",
         f"q = k*g + p*u (mod p) = k*g (mod p) -> u vanishes identically! 24/24 exact, 240/240 lift-invariant, 2400/2400 log additivity mod p^4."),
        ("#eff6ff", "#0284c7", "Ordinary Zero-Offset Control (U = O): Isolates N*log(U)",
         f"When oracle supplies U = O (u = 0): 28/28 exact recovery, slope {zo_ols['slope']:.4f}, AUC = {p2_sum['control_auc']:.4f}, MI_bc = {p2_sum['control_mi_bc']:.4f} bits."),
        ("#fef2f2", "#dc2626", "Cold Ordinary (gcd(N, p) = 1): Perfect p-Adic One-Time Pad",
         f"N*u bijects Z/p^(m-1)Z for all m >= 2 -> 0/28 at p^2,p^3,p^4; 560/560 affine exact; 28k AUC = {p3_sum['cold_auc_p2']:.5f}, MI_bc = {p3_sum['cold_mi_bc_p2']:.6f} bits."),
        ("#f5f3ff", "#7c3aed", "Lifted Rho Penalty & Core Lean 4 Formalization (158 Theorems)",
         f"E(Z/p^2 Z) rho: 112/112 verified, identical slope {lr_ols['slope']:.4f} with {p4_sum['mean_ops_overhead']:.2f}x ops overhead (28/28 > 4x). Lean 4: 158 thms, 0 sorry."),
    ]
    for i, (bg, border, head, body) in enumerate(cards):
        y = dy0 + i * 71
        svg.append(f'<rect x="{dx0}" y="{y}" width="490" height="62" fill="{bg}" stroke="{border}" stroke-width="1.2" rx="5"/>')
        svg.append(f'<text x="{dx0+12}" y="{y+20}" class="lbl" fill="{border}">{esc(head)}</text>')
        # Split body across two lines cleanly
        mid = len(body) // 2
        sp = body.find(" ", mid - 12)
        l1, l2 = (body[:sp], body[sp+1:]) if sp != -1 else (body, "")
        svg.append(f'<text x="{dx0+12}" y="{y+38}" class="note">{esc(l1)}</text>')
        if l2:
            svg.append(f'<text x="{dx0+12}" y="{y+52}" class="note">{esc(l2)}</text>')

    svg.append("</svg>\n")
    svg_path = study_dir / "REPORT.svg"
    pdf_path = study_dir / "REPORT.pdf"
    svg_path.write_text("".join(svg))
    subprocess.run(
        ["rsvg-convert", "-f", "pdf", "-o", str(pdf_path), str(svg_path)],
        check=True,
    )
    print(f"Wrote {svg_path.name} ({svg_path.stat().st_size} B) and {pdf_path.name} ({pdf_path.stat().st_size} B)")


if __name__ == "__main__":
    main()
