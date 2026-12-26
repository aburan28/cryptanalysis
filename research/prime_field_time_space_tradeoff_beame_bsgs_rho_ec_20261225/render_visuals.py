#!/usr/bin/env python3
"""Generate publication-grade 4-panel vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-time-space-tradeoff-beame-bsgs-rho-ec/results.json.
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
            / "20261225-prime-time-space-tradeoff-beame-bsgs-rho-ec"
            / "results.json"
        ).read_text()
    )

    p1a_sum = data["panel1a_summary"]
    p1b_sum = data["panel1b_summary"]
    p2_rows = data["panel2_rows"]
    p2_sum = data["panel2_summary"]
    p3a_rows = data["panel3a_rows"]
    p3a_sum = data["panel3a_summary"]
    p3b_rows = data["panel3b_rows"]
    p3b_sum = data["panel3b_summary"]

    W, H = 1140, 780
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.2px; font-weight: 700; }
  .subtitle { font-size: 9.4px; fill: #475569; }
  .ptitle { font-size: 11.4px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 8.8px; fill: #475569; }
  .lbl { font-size: 9.2px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.4px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>""",
        f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="22" y="26" class="title">Wave 106D: Time-Space Tradeoffs, Variable-Space BSGS, DP Precomputation &amp; Bit-Advice vs Cold Prime-Order E(F_p)</text>',
        '<text x="22" y="43" class="subtitle">'
        'PRIME-BRANCHING-PROGRAM-TIME-SPACE-TRADEOFF-BEAME-BSGS-RHO-EC-20261225 | '
        'P1A: 120/120 BSGS (24/24 min @sqrt(N)) | P1B: 1,024/1,024 DP | P2: 24/24 smooth (OLS 0.173) | '
        'P3: 672/672 cold + 28k sketch | 215 Lean 4 thms [pcc:unverified]</text>',
    ]

    panels = [
        (20, 54, 540, 344),
        (580, 54, 540, 344),
        (20, 414, 540, 346),
        (580, 414, 540, 346),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def poly(pts, color, width="2.0", dash=""):
        d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{da}/>')

    # =========================================================================
    # PANEL A: Exact Variable-Space BSGS AM-GM U-Curve (Panel 1A)
    # =========================================================================
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Variable-Space BSGS AM-GM U-Curve (24 Curves, 120/120 Cells)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 44, pw - 82, ph - 94
    sched_labels = ["N^(1/6)", "N^(1/4)", "N^(1/3)", "N^(1/2)", "N^(2/3)"]
    norm_vals = p1a_sum["schedule_mean_w_over_sqrt_n"]
    y_min_a, y_max_a = 0.0, 17.5

    for tv in [0, 3, 6, 9, 12, 15]:
        yy = gy0 + gh - (tv - y_min_a) / (y_max_a - y_min_a) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{tv}x</text>')

    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Horizontal theoretical reference W = 1.5 * sqrt(N)
    y_ref = gy0 + gh - (1.5 - y_min_a) / (y_max_a - y_min_a) * gh
    svg.append(f'<line x1="{gx0}" y1="{y_ref:.1f}" x2="{gx0+gw}" y2="{y_ref:.1f}" stroke="#059669" stroke-width="1.1" stroke-dasharray="4,3"/>')

    pts_a = []
    bar_w = 46
    for idx, (lab, val) in enumerate(zip(sched_labels, norm_vals)):
        cx = gx0 + (idx + 0.5) * (gw / 5.0)
        cy = gy0 + gh - (val - y_min_a) / (y_max_a - y_min_a) * gh
        pts_a.append((cx, cy))
        col = "#059669" if idx == 3 else "#2563eb"
        svg.append(
            f'<rect x="{cx - bar_w/2:.1f}" y="{cy:.1f}" width="{bar_w}" height="{gy0+gh-cy:.1f}" fill="{col}" fill-opacity="0.22" stroke="{col}" stroke-width="1.3" rx="3"/>'
        )
        svg.append(f'<text x="{cx:.1f}" y="{cy-6:.1f}" text-anchor="middle" class="lbl">{val:.2f}x</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14:.1f}" text-anchor="middle" class="tick">{esc(lab)}</text>')
    poly(pts_a, "#1d4ed8", "2.1")
    for idx, (cx, cy) in enumerate(pts_a):
        col = "#059669" if idx == 3 else "#1d4ed8"
        svg.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="4.0" fill="{col}"/>')

    svg.append(
        f'<rect x="{gx0+gw-212}" y="{gy0+8}" width="204" height="58" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>'
    )
    svg.append(f'<text x="{gx0+gw-204}" y="{gy0+22}" class="note">Unique global min @ S = N^(1/2): 24/24</text>')
    svg.append(f'<text x="{gx0+gw-204}" y="{gy0+36}" class="note">Mean T_on * S / N = {p1a_sum["mean_ts_over_n"]:.4f} (0 violations)</text>')
    svg.append(f'<text x="{gx0+gw-204}" y="{gy0+50}" class="note">P1B K=32 DP: {p1b_sum["online_speedup_n13_over_n14"]:.2f}x online, CGK >= {p1b_sum["min_cgk_n13"]:.2f}</text>')
    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">BSGS Baby-Table Schedule S (Mean W_tot / sqrt(N), 1,920 Verified Solves)</text>'
    )

    # =========================================================================
    # PANEL B: Cold Prime-Order 6-Regime Wall vs Smooth Positive Control (P2 & P3A)
    # =========================================================================
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Cold Single-Target Work Wall vs Smooth Pohlig-Hellman Control</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 44, pw - 80, ph - 94
    x_min_b, x_max_b = 11.5, 20.5
    y_min_b, y_max_b = 5.0, 14.2

    def map_b(xv, yv):
        return (
            gx0 + (xv - x_min_b) / (x_max_b - x_min_b) * gw,
            gy0 + gh - (yv - y_min_b) / (y_max_b - y_min_b) * gh,
        )

    for tv in [6, 8, 10, 12, 14]:
        _, yy = map_b(x_min_b, tv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{tv}</text>')
    for bv in [12, 14, 16, 18, 20]:
        xx, _ = map_b(bv, y_min_b)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14:.1f}" text-anchor="middle" class="tick">{bv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Group P3A by bit-length
    bits_3a = sorted(set(r["bits"] for r in p3a_rows))
    series_b = [
        ("dp_n13_k1_w", "#dc2626", "", f"DP N^(1/3) K=1 (slope {p3a_sum['ols_dp_n13_k1']['slope']:.3f})"),
        ("bsgs_n14_w", "#ea580c", "4,2", f"BSGS N^(1/4) (slope {p3a_sum['ols_bsgs_n14']['slope']:.3f})"),
        ("bsgs_n13_w", "#d97706", "", f"BSGS N^(1/3) (slope {p3a_sum['ols_bsgs_n13']['slope']:.3f})"),
        ("bsgs_n12_w", "#2563eb", "", f"BSGS N^(1/2) (slope {p3a_sum['ols_bsgs_n12']['slope']:.3f})"),
        ("rho_w", "#059669", "", f"O(1) W=16 Rho 720B (slope {p3a_sum['ols_rho']['slope']:.3f})"),
    ]
    for key, col, dash, _ in series_b:
        pts = []
        for b in bits_3a:
            vals = [r[key] for r in p3a_rows if r["bits"] == b]
            pts.append(map_b(b, math.log2(sum(vals) / len(vals))))
        poly(pts, col, "2.0", dash)
        for xx, yy in pts:
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="2.8" fill="{col}"/>')

    # Smooth Pohlig-Hellman control (Panel 2)
    bits_2 = sorted(set(r["bits"] for r in p2_rows))
    pts_sm = []
    for b in bits_2:
        vals = [r["total_group_ops"] for r in p2_rows if r["bits"] == b]
        pts_sm.append(map_b(b, math.log2(sum(vals) / len(vals))))
    poly(pts_sm, "#7c3aed", "2.2", "5,2")
    for xx, yy in pts_sm:
        svg.append(f'<rect x="{xx-2.7:.1f}" y="{yy-2.7:.1f}" width="5.4" height="5.4" fill="#7c3aed"/>')

    lx, ly = gx0 + 8, gy0 + 8
    svg.append(f'<rect x="{lx-4}" y="{ly-6}" width="218" height="86" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    leg_b = [(col, lbl) for _, col, _, lbl in series_b] + [
        ("#7c3aed", f"Smooth PH S<=7 (slope {p2_sum['ols_total_ops']['slope']:.3f})")
    ]
    for idx, (col, lbl) in enumerate(leg_b):
        yy = ly + 4 + idx * 12.8
        svg.append(f'<line x1="{lx}" y1="{yy:.1f}" x2="{lx+14}" y2="{yy:.1f}" stroke="{col}" stroke-width="2.1"/>')
        svg.append(f'<text x="{lx+19}" y="{yy+3:.1f}" class="note">{esc(lbl)}</text>')
    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Curve Bit-Length b (log2 Single-Target Total Work W_tot = P + T_online)</text>'
    )

    # =========================================================================
    # PANEL C: Compact Bit-Advice Sketch Zero-Compression Wall (Panel 3B, 28,000 targets)
    # =========================================================================
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Compact Bit-Advice Sketch Wall (28 Cold Curves, 28,000 Targets)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 44, pw - 80, ph - 94
    y_min_c, y_max_c = 0.43, 0.57

    def map_c(idx, val):
        return (
            gx0 + (idx + 0.5) / 28.0 * gw,
            gy0 + gh - (val - y_min_c) / (y_max_c - y_min_c) * gh,
        )

    for tv in [0.44, 0.47, 0.50, 0.53, 0.56]:
        _, yy = map_c(0, tv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{tv:.2f}</text>')
    # Null 0.50 line and +/- 0.06 leak threshold
    _, y50 = map_c(0, 0.50)
    _, yhi = map_c(0, 0.56)
    _, ylo = map_c(0, 0.44)
    svg.append(f'<line x1="{gx0}" y1="{y50:.1f}" x2="{gx0+gw}" y2="{y50:.1f}" stroke="#0f172a" stroke-width="1.2" stroke-dasharray="4,3"/>')
    svg.append(f'<line x1="{gx0}" y1="{yhi:.1f}" x2="{gx0+gw}" y2="{yhi:.1f}" stroke="#dc2626" stroke-width="1.0" stroke-dasharray="3,3"/>')
    svg.append(f'<line x1="{gx0}" y1="{ylo:.1f}" x2="{gx0+gw}" y2="{ylo:.1f}" stroke="#dc2626" stroke-width="1.0" stroke-dasharray="3,3"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    for i, r in enumerate(p3b_rows):
        xx, yh = map_c(i, r["hash_roc_auc"])
        _, yp = map_c(i, r["prefix_roc_auc"])
        svg.append(f'<circle cx="{xx:.1f}" cy="{yh:.1f}" r="3.2" fill="#2563eb" fill-opacity="0.85"/>')
        svg.append(f'<rect x="{xx-2.6:.1f}" y="{yp-2.6:.1f}" width="5.2" height="5.2" fill="#059669" fill-opacity="0.8"/>')
        if i % 4 == 0:
            svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14:.1f}" text-anchor="middle" class="tick">{r["bits"]}b</text>')

    lx, ly = gx0 + 8, gy0 + 8
    svg.append(f'<rect x="{lx-4}" y="{ly-6}" width="318" height="44" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<circle cx="{lx+5}" cy="{ly+5}" r="3.2" fill="#2563eb"/>')
    svg.append(f'<text x="{lx+14}" y="{ly+8}" class="note">Coord-Hash S=N^(1/3) AUC: {p3b_sum["mean_hash_roc_auc"]:.4f} (MI={p3b_sum["mean_hash_mi_bc_bits"]:.5f} b)</text>')
    svg.append(f'<rect x="{lx+2.4}" y="{ly+17}" width="5.2" height="5.2" fill="#059669"/>')
    svg.append(f'<text x="{lx+14}" y="{ly+23}" class="note">Compressed-Prefix AUC: {p3b_sum["mean_prefix_roc_auc"]:.4f} | 0/28 leaks, max|Z|={p3b_sum["max_abs_z"]:.2f}</text>')
    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Cold Prime-Order Curve Index (12..18b, Out-of-Sample LSB(k) ROC-AUC)</text>'
    )

    # =========================================================================
    # PANEL D: E2E Head-to-Head Peak RAM vs 18b Total Work (Panel 4) + Lean 4 Summary
    # =========================================================================
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. E2E Head-to-Head at 18b: RAM vs Work (112/112 Solves/Arm)</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 44, pw - 84, ph - 94
    # Log2(RAM bytes) on X [9..14], Log2(Work at 18b) on Y [9..13.2]
    x_min_d, x_max_d = 9.0, 14.2
    y_min_d, y_max_d = 8.8, 13.4

    def map_d(xv, yv):
        return (
            gx0 + (xv - x_min_d) / (x_max_d - x_min_d) * gw,
            gy0 + gh - (yv - y_min_d) / (y_max_d - y_min_d) * gh,
        )

    for tv in [9, 10, 11, 12, 13]:
        _, yy = map_d(x_min_d, tv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{tv}</text>')
    for xv in [9.5, 10.5, 11.5, 12.5, 13.5]:
        xx, _ = map_d(xv, y_min_d)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14:.1f}" text-anchor="middle" class="tick">{int(round(2**xv))} B</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    arms = data["panel4_head_to_head"]["arms"]
    arm_styles = {
        "pollard_rho_neg_w16": ("#059669", "W=16 Neg Rho (720 B, 710 w)", 8, -10),
        "bsgs_n12": ("#2563eb", "BSGS N^(1/2) (11.5 KiB, 722 w)", -155, -10),
        "bsgs_n13": ("#d97706", "BSGS N^(1/3) (1.5 KiB, 1,992 w)", 10, 4),
        "dp_precomp_n13_k1": ("#dc2626", "DP N^(1/3) K=1 (2.3 KiB, 5,790 w)", 10, 4),
    }
    for arm in arms:
        col, label, dx, dy = arm_styles[arm["name"]]
        xx, yy = map_d(math.log2(arm["ram_18b_bytes"]), math.log2(arm["w_18b"]))
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="6.0" fill="{col}" stroke="#ffffff" stroke-width="1.5"/>')
        svg.append(f'<text x="{xx+dx:.1f}" y="{yy+dy:.1f}" class="lbl" style="fill:{col}">{esc(label)}</text>')

    # Lean 4 certification badge inside Panel D
    bx, by = gx0 + 10, gy0 + 10
    svg.append(f'<rect x="{bx}" y="{by}" width="290" height="58" fill="#f1f5f9" stroke="#94a3b8" rx="4"/>')
    svg.append(f'<text x="{bx+8}" y="{by+16}" class="lbl">Panel 5: Core Lean 4 v4.34.1 Formalization</text>')
    svg.append(f'<text x="{bx+8}" y="{by+31}" class="note">215 constructive thms | 0 sorry | [propext, Quot.sound] only</text>')
    svg.append(f'<text x="{bx+8}" y="{by+46}" class="note">secp256k1: S=2^64 =&gt; T&gt;2^95; Shoup P+T&gt;2^127; S+T&gt;2^85</text>')
    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Peak Live Working-Set RAM (Bytes, log2) vs 18b Single-Target Work (log2)</text>'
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
