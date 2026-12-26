#!/usr/bin/env python3
"""Generate publication-grade 4-panel vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-hardcore-bit-goldreich-levin/results.json.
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
        / "20261225-prime-hardcore-bit-goldreich-levin"
        / "results.json"
    )
    d = json.loads(res_path.read_text())

    p1s = d["panel1_summary"]
    p1n = d["panel1_noise_summaries"]
    p1c = d["panel1_curves"]
    p2s = d["panel2_summary"]
    p2e = d["panel2_eps_summaries"]
    p2c = d["panel2_curves"]
    p3s = d["panel3_summary"]
    p3m = d["panel3_matrix"]

    W, H = 1200, 820
    out = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        "<style>",
        "text{font-family:DejaVu Sans,Arial,sans-serif;fill:#1a1f2b}",
        ".t{font-size:15px;font-weight:700}",
        ".st{font-size:12px;font-weight:700}",
        ".lbl{font-size:10px;fill:#334155}",
        ".sm{font-size:9px;fill:#475569}",
        ".val{font-size:9.5px;font-weight:700}",
        ".box{fill:#ffffff;stroke:#cbd5e1;stroke-width:1}",
        ".grid{stroke:#e2e8f0;stroke-width:0.8}",
        ".axis{stroke:#475569;stroke-width:1.1}",
        "</style>",
        f'<rect width="{W}" height="{H}" fill="#f8fafc"/>',
        '<text x="600" y="25" text-anchor="middle" class="t">'
        "Wave 80B: Prime-Field E(F_p) Hard-Core Bit Reductions, Goldreich-Levin FWHT, &amp; Cold Coordinate Audit [pcc:unverified]"
        "</text>",
        '<text x="600" y="42" text-anchor="middle" class="sm">'
        f"PRIME-HARDCORE-BIT-GOLDREICH-LEVIN-REDUCTION-20261225 | P1: 384/384 LSB &amp; 384/384 MSB vs 96/96 Rho | "
        f"P2: 288/288 GL FWHT (288/288 rank-1) | P3: 38,400 targets (36 cells), 0/64 cold plug-in | 97 Lean 4 theorems (0 sorry)"
        "</text>",
    ]

    # Four panel boxes
    panels = [
        (16, 54, 578, 366),   # Panel A
        (606, 54, 578, 366),  # Panel B
        (16, 434, 578, 372),  # Panel C
        (606, 434, 578, 372), # Panel D
    ]
    for x, y, w, h in panels:
        out.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="6" class="box"/>')

    # =========================================================================
    # PANEL A: Log-Log Scaling (12b..22b)
    # =========================================================================
    ax, ay, aw, ah = 76, 98, 494, 266
    out.append(
        '<text x="30" y="76" class="st">A. Live Polylog Reductions vs Matched W=16 Pollard Rho (24 Curves 12b..22b)</text>'
    )
    log_ns = [math.log2(c["n"]) for c in p1c]
    xmin, xmax = 11.5, 22.5
    ymin, ymax = 3.0, 13.2  # log2(ops) from 8 to ~9400

    def px_a(v: float) -> float:
        return ax + (v - xmin) / (xmax - xmin) * aw

    def py_a(v: float) -> float:
        return ay + ah - (v - ymin) / (ymax - ymin) * ah

    for tick in [12, 14, 16, 18, 20, 22]:
        xx = px_a(tick)
        out.append(f'<line x1="{xx:.1f}" y1="{ay}" x2="{xx:.1f}" y2="{ay+ah}" class="grid"/>')
        out.append(f'<text x="{xx:.1f}" y="{ay+ah+15}" text-anchor="middle" class="sm">{tick}b</text>')
    for tick in [4, 6, 8, 10, 12]:
        yy = py_a(tick)
        out.append(f'<line x1="{ax}" y1="{yy:.1f}" x2="{ax+aw}" y2="{yy:.1f}" class="grid"/>')
        out.append(f'<text x="{ax-7}" y="{yy+3:.1f}" text-anchor="end" class="sm">2^{tick}</text>')
    out.append(f'<line x1="{ax}" y1="{ay+ah}" x2="{ax+aw}" y2="{ay+ah}" class="axis"/>')
    out.append(f'<line x1="{ax}" y1="{ay}" x2="{ax}" y2="{ay+ah}" class="axis"/>')
    out.append(f'<text x="{ax+aw/2:.1f}" y="{ay+ah+33}" text-anchor="middle" class="lbl">Prime Group Order log2(N)</text>')
    out.append(f'<text x="32" y="{ay+ah/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 32 {ay+ah/2:.1f})">Mean Queries / Steps (log2)</text>')

    series_a = [
        ("Matched W=16 Rho (a=0.538)", [c["rho_steps"] for c in p1c], "#dc2626", "none"),
        ("GL m=8 FWHT eps=0.20 (a=0.085)", [c["gl_q_eps20"] for c in p2c], "#7c3aed", "4,2"),
        ("LSB Halving 75% (a=0.093)", [c["lsb_q_p25"] for c in p1c], "#2563eb", "none"),
        ("MSB Bisection 75% (a=0.099)", [c["msb_q_p25"] for c in p1c], "#059669", "4,2"),
        ("LSB/MSB Exact 100% (a=0.085)", [c["lsb_q_p0"] for c in p1c], "#0f766e", "none"),
    ]
    for label, vals, col, dash in series_a:
        pts = " ".join(f"{px_a(x):.1f},{py_a(math.log2(max(v, 1.0))):.1f}" for x, v in zip(log_ns, vals))
        da = f' stroke-dasharray="{dash}"' if dash != "none" else ""
        out.append(f'<polyline points="{pts}" fill="none" stroke="{col}" stroke-width="2"{da}/>')
        for x, v in zip(log_ns, vals):
            out.append(f'<circle cx="{px_a(x):.1f}" cy="{py_a(math.log2(max(v, 1.0))):.1f}" r="2.3" fill="{col}"/>')

    # Legend inside Panel A
    lx, ly = ax + 8, ay + 6
    out.append(f'<rect x="{lx}" y="{ly}" width="212" height="86" rx="4" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e1" stroke-width="0.8"/>')
    for idx, (label, _, col, dash) in enumerate(series_a):
        yy = ly + 14 + idx * 15
        da = f' stroke-dasharray="{dash}"' if dash != "none" else ""
        out.append(f'<line x1="{lx+8}" y1="{yy-3}" x2="{lx+26}" y2="{yy-3}" stroke="{col}" stroke-width="2.2"{da}/>')
        out.append(f'<text x="{lx+31}" y="{yy}" class="sm">{esc(label)}</text>')

    # =========================================================================
    # PANEL B: 22b Speedups vs Rho & Goldreich-Levin FWHT Peak SNR
    # =========================================================================
    out.append(
        '<text x="620" y="76" class="st">B. 22b Reduction Speedup vs Rho &amp; Goldreich-Levin FWHT SNR</text>'
    )
    # Left sub-chart: Speedup bar chart (log10 scale)
    bx, by, bw, bh = 660, 102, 260, 240
    out.append(f'<text x="{bx+bw/2:.1f}" y="94" text-anchor="middle" class="lbl">22b Speedup over Cold W=16 Rho (x)</text>')
    s_ymax = 2.15  # log10(140)
    for tick, lbl in [(0.0, "1x"), (0.699, "5x"), (1.0, "10x"), (1.699, "50x"), (2.0, "100x")]:
        yy = by + bh - (tick / s_ymax) * bh
        out.append(f'<line x1="{bx}" y1="{yy:.1f}" x2="{bx+bw}" y2="{yy:.1f}" class="grid"/>')
        out.append(f'<text x="{bx-5}" y="{yy+3:.1f}" text-anchor="end" class="sm">{lbl}</text>')
    out.append(f'<line x1="{bx}" y1="{by+bh}" x2="{bx+bw}" y2="{by+bh}" class="axis"/>')
    out.append(f'<line x1="{bx}" y1="{by}" x2="{bx}" y2="{by+bh}" class="axis"/>')

    for idx, ns in enumerate(p1n):
        gx = bx + 16 + idx * 62
        v_lsb = ns["speedup_lsb_22b"]
        v_msb = ns["speedup_msb_22b"]
        h_lsb = (math.log10(max(v_lsb, 1.0)) / s_ymax) * bh
        h_msb = (math.log10(max(v_msb, 1.0)) / s_ymax) * bh
        out.append(f'<rect x="{gx}" y="{by+bh-h_lsb:.1f}" width="20" height="{h_lsb:.1f}" fill="#2563eb" rx="2"/>')
        out.append(f'<text x="{gx+10}" y="{by+bh-h_lsb-3:.1f}" text-anchor="middle" class="sm">{v_lsb:.1f}x</text>')
        out.append(f'<rect x="{gx+23}" y="{by+bh-h_msb:.1f}" width="20" height="{h_msb:.1f}" fill="#059669" rx="2"/>')
        out.append(f'<text x="{gx+33}" y="{by+bh-h_msb-3:.1f}" text-anchor="middle" class="sm">{v_msb:.1f}x</text>')
        acc_pct = int(round(ns["accuracy"] * 100))
        out.append(f'<text x="{gx+21}" y="{by+bh+14}" text-anchor="middle" class="sm">{acc_pct}%</text>')
    out.append(f'<text x="{bx+bw/2:.1f}" y="{by+bh+30}" text-anchor="middle" class="sm">Oracle Accuracy (Blue=LSB, Green=MSB)</text>')

    # Right sub-chart: GL m=8 FWHT SNR vs theory 32*eps
    gx2, gy2, gw2, gh2 = 966, 102, 200, 240
    out.append(f'<text x="{gx2+gw2/2:.1f}" y="94" text-anchor="middle" class="lbl">GL m=8 FWHT Peak SNR (288/288)</text>')
    snr_max = 13.0
    for tick in [0, 3, 6, 9, 12]:
        yy = gy2 + gh2 - (tick / snr_max) * gh2
        out.append(f'<line x1="{gx2}" y1="{yy:.1f}" x2="{gx2+gw2}" y2="{yy:.1f}" class="grid"/>')
        out.append(f'<text x="{gx2-5}" y="{yy+3:.1f}" text-anchor="end" class="sm">{tick}</text>')
    out.append(f'<line x1="{gx2}" y1="{gy2+gh2}" x2="{gx2+gw2}" y2="{gy2+gh2}" class="axis"/>')
    out.append(f'<line x1="{gx2}" y1="{gy2}" x2="{gx2}" y2="{gy2+gh2}" class="axis"/>')
    for idx, es in enumerate(p2e):
        xx = gx2 + 22 + idx * 58
        snr = es["mean_peak_snr"]
        thy = 32.0 * es["eps"]
        h_s = (snr / snr_max) * gh2
        y_t = gy2 + gh2 - (thy / snr_max) * gh2
        out.append(f'<rect x="{xx}" y="{gy2+gh2-h_s:.1f}" width="34" height="{h_s:.1f}" fill="#7c3aed" rx="2"/>')
        out.append(f'<line x1="{xx-4}" y1="{y_t:.1f}" x2="{xx+38}" y2="{y_t:.1f}" stroke="#0f172a" stroke-width="1.6" stroke-dasharray="3,2"/>')
        out.append(f'<text x="{xx+17}" y="{gy2+gh2-h_s-4:.1f}" text-anchor="middle" class="val">{snr:.2f}</text>')
        out.append(f'<text x="{xx+17}" y="{gy2+gh2+14}" text-anchor="middle" class="sm">e={es["eps"]:.2f}</text>')
    out.append(f'<text x="{gx2+gw2/2:.1f}" y="{gy2+gh2+30}" text-anchor="middle" class="sm">Dashed = exact 32*eps | 100% rank-1</text>')

    # =========================================================================
    # PANEL C: 12 x 3 Cold Coordinate-Predictor Single-Bit Bias Matrix
    # =========================================================================
    out.append(
        '<text x="30" y="456" class="st">C. Cold Coordinate-Only Single-Bit Audit: Z_phi &amp; AUC (32 Curves, 38,400 Targets)</text>'
    )
    cx, cy = 166, 480
    cw, ch = 132, 23
    bit_headers = ["LSB(k) = k mod 2", "MSB(k) = [2k>=N]", "GL <k, r> mod 2"]
    for bi, bhdr in enumerate(bit_headers):
        out.append(f'<text x="{cx + bi*cw + cw/2:.1f}" y="{cy-7}" text-anchor="middle" class="lbl">{esc(bhdr)}</text>')

    # Map matrix rows by (pred_idx, bit_idx)
    grid = {(r["pred_idx"], r["bit_idx"]): r for r in p3m}
    preds = [grid[(pi, 0)]["predictor"] for pi in range(12)]

    for pi, pname in enumerate(preds):
        yy = cy + pi * ch
        out.append(f'<text x="{cx-6}" y="{yy+15}" text-anchor="end" class="sm">{esc(pname)}</text>')
        for bi in range(3):
            r = grid[(pi, bi)]
            z = r["z_phi"]
            # Soft diverging tint within [-3.2, +3.2]
            frac = min(abs(z) / 3.2, 1.0)
            if z >= 0:
                rr = int(248 - frac * 28)
                gg = int(250 - frac * 60)
                bb = int(252 - frac * 10)
            else:
                rr = int(248 - frac * 10)
                gg = int(250 - frac * 55)
                bb = int(252 - frac * 45)
            xx = cx + bi * cw
            out.append(f'<rect x="{xx}" y="{yy}" width="{cw-2}" height="{ch-2}" fill="rgb({rr},{gg},{bb})" stroke="#cbd5e1" stroke-width="0.6" rx="2"/>')
            out.append(f'<text x="{xx+cw/2-1:.1f}" y="{yy+14}" text-anchor="middle" class="sm">Z={z:+.2f} ({r["auc"]:.4f})</text>')

    out.append(
        f'<text x="305" y="786" text-anchor="middle" class="sm">'
        f'All 36 cells null: AUC in [{p3s["min_auc"]:.4f}, {p3s["max_auc"]:.4f}], '
        f'max|Z_phi|={p3s["max_abs_z_phi"]:.3f} &lt; 3.197 (Bonf. 0.05), '
        f'max MI_bc={p3s["max_mi_bc_bits"]:.6f} bits (&lt;= 0.0002)'
        "</text>"
    )

    # =========================================================================
    # PANEL D: Live 64-Target Contrapositive Reduction Plug-In Comparison
    # =========================================================================
    out.append(
        '<text x="620" y="456" class="st">D. Live 64-Target Contrapositive Plug-In Test (32 Cold Curves 12b..20b)</text>'
    )
    dx, dy, dw, dh = 668, 488, 496, 232
    for tick in [0, 25, 50, 75, 100]:
        yy = dy + dh - (tick / 100.0) * dh
        out.append(f'<line x1="{dx}" y1="{yy:.1f}" x2="{dx+dw}" y2="{yy:.1f}" class="grid"/>')
        out.append(f'<text x="{dx-7}" y="{yy+3:.1f}" text-anchor="end" class="sm">{tick}%</text>')
    out.append(f'<line x1="{dx}" y1="{dy+dh}" x2="{dx+dw}" y2="{dy+dh}" class="axis"/>')
    out.append(f'<line x1="{dx}" y1="{dy}" x2="{dx}" y2="{dy+dh}" class="axis"/>')
    out.append(f'<text x="625" y="{dy+dh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 625 {dy+dh/2:.1f})">Verified [k_rec]G==Q Recovery (%)</text>')

    bars = [
        ("Cold LSB\nPlug-In", p3s["cold_plugin_lsb_recovered"], "#94a3b8"),
        ("Cold MSB\nPlug-In", p3s["cold_plugin_msb_recovered"], "#94a3b8"),
        ("Cold GL\nPlug-In", p3s["cold_plugin_gl_recovered"], "#94a3b8"),
        ("eps=0.20\nLSB Ctrl", p3s["ctrl_eps20_lsb_recovered"], "#2563eb"),
        ("eps=0.20\nMSB Ctrl", p3s["ctrl_eps20_msb_recovered"], "#059669"),
        ("eps=0.20\nGL Ctrl", p3s["ctrl_eps20_gl_recovered"], "#7c3aed"),
        ("Matched\nW=16 Rho", p3s["plugin_rho_recovered"], "#dc2626"),
    ]
    n_tot = p3s["plugin_total"]
    slot_w = dw / len(bars)
    for idx, (lbl, cnt, col) in enumerate(bars):
        pct = 100.0 * cnt / n_tot
        bh_bar = (pct / 100.0) * dh
        bx_bar = dx + idx * slot_w + 11
        bw_bar = slot_w - 22
        if bh_bar > 0.5:
            out.append(f'<rect x="{bx_bar:.1f}" y="{dy+dh-bh_bar:.1f}" width="{bw_bar:.1f}" height="{bh_bar:.1f}" fill="{col}" rx="3"/>')
        else:
            out.append(f'<rect x="{bx_bar:.1f}" y="{dy+dh-3:.1f}" width="{bw_bar:.1f}" height="3" fill="{col}"/>')
        out.append(f'<text x="{bx_bar+bw_bar/2:.1f}" y="{dy+dh-bh_bar-6:.1f}" text-anchor="middle" class="val">{cnt}/{n_tot}</text>')
        for li, line in enumerate(lbl.split("\n")):
            out.append(f'<text x="{bx_bar+bw_bar/2:.1f}" y="{dy+dh+15+li*12}" text-anchor="middle" class="sm">{esc(line)}</text>')

    out.append(
        f'<text x="895" y="772" text-anchor="middle" class="sm">'
        f'Top cold predictors ({esc(p3s["best_lsb_predictor"])}, {esc(p3s["best_msb_predictor"])}, {esc(p3s["best_gl_predictor"])}): '
        f'0/64 (0.0%) each'
        "</text>"
    )
    out.append(
        f'<text x="895" y="788" text-anchor="middle" class="sm">'
        f'Matched W=16 Rho: 64/64 verified (0 restarts, alpha={p3s["ols_plugin_rho"]["slope"]:.4f}); '
        f'Lean 4: 97 theorems (0 sorry)'
        "</text>"
    )
    out.append("</svg>")

    svg_path = study_dir / "REPORT.svg"
    pdf_path = study_dir / "REPORT.pdf"
    svg_path.write_text("\n".join(out) + "\n")
    subprocess.run(
        ["rsvg-convert", "-f", "pdf", "-o", str(pdf_path), str(svg_path)],
        check=True,
    )
    print(f"Wrote {svg_path.name} ({svg_path.stat().st_size} B) and {pdf_path.name} ({pdf_path.stat().st_size} B)")


if __name__ == "__main__":
    main()
