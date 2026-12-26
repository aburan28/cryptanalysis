#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-fp6-jv-walk-charged/results.json.
"""
import json
import math
import subprocess
from pathlib import Path


def main() -> None:
    study_dir = Path(__file__).resolve().parent
    repo_root = study_dir.parent.parent
    data = json.loads(
        (repo_root / "benchmarks" / "20261225-fp6-jv-walk-charged" / "results.json").read_text()
    )

    p1 = data["panel1_rows"]
    p2 = data["panel2_rows"]
    p3_dens = data["panel3_density"]
    p3_walks = data["panel3_live_walks"]
    s = data["summary"]

    # Aggregate Panel 2 by prime (Arm U geometric mean across curves per prime)
    by_p = {}
    for row in p2:
        p = row["p"]
        u = [a for a in row["arms"] if a["arm"] == "U"][0]
        by_p.setdefault(p, []).append((row, u))

    def gmean(vals):
        return math.exp(sum(math.log(max(v, 1e-12)) for v in vals) / len(vals))

    p_list = sorted(by_p.keys())
    weak_w0, weak_w01, weak_w1 = [], [], []
    walk2_w0, walk23_w0, walk23_w1 = [], [], []
    shares = []
    for p in p_list:
        items = by_p[p]
        weak_w0.append(gmean([u["weak_u2"]["layer_a_plus_w0"] for _, u in items]))
        weak_w01.append(gmean([u["weak_u2"]["layer_a_plus_w01"] for _, u in items]))
        weak_w1.append(gmean([u["weak_u2"]["layer_a_plus_w1"] for _, u in items]))
        walk2_w0.append(gmean([u["generic_walk2_u2"]["layer_a_plus_w0"] for _, u in items]))
        walk23_w0.append(gmean([u["generic_walk23_u2"]["layer_a_plus_w0"] for _, u in items]))
        walk23_w1.append(gmean([u["generic_walk23_u2"]["layer_a_plus_w1"] for _, u in items]))
        pm = items[0][1]["phase_muls"]
        tot = max(pm["total"], 1.0)
        shares.append((p, pm["enum"] / tot, pm["sieve"] / tot, pm["descent"] / tot, pm["la"] / tot))

    # Also include Panel 1 Arm U2 w=0 & w=1 for continuous ladder 17..1823
    p1_by_p = {}
    for r in p1:
        p1_by_p.setdefault(r["p"], []).append(r)
    full_p = sorted(p1_by_p.keys()) + p_list
    full_weak_w0 = [gmean([r["weak_u2"]["layer_a_plus_w0"] for r in p1_by_p[p]]) for p in sorted(p1_by_p.keys())] + weak_w0
    full_weak_w1 = [gmean([r["weak_u2"]["layer_a_plus_w1"] for r in p1_by_p[p]]) for p in sorted(p1_by_p.keys())] + weak_w1

    W, H = 1120, 760
    svg = []
    svg.append(f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">')
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16.5px; font-weight: 700; }
  .subtitle { font-size: 9.8px; fill: #4a5568; }
  .ptitle { font-size: 12.2px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.2px; fill: #475569; }
  .lbl { font-size: 9.8px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.9px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')
    svg.append(
        '<text x="22" y="27" class="title">Wave 51A: Joux-Vitse E(F_{p^6}) Weak-Class Cover Sieve vs Walk-Charged Generic Curve &amp; Matched W=16 Rho</text>'
    )
    svg.append(
        f'<text x="22" y="44" class="subtitle">'
        f'FP6-JV-WALK-CHARGED-AUDIT-20261225 | P1 {s["panel1_cover_e2e_verified"]}/{s["panel1_curves"]} E2E cover &amp; '
        f'{s["panel1_rho_w16_verified"]}/{s["panel1_curves"]} rho (p=17..101) | P2 {s["panel2_sieve_relations_verified"]} live verified sieve rels (p=251..1823) | '
        f'47 Lean 4 thms (0 sorry) | transfers_to_fp=false [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 530, 330),
        (570, 56, 530, 330),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def polyline(pts, color, dash="", width="2.1"):
        pstr = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<polyline fill="none" stroke="{color}" stroke-width="{width}"{da} points="{pstr}"/>')
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.4" fill="{color}" stroke="#ffffff" stroke-width="0.7"/>')

    # -------------------------------------------------------------------------
    # PANEL A: Log-Log Cover / Rho Ratio across p=17..1823 (Weak vs Walk-Charged)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(f'<text x="{px+14}" y="{py+21}" class="ptitle">A. Fully-Charged Cover / Tuned Rho (U2) Across p = 17..1823</text>')
    gx0, gy0, gw, gh = px + 58, py + 38, pw - 80, ph - 88
    lx_min, lx_max = math.log10(14.0), math.log10(2200.0)
    ly_min, ly_max = -2.0, 3.0  # 0.01x to 1000x

    def map_a(p_val, r_val):
        xx = gx0 + (math.log10(p_val) - lx_min) / (lx_max - lx_min) * gw
        yy = gy0 + gh - (math.log10(max(r_val, 0.01)) - ly_min) / (ly_max - ly_min) * gh
        return xx, yy

    for exp in [-2, -1, 0, 1, 2, 3]:
        _, yy = map_a(100, 10 ** exp)
        cls = "grid" if exp != 0 else ""
        if exp == 0:
            svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="#dc2626" stroke-width="1.3" stroke-dasharray="5,4"/>')
        else:
            svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="{cls}"/>')
        lbl = { -2: "0.01x", -1: "0.1x", 0: "1.0x", 1: "10x", 2: "100x", 3: "1000x" }[exp]
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{lbl}</text>')

    for pv in [17, 53, 101, 251, 509, 1009, 1823]:
        xx, _ = map_a(pv, 1.0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{pv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    polyline([map_a(p, r) for p, r in zip(full_p, full_weak_w0)], "#059669")
    polyline([map_a(p, r) for p, r in zip(full_p, full_weak_w1)], "#0d9488", "4,3", "1.9")
    polyline([map_a(p, r) for p, r in zip(p_list, walk23_w0)], "#dc2626")
    polyline([map_a(p, r) for p, r in zip(p_list, walk23_w1)], "#f59e0b", "4,3", "1.9")

    # Direct endpoint annotations
    x_e, y_e = map_a(1823, weak_w0[-1])
    svg.append(f'<text x="{x_e-6:.1f}" y="{y_e+13:.1f}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">Weak U2 w=0: {weak_w0[-1]:.3f}x</text>')
    x_e2, y_e2 = map_a(1823, walk23_w0[-1])
    svg.append(f'<text x="{x_e2-6:.1f}" y="{y_e2-7:.1f}" text-anchor="end" class="note" style="fill:#b91c1c;font-weight:700">Walk23+Cov w=0: {walk23_w0[-1]:.2f}x</text>')

    # Legend
    lx, ly = gx0 + 8, gy0 + 8
    svg.append(f'<rect x="{lx}" y="{ly}" width="224" height="72" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    leg_a = [
        ("#059669", "", "Weak class U2 w=0 (muls only)"),
        ("#0d9488", "4,3", "Weak class U2 w=1 (full A+ adds)"),
        ("#dc2626", "", "Generic + 2,3-walk U2 w=0"),
        ("#f59e0b", "4,3", "Generic + 2,3-walk U2 w=1 (A+)"),
    ]
    for idx, (col, dsh, txt) in enumerate(leg_a):
        yy = ly + 14 + idx * 15
        da = f' stroke-dasharray="{dsh}"' if dsh else ""
        svg.append(f'<line x1="{lx+8}" y1="{yy}" x2="{lx+26}" y2="{yy}" stroke="{col}" stroke-width="2.1"{da}/>')
        svg.append(f'<text x="{lx+32}" y="{yy+3}" class="note">{txt}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Base prime p (log scale; l ~ p^6 / 4)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Ratio cover / rho (log scale)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Section 5a GAE Band (w=0, 0.1, 1) at Historical Primes 1009, 1511, 1823
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(f'<text x="{px+14}" y="{py+21}" class="ptitle">B. Historical Primes (1009, 1511, 1823): GAE Band w in {{0, 0.1, 1}} (U2 A+)</text>')
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 78, ph - 92
    ly_min_b, ly_max_b = -2.0, 0.8  # 0.01x to 6.3x

    def map_b_y(v):
        return gy0 + gh - (math.log10(max(v, 0.01)) - ly_min_b) / (ly_max_b - ly_min_b) * gh

    for v, lbl in [(0.01, "0.01x"), (0.05, "0.05x"), (0.1, "0.1x"), (0.5, "0.5x"), (1.0, "1.0x"), (3.0, "3.0x")]:
        yy = map_b_y(v)
        if v == 1.0:
            svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="#dc2626" stroke-width="1.3" stroke-dasharray="5,4"/>')
        else:
            svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{lbl}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    hist_p = [1009, 1511, 1823]
    group_w = gw / len(hist_p)
    bar_w = 22
    series_colors = [("#059669", "Weak w=0"), ("#0d9488", "Weak w=1"), ("#2563eb", "+Walk2 w=0"), ("#dc2626", "+Walk23 w=0"), ("#f59e0b", "+Walk23 w=1")]
    for gi, hp in enumerate(hist_p):
        idx = p_list.index(hp)
        vals = [weak_w0[idx], weak_w1[idx], walk2_w0[idx], walk23_w0[idx], walk23_w1[idx]]
        cx = gx0 + gi * group_w + group_w * 0.5
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="lbl">p = {hp}</text>')
        start_x = cx - (len(vals) * (bar_w + 3)) / 2
        for bi, val in enumerate(vals):
            bx = start_x + bi * (bar_w + 3)
            by = map_b_y(val)
            bh = (gy0 + gh) - by
            col = series_colors[bi][0]
            svg.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bar_w}" height="{max(bh, 1.0):.1f}" fill="{col}" fill-opacity="0.86" rx="2"/>')
            svg.append(f'<text x="{bx+bar_w/2:.1f}" y="{by-4:.1f}" text-anchor="middle" class="tick" style="font-size:7.6px">{val:.2f}</text>')

    # Legend strip at top of Panel B
    for bi, (col, lbl) in enumerate(series_colors):
        lx = gx0 + 4 + bi * 89
        svg.append(f'<rect x="{lx}" y="{py+27}" width="9" height="9" fill="{col}" rx="1.5"/>')
        svg.append(f'<text x="{lx+12}" y="{py+35}" class="tick" style="font-size:8.3px">{lbl}</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Ratio vs U2 rho (log)</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Panel 3 Weak-Locus Density (frac * p^2 -> 3) & Volcano Exhaustion
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(f'<text x="{px+14}" y="{py+21}" class="ptitle">C. Weak-Locus Density (frac * p^2 vs 3) &amp; 2-Volcano Crater Obstruction</text>')
    # Left subchart: density frac*q vs p
    gx0, gy0, gw, gh = px + 50, py + 44, 215, ph - 98
    for yv in [0, 1, 2, 3, 4]:
        yy = gy0 + gh - yv / 4.2 * gh
        if yv == 3:
            svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="#2563eb" stroke-width="1.2" stroke-dasharray="5,4"/>')
        else:
            svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}.0</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    bw = 26
    for i, r in enumerate(p3_dens):
        bx = gx0 + 12 + i * 40
        v = r["weak_fraction_times_q"]
        by = gy0 + gh - min(v, 4.1) / 4.2 * gh
        svg.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bw}" height="{gy0+gh-by:.1f}" fill="#3b82f6" fill-opacity="0.82" rx="2"/>')
        svg.append(f'<text x="{bx+bw/2:.1f}" y="{by-4:.1f}" text-anchor="middle" class="tick" style="font-size:8px">{v:.2f}</text>')
        svg.append(f'<text x="{bx+bw/2:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{r["p"]}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">p (111/111 lifts ok; |z|&lt;=2.11)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Weak frac * p^2</text>')

    # Right subchart: Live walk outcomes (2-only vs 2,3-isogeny pooled over p=17,37,53)
    rx0, ry0, rw, rh = px + 310, py + 44, 195, ph - 98
    w2_f = sum(r["found"] for r in p3_walks if r["mode"] == "2-isogeny-only")
    w2_e = sum(r["crater_exhausted"] for r in p3_walks if r["mode"] == "2-isogeny-only")
    w2_c = sum(r["capped"] for r in p3_walks if r["mode"] == "2-isogeny-only")
    w2_t = max(w2_f + w2_e + w2_c, 1)
    w23_f = sum(r["found"] for r in p3_walks if r["mode"] == "2,3-isogeny")
    w23_e = sum(r["crater_exhausted"] for r in p3_walks if r["mode"] == "2,3-isogeny")
    w23_c = sum(r["capped"] for r in p3_walks if r["mode"] == "2,3-isogeny")
    w23_t = max(w23_f + w23_e + w23_c, 1)
    for pct in [0, 25, 50, 75, 100]:
        yy = ry0 + rh - pct / 100.0 * rh
        svg.append(f'<line x1="{rx0}" y1="{yy:.1f}" x2="{rx0+rw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{rx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{pct}%</text>')
    svg.append(f'<line x1="{rx0}" y1="{ry0}" x2="{rx0}" y2="{ry0+rh}" class="axis"/>')
    svg.append(f'<line x1="{rx0}" y1="{ry0+rh}" x2="{rx0+rw}" y2="{ry0+rh}" class="axis"/>')

    bars_w = [
        ("2-only", w2_f / w2_t, w2_e / w2_t, w2_c / w2_t),
        ("2,3-walk", w23_f / w23_t, w23_e / w23_t, w23_c / w23_t),
    ]
    for bi, (lbl, pf, pe, pc) in enumerate(bars_w):
        bx = rx0 + 28 + bi * 86
        bw2 = 48
        y_cur = ry0 + rh
        for frac, col in [(pf, "#059669"), (pe, "#dc2626"), (pc, "#94a3b8")]:
            h_seg = frac * rh
            y_cur -= h_seg
            svg.append(f'<rect x="{bx:.1f}" y="{y_cur:.1f}" width="{bw2}" height="{h_seg:.1f}" fill="{col}" fill-opacity="0.88"/>')
        svg.append(f'<text x="{bx+bw2/2:.1f}" y="{ry0+rh+14}" text-anchor="middle" class="lbl">{lbl}</text>')
        svg.append(f'<text x="{bx+bw2/2:.1f}" y="{ry0-6}" text-anchor="middle" class="note">exh {pe*100:.0f}%</text>')
    svg.append(f'<text x="{rx0+rw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="note">Green=hit, Red=crater exh, Gray=cap</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Cover Phase Shares (Enum / Sieve / Nagao F4 Descent / Sparse LA)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(f'<text x="{px+14}" y="{py+21}" class="ptitle">D. Weak-Class Cover Phase Shares (Arm U Muls) &amp; Prime-Field Verdict</text>')
    gx0, gy0, gw, gh = px + 54, py + 48, pw - 80, ph - 122
    for pct in [0, 25, 50, 75, 100]:
        yy = gy0 + gh - pct / 100.0 * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{pct}%</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    ph_cols = [("#2563eb", "Enum"), ("#0ea5e9", "Sieve"), ("#f59e0b", "Nagao F4 Descent"), ("#7c3aed", "Sparse LA")]
    for i, (col, lbl) in enumerate(ph_cols):
        lx = gx0 + i * 112
        svg.append(f'<rect x="{lx}" y="{py+30}" width="9" height="9" fill="{col}" rx="1.5"/>')
        svg.append(f'<text x="{lx+12}" y="{py+38}" class="tick" style="font-size:8.6px">{lbl}</text>')

    bw3 = 46
    step_x = gw / len(shares)
    for i, (pv, se, ss, sd, sla) in enumerate(shares):
        bx = gx0 + i * step_x + (step_x - bw3) / 2
        y_cur = gy0 + gh
        for frac, col in [(se, "#2563eb"), (ss, "#0ea5e9"), (sd, "#f59e0b"), (sla, "#7c3aed")]:
            h_seg = frac * gh
            y_cur -= h_seg
            svg.append(f'<rect x="{bx:.1f}" y="{y_cur:.1f}" width="{bw3}" height="{h_seg:.1f}" fill="{col}" fill-opacity="0.88"/>')
        svg.append(f'<text x="{bx+bw3/2:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="lbl">p={pv}</text>')
        svg.append(f'<text x="{bx+bw3/2:.1f}" y="{gy0+gh+26}" text-anchor="middle" class="tick">LA {sla*100:.1f}%</text>')

    # Verdict callout box at bottom of Panel D
    svg.append(f'<rect x="{px+16}" y="{py+ph-44}" width="{pw-32}" height="32" fill="#f1f5f9" stroke="#cbd5e1" rx="4"/>')
    svg.append(
        f'<text x="{px+24}" y="{py+ph-29}" class="note" style="font-weight:700;fill:#0f172a">'
        f'Resolution: Weak-class sub-rho SURVIVES full F4/LA/hash charging (0.026-0.040x at p=1823);</text>'
    )
    svg.append(
        f'<text x="{px+24}" y="{py+ph-17}" class="note" style="fill:#991b1b">'
        f'2,3-walk pushes generic U2 w=0 ABOVE rho at p=1009..1823 (3.21/2.18/1.69x); prime-field transfer = FALSE.</text>'
    )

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
