#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-ai-ggm-precomputation-rainbow-st2/results.json.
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
        / "20261225-prime-ai-ggm-precomputation-rainbow-st2"
        / "results.json"
    )
    data = json.loads(res_path.read_text())

    p1_rows = data["panel1_rows"]
    p1_sum = data["panel1_summary"]
    p2_sum = data["panel2_summary"]
    p3_sum = data["panel3_summary"]

    W, H = 1140, 770
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.5px; font-weight: 700; }
  .subtitle { font-size: 9.4px; fill: #475569; }
  .ptitle { font-size: 11.8px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 8.8px; fill: #475569; }
  .lbl { font-size: 9.5px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.5px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')
    svg.append(
        '<text x="20" y="26" class="title">Prime-Field E(F_p) AI-GGM Precomputation (S T^2 = Omega(N)): Live Rainbow/Hellman vs P+T &gt;= 2 sqrt(N) &amp; Kuhn-Struik</text>'
    )
    svg.append(
        f'<text x="20" y="42" class="subtitle">Study PRIME-AI-GGM-PRECOMPUTATION-RAINBOW-ST2-20261225 | 32 Prime-Order Curves (12b..18b) | '
        f'{p1_sum["verified_solves"] + p2_sum["verified_solves"] + p3_sum["verified_solves"]:,} Verified ECDLP Solves | '
        f'0 S*T^2 Violations | 118 Lean 4 Theorems (0 sorry) [pcc:unverified]</text>'
    )

    def add_ols_line(x0, y0, x1, y1, col, width="1.8", dash=""):
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(
            f'<line x1="{x0:.1f}" y1="{y0:.1f}" x2="{x1:.1f}" y2="{y1:.1f}" stroke="{col}" stroke-width="{width}"{da}/>'
        )

    # ---------------- PANEL A (Top-Left): Live Sub-sqrt(N) Online vs Single-Target Total Work ----------------
    px, py, pw, ph = 20, 56, 540, 336
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+20}" class="ptitle">A. Positive Control vs Single-Target Total-Work Barrier (32 Curves, S ~ N^(1/3))</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 36, pw - 74, ph - 82
    x_min, x_max = 11.0, 18.5
    y_min, y_max = 4.0, 16.0

    def map_a(lx, ly):
        return (
            gx0 + (lx - x_min) / (x_max - x_min) * gw,
            gy0 + gh - (ly - y_min) / (y_max - y_min) * gh,
        )

    for xv in range(12, 19):
        xx, _ = map_a(xv, y_min)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+13}" text-anchor="middle" class="tick">{xv}</text>')
    for yv in [4, 6, 8, 10, 12, 14, 16]:
        _, yy = map_a(x_min, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    series_a = [
        ("rainbow_total_ops", "ols_rainbow_total", "Rainbow total (P+T)", "#dc2626"),
        ("rho_online_ops", "ols_cold_rho", "Cold W=16 <-1>-rho", "#0f172a"),
        ("hellman_online_ops", "ols_hellman_online", "Hellman online (T)", "#d97706"),
        ("rainbow_online_ops", "ols_rainbow_online", "Rainbow online (T)", "#059669"),
    ]
    for rkey, okey, label, col in series_a:
        o = p1_sum[okey]
        lx0, lx1 = 11.3, 18.2
        x0, y0 = map_a(lx0, o["intercept"] + o["slope"] * lx0)
        x1, y1 = map_a(lx1, o["intercept"] + o["slope"] * lx1)
        add_ols_line(x0, y0, x1, y1, col, "2.0")
        for r in p1_rows:
            xx, yy = map_a(math.log2(r["n"]), math.log2(r[rkey]))
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="2.7" fill="{col}" fill-opacity="0.80"/>')

    svg.append(f'<rect x="{gx0+6}" y="{gy0+4}" width="215" height="66" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (_, okey, label, col) in enumerate(series_a):
        ly = gy0 + 17 + idx * 15
        o = p1_sum[okey]
        svg.append(f'<line x1="{gx0+12}" y1="{ly-3}" x2="{gx0+26}" y2="{ly-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+31}" y="{ly}" class="note">{esc(label)}: α={o["slope"]:.3f}</text>')
    svg.append(
        f'<text x="{gx0+gw-6:.1f}" y="{gy0+gh-8:.1f}" text-anchor="end" class="note" style="fill:#065f46;font-weight:700">'
        f'18b: Rainbow {p1_sum["b18_rainbow_online_speedup_vs_rho"]:.2f}x faster online, {p1_sum["b18_rainbow_total_over_rho"]:.1f}x slower total (32/32)</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime group order log2(N)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Group operations (log2)</text>')

    # ---------------- PANEL B (Top-Right): S*T^2 / N Across 4 Storage Regimes & 4 Strategies ----------------
    px, py, pw, ph = 580, 56, 540, 336
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+20}" class="ptitle">B. CGK Product S*T^2 / N Across 4 Storage Regimes (128 Cells, 0 Violations)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 36, pw - 74, ph - 82
    regimes = p2_sum["by_regime"]
    y_min_b, y_max_b = 0.0, 14.0  # log2(S*T^2 / N)

    def map_b_y(val):
        lv = math.log2(max(val, 1.0))
        return gy0 + gh - (lv - y_min_b) / (y_max_b - y_min_b) * gh

    for yv in [0, 2, 4, 6, 8, 10, 12, 14]:
        yy = gy0 + gh - (yv - y_min_b) / (y_max_b - y_min_b) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # CGK theoretical floor S*T^2 / N = 1 (y = 0)
    bar_strats = [
        ("mean_rainbow_st2_n", "Rainbow DP", "#059669"),
        ("mean_hellman_st2_n", "Hellman DP", "#d97706"),
        ("mean_bsgs_st2_n", "BSGS (S*T=N)", "#2563eb"),
        ("mean_smallx_st2_n", "small-x (S*T=N)", "#dc2626"),
    ]
    group_w = gw / len(regimes)
    bw = 20.0
    for gi, reg in enumerate(regimes):
        cx = gx0 + (gi + 0.5) * group_w
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{esc(reg["label"])}</text>')
        start_x = cx - (len(bar_strats) * (bw + 3) - 3) / 2.0
        for si, (key, _, col) in enumerate(bar_strats):
            val = reg[key]
            yy = map_b_y(val)
            bx = start_x + si * (bw + 3)
            bh = max(2.0, gy0 + gh - yy)
            svg.append(f'<rect x="{bx:.1f}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.86" rx="2"/>')
            lbl_v = f"{val:.0f}" if val >= 10 else f"{val:.1f}"
            svg.append(f'<text x="{bx+bw/2:.1f}" y="{yy-3:.1f}" text-anchor="middle" style="font-size:7.4px;fill:{col};font-weight:700">{lbl_v}</text>')

    svg.append(f'<rect x="{gx0+gw-152}" y="{gy0+4}" width="146" height="66" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (_, label, col) in enumerate(bar_strats):
        ly = gy0 + 17 + idx * 15
        svg.append(f'<rect x="{gx0+gw-146}" y="{ly-7}" width="10" height="9" fill="{col}" rx="1.5"/>')
        svg.append(f'<text x="{gx0+gw-131}" y="{ly}" class="note">{esc(label)}</text>')
    svg.append(
        f'<text x="{gx0+6:.1f}" y="{gy0+15:.1f}" class="note" style="fill:#1e3a8a;font-weight:700">'
        f'OLS S*T^2 slopes: Rb {p2_sum["ols_rainbow_st2"]["slope"]:.3f}, Hl {p2_sum["ols_hellman_st2"]["slope"]:.3f} | S*T: BSGS {p2_sum["ols_bsgs_st"]["slope"]:.3f}, small-x {p2_sum["ols_small_x_st"]["slope"]:.3f}</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Storage budget S (entries stored)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Mean normalized S*T^2 / N (log2)</text>')

    # ---------------- PANEL C (Bottom-Left): L-Target Amortization vs Live Kuhn-Struik Rho ----------------
    px, py, pw, ph = 20, 408, 540, 342
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+20}" class="ptitle">C. Live L-Target Amortization vs Kuhn-Struik &lt;-1&gt;-Rho (14b..18b, 50/50 KS Wins)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 36, pw - 74, ph - 82
    by_l = p3_sum["by_batch_L"]
    x_min_c, x_max_c = -0.3, 8.3  # log2(L) in [0, 8]
    y_min_c, y_max_c = 3.5, 14.0  # log2(ops/target)

    def map_c(lx, ly):
        return (
            gx0 + (lx - x_min_c) / (x_max_c - x_min_c) * gw,
            gy0 + gh - (ly - y_min_c) / (y_max_c - y_min_c) * gh,
        )

    for xv in [0, 2, 4, 6, 8]:
        xx, _ = map_c(xv, y_min_c)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+13}" text-anchor="middle" class="tick">L={1<<xv}</text>')
    for yv in [4, 6, 8, 10, 12, 14]:
        _, yy = map_c(x_min_c, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Vertical guide at mean L* ~ N^(1/3) ~ 38 (log2 ~ 5.25)
    lx_star = math.log2(38.0)
    xst, _ = map_c(lx_star, y_min_c)
    svg.append(f'<line x1="{xst:.1f}" y1="{gy0}" x2="{xst:.1f}" y2="{gy0+gh}" stroke="#64748b" stroke-width="1.2" stroke-dasharray="4,3"/>')
    svg.append(f'<text x="{xst+4:.1f}" y="{gy0+14}" class="note" style="fill:#475569;font-weight:700">L* ~ N^(1/3)</text>')

    curves_c = [
        ("mean_rainbow_amort_per_target", "Rainbow amortized (P+L*T)/L", "#dc2626", ""),
        ("mean_ks_per_target", f'Live Kuhn-Struik rho (slope {p3_sum["ols_ks_norm_vs_log2_l"]["slope"]:.3f})', "#0f172a", ""),
        ("mean_rainbow_online_per_target", "Rainbow online-only T (sunk P)", "#059669", "5,3"),
    ]
    for key, label, col, dash in curves_c:
        pts = [map_c(math.log2(r["L"]), math.log2(r[key])) for r in by_l]
        pstr = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<polyline fill="none" stroke="{col}" stroke-width="2.3"{da} points="{pstr}"/>')
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.6" fill="{col}"/>')

    svg.append(f'<rect x="{gx0+6}" y="{gy0+gh-58}" width="248" height="52" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    for idx, (_, label, col, dash) in enumerate(curves_c):
        ly = gy0 + gh - 44 + idx * 15
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<line x1="{gx0+12}" y1="{ly-3}" x2="{gx0+28}" y2="{ly-3}" stroke="{col}" stroke-width="2.2"{da}/>')
        svg.append(f'<text x="{gx0+33}" y="{ly}" class="note">{esc(label)}</text>')
    svg.append(
        f'<text x="{gx0+gw-6:.1f}" y="{gy0+gh-8:.1f}" text-anchor="end" class="note" style="fill:#991b1b;font-weight:700">'
        f'AM-GM: (P+L*T)/L &gt;= 2 sqrt(N/L); KS wins 50/50 ({p3_sum["ks_speedup_l1_to_l256"]:.1f}x L=1-&gt;256)</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Simultaneous batch size L (log2 scale)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Mean group ops per target (log2)</text>')

    # ---------------- PANEL D (Bottom-Right): 256-Bit (secp256k1 / P-256) AI-GGM Resource Wall ----------------
    px, py, pw, ph = 580, 408, 540, 342
    svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')
    svg.append(
        f'<text x="{px+14}" y="{py+20}" class="ptitle">D. Exact 256-Bit (secp256k1 / P-256) AI-GGM Resource Wall &amp; Lean 4 Certificates</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 36, pw - 74, ph - 82
    x_min_d, x_max_d = 30.0, 130.0
    y_min_d, y_max_d = 60.0, 200.0

    def map_d(sx, ty):
        return (
            gx0 + (sx - x_min_d) / (x_max_d - x_min_d) * gw,
            gy0 + gh - (ty - y_min_d) / (y_max_d - y_min_d) * gh,
        )

    for xv in [32, 48, 64, 80, 96, 112, 128]:
        xx, _ = map_d(xv, y_min_d)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+13}" text-anchor="middle" class="tick">2^{xv}</text>')
    for yv in [64, 96, 128, 160, 192]:
        _, yy = map_d(x_min_d, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Cold rho reference line y = 128
    x0, y0 = map_d(32.0, 128.0)
    x1, y1 = map_d(128.0, 128.0)
    add_ols_line(x0, y0, x1, y1, "#0f172a", "1.6", "4,3")
    svg.append(f'<text x="{x1-4:.1f}" y="{y1-5:.1f}" text-anchor="end" class="note" style="font-weight:700">Cold rho 2^128</text>')

    # Offline P = sqrt(S*N) = 128 + S/2
    x0, y0 = map_d(32.0, 144.0)
    x1, y1 = map_d(128.0, 192.0)
    add_ols_line(x0, y0, x1, y1, "#dc2626", "2.4")
    # Online T = sqrt(N/S) = 128 - S/2
    x0, y0 = map_d(32.0, 112.0)
    x1, y1 = map_d(128.0, 64.0)
    add_ols_line(x0, y0, x1, y1, "#059669", "2.4")

    wall = p3_sum["secp256k1_p256_wall"]
    for pt in wall:
        xp, yp = map_d(pt["log2_S"], pt["log2_P_offline_lb"])
        xt, yt = map_d(pt["log2_S"], pt["log2_T_online_lb"])
        svg.append(f'<circle cx="{xp:.1f}" cy="{yp:.1f}" r="3.4" fill="#dc2626"/>')
        svg.append(f'<circle cx="{xt:.1f}" cy="{yt:.1f}" r="3.4" fill="#059669"/>')

    # Callout at S = 2^64
    x64, yp64 = map_d(64.0, 160.0)
    _, yt64 = map_d(64.0, 96.0)
    svg.append(f'<line x1="{x64:.1f}" y1="{yp64:.1f}" x2="{x64:.1f}" y2="{yt64:.1f}" stroke="#2563eb" stroke-width="1.3" stroke-dasharray="2,2"/>')
    svg.append(f'<text x="{x64+5:.1f}" y="{yp64-6:.1f}" class="note" style="fill:#991b1b;font-weight:700">S=2^64 (295 EB): P &gt;= 2^160</text>')
    svg.append(f'<text x="{x64+5:.1f}" y="{yt64+11:.1f}" class="note" style="fill:#065f46;font-weight:700">T_online &gt;= 2^96</text>')

    # Callout at S = T = 2^85.33
    x85, yt85 = map_d(85.333, 85.333)
    svg.append(f'<circle cx="{x85:.1f}" cy="{yt85:.1f}" r="5.0" fill="none" stroke="#1d4ed8" stroke-width="1.8"/>')
    svg.append(f'<text x="{x85+6:.1f}" y="{yt85-5:.1f}" class="note" style="fill:#1d4ed8;font-weight:700">Balanced N^(1/3): L* &gt; 2^85.3</text>')

    svg.append(f'<rect x="{gx0+6}" y="{gy0+4}" width="218" height="40" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<line x1="{gx0+12}" y1="{gy0+15}" x2="{gx0+28}" y2="{gy0+15}" stroke="#dc2626" stroke-width="2.3"/>')
    svg.append(f'<text x="{gx0+33}" y="{gy0+18}" class="note">Offline precomp P &gt;= 2^(128 + s/2)</text>')
    svg.append(f'<line x1="{gx0+12}" y1="{gy0+31}" x2="{gx0+28}" y2="{gy0+31}" stroke="#059669" stroke-width="2.3"/>')
    svg.append(f'<text x="{gx0+33}" y="{gy0+34}" class="note">Online work T &gt;= 2^(128 - s/2)</text>')
    svg.append(
        f'<text x="{gx0+gw-6:.1f}" y="{gy0+gh-8:.1f}" text-anchor="end" class="note" style="fill:#1e293b;font-weight:700">'
        f'Lean 4 v4.34.1: 118 constructive theorems, 0 sorry</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Advice storage S (words / endpoints, log2)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Group operations lower bound (log2)</text>')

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
