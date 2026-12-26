#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-sat-cdcl-tseitin-ec/results.json.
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
        (repo_root / "benchmarks" / "20261225-prime-sat-cdcl-tseitin-ec" / "results.json").read_text()
    )

    p1a_sum = data["panel1a_summary"]
    p2_rows = data["panel2_rows"]
    p2_sum = data["panel2_summary"]
    p3a_exact = data["panel3a_exact_rows"]
    p3a_capped = data["panel3a_capped_rows"]
    p3a_sum = data["panel3a_summary"]
    p3b_cold = data["panel3b_cold_rows"]
    p3b_ctrl = data["panel3b_ctrl_rows"]
    p3b_sum = data["panel3b_summary"]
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
  .title { font-size: 16px; font-weight: 700; }
  .subtitle { font-size: 9.5px; fill: #475569; }
  .ptitle { font-size: 11.8px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="22" y="27" class="title">Wave 98D: Boolean SAT/CDCL Tseitin Bit-Blasting &amp; Algebraic-Degree Wall on Cold Prime-Order E(F_p)</text>'
    )
    svg.append(
        f'<text x="22" y="44" class="subtitle">'
        f'EXP-PSAT-001 | P1: 48/48 GF(2) XOR-SAT &amp; 16/16 tiny EC-DLP | P2: 72/72 leaky-bit collapse | '
        f'P3A/B: 0/216 forced k-bits, 0/28 ANF hits (28k targets) | P4: 112/112 W=16 rho vs 0/28 CDCL | '
        f'P5: 189 Lean 4 theorems [pcc:unverified]</text>'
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
    # PANEL A: Positive Control B (Leaky-Bit Collapse) vs Cold Unconstrained CDCL
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Control B: Leaky-Bit O(2^r) Collapse vs Cold CDCL Wall</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 40, pw - 78, ph - 88
    xmin, xmax = 3.5, 12.6
    ymin, ymax = -0.3, 10.2

    def map_a(lx: float, ly: float):
        xx = gx0 + (lx - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (ly - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [0, 2, 4, 6, 8, 10]:
        _, yy = map_a(4, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [4, 6, 8, 10, 12]:
        xx, _ = map_a(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Cold exact CDCL trend + points
    c_ols = p3a_sum["ols_log2conf_vs_log2n"]
    poly_path(
        [map_a(3.8, c_ols["intercept"] + c_ols["slope"] * 3.8),
         map_a(11.6, min(ymax, c_ols["intercept"] + c_ols["slope"] * 11.6))],
        "#dc2626", "1.9", "5,3"
    )
    for r in p3a_exact:
        xx, yy = map_a(math.log2(r["order"]), math.log2(max(1, r["conflicts"])))
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.4" fill="#dc2626" stroke="#fff" stroke-width="0.6"/>')
    for r in p3a_capped:
        xx, yy = map_a(math.log2(r["order"]), math.log2(max(1, r["conflicts"])))
        fill = "#991b1b" if r["censored"] else "#dc2626"
        svg.append(f'<rect x="{xx-3.2:.1f}" y="{yy-3.2:.1f}" width="6.4" height="6.4" fill="{fill}" stroke="#fff" stroke-width="0.6"/>')

    # Leaky-bit r=2, 3, 4 means by bitwidth
    r_styles = [(2, "#059669", "ols_r2"), (3, "#2563eb", "ols_r3"), (4, "#d97706", "ols_r4")]
    for r_val, col, ols_k in r_styles:
        pts = []
        for b in [8, 9, 10, 11, 12]:
            sub = [row for row in p2_rows if row["bits"] == b and row["r_unknown"] == r_val]
            mx = statistics.mean(math.log2(row["order"]) for row in sub)
            my = statistics.mean(math.log2(row["conflicts"] + 1) for row in sub)
            pts.append(map_a(mx, my))
        poly_path(pts, col, "2.0")
        for xx, yy in pts:
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.1" fill="{col}" stroke="#fff" stroke-width="0.6"/>')

    # Legend A
    svg.append(f'<rect x="{gx0+6}" y="{gy0+4}" width="248" height="66" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<circle cx="{gx0+16}" cy="{gy0+16}" r="3.4" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+25}" y="{gy0+19}" class="note">Cold CDCL (4..10b): slope {c_ols["slope"]:.3f} (0/216 forced k)</text>')
    svg.append(f'<circle cx="{gx0+16}" cy="{gy0+31}" r="3.1" fill="#d97706"/>')
    svg.append(f'<text x="{gx0+25}" y="{gy0+34}" class="note">Leaky r=4 (24 curves): mean {p2_sum["mean_conflicts_r4"]:.2f}, slope {p2_sum["ols_r4"]["slope"]:.3f}</text>')
    svg.append(f'<circle cx="{gx0+16}" cy="{gy0+45}" r="3.1" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+25}" y="{gy0+48}" class="note">Leaky r=3 (24 curves): mean {p2_sum["mean_conflicts_r3"]:.2f}, slope {p2_sum["ols_r3"]["slope"]:.3f}</text>')
    svg.append(f'<circle cx="{gx0+16}" cy="{gy0+59}" r="3.1" fill="#059669"/>')
    svg.append(f'<text x="{gx0+25}" y="{gy0+62}" class="note">Leaky r=2 (24 curves): mean {p2_sum["mean_conflicts_r2"]:.2f}, slope {p2_sum["ols_r2"]["slope"]:.3f}</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime-order curve size log2(N)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">CDCL conflicts (log2)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Head-to-Head Scaling (Cold CDCL vs W=16 Pollard Rho vs GF(2) XOR-SAT)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Head-to-Head Scaling: Cold CDCL Wall vs W=16 Pollard Rho</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 40, pw - 80, ph - 88
    xmin, xmax = 3.5, 19.0
    ymin, ymax = 0.0, 18.0

    def map_b(lx: float, ly: float):
        xx = gx0 + (lx - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (ly - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [0, 4, 8, 12, 16]:
        _, yy = map_b(4, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [4, 8, 12, 16, 18]:
        xx, _ = map_b(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Reference O(sqrt(N)) slope-0.5 line and O(N) brute-force line
    poly_path([map_b(4.0, 2.0), map_b(18.5, 9.25)], "#94a3b8", "1.2", "3,3")
    # Extrapolated CDCL conflict trend 4..18b
    poly_path(
        [map_b(4.0, max(ymin, c_ols["intercept"] + c_ols["slope"] * 4.0)),
         map_b(18.2, min(ymax, c_ols["intercept"] + c_ols["slope"] * 18.2))],
        "#dc2626", "2.0", "5,3"
    )
    # Pollard rho trend 12..18b
    r_ols = p4_sum["rho_ols_log2steps_vs_log2n"]
    poly_path(
        [map_b(11.5, r_ols["intercept"] + r_ols["slope"] * 11.5),
         map_b(18.5, r_ols["intercept"] + r_ols["slope"] * 18.5)],
        "#059669", "2.0", "5,3"
    )
    for r in p3a_exact:
        xx, yy = map_b(math.log2(r["order"]), math.log2(max(1, r["conflicts"])))
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.0" fill="#dc2626" stroke="#fff" stroke-width="0.5"/>')
    for r in p4_rows:
        xx, yy = map_b(math.log2(r["order"]), math.log2(r["rho_mean_steps"]))
        svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.2" fill="#059669" stroke="#fff" stroke-width="0.5"/>')

    # 18b gap callout
    x18, y18_c = map_b(18.0, math.log2(p4_sum["bits18_proj_cdcl_conflicts"]))
    _, y18_r = map_b(18.0, math.log2(p4_sum["bits18_mean_rho_steps"]))
    svg.append(f'<line x1="{x18:.1f}" y1="{y18_c+4:.1f}" x2="{x18:.1f}" y2="{y18_r-4:.1f}" stroke="#7c3aed" stroke-width="1.6"/>')
    svg.append(
        f'<text x="{x18-6:.1f}" y="{(y18_c+y18_r)/2+3:.1f}" text-anchor="end" class="note" style="fill:#6d28d9;font-weight:700">'
        f'18b: {p4_sum["bits18_proj_conf_over_rho"]:.0f}x conflicts (0/28 solved)</text>'
    )

    # Legend B
    svg.append(f'<rect x="{gx0+6}" y="{gy0+4}" width="262" height="54" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<circle cx="{gx0+16}" cy="{gy0+16}" r="3.2" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+25}" y="{gy0+19}" class="note">Tseitin-CDCL conflicts: slope {c_ols["slope"]:.3f} (R^2={c_ols["r2"]:.2f})</text>')
    svg.append(f'<circle cx="{gx0+16}" cy="{gy0+31}" r="3.2" fill="#059669"/>')
    svg.append(f'<text x="{gx0+25}" y="{gy0+34}" class="note">W=16 Pollard rho (112/112): slope {r_ols["slope"]:.3f}, 720 B RAM</text>')
    svg.append(f'<line x1="{gx0+11}" y1="{gy0+46}" x2="{gx0+21}" y2="{gy0+46}" stroke="#94a3b8" stroke-width="1.4" stroke-dasharray="3,2"/>')
    svg.append(f'<text x="{gx0+25}" y="{gy0+49}" class="note">O(sqrt(N)) slope 0.50 barrier | GF(2) XOR-SAT: 0.144</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Group order log2(N)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Work: CDCL conflicts / Rho steps (log2)</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Cold Boolean ANF / Walsh-Hadamard / Degree-2 Bit-Clause Wall (Panel 3B)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Panel 3B: Cold ANF/Walsh Bit-Correlation Wall (28 Curves, 28k Targets)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 42, pw - 78, ph - 90
    xmin, xmax = 11.5, 18.5
    ymin, ymax = 0.0, 36.0

    def map_c(lx: float, ly: float):
        xx = gx0 + (lx - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (ly - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [0, 5, 10, 15, 20, 25, 30, 35]:
        _, yy = map_c(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    for xv in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_c(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Global Bonferroni threshold line
    zcrit = p3b_sum["z_crit_global"]
    _, yz = map_c(12, zcrit)
    svg.append(f'<line x1="{gx0}" y1="{yz:.1f}" x2="{gx0+gw}" y2="{yz:.1f}" stroke="#d97706" stroke-width="1.6" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{gx0+gw-4}" y="{yz-5:.1f}" text-anchor="end" class="note" style="fill:#b45309;font-weight:700">Global Bonferroni alpha=0.01 (158,928 tests): Z={zcrit:.2f}</text>')

    # Plot cold curves vs shift-XOR controls
    for idx, (rc, rl) in enumerate(zip(p3b_cold, p3b_ctrl)):
        jitter = ((idx % 4) - 1.5) * 0.12
        bx = rc["bits"] + jitter
        xc, yc = map_c(bx, rc["max_z_overall"])
        xl, yl = map_c(bx, rl["max_z_overall"])
        svg.append(f'<circle cx="{xc:.1f}" cy="{yc:.1f}" r="3.4" fill="#2563eb" stroke="#fff" stroke-width="0.6"/>')
        svg.append(f'<rect x="{xl-3.0:.1f}" y="{yl-3.0:.1f}" width="6.0" height="6.0" fill="#059669" stroke="#fff" stroke-width="0.6"/>')

    # Legend C
    svg.append(f'<rect x="{gx0+6}" y="{gy0+40}" width="290" height="44" fill="#ffffff" fill-opacity="0.93" stroke="#e2e8f0" rx="4"/>')
    svg.append(f'<rect x="{gx0+13}" y="{gy0+50}" width="6" height="6" fill="#059669"/>')
    svg.append(f'<text x="{gx0+25}" y="{gy0+56}" class="note">GF(2) Shift-XOR Control: 28/28 detected (Z={p3b_sum["ctrl_min_z_global"]:.1f}, MI=0.999b)</text>')
    svg.append(f'<circle cx="{gx0+16}" cy="{gy0+70}" r="3.4" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+25}" y="{gy0+73}" class="note">Cold E(F_p): 0/28 hits (max Z={p3b_sum["cold_max_z_global"]:.2f}, MI_bc={p3b_sum["cold_mean_mi_bc"]:.5f}b)</text>')

    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime-order curve bitwidth (b)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Max Deg-1 / Deg-2 |Z|-score</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Tseitin CNF Size Growth & Concrete secp256k1 Log2 Gap Summary
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Tseitin CNF Explosion (V, C) &amp; Concrete secp256k1 Log2 Wall</text>'
    )
    gx0, gy0, gw, gh = px + 148, py + 46, pw - 196, ph - 96

    bars = [
        ("GF(2) XOR-SAT (n=256)", math.log2(256**3), "#059669", "2^24.0 poly ops"),
        ("secp256k1 Tseitin Vars", p4_sum["secp256k1_proj_log2_vars"], "#2563eb", f'2^{p4_sum["secp256k1_proj_log2_vars"]:.1f} vars'),
        ("secp256k1 Tseitin Clauses", p4_sum["secp256k1_proj_log2_clauses"], "#0284c7", f'2^{p4_sum["secp256k1_proj_log2_clauses"]:.1f} clauses'),
        ("W=16 Pollard Rho (256b)", p4_sum["secp256k1_rho_log2_steps"], "#0f766e", f'2^{p4_sum["secp256k1_rho_log2_steps"]:.1f} steps (O(1) RAM)'),
        ("Tseitin-CDCL Conflicts", p4_sum["secp256k1_proj_log2_conflicts"], "#dc2626", f'2^{p4_sum["secp256k1_proj_log2_conflicts"]:.1f} (+{p4_sum["secp256k1_proj_log2_gap_over_rho"]:.1f}b vs rho)'),
        ("CDCL Clause Visits (256b)", p4_sum["secp256k1_proj_log2_conflicts"] + p4_sum["secp256k1_proj_log2_vars"], "#7c3aed", f'2^{p4_sum["secp256k1_proj_log2_conflicts"]+p4_sum["secp256k1_proj_log2_vars"]:.1f} clause-ops'),
    ]
    max_x = 320.0
    for xv in [0, 64, 128, 192, 256, 320]:
        xx = gx0 + (xv / max_x) * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">2^{xv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bh = 22.0
    gap = gh / len(bars)
    for idx, (lbl, val, col, tag) in enumerate(bars):
        yy = gy0 + idx * gap + (gap - bh) / 2.0
        bw = max(4.0, min(gw, (val / max_x) * gw))
        svg.append(f'<text x="{gx0-8}" y="{yy+bh/2+3:.1f}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.88" rx="3"/>')
        tx = gx0 + bw + 5.0 if bw < gw - 95 else gx0 + bw - 5.0
        anchor = "start" if bw < gw - 95 else "end"
        tcol = "#18212b" if bw < gw - 95 else "#ffffff"
        svg.append(
            f'<text x="{tx:.1f}" y="{yy+bh/2+3:.1f}" text-anchor="{anchor}" class="note" style="fill:{tcol};font-weight:600">{esc(tag)}</text>'
        )

    svg.append(
        f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">'
        f'Log2 complexity scale (189 Lean 4 theorems, 0 sorry, [propext, Quot.sound])</text>'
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
