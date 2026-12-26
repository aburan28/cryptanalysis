#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-rns-crt-garner-decomposition-ec/results.json.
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
            / "20261225-prime-rns-crt-garner-decomposition-ec"
            / "results.json"
        ).read_text()
    )

    p1 = data["panel1_summary"]
    p1_rows = data["panel1_rows"]
    p2 = data["panel2_summary"]
    p3a = data["panel3a_summary"]
    p3a_mod = data["panel3a_moduli"]
    p3b = data["panel3b_summary"]
    p3b_mod = data["panel3b_moduli"]
    p4 = data["panel4_summary"]
    p4_rows = data["panel4_rows"]

    W, H = 1120, 760
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.5px; font-weight: 700; }
  .subtitle { font-size: 9.5px; fill: #475569; }
  .ptitle { font-size: 11.8px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .ref { stroke: #94a3b8; stroke-width: 1.0; stroke-dasharray: 4,3; }
  .tick { font-size: 9px; fill: #475569; }
  .lbl { font-size: 9.5px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.5px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="24" y="27" class="title">Wave 107A: RNS, CRT &amp; Garner Decomposition Wall on Prime-Order E(F_p)</text>'
    )
    svg.append(
        f'<text x="24" y="44" class="subtitle">'
        f'EXP-PRNS-001 | P1: {p1["ph_verified"]}/{p1["total_curves"]} smooth PH+Garner (OLS {p1["ph_ols_ops"]["slope"]:.3f}) | '
        f'P2: {p2["field_mul_exact"]}/{p2["total_field_pairs"]} RNS field &amp; {p2["ec_ops_exact"]}/{p2["total_ec_ops"]} EC parity | '
        f'P3A: {p3a["coprime_pairs"]}/{p3a["total_order_pairs"]} gcd=1, 0/28 leak | '
        f'P3B: {p3b["mean_hom_mismatch_rate"]*100:.2f}% lift break | '
        f'P4: 112/112 exact 1.000000x step parity ({p4["wall_overhead_ratio"]:.1f}x wall) | 224 Lean 4 thms</text>'
    )

    panels = [
        (20, 58, 530, 332),
        (570, 58, 530, 332),
        (20, 408, 530, 332),
        (570, 408, 530, 332),
    ]
    for px, py, pw, ph in panels:
        svg.append(f'<rect x="{px}" y="{py}" width="{pw}" height="{ph}" class="card"/>')

    # -------------------------------------------------------------------------
    # PANEL A: Panel 1 Smooth PH+Garner vs Full-Order Rho & Panel 4 Cold Rho
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Group-Order CRT Split (Smooth) vs Prime-Order Pollard Rho Floor</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 44, pw - 84, ph - 92
    x_lo, x_hi = 11.2, 20.5
    y_lo, y_hi = 5.0, 12.2

    def sx_a(v: float) -> float:
        return gx0 + (v - x_lo) / (x_hi - x_lo) * gw

    def sy_a(v: float) -> float:
        return gy0 + gh - (v - y_lo) / (y_hi - y_lo) * gh

    for bv in [12, 14, 16, 18, 20]:
        xx = sx_a(float(bv))
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{bv}b</text>')
    for yv in [6, 8, 10, 12]:
        yy = sy_a(float(yv))
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')

    # OLS lines
    ph_ols = p1["ph_ols_ops"]
    rho1_ols = p1["rho_ols_steps"]
    rho4_ols = p4["native_ols_steps"]

    def line_pts(ols: dict, xa: float, xb: float) -> str:
        return f"{sx_a(xa):.1f},{sy_a(ols['intercept'] + ols['slope']*xa):.1f} {sx_a(xb):.1f},{sy_a(ols['intercept'] + ols['slope']*xb):.1f}"

    svg.append(
        f'<polyline fill="none" stroke="#059669" stroke-width="1.8" points="{line_pts(ph_ols, 11.4, 20.0)}"/>'
    )
    svg.append(
        f'<polyline fill="none" stroke="#dc2626" stroke-width="1.5" stroke-dasharray="5,3" points="{line_pts(rho1_ols, 11.4, 20.0)}"/>'
    )
    svg.append(
        f'<polyline fill="none" stroke="#2563eb" stroke-width="1.8" points="{line_pts(rho4_ols, 11.4, 18.2)}"/>'
    )

    for r in p1_rows:
        bx = math.log2(r["order"])
        svg.append(
            f'<circle cx="{sx_a(bx):.1f}" cy="{sy_a(math.log2(max(1, r["ph_ec_ops"]))):.1f}" r="3.3" fill="#059669" stroke="#ffffff" stroke-width="0.6"/>'
        )
        svg.append(
            f'<circle cx="{sx_a(bx):.1f}" cy="{sy_a(math.log2(max(1, r["rho_steps"]))):.1f}" r="3.0" fill="#dc2626" opacity="0.78"/>'
        )

    for r in p4_rows:
        bx = math.log2(r["order"])
        svg.append(
            f'<rect x="{sx_a(bx)-2.8:.1f}" y="{sy_a(math.log2(max(1.0, r["mean_native_steps"])))-2.8:.1f}" width="5.6" height="5.6" fill="#2563eb" stroke="#ffffff" stroke-width="0.6"/>'
        )

    svg.append(
        f'<text x="{gx0+6}" y="{gy0+14}" class="note" style="fill:#dc2626;font-weight:700">Smooth Full Rho (24/24): OLS {rho1_ols["slope"]:.3f}</text>'
    )
    svg.append(
        f'<text x="{gx0+6}" y="{gy0+26}" class="note" style="fill:#2563eb;font-weight:700">Cold Prime Rho (112/112, Native=RNS): OLS {rho4_ols["slope"]:.3f}</text>'
    )
    svg.append(
        f'<text x="{gx0+6}" y="{gy0+38}" class="note" style="fill:#059669;font-weight:700">Smooth PH+Garner (24/24, q&lt;=37): OLS {ph_ols["slope"]:.3f} (20b: {p1["speedup_20b_steps"]:.2f}x ops, 18.1x wall)</text>'
    )

    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-28}" text-anchor="middle" class="lbl">Subgroup / Prime Order Bit-Length log2(N)</text>')
    svg.append(f'<text x="{gx0+4}" y="{py+ph-11}" class="note">Smooth composite N splits via Garner CRT; prime N has 420/420 gcd(N,q)=1 &amp; 0/28 splits</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Group Operations / Steps (log2)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Panel 3A RNS-Channel Zero-Information Wall (m_j in {3..17})
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Panel 3A: RNS-Channel Zero-Information Wall (28 Cold Curves, 28k Targets)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 44, pw - 82, ph - 92
    y_lo_b, y_hi_b = 0.0, 0.60

    def sy_b(v: float) -> float:
        return gy0 + gh - (v - y_lo_b) / (y_hi_b - y_lo_b) * gh

    for yv in [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6]:
        yy = sy_b(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.1f}</text>')

    # AUC = 0.50 null line
    y50 = sy_b(0.50)
    svg.append(f'<line x1="{gx0}" y1="{y50:.1f}" x2="{gx0+gw}" y2="{y50:.1f}" stroke="#7c3aed" stroke-width="1.1" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{gx0+gw-4}" y="{y50-5:.1f}" text-anchor="end" class="note" style="fill:#7c3aed;font-weight:700">Null ROC-AUC = 0.500 (obs x={p3a["mean_roc_auc_x"]:.4f}, y={p3a["mean_roc_auc_y"]:.4f})</text>')

    n_mod = len(p3a_mod)
    slot_w = gw / n_mod
    bar_w = slot_w * 0.25
    auc_pts_x = []
    auc_pts_y = []
    for i, row in enumerate(p3a_mod):
        cx = gx0 + (i + 0.5) * slot_w
        # Expected 1/m bar (gray) & observed x mod m == k mod m bar (teal) & y bar (blue)
        for dx, val, col in [
            (-bar_w, row["expected_match"], "#94a3b8"),
            (0.0, row["observed_match_x"], "#0d9488"),
            (bar_w, row["observed_match_y"], "#2563eb"),
        ]:
            top = sy_b(val)
            svg.append(
                f'<rect x="{cx+dx-bar_w/2:.1f}" y="{top:.1f}" width="{bar_w-1.2:.1f}" height="{gy0+gh-top:.1f}" fill="{col}" rx="1.5"/>'
            )
        auc_pts_x.append(f"{cx:.1f},{sy_b(row['mean_auc_x']):.1f}")
        auc_pts_y.append(f"{cx:.1f},{sy_b(row['mean_auc_y']):.1f}")
        svg.append(
            f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">m={row["m"]}</text>'
        )

    svg.append(f'<polyline fill="none" stroke="#7c3aed" stroke-width="1.6" points="{" ".join(auc_pts_x)}"/>')
    svg.append(f'<polyline fill="none" stroke="#c026d3" stroke-width="1.4" stroke-dasharray="3,2" points="{" ".join(auc_pts_y)}"/>')
    for i, row in enumerate(p3a_mod):
        cx = gx0 + (i + 0.5) * slot_w
        svg.append(f'<circle cx="{cx:.1f}" cy="{sy_b(row["mean_auc_x"]):.1f}" r="3.2" fill="#7c3aed"/>')
        svg.append(f'<circle cx="{cx:.1f}" cy="{sy_b(row["mean_auc_y"]):.1f}" r="2.8" fill="#c026d3"/>')

    svg.append(
        f'<text x="{gx0+gw-4}" y="{gy0+gh-105:.1f}" text-anchor="end" class="note" style="fill:#475569">Gray: null 1/m | Teal: x%m==k%m | Blue: y%m==k%m</text>'
    )
    svg.append(
        f'<text x="{gx0+gw-4}" y="{gy0+gh-92:.1f}" text-anchor="end" class="note" style="fill:#0f172a;font-weight:700">0/28 leaking | max|Z|_pooled={p3a["max_abs_z_pooled"]:.3f} | MI_bc={p3a["mean_mi_bc_x"]:.4f} b</text>'
    )

    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-28}" text-anchor="middle" class="lbl">RNS Residue Channel Modulus m_j</text>')
    svg.append(f'<text x="{gx0+4}" y="{py+ph-11}" class="note">Exact match rates track 1/m_j identically; LSB(k) ROC-AUC locks flat at 0.500 across all channels</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Match Rate / ROC-AUC</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Panel 3B Naive Integer-Lift Breakdown E(Z/pZ) -/-> E(Z/m_i Z)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Panel 3B: Naive Ring-Lift Breakdown E(Z/pZ) -/-&gt; E(Z/m_i Z)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 44, pw - 82, ph - 92
    y_lo_c, y_hi_c = 0.0, 108.0

    def sy_c(v: float) -> float:
        return gy0 + gh - (v - y_lo_c) / (y_hi_c - y_lo_c) * gh

    for yv in [0, 20, 40, 60, 80, 100]:
        yy = sy_c(float(yv))
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}%</text>')

    y90 = sy_c(90.0)
    svg.append(f'<line x1="{gx0}" y1="{y90:.1f}" x2="{gx0+gw}" y2="{y90:.1f}" stroke="#b91c1c" stroke-width="1.1" stroke-dasharray="5,3"/>')
    svg.append(f'<text x="{gx0+6}" y="{y90-4:.1f}" class="note" style="fill:#b91c1c;font-weight:700">90% catastrophic breakdown threshold (28/28 curves exceed; min {p3b["min_curve_mismatch_rate"]*100:.2f}%)</text>')

    n_lm = len(p3b_mod)
    slot_w = gw / n_lm
    bw = slot_w * 0.32
    for i, row in enumerate(p3b_mod):
        cx = gx0 + (i + 0.5) * slot_w
        off_pct = row["off_curve_rate"] * 100.0
        hom_pct = row["hom_mismatch_rate"] * 100.0
        t_off = sy_c(off_pct)
        t_hom = sy_c(hom_pct)
        svg.append(
            f'<rect x="{cx-bw-1.5:.1f}" y="{t_off:.1f}" width="{bw:.1f}" height="{gy0+gh-t_off:.1f}" fill="#f59e0b" rx="2"/>'
        )
        svg.append(
            f'<rect x="{cx+1.5:.1f}" y="{t_hom:.1f}" width="{bw:.1f}" height="{gy0+gh-t_hom:.1f}" fill="#dc2626" rx="2"/>'
        )
        svg.append(
            f'<text x="{cx-bw/2-1.5:.1f}" y="{t_off-4:.1f}" text-anchor="middle" class="note" style="fill:#b45309;font-weight:700">{off_pct:.1f}%</text>'
        )
        svg.append(
            f'<text x="{cx+bw/2+1.5:.1f}" y="{t_hom-4:.1f}" text-anchor="middle" class="note" style="fill:#b91c1c;font-weight:700">{hom_pct:.2f}%</text>'
        )
        svg.append(
            f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">m={row["m"]} ({row["nonsingular_curves"]}c)</text>'
        )

    svg.append(
        f'<text x="{gx0+gw-4}" y="{gy0+gh-10:.1f}" text-anchor="end" class="note" style="fill:#0f172a;font-weight:700">Amber: Q mod m off-curve ({p3b["mean_off_curve_rate"]*100:.1f}%) | Red: hom mismatch ({p3b["mean_hom_mismatch_rate"]*100:.2f}%) | 0/28 solves</text>'
    )
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-28}" text-anchor="middle" class="lbl">Lift-Reduction Modulus m_i (Non-Singular Reduced Curves)</text>')
    svg.append(f'<text x="{gx0+4}" y="{py+ph-11}" class="note">Zero ring homomorphisms Z/pZ -&gt; Z/m_i Z (gcd(p,m_i)=1) destroys curve equation &amp; group law</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Breakdown Rate (%)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Panel 4 Native vs Exact RNS/Garner W=16 Negation Pollard Rho
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Panel 4: Exact Representation Invariance (112/112) vs RNS Wall Cost</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 44, pw - 86, ph - 92
    # Plot log2(mean_wall_us) for Native vs RNS across 28 curves (12..18b), annotated with 1.000000x step parity
    x_lo_d, x_hi_d = 11.4, 18.4
    y_lo_d, y_hi_d = 4.0, 14.5

    def sx_d(v: float) -> float:
        return gx0 + (v - x_lo_d) / (x_hi_d - x_lo_d) * gw

    def sy_d(v: float) -> float:
        return gy0 + gh - (v - y_lo_d) / (y_hi_d - y_lo_d) * gh

    for bv in [12, 13, 14, 15, 16, 17, 18]:
        xx = sx_d(float(bv))
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{bv}b</text>')
    for yv in [4, 6, 8, 10, 12, 14]:
        yy = sy_d(float(yv))
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv} us</text>')

    nat_pts = []
    rns_pts = []
    for r in p4_rows:
        bx = math.log2(r["order"])
        yn = math.log2(max(1.0, r["mean_native_wall_us"]))
        yr = math.log2(max(1.0, r["mean_rns_wall_us"]))
        nat_pts.append((bx, yn))
        rns_pts.append((bx, yr))
        svg.append(
            f'<line x1="{sx_d(bx):.1f}" y1="{sy_d(yn):.1f}" x2="{sx_d(bx):.1f}" y2="{sy_d(yr):.1f}" stroke="#cbd5e1" stroke-width="1.0"/>'
        )
        svg.append(
            f'<circle cx="{sx_d(bx):.1f}" cy="{sy_d(yn):.1f}" r="3.4" fill="#0f766e" stroke="#ffffff" stroke-width="0.6"/>'
        )
        svg.append(
            f'<circle cx="{sx_d(bx):.1f}" cy="{sy_d(yr):.1f}" r="3.4" fill="#ea580c" stroke="#ffffff" stroke-width="0.6"/>'
        )

    # Box with exact invariance metrics
    svg.append(
        f'<rect x="{gx0+8}" y="{gy0+6}" width="290" height="58" fill="#fff7ed" stroke="#fdba74" stroke-width="1" rx="4"/>'
    )
    svg.append(
        f'<text x="{gx0+14}" y="{gy0+20}" class="note" style="fill:#9a3412;font-weight:700">Exact RNS/Garner W=16 Rho: {p4["rns_verified"]}/{p4["total_targets"]} verified</text>'
    )
    svg.append(
        f'<text x="{gx0+14}" y="{gy0+33}" class="note" style="fill:#0f766e;font-weight:700">Step Parity: {p4["exact_step_parity"]}/{p4["total_targets"]} ({p4["step_ratio"]:.6f}x, Welch Z={p4["welch_z"]:.4f})</text>'
    )
    svg.append(
        f'<text x="{gx0+14}" y="{gy0+46}" class="note" style="fill:#334155">Wall Overhead: {p4["wall_overhead_ratio"]:.2f}x ({p4["mean_rns_field_ops_per_step"]:.1f} RNS ops/step)</text>'
    )
    svg.append(
        f'<text x="{gx0+14}" y="{gy0+58}" class="note" style="fill:#334155">RAM: {p4["native_max_bytes"]} B (native) / {p4["rns_max_bytes"]} B (RNS) | 0/28 sub-rho</text>'
    )

    svg.append(
        f'<text x="{gx0+gw-4}" y="{sy_d(12.8):.1f}" text-anchor="end" class="note" style="fill:#ea580c;font-weight:700">Orange: Exact RNS/Garner Rho ({p4["total_rns_wall_ms"]:.1f} ms total)</text>'
    )
    svg.append(
        f'<text x="{gx0+gw-4}" y="{sy_d(5.2):.1f}" text-anchor="end" class="note" style="fill:#0f766e;font-weight:700">Teal: Native u128 Rho ({p4["total_native_wall_ms"]:.1f} ms total)</text>'
    )

    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-28}" text-anchor="middle" class="lbl">Cold Prime-Order Curve Bit-Length log2(N)</text>')
    svg.append(f'<text x="{gx0+4}" y="{py+ph-11}" class="note">RNS isomorphism changes 0 group steps (1.000000x) while adding 31.54x channel/Garner overhead</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Mean Solve Wall Time (log2 us)</text>')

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
