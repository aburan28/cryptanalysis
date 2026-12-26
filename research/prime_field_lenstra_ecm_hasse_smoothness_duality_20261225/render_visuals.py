#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-lenstra-ecm-hasse-smoothness-duality/results.json.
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
        / "20261225-prime-lenstra-ecm-hasse-smoothness-duality"
        / "results.json"
    )
    data = json.loads(res_path.read_text())

    p1_sum = data["panel1_summary"]
    p1_bits = data["panel1_by_bits"]
    p1_rows = data["panel1_rows"]
    p2_sum = data["panel2_summary"]
    p2_rows = data["panel2_rows"]
    p3_sum = data["panel3_summary"]
    p3_rows = data["panel3_rows"]

    W, H = 1140, 780
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, sans-serif; fill: #18212b; }
  .title { font-size: 16px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #475569; }
  .ptitle { font-size: 12px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9px; fill: #475569; }
  .lbl { font-size: 9.6px; font-weight: 700; fill: #334155; }
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
  .badge { font-size: 8.6px; font-weight: 700; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    # Header
    svg.append(
        '<text x="24" y="28" class="title">Wave 71D: Lenstra ECM L_q[1/2] Hasse-Smoothness Engine vs Tate Isogeny-Class Rigidity Duality</text>'
    )
    svg.append(
        f'<text x="24" y="45" class="subtitle">'
        f'PRIME-LENSTRA-ECM-HASSE-SMOOTHNESS-DUALITY-20261225 | '
        f'P1: 44/44 semiprimes ECM slope {p1_sum["ecm_ops_ols"]["slope"]:.3f} vs Rho {p1_sum["rho_ops_ols"]["slope"]:.3f} ({p1_sum["speedup_44b_rho_over_ecm"]:.2f}x at 44b) | '
        f'P2: 16k curves &amp; {p2_sum["total_velu_order_invariant"]}/{p2_sum["total_velu_isogenies"]} Velu invar | '
        f'P3: PH {p3_sum["ph_ec_ops_ols"]["slope"]:.3f} vs Rho {p3_sum["rho_ec_ops_ols"]["slope"]:.3f} ({p3_sum["speedup_24b_rho_over_ph"]:.1f}x at 24b) [pcc:unverified]'
        f"</text>"
    )

    # =========================================================================
    # Panel A (Top-Left): Panel 1 Factoring Scaling (ECM vs Brent Pollard-Rho)
    # =========================================================================
    ax, ay, aw, ah = 24, 62, 536, 336
    svg.append(f'<rect x="{ax}" y="{ay}" width="{aw}" height="{ah}" class="card"/>')
    svg.append(
        f'<text x="{ax+14}" y="{ay+22}" class="ptitle">'
        f'A. Panel 1: Stage-1+2 Montgomery ECM vs Brent Pollard-Rho (24..44b)</text>'
    )

    px0, py0, pw, ph = ax + 56, ay + 44, aw - 76, ah - 96
    x_min, x_max = 11.5, 22.2
    y_min, y_max = 7.0, 12.6

    def map_a(xv: float, yv: float) -> tuple[float, float]:
        sx = px0 + (xv - x_min) / (x_max - x_min) * pw
        sy = py0 + ph - (yv - y_min) / (y_max - y_min) * ph
        return sx, sy

    # Grid & ticks
    for tick_y in [7, 8, 9, 10, 11, 12]:
        _, gy = map_a(x_min, float(tick_y))
        svg.append(f'<line x1="{px0}" y1="{gy:.1f}" x2="{px0+pw}" y2="{gy:.1f}" class="grid"/>')
        svg.append(
            f'<text x="{px0-8}" y="{gy+3:.1f}" text-anchor="end" class="tick">2^{tick_y}</text>'
        )
    for tick_x in [12, 14, 16, 18, 20, 22]:
        gx, _ = map_a(float(tick_x), y_min)
        svg.append(f'<line x1="{gx:.1f}" y1="{py0}" x2="{gx:.1f}" y2="{py0+ph}" class="grid"/>')
        svg.append(
            f'<text x="{gx:.1f}" y="{py0+ph+14}" text-anchor="middle" class="tick">{tick_x}b</text>'
        )
    svg.append(f'<line x1="{px0}" y1="{py0}" x2="{px0}" y2="{py0+ph}" class="axis"/>')
    svg.append(f'<line x1="{px0}" y1="{py0+ph}" x2="{px0+pw}" y2="{py0+ph}" class="axis"/>')

    # Individual 44 semiprime points (light dots)
    for r in p1_rows:
        lq = math.log2(min(r["q1"], r["q2"]))
        le = math.log2(max(r["ecm_mean_ops"], 1.0))
        lr = math.log2(max(r["rho_mean_ops"], 1.0))
        xe, ye = map_a(lq, le)
        xr, yr = map_a(lq, lr)
        svg.append(f'<circle cx="{xr:.1f}" cy="{yr:.1f}" r="2.6" fill="#fca5a5"/>')
        svg.append(f'<circle cx="{xe:.1f}" cy="{ye:.1f}" r="2.6" fill="#99f6e4"/>')

    # Bit-length mean curves
    ecm_pts = []
    rho_pts = []
    for r in p1_bits:
        lq = r["bits"] / 2.0 - 0.15
        xe, ye = map_a(lq, math.log2(r["mean_ecm_ops"]))
        xr, yr = map_a(lq, math.log2(r["mean_rho_ops"]))
        ecm_pts.append(f"{xe:.1f},{ye:.1f}")
        rho_pts.append(f"{xr:.1f},{yr:.1f}")
    svg.append(
        f'<polyline fill="none" stroke="#dc2626" stroke-width="2.1" points="{" ".join(rho_pts)}"/>'
    )
    svg.append(
        f'<polyline fill="none" stroke="#0f766e" stroke-width="2.3" points="{" ".join(ecm_pts)}"/>'
    )
    for r in p1_bits:
        lq = r["bits"] / 2.0 - 0.15
        xe, ye = map_a(lq, math.log2(r["mean_ecm_ops"]))
        xr, yr = map_a(lq, math.log2(r["mean_rho_ops"]))
        svg.append(f'<circle cx="{xr:.1f}" cy="{yr:.1f}" r="3.6" fill="#dc2626"/>')
        svg.append(f'<circle cx="{xe:.1f}" cy="{ye:.1f}" r="3.6" fill="#0f766e"/>')

    # OLS trend lines
    for fit, color in [
        (p1_sum["ecm_ops_ols"], "#0f766e"),
        (p1_sum["rho_ops_ols"], "#dc2626"),
    ]:
        x1, y1 = map_a(11.8, fit["intercept"] + fit["slope"] * 11.8)
        x2, y2 = map_a(21.9, fit["intercept"] + fit["slope"] * 21.9)
        svg.append(
            f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" '
            f'stroke="{color}" stroke-width="1.3" stroke-dasharray="5,3"/>'
        )

    svg.append(
        f'<text x="{px0+pw/2:.1f}" y="{py0+ph+32}" text-anchor="middle" class="lbl">'
        f'Smaller prime factor bit-length log2(q_min) [M = q1*q2: 24..44b]</text>'
    )
    svg.append(
        f'<text x="{ax+16}" y="{py0+ph/2:.1f}" text-anchor="middle" class="lbl" '
        f'transform="rotate(-90 {ax+16} {py0+ph/2:.1f})">Total modular ops (log2)</text>'
    )
    # Legend A
    lx, ly = px0 + 10, py0 + 8
    svg.append(f'<rect x="{lx}" y="{ly}" width="256" height="52" fill="#f8fafc" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<line x1="{lx+8}" y1="{ly+15}" x2="{lx+26}" y2="{ly+15}" stroke="#0f766e" stroke-width="2.3"/>')
    svg.append(
        f'<text x="{lx+32}" y="{ly+18}" class="note">ECM S1+S2: slope {p1_sum["ecm_ops_ols"]["slope"]:.3f} (R^2={p1_sum["ecm_ops_ols"]["r2"]:.2f})</text>'
    )
    svg.append(f'<line x1="{lx+8}" y1="{ly+31}" x2="{lx+26}" y2="{ly+31}" stroke="#dc2626" stroke-width="2.1"/>')
    svg.append(
        f'<text x="{lx+32}" y="{ly+34}" class="note">Brent Rho: slope {p1_sum["rho_ops_ols"]["slope"]:.3f} (R^2={p1_sum["rho_ops_ols"]["r2"]:.2f})</text>'
    )
    svg.append(
        f'<text x="{lx+8}" y="{ly+47}" class="note">p-1 controls: 6/6 smooth, 0/6 safe | ECM safe: 6/6</text>'
    )

    # =========================================================================
    # Panel B (Top-Right): Panel 2A Hasse-Interval Smoothness Census vs Dickman rho(u)
    # =========================================================================
    bx, by, bw, bh = 580, 62, 536, 336
    svg.append(f'<rect x="{bx}" y="{by}" width="{bw}" height="{bh}" class="card"/>')
    svg.append(
        f'<text x="{bx+14}" y="{by+22}" class="ptitle">'
        f'B. Panel 2A: Hasse-Interval B-Smooth Density (16k Curves, 14..24b)</text>'
    )

    qx0, qy0, qw, qh = bx + 58, by + 44, bw - 78, bh - 96
    bx_min, bx_max = 13.5, 24.5
    # Log10 scale from 0.002 to 0.55 so u=2, u=3, u=4 are all clearly visible
    by_min, by_max = math.log10(0.0025), math.log10(0.55)

    def map_b(xv: float, rate: float) -> tuple[float, float]:
        sx = qx0 + (xv - bx_min) / (bx_max - bx_min) * qw
        lv = math.log10(max(rate, 0.0025))
        sy = qy0 + qh - (lv - by_min) / (by_max - by_min) * qh
        return sx, sy

    for rv, lbl in [(0.005, "0.5%"), (0.01, "1%"), (0.05, "5%"), (0.1, "10%"), (0.3, "30%")]:
        _, gy = map_b(bx_min, rv)
        svg.append(f'<line x1="{qx0}" y1="{gy:.1f}" x2="{qx0+qw}" y2="{gy:.1f}" class="grid"/>')
        svg.append(f'<text x="{qx0-8}" y="{gy+3:.1f}" text-anchor="end" class="tick">{lbl}</text>')
    for tx in [14, 16, 18, 20, 22, 24]:
        gx, _ = map_b(float(tx), 0.01)
        svg.append(f'<line x1="{gx:.1f}" y1="{qy0}" x2="{gx:.1f}" y2="{qy0+qh}" class="grid"/>')
        svg.append(
            f'<text x="{gx:.1f}" y="{qy0+qh+14}" text-anchor="middle" class="tick">{tx}b</text>'
        )
    svg.append(f'<line x1="{qx0}" y1="{qy0}" x2="{qx0}" y2="{qy0+qh}" class="axis"/>')
    svg.append(f'<line x1="{qx0}" y1="{qy0+qh}" x2="{qx0+qw}" y2="{qy0+qh}" class="axis"/>')

    # Dickman reference lines
    for rho_val, col, tag in [
        (0.306853, "#0f766e", "rho(2)=30.7%"),
        (0.048608, "#2563eb", "rho(3)=4.86%"),
        (0.004911, "#7c3aed", "rho(4)=0.49%"),
    ]:
        _, gy = map_b(bx_min, rho_val)
        svg.append(
            f'<line x1="{qx0}" y1="{gy:.1f}" x2="{qx0+qw}" y2="{gy:.1f}" '
            f'stroke="{col}" stroke-width="1.2" stroke-dasharray="5,3"/>'
        )
        svg.append(
            f'<text x="{qx0+qw-4}" y="{gy-3:.1f}" text-anchor="end" class="note" fill="{col}">{tag}</text>'
        )

    # Plot empirical curves per prime
    for key, col in [("rate_u2", "#0f766e"), ("rate_u3", "#2563eb"), ("rate_u4", "#7c3aed")]:
        pts = []
        for r in p2_rows:
            lp = math.log2(r["p"])
            px, py = map_b(lp, r[key])
            pts.append(f"{px:.1f},{py:.1f}")
        svg.append(f'<polyline fill="none" stroke="{col}" stroke-width="2" points="{" ".join(pts)}"/>')
        for r in p2_rows:
            lp = math.log2(r["p"])
            px, py = map_b(lp, r[key])
            svg.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="3.1" fill="{col}"/>')

    svg.append(
        f'<text x="{qx0+qw/2:.1f}" y="{qy0+qh+32}" text-anchor="middle" class="lbl">'
        f'Prime field size log2(p) [1,000 random curves per prime]</text>'
    )
    svg.append(
        f'<text x="{bx+16}" y="{qy0+qh/2:.1f}" text-anchor="middle" class="lbl" '
        f'transform="rotate(-90 {bx+16} {qy0+qh/2:.1f})">B-smooth fraction (log scale)</text>'
    )
    svg.append(
        f'<text x="{qx0+8}" y="{qy0+qh-8}" class="note">'
        f'Flatness slopes: u=2 ({p2_sum["u2_flatness_ols"]["slope"]:+.4f}/b), '
        f'u=3 ({p2_sum["u3_flatness_ols"]["slope"]:+.4f}/b), u=4 ({p2_sum["u4_flatness_ols"]["slope"]:+.4f}/b)</text>'
    )

    # =========================================================================
    # Panel C (Bottom-Left): Panel 3 Smooth Pohlig-Hellman vs Prime-Order W=16 Pollard Rho
    # =========================================================================
    cx, cy, cw, ch = 24, 414, 536, 342
    svg.append(f'<rect x="{cx}" y="{cy}" width="{cw}" height="{ch}" class="card"/>')
    svg.append(
        f'<text x="{cx+14}" y="{cy+22}" class="ptitle">'
        f'C. Panel 3: Same-Field Smooth Pohlig-Hellman vs Fixed Prime-Order W=16 Rho</text>'
    )

    rx0, ry0, rw, rh = cx + 56, cy + 44, cw - 76, ch - 96
    cx_min, cx_max = 11.5, 24.5
    cy_min, cy_max = 6.5, 14.2

    def map_c(xv: float, yv: float) -> tuple[float, float]:
        sx = rx0 + (xv - cx_min) / (cx_max - cx_min) * rw
        sy = ry0 + rh - (yv - cy_min) / (cy_max - cy_min) * rh
        return sx, sy

    for ty in [7, 8, 9, 10, 11, 12, 13, 14]:
        _, gy = map_c(cx_min, float(ty))
        svg.append(f'<line x1="{rx0}" y1="{gy:.1f}" x2="{rx0+rw}" y2="{gy:.1f}" class="grid"/>')
        svg.append(
            f'<text x="{rx0-8}" y="{gy+3:.1f}" text-anchor="end" class="tick">2^{ty}</text>'
        )
    for tx in [12, 14, 16, 18, 20, 22, 24]:
        gx, _ = map_c(float(tx), cy_min)
        svg.append(f'<line x1="{gx:.1f}" y1="{ry0}" x2="{gx:.1f}" y2="{ry0+rh}" class="grid"/>')
        svg.append(
            f'<text x="{gx:.1f}" y="{ry0+rh+14}" text-anchor="middle" class="tick">{tx}b</text>'
        )
    svg.append(f'<line x1="{rx0}" y1="{ry0}" x2="{rx0}" y2="{ry0+rh}" class="axis"/>')
    svg.append(f'<line x1="{rx0}" y1="{ry0+rh}" x2="{rx0+rw}" y2="{ry0+rh}" class="axis"/>')

    ph_pts = []
    rho3_pts = []
    for r in p3_rows:
        xo_ph = math.log2(r["smooth_gen_order"])
        yo_ph = math.log2(r["mean_ph_ec_ops"])
        xo_rh = math.log2(r["prime_order_n"])
        yo_rh = math.log2(r["mean_rho_ec_ops"])
        x1, y1 = map_c(xo_ph, yo_ph)
        x2, y2 = map_c(xo_rh, yo_rh)
        ph_pts.append((xo_ph, x1, y1))
        rho3_pts.append((xo_rh, x2, y2))
    ph_pts.sort(key=lambda t: t[0])
    rho3_pts.sort(key=lambda t: t[0])

    svg.append(
        f'<polyline fill="none" stroke="#dc2626" stroke-width="2.2" '
        f'points="{" ".join(f"{x:.1f},{y:.1f}" for _, x, y in rho3_pts)}"/>'
    )
    svg.append(
        f'<polyline fill="none" stroke="#0f766e" stroke-width="2.3" '
        f'points="{" ".join(f"{x:.1f},{y:.1f}" for _, x, y in ph_pts)}"/>'
    )
    for _, x, y in rho3_pts:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.5" fill="#dc2626"/>')
    for _, x, y in ph_pts:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.5" fill="#0f766e"/>')

    # Annotate 24b gap
    gx24, y_ph24 = map_c(22.3, math.log2(p3_sum["mean_24b_ph_ec_ops"]))
    _, y_rh24 = map_c(23.3, math.log2(p3_sum["mean_24b_rho_ec_ops"]))
    svg.append(
        f'<line x1="{rx0+rw-24:.1f}" y1="{y_ph24:.1f}" x2="{rx0+rw-24:.1f}" y2="{y_rh24:.1f}" '
        f'stroke="#0f172a" stroke-width="1.3" stroke-dasharray="2,2"/>'
    )
    svg.append(
        f'<text x="{rx0+rw-28:.1f}" y="{(y_ph24+y_rh24)/2:.1f}" text-anchor="end" class="badge" fill="#0f172a">'
        f'{p3_sum["speedup_24b_rho_over_ph"]:.1f}x gap at 24b</text>'
    )

    svg.append(
        f'<text x="{rx0+rw/2:.1f}" y="{ry0+rh+32}" text-anchor="middle" class="lbl">'
        f'Subgroup order log2(ord) over identical prime fields F_p (14..24b)</text>'
    )
    svg.append(
        f'<text x="{cx+16}" y="{ry0+rh/2:.1f}" text-anchor="middle" class="lbl" '
        f'transform="rotate(-90 {cx+16} {ry0+rh/2:.1f})">EC group operations (log2)</text>'
    )
    lx, ly = rx0 + 10, ry0 + 8
    svg.append(f'<rect x="{lx}" y="{ly}" width="276" height="52" fill="#f8fafc" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<line x1="{lx+8}" y1="{ly+15}" x2="{lx+26}" y2="{ly+15}" stroke="#dc2626" stroke-width="2.2"/>')
    svg.append(
        f'<text x="{lx+32}" y="{ly+18}" class="note">Prime-Order W=16 Rho: slope {p3_sum["rho_ec_ops_ols"]["slope"]:.3f} (64/64, {p3_sum["max_rho_peak_bytes"]}B)</text>'
    )
    svg.append(f'<line x1="{lx+8}" y1="{ly+31}" x2="{lx+26}" y2="{ly+31}" stroke="#0f766e" stroke-width="2.3"/>')
    svg.append(
        f'<text x="{lx+32}" y="{ly+34}" class="note">Smooth-Curve PH: slope {p3_sum["ph_ec_ops_ols"]["slope"]:.3f} (64/64 verified)</text>'
    )
    svg.append(
        f'<text x="{lx+8}" y="{ly+47}" class="note">24b mean: {p3_sum["mean_24b_ph_ec_ops"]:.1f} ops (PH) vs {p3_sum["mean_24b_rho_ec_ops"]:.1f} ops (Rho)</text>'
    )

    # =========================================================================
    # Panel D (Bottom-Right): Curve-Randomization vs Tate Rigidity Duality Scorecard
    # =========================================================================
    dx, dy, dw, dh = 580, 414, 536, 342
    svg.append(f'<rect x="{dx}" y="{dy}" width="{dw}" height="{dh}" class="card"/>')
    svg.append(
        f'<text x="{dx+14}" y="{dy+22}" class="ptitle">'
        f'D. Curve-Randomization vs Tate Isogeny-Class Rigidity Scorecard</text>'
    )

    rows_card = [
        (
            "1. ECM Curve-Randomization (Factoring)",
            f'44/44 balanced (slope {p1_sum["ecm_ops_ols"]["slope"]:.3f} vs Rho {p1_sum["rho_ops_ols"]["slope"]:.3f}), 6/6 safe-prime escape',
            "#ecfdf5",
            "#047857",
            "L_q[1/2] WORKS",
        ),
        (
            "2. Pollard p-1 Fixed Multiplicative Group",
            f'{p1_sum["pm1_smooth_recovered"]}/6 p-1-smooth (267 ops) vs {p1_sum["pm1_safe_recovered"]}/6 safe-prime (fixed ord q-1)',
            "#fff7ed",
            "#c2410c",
            "LOCKED TO q-1",
        ),
        (
            "3. Hasse-Interval Smooth-Curve Engine",
            f'16,000 curves: u2={p2_sum["u2_empirical_rate"]*100:.1f}%, u3={p2_sum["u3_empirical_rate"]*100:.2f}%, u4={p2_sum["u4_empirical_rate"]*100:.2f}% (flat)',
            "#eff6ff",
            "#1d4ed8",
            "O(1/rho(u)) CURVES",
        ),
        (
            "4. Tate Isogeny-Class Rigidity (Velu)",
            f'{p2_sum["total_velu_order_invariant"]}/{p2_sum["total_velu_isogenies"]} ell in {{3,5,7}} isogenies: #E\'==#E==N, 0 smooth escapes',
            "#fef2f2",
            "#b91c1c",
            "100% RIGID",
        ),
        (
            "5. Coprime Non-Transferability (Same F_p)",
            f'{p2_sum["total_coprime_pairs"]}/{p2_sum["total_non_transfer_pairs"]} gcd(N,#E_sm)=1, {p2_sum["total_factorial_nonvanish_ok"]}/{p2_sum["total_factorial_nonvanish_checks"]} [B!]G!=O, Hom={{0}}',
            "#fef2f2",
            "#b91c1c",
            "ZERO TRANSFER",
        ),
        (
            "6. Machine-Checked Lean 4 Certification",
            "110 constructive theorems, v4.34.1, 0 sorry, standard axioms only",
            "#f5f3ff",
            "#6d28d9",
            "PROVED (1.25s)",
        ),
    ]

    ry = dy + 40
    for title, desc, bg, fg, badge in rows_card:
        svg.append(
            f'<rect x="{dx+14}" y="{ry}" width="{dw-28}" height="43" fill="{bg}" stroke="#e2e8f0" rx="5"/>'
        )
        svg.append(f'<text x="{dx+24}" y="{ry+17}" class="lbl" fill="#0f172a">{esc(title)}</text>')
        svg.append(f'<text x="{dx+24}" y="{ry+34}" class="note">{esc(desc)}</text>')
        svg.append(
            f'<rect x="{dx+dw-132}" y="{ry+11}" width="108" height="21" fill="#ffffff" stroke="{fg}" rx="4"/>'
        )
        svg.append(
            f'<text x="{dx+dw-78}" y="{ry+25}" text-anchor="middle" class="badge" fill="{fg}">{esc(badge)}</text>'
        )
        ry += 49

    # Footer
    svg.append(
        f'<text x="24" y="{H-10}" class="subtitle">'
        f'All empirical values tagged [pcc:unverified] | Zero-dep Rust (#![forbid(unsafe_code)]) + Core Lean 4 v4.34.1 | '
        f'Benchrec wall_s={data["wall_s"]:.3f}s (commit_dirty=false)</text>'
    )
    svg.append("</svg>")

    svg_path = study_dir / "REPORT.svg"
    pdf_path = study_dir / "REPORT.pdf"
    svg_text = "\n".join(svg) + "\n"
    svg_path.write_text(svg_text)

    subprocess.run(
        ["rsvg-convert", "-f", "pdf", "-o", str(pdf_path), str(svg_path)],
        check=True,
    )
    print(
        f"Generated {svg_path.name} ({svg_path.stat().st_size} B) and "
        f"{pdf_path.name} ({pdf_path.stat().st_size} B)"
    )


if __name__ == "__main__":
    main()
