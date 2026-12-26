#!/usr/bin/env python3
"""Zero-dependency publication-grade SVG and PDF visual generator for Wave 73D
(BIN-PRIME-KOBLITZ-SETUP-PHASE-VS-RHO-20261225). Both outputs stay strictly < 64 KiB."""
import json
import math
import pathlib
import zlib

ROOT = pathlib.Path(__file__).parent
DATA = json.loads((ROOT / "results" / "measurements.json").read_text())


def render_svg() -> str:
    p1 = DATA["panel1_koblitz_setup_comparison"]
    p2 = DATA["panel2_koblitz_vs_rho"]
    p3 = DATA["panel3_fp_vs_rho"]
    ex = DATA["panel2_extrapolation"]

    w, h = 1140, 720
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<defs>',
        '  <style>',
        '    .bg { fill: #f8fafc; }',
        '    .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1.2; rx: 8; }',
        '    .title { font: 700 18px system-ui, -apple-system, sans-serif; fill: #0f172a; }',
        '    .sub { font: 400 12px system-ui, -apple-system, sans-serif; fill: #475569; }',
        '    .ptitle { font: 700 13px system-ui, -apple-system, sans-serif; fill: #1e293b; }',
        '    .axis { stroke: #64748b; stroke-width: 1.1; }',
        '    .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }',
        '    .lbl { font: 400 10.5px ui-monospace, monospace; fill: #334155; }',
        '    .val { font: 600 10px ui-monospace, monospace; fill: #0f172a; }',
        '    .leg { font: 500 11px system-ui, -apple-system, sans-serif; fill: #1e293b; }',
        '  </style>',
        '</defs>',
        f'<rect class="bg" x="0" y="0" width="{w}" height="{h}"/>',
        '<text class="title" x="28" y="34">Wave 73D: Binary Koblitz Setup Phase vs 2n-Frobenius Pollard Rho &amp; Prime-Field E(F_p) Audit</text>',
        '<text class="sub" x="28" y="54">Auditing LEAD-ICB-koblitz-setup-phase-cost | 368/368 verified solves (0.52 s) | 106 Lean 4 theorems (0 sorry) | [pcc:unverified]</text>',
    ]

    # --- Panel A (Top-Left): Naive vs Engineered Koblitz Setup Ops Speedup ---
    ax, ay, aw, ah = 24, 72, 536, 296
    lines.append(f'<rect class="card" x="{ax}" y="{ay}" width="{aw}" height="{ah}"/>')
    lines.append(f'<text class="ptitle" x="{ax+16}" y="{ay+24}">Panel 1: Setup Engineering Speedup (Naive Unquotiented vs 2n-Orbit + 1LP + 2-Core + Wiedemann)</text>')

    px0, py0, pw, ph = ax + 58, ay + 48, aw - 82, ah - 92
    # Log10 y-axis from 10^1 (1) to 10^3 (3)
    for exp in [1.0, 1.5, 2.0, 2.5, 3.0]:
        yy = py0 + ph - (exp - 1.0) / 2.0 * ph
        lines.append(f'<line class="grid" x1="{px0}" y1="{yy:.1f}" x2="{px0+pw}" y2="{yy:.1f}"/>')
        label = f"{10**exp:.0f}x" if exp in (1.0, 2.0, 3.0) else f"{10**exp:.0f}x"
        lines.append(f'<text class="lbl" x="{px0-8}" y="{yy+3.5:.1f}" text-anchor="end">{label}</text>')
    lines.append(f'<line class="axis" x1="{px0}" y1="{py0}" x2="{px0}" y2="{py0+ph}"/>')
    lines.append(f'<line class="axis" x1="{px0}" y1="{py0+ph}" x2="{px0+pw}" y2="{py0+ph}"/>')

    n_p1 = len(p1)
    grp_w = pw / n_p1
    for i, row in enumerate(p1):
        gx = px0 + i * grp_w + 10
        bw = (grp_w - 28) / 3.0
        vals = [
            (row["total_ops_speedup"], "#2563eb"),
            (row["harvest_speedup"], "#0d9488"),
            (row["wall_speedup"], "#f59e0b"),
        ]
        for j, (v, col) in enumerate(vals):
            lv = max(1.0, min(3.0, math.log10(max(v, 10.0))))
            bh = (lv - 1.0) / 2.0 * ph
            bx = gx + j * (bw + 2)
            by = py0 + ph - bh
            lines.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" rx="2"/>')
            if j == 0:
                lines.append(f'<text class="val" x="{bx+bw/2:.1f}" y="{by-4:.1f}" text-anchor="middle">{v:.0f}x</text>')
        cx = gx + (grp_w - 22) / 2.0
        lines.append(f'<text class="lbl" x="{cx:.1f}" y="{py0+ph+15}" text-anchor="middle">{row["id"]}</text>')
        lines.append(f'<text class="lbl" x="{cx:.1f}" y="{py0+ph+28}" text-anchor="middle">2n={2*row["n"]}</text>')

    # Legend Panel A
    ly = ay + ah - 12
    for lx, col, txt in [(px0, "#2563eb", "Total Ops Speedup"), (px0+140, "#0d9488", "Harvest Ops Speedup"), (px0+295, "#f59e0b", "Wall-Time Speedup")]:
        lines.append(f'<rect x="{lx}" y="{ly-9}" width="10" height="10" fill="{col}" rx="2"/>')
        lines.append(f'<text class="leg" x="{lx+14}" y="{ly}">{txt}</text>')

    # --- Panel B (Top-Right): Scaling vs log2(N_orb) (Koblitz Setup, Descent, 2n-Rho & F_p) ---
    bx, by, bw_c, bh_c = 580, 72, 536, 296
    lines.append(f'<rect class="card" x="{bx}" y="{by}" width="{bw_c}" height="{bh_c}"/>')
    lines.append(f'<text class="ptitle" x="{bx+16}" y="{by+24}">Panel 2: Log-Log Cost Scaling vs Orbit Space N_orb (Koblitz vs 2n-Rho vs F_p)</text>')

    qx0, qy0, qw, qh = bx + 58, by + 48, bw_c - 82, bh_c - 92
    x_min, x_max = 6.0, 22.0   # log2(N_orb): 77 (6.27b) to 2.62M (21.32b)
    y_min, y_max = 1.0, 17.0   # log2(ops): 2 (1b) to 131k (17b)

    def map_pt(lx, ly):
        return qx0 + (lx - x_min) / (x_max - x_min) * qw, qy0 + qh - (ly - y_min) / (y_max - y_min) * qh

    for yv in [2, 5, 8, 11, 14, 17]:
        _, yy = map_pt(x_min, yv)
        lines.append(f'<line class="grid" x1="{qx0}" y1="{yy:.1f}" x2="{qx0+qw}" y2="{yy:.1f}"/>')
        lines.append(f'<text class="lbl" x="{qx0-8}" y="{yy+3.5:.1f}" text-anchor="end">2^{yv}</text>')
    for xv in [6, 10, 14, 18, 22]:
        xx, _ = map_pt(xv, y_min)
        lines.append(f'<line class="grid" x1="{xx:.1f}" y1="{qy0}" x2="{xx:.1f}" y2="{qy0+qh}"/>')
        lines.append(f'<text class="lbl" x="{xx:.1f}" y="{qy0+qh+15}" text-anchor="middle">2^{xv}</text>')
    lines.append(f'<line class="axis" x1="{qx0}" y1="{qy0}" x2="{qx0}" y2="{qy0+qh}"/>')
    lines.append(f'<line class="axis" x1="{qx0}" y1="{qy0+qh}" x2="{qx0+qw}" y2="{qy0+qh}"/>')
    lines.append(f'<text class="lbl" x="{qx0+qw/2:.1f}" y="{qy0+qh+29}" text-anchor="middle">log2(N_orb)  [Koblitz: (r-1)/(2n) | F_p: (r-1)/2]</text>')

    series = [
        ("Koblitz Setup", [(math.log2(r["n_orbits"]), math.log2(r["mean_setup_gae"])) for r in p2], "#dc2626", "none"),
        ("Koblitz 2n-Rho", [(math.log2(r["n_orbits"]), math.log2(r["mean_rho_ops"])) for r in p2], "#16a34a", "none"),
        ("Koblitz Descent", [(math.log2(r["n_orbits"]), math.log2(r["mean_descent_ops"])) for r in p2], "#2563eb", "4,3"),
        ("F_p Setup (n=1)", [(math.log2(r["n_orbits"]), math.log2(r["mean_setup_gae"])) for r in p3], "#9333ea", "none"),
        ("F_p Neg-Rho", [(math.log2(r["n_orbits"]), math.log2(r["mean_rho_ops"])) for r in p3], "#ea580c", "3,2"),
    ]
    for _, pts, col, dash in series:
        coords = [map_pt(x, y) for x, y in pts]
        poly = " ".join(f"{cx:.1f},{cy:.1f}" for cx, cy in coords)
        da = f' stroke-dasharray="{dash}"' if dash != "none" else ""
        lines.append(f'<polyline fill="none" stroke="{col}" stroke-width="2.2"{da} points="{poly}"/>')
        for cx, cy in coords:
            lines.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="3.4" fill="{col}" stroke="#fff" stroke-width="0.9"/>')

    # Slope callouts
    lines.append(f'<text class="val" x="{qx0+12}" y="{qy0+16}" fill="#dc2626">Koblitz alpha_setup={DATA["panel2_alpha_setup_n17_23"]:.2f} (n17-23)</text>')
    lines.append(f'<text class="val" x="{qx0+12}" y="{qy0+30}" fill="#9333ea">F_p alpha_setup={DATA["panel3_alpha_setup_fp"]:.2f} vs rho={DATA["panel3_alpha_rho_fp"]:.2f}</text>')

    ly2 = by + bh_c - 12
    for lx, col, txt in [(qx0-12, "#dc2626", "K-Setup"), (qx0+58, "#16a34a", "K-2nRho"), (qx0+136, "#2563eb", "K-Desc"), (qx0+205, "#9333ea", "Fp-Setup"), (qx0+285, "#ea580c", "Fp-Rho")]:
        lines.append(f'<line x1="{lx}" y1="{ly2-4}" x2="{lx+14}" y2="{ly2-4}" stroke="{col}" stroke-width="2.5"/>')
        lines.append(f'<text class="leg" x="{lx+18}" y="{ly2}">{txt}</text>')

    # --- Panel C (Bottom-Left): Matched-Order Koblitz vs E(F_p) Cold/Rho Gap & Setup Inflation ---
    cx0, cy0, cw, ch = 24, 388, 536, 308
    lines.append(f'<rect class="card" x="{cx0}" y="{cy0}" width="{cw}" height="{ch}"/>')
    lines.append(f'<text class="ptitle" x="{cx0+16}" y="{cy0+24}">Panel 3: Matched-Order Koblitz vs Prime-Field E(F_p) (n=1, Zero Frobenius Compression)</text>')

    rx0, ry0, rw, rh = cx0 + 58, cy0 + 50, cw - 82, ch - 100
    # Compare 3 matched prime-order pairs: 17b (K17_a1 vs FP17_1), 19b (K19_a1 vs FP19_1), 23b (K23_a1 vs FP23_1)
    pairs = [
        ("17b (~65k)", p2[1], p3[2]),
        ("19b (~262k)", p2[3], p3[4]),
        ("23b (~4.2M)", p2[5], p3[6]),
    ]
    # Plot log10(mean_setup_gae) for Koblitz vs F_p, plus cold_over_rho callouts
    for exp in [2.0, 3.0, 4.0, 5.0]:
        yy = ry0 + rh - (exp - 2.0) / 3.0 * rh
        lines.append(f'<line class="grid" x1="{rx0}" y1="{yy:.1f}" x2="{rx0+rw}" y2="{yy:.1f}"/>')
        lines.append(f'<text class="lbl" x="{rx0-8}" y="{yy+3.5:.1f}" text-anchor="end">10^{int(exp)}</text>')
    lines.append(f'<line class="axis" x1="{rx0}" y1="{ry0}" x2="{rx0}" y2="{ry0+rh}"/>')
    lines.append(f'<line class="axis" x1="{rx0}" y1="{ry0+rh}" x2="{rx0+rw}" y2="{ry0+rh}"/>')

    pg_w = rw / len(pairs)
    for i, (label, kr, fr) in enumerate(pairs):
        gx = rx0 + i * pg_w + 26
        bw = (pg_w - 64) / 2.0
        for j, (val, col, tag) in enumerate([
            (kr["mean_setup_gae"], "#0284c7", f'{kr["cold_over_rho"]:.1f}x rho'),
            (fr["mean_setup_gae"], "#9333ea", f'{fr["cold_over_rho"]:.1f}x rho'),
        ]):
            lv = max(2.0, min(5.0, math.log10(val)))
            bh_v = (lv - 2.0) / 3.0 * rh
            bx_v = gx + j * (bw + 8)
            by_v = ry0 + rh - bh_v
            lines.append(f'<rect x="{bx_v:.1f}" y="{by_v:.1f}" width="{bw:.1f}" height="{bh_v:.1f}" fill="{col}" rx="3"/>')
            lines.append(f'<text class="val" x="{bx_v+bw/2:.1f}" y="{by_v-5:.1f}" text-anchor="middle">{val:,.0f}</text>')
            lines.append(f'<text class="lbl" x="{bx_v+bw/2:.1f}" y="{by_v+14:.1f}" text-anchor="middle" fill="#ffffff">{tag}</text>')
        ratio = fr["mean_setup_gae"] / kr["mean_setup_gae"]
        mid = gx + bw + 4
        lines.append(f'<text class="lbl" x="{mid:.1f}" y="{ry0+rh+16}" text-anchor="middle">{label}</text>')
        lines.append(f'<text class="val" x="{mid:.1f}" y="{ry0+rh+30}" text-anchor="middle">F_p / Koblitz = {ratio:.1f}x setup</text>')

    ly3 = cy0 + ch - 12
    for lx, col, txt in [(rx0, "#0284c7", "Binary Koblitz Setup GAE (2n=34..46x)"), (rx0+245, "#9333ea", "Prime-Field F_p Setup GAE (2x only)")]:
        lines.append(f'<rect x="{lx}" y="{ly3-9}" width="10" height="10" fill="{col}" rx="2"/>')
        lines.append(f'<text class="leg" x="{lx+14}" y="{ly3}">{txt}</text>')

    # --- Panel D (Bottom-Right): Multi-Target Break-Even L* (ECC2K-130, K-163, K-233) ---
    dx0, dy0, dw, dh = 580, 388, 536, 308
    lines.append(f'<rect class="card" x="{dx0}" y="{dy0}" width="{dw}" height="{dh}"/>')
    lines.append(f'<text class="ptitle" x="{dx0+16}" y="{dy0+24}">Panel 4: Multi-Target Break-Even log2(L*) = log2(Setup / Rho) at Cryptographic Sizes</text>')

    ex0, ey0, ew, eh = dx0 + 58, dy0 + 50, dw - 82, dh - 100
    for yv in [0, 10, 20, 30, 40]:
        yy = ey0 + eh - (yv / 42.0) * eh
        lines.append(f'<line class="grid" x1="{ex0}" y1="{yy:.1f}" x2="{ex0+ew}" y2="{yy:.1f}"/>')
        lines.append(f'<text class="lbl" x="{ex0-8}" y="{yy+3.5:.1f}" text-anchor="end">2^{yv}</text>')
    lines.append(f'<line class="axis" x1="{ex0}" y1="{ey0}" x2="{ex0}" y2="{ey0+eh}"/>')
    lines.append(f'<line class="axis" x1="{ex0}" y1="{ey0+eh}" x2="{ex0+ew}" y2="{ey0+eh}"/>')
    # One-target line L = 1 (log2 = 0)
    lines.append(f'<text class="val" x="{ex0+ew-4}" y="{ey0+eh-5}" text-anchor="end" fill="#16a34a">L = 1 (one-target line: strictly dominated)</text>')

    eg_w = ew / len(ex)
    for i, row in enumerate(ex):
        gx = ex0 + i * eg_w + 18
        bw = (eg_w - 44) / 3.0
        bars = [
            (row["emp_log2_l_star"], "#2563eb"),
            (row["asym_log2_l_star"], "#dc2626"),
            (row["fp_asym_log2_l_star"], "#9333ea"),
        ]
        for j, (v, col) in enumerate(bars):
            bh_v = min(42.0, v) / 42.0 * eh
            bx_v = gx + j * (bw + 4)
            by_v = ey0 + eh - bh_v
            lines.append(f'<rect x="{bx_v:.1f}" y="{by_v:.1f}" width="{bw:.1f}" height="{bh_v:.1f}" fill="{col}" rx="2"/>')
            lines.append(f'<text class="val" x="{bx_v+bw/2:.1f}" y="{by_v-4:.1f}" text-anchor="middle">{v:.1f}b</text>')
        mid = gx + 1.5 * bw + 4
        lines.append(f'<text class="lbl" x="{mid:.1f}" y="{ey0+eh+16}" text-anchor="middle">{row["id"]} (n={row["n"]})</text>')
        lines.append(f'<text class="lbl" x="{mid:.1f}" y="{ey0+eh+30}" text-anchor="middle">L* &gt; 2^{row["emp_log2_l_star"]:.1f}</text>')

    ly4 = dy0 + dh - 12
    for lx, col, txt in [(ex0, "#2563eb", "Koblitz Empirical OLS"), (ex0+155, "#dc2626", "Koblitz Asym (2/3 vs 1/2)"), (ex0+335, "#9333ea", "Matched F_p (n=1)")]:
        lines.append(f'<rect x="{lx}" y="{ly4-9}" width="10" height="10" fill="{col}" rx="2"/>')
        lines.append(f'<text class="leg" x="{lx+14}" y="{ly4}">{txt}</text>')

    lines.append("</svg>")
    return "\n".join(lines) + "\n"


def pdf_escape(s: str) -> str:
    return s.replace("\\", "\\\\").replace("(", "\\(").replace(")", "\\)")


def render_pdf() -> bytes:
    """Emit a crisp, compact, vector-text single-page PDF summary (< 12 KiB, zero dependencies)."""
    p1 = DATA["panel1_koblitz_setup_comparison"]
    p2 = DATA["panel2_koblitz_vs_rho"]
    p3 = DATA["panel3_fp_vs_rho"]
    ex = DATA["panel2_extrapolation"]

    ops = []
    # Background header banner
    ops.append("0.06 0.09 0.16 rg 0 732 612 60 re f")
    ops.append("1 1 1 rg BT /F2 13 Tf 36 766 Td (Wave 73D: Binary Koblitz Setup Phase vs 2n-Frobenius Pollard Rho & E(F_p)) Tj ET")
    ops.append("0.80 0.85 0.94 rg BT /F1 8.5 Tf 36 748 Td (EXP-BPKS-001 | Auditing LEAD-ICB-koblitz-setup-phase-cost | 368/368 verified | 106 Lean 4 thms | [pcc:unverified]) Tj ET")

    y = 712
    def heading(txt: str):
        nonlocal y
        ops.append(f"0.12 0.25 0.55 rg BT /F2 10.5 Tf 36 {y} Td ({pdf_escape(txt)}) Tj ET")
        ops.append(f"0.80 0.85 0.92 RG 0.8 w 36 {y-4} m 576 {y-4} l S")
        y -= 16

    def line(txt: str, mono: bool = True, size: float = 8.0):
        nonlocal y
        font = "/F3" if mono else "/F1"
        ops.append(f"0.10 0.12 0.16 rg BT {font} {size} Tf 36 {y} Td ({pdf_escape(txt)}) Tj ET")
        y -= (size + 3.2)

    heading("1. Verdict & Executive Summary [pcc:unverified]")
    line("Verdict: CLOSED_ONE_TARGET_SETUP_DOMINATED (falsifier_triggered=false, wall_s=0.520s, 368/368 verified).", False, 8.5)
    line("Engineering 2n-orbit compression + 1LP + 2-core + sparse Wiedemann cuts naive Koblitz setup by 50.6x..311.7x,", False, 8.5)
    line("yet one-target setup STILL dominates 98.4%-99.5% of cold IC cost, scales super-0.50 (alpha=0.617 at n=17..23),", False, 8.5)
    line("loses strictly to matched 2n-Frobenius W=16 Pollard rho (3.05x..7.46x, O(1) RAM) across all K-retunes, and", False, 8.5)
    line("loses the entire n-fold Frobenius compression on prime-field E(F_p) (n=1, 2x only, 4.46x..22.26x rho).", False, 8.5)
    y -= 6

    heading("2. Panel 1: Binary Koblitz Frobenius-Orbit Compression & Setup Speedup [pcc:unverified]")
    line("Curve    n  2n   |B|  K_orb  Peel/Core   NaiveOps    EngOps   OpsGain  HarvGain  WallGain  Verified")
    for r in p1:
        n_tot = r["naive_harvest_ops"] + r["naive_la_mod_r_ops"]
        e_tot = r["eng_harvest_ops"] + r["eng_la_mod_r_ops"]
        line(f'{r["id"]:7s} {r["n"]:2d} {2*r["n"]:3d} {r["expanded_fb"]:5d} {r["k_orb"]:5d}  {r["eng_peeled_vars"]:3d}/{r["eng_core_vars"]:<4d} {n_tot:10d} {e_tot:9d} {r["total_ops_speedup"]:7.1f}x  {r["harvest_speedup"]:7.1f}x  {r["wall_speedup"]:7.1f}x    {r["naive_verified"]+r["eng_verified"]:2d}/16')
    y -= 6

    heading("3. Panel 2: One-Target Koblitz Setup+Descent vs 2n-Frobenius W=16 Pollard Rho [pcc:unverified]")
    line("Curve    N_orb   Harvest   LA_GAE   SetupGAE  Descent  ColdGAE   2n-Rho  Setup%  Cold/Rho  Onl/Rho  Verif")
    for r in p2:
        line(f'{r["id"]:7s} {r["n_orbits"]:6d} {r["mean_harvest_ops"]:8.1f} {r["mean_la_gae"]:8.1f} {r["mean_setup_gae"]:9.1f} {r["mean_descent_ops"]:8.1f} {r["mean_cold_gae"]:8.1f} {r["mean_rho_ops"]:8.1f} {r["setup_share_pct"]:6.2f}%  {r["cold_over_rho"]:7.2f}x  {r["online_over_rho"]:6.3f}x   {r["ic_verified"]}/8')
    line(f'OLS Exponents: alpha_harvest={DATA["panel2_alpha_harvest"]:.4f}, alpha_setup={DATA["panel2_alpha_setup"]:.4f} (n17-23: {DATA["panel2_alpha_setup_n17_23"]:.4f}), alpha_desc={DATA["panel2_alpha_descent"]:.4f}, alpha_rho={DATA["panel2_alpha_rho_n17_23"]:.4f}.', False, 8.0)
    line(f'K-Retune Sweep (0.5x..2.0x K_orb, 24 configs): min Cold/Rho = {DATA["panel2_min_retune_cold_over_rho"]:.3f}x >> 1.0 (zero wins over rho).', False, 8.0)
    y -= 6

    heading("4. Multi-Target Amortization Break-Even L* = Setup / Rho (ECC2K-130 / K-163 / K-233) [pcc:unverified]")
    line("Curve       n   log2(r)  log2(N_orb)  K-Setup(asym)  K-Rho(asym)  log2(L*_asym)  log2(L*_emp)  Fp-log2(L*)")
    for r in ex:
        line(f'{r["id"]:10s} {r["n"]:3d}   {r["log2_r"]:5.1f}     {r["log2_n_orbits_koblitz"]:6.2f}        {r["asym_log2_setup"]:6.2f}b      {r["asym_log2_rho"]:6.2f}b        {r["asym_log2_l_star"]:6.2f}b       {r["emp_log2_l_star"]:6.2f}b       {r["fp_asym_log2_l_star"]:6.2f}b')
    y -= 6

    heading("5. Panel 3: Prime-Field E(F_p) (n=1, 64/64 Cold Solves, Zero Frobenius Compression) [pcc:unverified]")
    line("Curve   Bits      r   N_orb(Fp)  FrobTriv  Comp   SetupGAE  Descent   NegRho  Setup%  Cold/Rho  RAM(IC/Rho) Verif")
    for r in p3:
        line(f'{r["id"]:7s} {r["bits"]:3d}b {r["r"]:7d} {r["n_orbits"]:9d}    {r["frob_trivial_pass"]:2d}/{r["frob_checks"]:2d}  {r["compression_ratio"]:4.1f}x {r["mean_setup_gae"]:9.1f} {r["mean_descent_ops"]:8.1f} {r["mean_rho_ops"]:8.1f} {r["setup_share_pct"]:6.2f}%  {r["cold_over_rho"]:7.2f}x  {r["ic_ram_bytes"]//1024:4d}K/{r["rho_ram_bytes"]}B  {r["ic_verified"]}/8')
    line(f'Prime-Field OLS: alpha_setup_fp={DATA["panel3_alpha_setup_fp"]:.4f} vs alpha_rho_fp={DATA["panel3_alpha_rho_fp"]:.4f}; transfers_to_prime_field_fp=false.', False, 8.0)
    y -= 6

    heading("6. Lean 4 v4.34.1 Formalization & Audit Provenance")
    line("lean/KoblitzSetupPhaseVsRho.lean: 106 proved theorems, 0 sorry, 0 custom axioms (standard axioms only).", False, 8.2)
    line("Benchrec: commit_dirty=false, elapsed_s=0.5204s < 20s; Otto audit --reverify exit 0 (status: accept).", False, 8.2)

    stream = "\n".join(ops).encode("latin-1")
    zstream = zlib.compress(stream, level=9)

    objs = [
        b"1 0 obj << /Type /Catalog /Pages 2 0 R >> endobj\n",
        b"2 0 obj << /Type /Pages /Kids [3 0 R] /Count 1 >> endobj\n",
        b"3 0 obj << /Type /Page /Parent 2 0 R /MediaBox [0 0 612 792] /Resources << /Font << /F1 4 0 R /F2 5 0 R /F3 6 0 R >> >> /Contents 7 0 R >> endobj\n",
        b"4 0 obj << /Type /Font /Subtype /Type1 /BaseFont /Helvetica >> endobj\n",
        b"5 0 obj << /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Bold >> endobj\n",
        b"6 0 obj << /Type /Font /Subtype /Type1 /BaseFont /Courier >> endobj\n",
        f"7 0 obj << /Length {len(zstream)} /Filter /FlateDecode >>\nstream\n".encode("ascii")
        + zstream
        + b"\nendstream\nendobj\n",
    ]
    out = bytearray(b"%PDF-1.4\n%\xe2\xe3\xcf\xd3\n")
    offsets = [0]
    for obj in objs:
        offsets.append(len(out))
        out.extend(obj)
    xref_pos = len(out)
    out.extend(f"xref\n0 {len(objs)+1}\n0000000000 65535 f \n".encode("ascii"))
    for off in offsets[1:]:
        out.extend(f"{off:010d} 00000 n \n".encode("ascii"))
    out.extend(
        f"trailer << /Size {len(objs)+1} /Root 1 0 R >>\nstartxref\n{xref_pos}\n%%EOF\n".encode("ascii")
    )
    return bytes(out)


def main() -> None:
    svg_text = render_svg()
    svg_path = ROOT / "REPORT.svg"
    svg_path.write_text(svg_text)

    pdf_bytes = render_pdf()
    pdf_path = ROOT / "REPORT.pdf"
    pdf_path.write_bytes(pdf_bytes)

    assert len(svg_text.encode()) < 65536, f"SVG too large: {len(svg_text.encode())}"
    assert len(pdf_bytes) < 65536, f"PDF too large: {len(pdf_bytes)}"
    print(f"Wrote {svg_path.name} ({len(svg_text.encode())} B) and {pdf_path.name} ({len(pdf_bytes)} B)")


if __name__ == "__main__":
    main()
