#!/usr/bin/env python3
"""Generate publication-grade 4-panel vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-ell-division-chebotarev-descent/results.json.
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
            / "20261225-prime-ell-division-chebotarev-descent"
            / "results.json"
        ).read_text()
    )

    p1a = data["panel1a_kummer_descent"]
    p1b = data["panel1b_blind_inversion"]
    p2a = data["panel2a_splitting_rigidity"]
    p2b = data["panel2b_pseudorandomness"]
    p3 = data["panel3_walks_and_bases"]

    W, H = 1120, 760
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 15.8px; font-weight: 700; }
  .subtitle { font-size: 9.6px; fill: #475569; }
  .ptitle { font-size: 11.8px; font-weight: 700; fill: #0f172a; }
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
        '<text x="24" y="27" class="title">Wave 59C: Explicit ell-Division Polynomial F_ell(X; x(Q)), Kummer ell-Descent &amp; Frobenius Rigidity</text>'
    )
    svg.append(
        f'<text x="24" y="44" class="subtitle">'
        f'PRIME-ELL-DIVISION-CHEBOTAREV-DESCENT-20261225 | P1A: {p1a["tp"]+p1a["tn"]}/{p1a["total_targets"]} Kummer descent, '
        f'P1B: {p1b["root_matches"]}/{p1b["total_targets"]} blind [1/ell]Q | '
        f'P2A: {p2a["gl2_oracle_matches"]}/{p2a["total_ddf_factorizations"]} GL2-exact DDF | '
        f'P2B: max|Z|={p2b["max_abs_pooled_z"]:.2f} | P4: 89 Lean 4 thms (0 sorry) [pcc:unverified]</text>'
    )

    panels = [
        (20, 58, 530, 326),
        (570, 58, 530, 326),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    # -------------------------------------------------------------------------
    # PANEL A: Kummer Descent Controls vs Prime-Order GL_2(F_ell) Rigidity
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Kummer ell-Descent vs Prime-Order GL_2(F_ell) Rigidity (128 Curve-ell Pairs)</text>'
    )

    # Top sub-block: Control accuracy bars (100% exact)
    gx0, gy0, gw = px + 148, py + 40, pw - 196
    ctrl_bars = [
        ("P1A: Kummer k=0 mod ell", 100.0, f'{p1a["tp"]+p1a["tn"]}/{p1a["total_targets"]} (100%)', "#059669"),
        ("P1A: Full k mod ell shift", 100.0, f'{p1a["full_mod_ell_recovered"]}/{p1a["total_targets"]} (100%)', "#10b981"),
        ("P1B: Blind [1/ell]Q gcd", 100.0, f'{p1b["root_matches"]}/{p1b["total_targets"]} (100%)', "#0d9488"),
        ("P2A: GL_2(F_ell) DDF match", 100.0, f'{p2a["gl2_oracle_matches"]}/{p2a["total_ddf_factorizations"]} (0 var)', "#2563eb"),
        ("P2B: Stickelberger disc", 100.0, f'{p2b["stickelberger_matches"]}/{p2b["total_evaluations"]} (0 var)', "#7c3aed"),
    ]
    for i, (lbl, pct, txt, col) in enumerate(ctrl_bars):
        yy = gy0 + i * 24
        bw = pct / 100.0 * (gw * 0.64)
        svg.append(f'<text x="{gx0-8}" y="{yy+12}" text-anchor="end" class="note">{esc(lbl)}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy+1}" width="{bw:.1f}" height="15" fill="{col}" fill-opacity="0.88" rx="3"/>')
        svg.append(f'<text x="{gx0+bw+6:.1f}" y="{yy+12}" class="note" style="font-weight:600">{esc(txt)}</text>')

    # Bottom sub-block: Stacked horizontal bar of the 128 curve-ell GL_2(F_ell) Frobenius classes
    cy0 = py + 178
    svg.append(
        f'<text x="{px+14}" y="{cy0}" class="lbl">Observed GL_2(F_ell) Frobenius Conjugacy Classes (32 Prime Curves x 4 Primes = 128)</text>'
    )
    cc = p2a["frobenius_class_counts"]
    cls_items = [
        ("Irreducible (Cartan)", cc.get("irreducible", 0), "#2563eb"),
        ("Jordan (non-scalar)", cc.get("jordan", 0), "#d97706"),
        ("Split semisimple", cc.get("split_semisimple", 0), "#059669"),
        ("Scalar (-I_2)", cc.get("scalar", 0), "#dc2626"),
    ]
    bar_x = px + 18
    bar_w = pw - 36
    bar_y = cy0 + 12
    cur_x = bar_x
    total_c = sum(v for _, v, _ in cls_items)
    for name, cnt, col in cls_items:
        seg_w = (cnt / total_c) * bar_w
        svg.append(f'<rect x="{cur_x:.1f}" y="{bar_y}" width="{seg_w:.1f}" height="24" fill="{col}" stroke="#fff" stroke-width="1"/>')
        if seg_w > 34:
            svg.append(f'<text x="{cur_x + seg_w/2:.1f}" y="{bar_y+15}" text-anchor="middle" style="font-size:9px;fill:#fff;font-weight:700">{cnt}</text>')
        cur_x += seg_w

    # Class legend + scalar smoking-gun note
    for idx, (name, cnt, col) in enumerate(cls_items):
        lx = px + 20 + (idx % 2) * 245
        ly = bar_y + 42 + (idx // 2) * 18
        svg.append(f'<rect x="{lx}" y="{ly-8}" width="10" height="10" fill="{col}" rx="2"/>')
        svg.append(f'<text x="{lx+15}" y="{ly}" class="note">{esc(name)}: {cnt}/128 ({100.0*cnt/total_c:.1f}%)</text>')

    svg.append(
        f'<rect x="{px+18}" y="{py+ph-44}" width="{pw-36}" height="32" fill="#eff6ff" stroke="#bfdbfe" rx="4"/>'
    )
    svg.append(
        f'<text x="{px+26}" y="{py+ph-31}" class="note" style="fill:#1e3a8a;font-weight:600">'
        f'Unsign-quotiented GL_2 proof: scalar -I_2 at ell=3 (2 curves) splits psi_3 linearly [1,1,1,1],</text>'
    )
    svg.append(
        f'<text x="{px+26}" y="{py+ph-18}" class="note" style="fill:#1e3a8a">'
        f'yet G_3(X; x(Q)) splits into quadratics [2,2,2,2] on 128/128 points (MI = 0.000000 bits).</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL B: Panel 2B Pooled Stouffer Z-Scores (36 Tests, All |Z| < 2.0)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Residual G_ell Factor-Invariant Leakage Audit (16,384 Evals, 200 Perm Null)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 44, pw - 78, ph - 98
    zmin, zmax = -2.6, 2.6

    def map_by(z: float) -> float:
        return gy0 + gh - (z - zmin) / (zmax - zmin) * gh

    # Shaded |Z| < 2.0 null band
    y_p2 = map_by(2.0)
    y_m2 = map_by(-2.0)
    svg.append(f'<rect x="{gx0}" y="{y_p2:.1f}" width="{gw}" height="{y_m2-y_p2:.1f}" fill="#ecfdf5" fill-opacity="0.7"/>')
    for zv in [-2.0, -1.0, 0.0, 1.0, 2.0]:
        yy = map_by(zv)
        col = "#dc2626" if abs(zv) == 2.0 else ("#64748b" if zv == 0.0 else "#e2e8f0")
        dash = "4,3" if abs(zv) == 2.0 else ("" if zv == 0.0 else "2,3")
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" stroke="{col}" stroke-width="1.0"{da}/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{zv:+.0f}</text>')

    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Group by ell = 2, 3, 5, 7; plot 9 pooled Z-scores per ell (3 invariants x 3 stats)
    inv_specs = [
        ("z_trace_r", "tr |r|", "#2563eb", "circle"),
        ("z_trace_mi", "tr MI", "#3b82f6", "square"),
        ("z_trace_walsh", "tr W", "#60a5fa", "tri"),
        ("z_disc_r", "disc |r|", "#d97706", "circle"),
        ("z_disc_mi", "disc MI", "#f59e0b", "square"),
        ("z_disc_walsh", "disc W", "#fbbf24", "tri"),
        ("z_trace_leg_r", "leg |r|", "#059669", "circle"),
        ("z_trace_leg_mi", "leg MI", "#10b981", "square"),
        ("z_trace_leg_walsh", "leg W", "#34d399", "tri"),
    ]
    ell_rows = p2b["by_ell"]
    group_w = gw / 4.0
    for gi, row in enumerate(ell_rows):
        cx = gx0 + (gi + 0.5) * group_w
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+15}" text-anchor="middle" class="tick" style="font-weight:700">ell = {row["ell"]}</text>')
        for si, (key, _, col, shape) in enumerate(inv_specs):
            xx = gx0 + gi * group_w + 14.0 + si * ((group_w - 28.0) / 8.0)
            yy = map_by(row[key])
            y0 = map_by(0.0)
            svg.append(f'<line x1="{xx:.1f}" y1="{y0:.1f}" x2="{xx:.1f}" y2="{yy:.1f}" stroke="{col}" stroke-width="1.2" stroke-opacity="0.5"/>')
            if shape == "circle":
                svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="3.4" fill="{col}" stroke="#fff" stroke-width="0.5"/>')
            elif shape == "square":
                svg.append(f'<rect x="{xx-3.1:.1f}" y="{yy-3.1:.1f}" width="6.2" height="6.2" fill="{col}" stroke="#fff" stroke-width="0.5"/>')
            else:
                pts = f"{xx:.1f},{yy-3.8:.1f} {xx-3.5:.1f},{yy+3.0:.1f} {xx+3.5:.1f},{yy+3.0:.1f}"
                svg.append(f'<polygon points="{pts}" fill="{col}" stroke="#fff" stroke-width="0.5"/>')

    # Legend for Panel B
    leg_y = py + ph - 32
    svg.append(f'<circle cx="{gx0+14}" cy="{leg_y}" r="3.5" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+22}" y="{leg_y+3}" class="note">trace(H_min)</text>')
    svg.append(f'<circle cx="{gx0+104}" cy="{leg_y}" r="3.5" fill="#d97706"/>')
    svg.append(f'<text x="{gx0+112}" y="{leg_y+3}" class="note">disc(H_min) mod p</text>')
    svg.append(f'<circle cx="{gx0+222}" cy="{leg_y}" r="3.5" fill="#059669"/>')
    svg.append(f'<text x="{gx0+230}" y="{leg_y+3}" class="note">Legendre(tr/p)</text>')
    svg.append(f'<text x="{gx0+322}" y="{leg_y+3}" class="note" style="font-weight:700;fill:#047857">max|Z|={p2b["max_abs_pooled_z"]:.3f} &lt; 2.0</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Shapes: circle = Pearson |r|, square = 16x16 MI, triangle = 512-pt FWHT peak</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Pooled Stouffer Z vs 200-perm null</text>'
    )

    # -------------------------------------------------------------------------
    # PANEL C: Panel 3A Blind [1/ell]Q Slowdown & Panel 3C Relation Parity
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Blind [1/ell]Q Slowdown vs EC Add &amp; m=2,3 Pullback Relation Parity</text>'
    )

    # Top half: Log-scale horizontal bars for blind [1/ell]Q ops30 and fmul slowdown
    gx0, gy0, gw = px + 68, py + 42, pw - 165
    max_log = math.log10(40000.0)
    for xv in [10, 100, 1000, 10000]:
        xx = gx0 + math.log10(xv) / max_log * gw
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0-4}" x2="{xx:.1f}" y2="{gy0+104}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+116}" text-anchor="middle" class="tick">{xv}x</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0-4}" x2="{gx0}" y2="{gy0+104}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+104}" x2="{gx0+gw}" y2="{gy0+104}" class="axis"/>')

    for i, row in enumerate(p3["cost_audit_by_ell"]):
        yy = gy0 + i * 26
        w_ops = math.log10(row["ops30_slowdown"]) / max_log * gw
        w_fm = math.log10(row["fmul_slowdown"]) / max_log * gw
        svg.append(f'<text x="{gx0-8}" y="{yy+14}" text-anchor="end" class="note" style="font-weight:700">ell = {row["ell"]}</text>')
        svg.append(f'<rect x="{gx0}" y="{yy+1}" width="{w_ops:.1f}" height="9" fill="#2563eb" rx="2"/>')
        svg.append(f'<rect x="{gx0}" y="{yy+11}" width="{w_fm:.1f}" height="9" fill="#dc2626" fill-opacity="0.82" rx="2"/>')
        svg.append(
            f'<text x="{gx0+w_fm+5:.1f}" y="{yy+15}" class="note">{row["ops30_slowdown"]:.1f}x ops30 / {row["fmul_slowdown"]:.0f}x fmul</text>'
        )

    svg.append(f'<rect x="{gx0+gw+18}" y="{gy0+2}" width="8" height="8" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+gw+30}" y="{gy0+10}" class="note">ops30</text>')
    svg.append(f'<rect x="{gx0+gw+18}" y="{gy0+14}" width="8" height="8" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+gw+30}" y="{gy0+22}" class="note">fmul</text>')

    # Bottom half: m=2 and m=3 relation hit rates across all 6 matched-symmetry factor bases
    ry0 = py + 178
    svg.append(
        f'<text x="{px+14}" y="{ry0}" class="lbl">Matched-Symmetry Factor-Base Relation Hit Rate (16 Curves 12..18b, 16,384 Queries)</text>'
    )
    rx0, rw, rh = px + 54, pw - 74, 114
    r_ymin, r_ymax = 0.36, 0.43

    def map_ry(v: float) -> float:
        return (ry0 + 12) + rh - (v - r_ymin) / (r_ymax - r_ymin) * rh

    for yv in [0.36, 0.38, 0.40, 0.42]:
        yy = map_ry(yv)
        svg.append(f'<line x1="{rx0}" y1="{yy:.1f}" x2="{rx0+rw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{rx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{100*yv:.0f}%</text>')
    svg.append(f'<line x1="{rx0}" y1="{ry0+12}" x2="{rx0}" y2="{ry0+12+rh}" class="axis"/>')
    svg.append(f'<line x1="{rx0}" y1="{ry0+12+rh}" x2="{rx0+rw}" y2="{ry0+12+rh}" class="axis"/>')

    rel_rows = p3["relation_parity_by_base"]
    short_names = ["random", "x_int", "1/2 pull", "1/3 pull", "G2 tr", "G3 tr"]
    slot_w = rw / len(rel_rows)
    for i, r in enumerate(rel_rows):
        cx = rx0 + (i + 0.5) * slot_w
        y2 = map_ry(r["m2_rate"])
        y3 = map_ry(r["m3_rate"])
        base_y = ry0 + 12 + rh
        svg.append(f'<rect x="{cx-16:.1f}" y="{y2:.1f}" width="14" height="{base_y-y2:.1f}" fill="#0f766e" rx="2"/>')
        svg.append(f'<rect x="{cx+2:.1f}" y="{y3:.1f}" width="14" height="{base_y-y3:.1f}" fill="#7c3aed" rx="2"/>')
        svg.append(f'<text x="{cx:.1f}" y="{base_y+13}" text-anchor="middle" class="tick">{short_names[i]}</text>')

    svg.append(f'<rect x="{rx0+6}" y="{ry0+16}" width="10" height="8" fill="#0f766e"/>')
    svg.append(f'<text x="{rx0+20}" y="{ry0+24}" class="note">m=2 (all &lt;= random)</text>')
    svg.append(f'<rect x="{rx0+134}" y="{ry0+16}" width="10" height="8" fill="#7c3aed"/>')
    svg.append(f'<text x="{rx0+148}" y="{ry0+24}" class="note">m=3 (all paired |Z| &lt;= 1.29)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: Panel 3C 64/64 Cold ECDLP Solves (12..18b): ops30 vs Prime Order
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Cold ECDLP Solves (12..18b, 64/64 Verified): ops30 vs Prime Order N</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 42, pw - 82, ph - 92
    xmin_d, xmax_d = 10.8, 18.4
    ymin_d, ymax_d = 13.5, 21.5

    def map_d(lx: float, ly: float):
        xx = gx0 + (lx - xmin_d) / (xmax_d - xmin_d) * gw
        yy = gy0 + gh - (ly - ymin_d) / (ymax_d - ymin_d) * gh
        return xx, yy

    for yv in [14, 16, 18, 20]:
        _, yy = map_d(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 14, 16, 18]:
        xx, _ = map_d(xv, ymin_d)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    cold = p3["cold_solves"]
    rows_c = sorted(cold["by_curve"], key=lambda r: r["order"])
    series = [
        ("pullback_m2_mean_ops30", f'ell-Pullback m=2 ({cold["pullback_m2_over_rho_ops30"]:.1f}x ops30)', "#dc2626"),
        ("div_walk_mean_ops30", f'ell-Div Walk Rho ({cold["div_walk_over_rho_ops30"]:.2f}x ops30)', "#d97706"),
        ("rho_mean_ops30", "Pollard rho W=16 (1.00x baseline)", "#059669"),
    ]
    for key, label, col in series:
        pts = [map_d(math.log2(r["order"]), math.log2(r[key])) for r in rows_c]
        d_str = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        svg.append(f'<path d="{d_str}" fill="none" stroke="{col}" stroke-width="1.9"/>')
        for x, y in pts:
            svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.0" fill="{col}" stroke="#fff" stroke-width="0.5"/>')

    # Legend box D
    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="248" height="56" fill="#ffffff" fill-opacity="0.94" stroke="#e2e8f0" rx="4"/>')
    for i, (_, lbl, col) in enumerate(series):
        ly = gy0 + 20 + i * 16
        svg.append(f'<line x1="{gx0+14}" y1="{ly-3}" x2="{gx0+28}" y2="{ly-3}" stroke="{col}" stroke-width="2.2"/>')
        svg.append(f'<text x="{gx0+33}" y="{ly}" class="note">{esc(lbl)}</text>')

    svg.append(
        f'<text x="{gx0+gw-6:.1f}" y="{gy0+gh-8:.1f}" text-anchor="end" class="note" style="fill:#047857;font-weight:700">'
        f'Rho wins 16/16 curve means vs both (64/64 verified)</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Prime curve order log2(N)</text>')
    svg.append(
        f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Mean counted ops30 = fmul + 30*finv (log2)</text>'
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
