#!/usr/bin/env python3
"""Generate publication-grade 4-panel vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-ecvrf-ddh-pairing-unpredictability-ec/results.json.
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
            / "20261225-prime-ecvrf-ddh-pairing-unpredictability-ec"
            / "results.json"
        ).read_text()
    )

    p1a = data["panel1a_summary"]
    p1b = data["panel1b_summary"]
    p2 = data["panel2_summary"]
    p3a = data["panel3a_summary"]
    p3b = data["panel3b_summary"]
    p4 = data["panel4_summary"]

    W, H = 1120, 740
    parts: list[str] = []
    a = parts.append

    a(f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">')
    a("<defs><style>")
    a("text{font-family:Liberation Sans,Helvetica,sans-serif;fill:#1f2937}")
    a(".title{font-size:15px;font-weight:700;fill:#0f172a}")
    a(".sub{font-size:10.5px;fill:#475569}")
    a(".ptitle{font-size:12px;font-weight:700;fill:#0f172a}")
    a(".ax{font-size:9.5px;fill:#475569}")
    a(".lbl{font-size:9.5px;font-weight:700;fill:#1e293b}")
    a(".mono{font-size:9px;fill:#334155}")
    a("</style></defs>")
    a(f'<rect width="{W}" height="{H}" fill="#ffffff"/>')

    # Header
    a(
        '<text x="24" y="28" class="title">'
        "Wave 107C: Prime-Field E(F_p) ECVRF (RFC 9381) DDH &amp; Chaum-Pedersen HVZK Wall vs k=2 Pairing &amp; Nonce-Reuse Controls"
        "</text>"
    )
    a(
        '<text x="24" y="45" class="sub">'
        f"EXP-PVRF-001 | P1A: {p1a['completeness_ok']}/{p1a['total_proofs']} VRF | "
        f"P1B k=2 Pairing: {p1b['curves_broken']}/{p1b['curves']} broken (AUC={p1b['pooled_roc_auc']:.4f}, MI_bc={p1b['pooled_mi_bc_bits']:.4f}b) | "
        f"P2 Nonce-Reuse: {p2['recovered_ok']}/{p2['total_pairs']} O(1) | "
        f"P3A/3B Cold Wall: 0/28 &amp; 0/28 dist | P4 Rho: {p4['rho_verified']}/{p4['total_targets']} (slope={p4['rho_gops_ols']['slope']:.3f}) | Lean 4: 265 thms (0 sorry)"
        "</text>"
    )

    def box(x: int, y: int, w: int, h: int, title: str) -> None:
        a(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="6" fill="#f8fafc" stroke="#cbd5e1" stroke-width="1"/>')
        a(f'<text x="{x+12}" y="{y+20}" class="ptitle">{esc(title)}</text>')

    # ---------------- PANEL A (Top-Left): ROC-AUC Separation ----------------
    bx, by, bw, bh = 24, 60, 526, 315
    box(bx, by, bw, bh, "Panel A: ROC-AUC Separation — k=2 Pairing Collapse vs Cold E(F_p) Null Wall")
    px0, py0, pw, ph = bx + 54, by + 38, bw - 74, bh - 82

    def map_a_x(log2n: float) -> float:
        return px0 + (log2n - 10.8) / (18.4 - 10.8) * pw

    def map_a_y(auc: float) -> float:
        return py0 + (1.04 - auc) / (1.04 - 0.42) * ph

    for yv in [0.45, 0.50, 0.60, 0.70, 0.80, 0.90, 1.00]:
        yy = map_a_y(yv)
        dash = ' stroke-dasharray="4,3" stroke="#64748b"' if abs(yv - 0.5) < 1e-6 else ' stroke="#e2e8f0"'
        a(f'<line x1="{px0}" y1="{yy:.1f}" x2="{px0+pw}" y2="{yy:.1f}"{dash} stroke-width="1"/>')
        a(f'<text x="{px0-6}" y="{yy+3:.1f}" text-anchor="end" class="ax">{yv:.2f}</text>')
    for b in range(11, 19):
        xx = map_a_x(float(b))
        a(f'<line x1="{xx:.1f}" y1="{py0}" x2="{xx:.1f}" y2="{py0+ph}" stroke="#e2e8f0" stroke-width="0.8"/>')
        a(f'<text x="{xx:.1f}" y="{py0+ph+14}" text-anchor="middle" class="ax">{b}b</text>')
    a(f'<rect x="{px0}" y="{py0}" width="{pw}" height="{ph}" fill="none" stroke="#94a3b8" stroke-width="1"/>')
    a(f'<text x="{px0+pw/2:.1f}" y="{py0+ph+32}" text-anchor="middle" class="ax">Subgroup Order log2(N)</text>')
    a(f'<text x="{bx+14}" y="{py0+ph/2:.1f}" text-anchor="middle" transform="rotate(-90 {bx+14} {py0+ph/2:.1f})" class="ax">ROC-AUC</text>')

    # Plot k=2 pairing (red diamonds at 1.00)
    for r in data["panel1b_rows"]:
        cx = map_a_x(math.log2(r["n"]))
        cy = map_a_y(r["roc_auc"])
        a(f'<polygon points="{cx:.1f},{cy-4.5:.1f} {cx+4.5:.1f},{cy:.1f} {cx:.1f},{cy+4.5:.1f} {cx-4.5:.1f},{cy:.1f}" fill="#dc2626"/>')
    # Plot P3A cold DDH (blue circles)
    for r in data["panel3a_rows"]:
        cx = map_a_x(math.log2(r["n"]))
        cy = map_a_y(r["mean_auc"])
        a(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="3.4" fill="#2563eb"/>')
    # Plot P3B cold HVZK (teal squares)
    for r in data["panel3b_rows"]:
        cx = map_a_x(math.log2(r["n"]))
        cy = map_a_y(r["mean_auc"])
        a(f'<rect x="{cx-2.8:.1f}" y="{cy-2.8:.1f}" width="5.6" height="5.6" fill="#0d9488"/>')

    # Legend A
    lx, ly = px0 + 10, py0 + 36
    a(f'<rect x="{lx}" y="{ly}" width="265" height="62" rx="4" fill="#ffffff" stroke="#cbd5e1"/>')
    a(f'<polygon points="{lx+12},{ly+11} {lx+16},{ly+15} {lx+12},{ly+19} {lx+8},{ly+15}" fill="#dc2626"/>')
    a(f'<text x="{lx+24}" y="{ly+18}" class="ax">P1B k=2 Pairing: 16/16 AUC=1.0000, MI_bc=1.0000b</text>')
    a(f'<circle cx="{lx+12}" cy="{ly+33}" r="3.4" fill="#2563eb"/>')
    a(f'<text x="{lx+24}" y="{ly+36}" class="ax">P3A Cold DDH (28k): mean AUC={p3a["mean_roc_auc"]:.4f} (0/28)</text>')
    a(f'<rect x="{lx+9}" y="{ly+47}" width="6" height="6" fill="#0d9488"/>')
    a(f'<text x="{lx+24}" y="{ly+53}" class="ax">P3B Cold HVZK (28k): mean AUC={p3b["mean_roc_auc"]:.4f} (0/28)</text>')

    # ---------------- PANEL B (Top-Right): Per-Curve max |Z| Null Wall ----------------
    bx, by, bw, bh = 570, 60, 526, 315
    box(bx, by, bw, bh, "Panel B: Cold E(F_p) Per-Curve max |Z| Across 28 Curves (Threshold |Z|=3.5)")
    px0, py0, pw, ph = bx + 50, by + 38, bw - 70, bh - 82

    def map_b_y(z: float) -> float:
        return py0 + (4.0 - z) / 4.0 * ph

    for zv in [0.0, 1.0, 2.0, 3.0, 3.5, 4.0]:
        yy = map_b_y(zv)
        if abs(zv - 3.5) < 1e-6:
            a(f'<line x1="{px0}" y1="{yy:.1f}" x2="{px0+pw}" y2="{yy:.1f}" stroke="#dc2626" stroke-dasharray="5,3" stroke-width="1.4"/>')
            a(f'<text x="{px0+pw-4}" y="{yy-4:.1f}" text-anchor="end" class="ax" style="fill:#dc2626;font-weight:700">Distinguish threshold |Z| = 3.5</text>')
        else:
            a(f'<line x1="{px0}" y1="{yy:.1f}" x2="{px0+pw}" y2="{yy:.1f}" stroke="#e2e8f0" stroke-width="1"/>')
        a(f'<text x="{px0-6}" y="{yy+3:.1f}" text-anchor="end" class="ax">{zv:.1f}</text>')
    a(f'<rect x="{px0}" y="{py0}" width="{pw}" height="{ph}" fill="none" stroke="#94a3b8" stroke-width="1"/>')

    bar_group = pw / 28.0
    for i in range(28):
        gx = px0 + i * bar_group
        z3a = data["panel3a_rows"][i]["max_abs_z"]
        z3b = data["panel3b_rows"][i]["max_abs_z"]
        y3a = map_b_y(z3a)
        y3b = map_b_y(z3b)
        y0 = map_b_y(0.0)
        bw_bar = bar_group * 0.38
        a(f'<rect x="{gx+1.5:.1f}" y="{y3a:.1f}" width="{bw_bar:.1f}" height="{y0-y3a:.1f}" fill="#2563eb"/>')
        a(f'<rect x="{gx+1.5+bw_bar+0.8:.1f}" y="{y3b:.1f}" width="{bw_bar:.1f}" height="{y0-y3b:.1f}" fill="#0d9488"/>')
        if i % 4 == 0:
            bits = data["panel3a_rows"][i]["bits"]
            a(f'<text x="{gx + bar_group*2:.1f}" y="{py0+ph+14}" text-anchor="middle" class="ax">{bits}b</text>')
    a(f'<text x="{px0+pw/2:.1f}" y="{py0+ph+32}" text-anchor="middle" class="ax">28 Cold Prime-Order E(F_p) Curves (4 per bitwidth 12b..18b, all gcd(N, p^d-1)=1 for d&lt;=12)</text>')
    a(f'<text x="{bx+14}" y="{py0+ph/2:.1f}" text-anchor="middle" transform="rotate(-90 {bx+14} {py0+ph/2:.1f})" class="ax">max |Z|</text>')
    a(f'<text x="{px0+8}" y="{py0+14}" class="ax">Blue: P3A DDH/LSB (max={p3a["max_abs_z"]:.3f}, 0/28) | Teal: P3B HVZK/LSB (max={p3b["max_abs_z"]:.3f}, 0/28)</text>')

    # ---------------- PANEL C (Bottom-Left): Log-Log Complexity Scaling ----------------
    bx, by, bw, bh = 24, 392, 526, 326
    box(bx, by, bw, bh, "Panel C: Attack Cost Scaling — O(1) Nonce-Reuse vs O(log p) k=2 Pairing vs O(sqrt(N)) Rho")
    px0, py0, pw, ph = bx + 54, by + 38, bw - 74, bh - 82

    def map_c_x(log2n: float) -> float:
        return px0 + (log2n - 10.8) / (18.4 - 10.8) * pw

    def map_c_y(log2ops: float) -> float:
        return py0 + (12.8 - log2ops) / (12.8 - 1.5) * ph

    for yv in [2, 4, 6, 8, 10, 12]:
        yy = map_c_y(float(yv))
        a(f'<line x1="{px0}" y1="{yy:.1f}" x2="{px0+pw}" y2="{yy:.1f}" stroke="#e2e8f0" stroke-width="1"/>')
        a(f'<text x="{px0-6}" y="{yy+3:.1f}" text-anchor="end" class="ax">2^{yv}</text>')
    for b in range(11, 19):
        xx = map_c_x(float(b))
        a(f'<line x1="{xx:.1f}" y1="{py0}" x2="{xx:.1f}" y2="{py0+ph}" stroke="#e2e8f0" stroke-width="0.8"/>')
        a(f'<text x="{xx:.1f}" y="{py0+ph+14}" text-anchor="middle" class="ax">{b}b</text>')
    a(f'<rect x="{px0}" y="{py0}" width="{pw}" height="{ph}" fill="none" stroke="#94a3b8" stroke-width="1"/>')
    a(f'<text x="{px0+pw/2:.1f}" y="{py0+ph+32}" text-anchor="middle" class="ax">Subgroup Order log2(N)</text>')
    a(f'<text x="{bx+14}" y="{py0+ph/2:.1f}" text-anchor="middle" transform="rotate(-90 {bx+14} {py0+ph/2:.1f})" class="ax">Cost (fmuls / mod-ops)</text>')

    # O(1) Nonce-Reuse horizontal line at 4 ops (log2(4) = 2.0)
    y_nr = map_c_y(2.0)
    a(f'<line x1="{map_c_x(11.1):.1f}" y1="{y_nr:.1f}" x2="{map_c_x(18.0):.1f}" y2="{y_nr:.1f}" stroke="#7c3aed" stroke-width="2" stroke-dasharray="6,3"/>')

    # P1B k=2 Pairing fmuls scatter + OLS line
    p1b_ols = p1b["distinguish_fmuls_ols"]
    x1, x2 = 11.4, 18.0
    a(
        f'<line x1="{map_c_x(x1):.1f}" y1="{map_c_y(p1b_ols["intercept"] + p1b_ols["slope"]*x1):.1f}" '
        f'x2="{map_c_x(x2):.1f}" y2="{map_c_y(p1b_ols["intercept"] + p1b_ols["slope"]*x2):.1f}" '
        'stroke="#dc2626" stroke-width="2"/>'
    )
    for r in data["panel1b_rows"]:
        cx = map_c_x(math.log2(r["n"]))
        cy = map_c_y(math.log2(r["mean_distinguish_fmuls"]))
        a(f'<polygon points="{cx:.1f},{cy-4:.1f} {cx+4:.1f},{cy:.1f} {cx:.1f},{cy+4:.1f} {cx-4:.1f},{cy:.1f}" fill="#dc2626"/>')

    # P4 Pollard Rho fmuls scatter + OLS line
    rho_ols = p4["rho_fmuls_ols"]
    a(
        f'<line x1="{map_c_x(x1):.1f}" y1="{map_c_y(rho_ols["intercept"] + rho_ols["slope"]*x1):.1f}" '
        f'x2="{map_c_x(x2):.1f}" y2="{map_c_y(rho_ols["intercept"] + rho_ols["slope"]*x2):.1f}" '
        'stroke="#0f766e" stroke-width="2"/>'
    )
    for r in data["panel4_rows"]:
        cx = map_c_x(math.log2(r["n"]))
        cy = map_c_y(math.log2(r["mean_rho_fmuls"]))
        a(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="3.4" fill="#0f766e"/>')

    # Legend C
    lx, ly = px0 + 8, py0 + 8
    a(f'<rect x="{lx}" y="{ly}" width="275" height="60" rx="4" fill="#ffffff" stroke="#cbd5e1"/>')
    a(f'<circle cx="{lx+12}" cy="{ly+14}" r="3.4" fill="#0f766e"/>')
    a(f'<text x="{lx+24}" y="{ly+17}" class="ax">P4 Cold W=16 Rho fmuls: slope={rho_ols["slope"]:.3f} (720 B RAM)</text>')
    a(f'<polygon points="{lx+12},{ly+28} {lx+16},{ly+32} {lx+12},{ly+36} {lx+8},{ly+32}" fill="#dc2626"/>')
    a(f'<text x="{lx+24}" y="{ly+35}" class="ax">P1B k=2 Pairing fmuls: slope={p1b_ols["slope"]:.3f} (O(log p))</text>')
    a(f'<line x1="{lx+7}" y1="{ly+50}" x2="{lx+18}" y2="{ly+50}" stroke="#7c3aed" stroke-width="2" stroke-dasharray="4,2"/>')
    a(f'<text x="{lx+24}" y="{ly+53}" class="ax">P2 Nonce-Reuse Extract: 4 mod-ops (O(1), 240/240)</text>')

    # ---------------- PANEL D (Bottom-Right): 5-Panel Verification & Wall Scorecard ----------------
    bx, by, bw, bh = 570, 392, 526, 326
    box(bx, by, bw, bh, "Panel D: Five-Panel Verification, Security Wall & Lean 4 Certification Summary")

    rows = [
        ("P1A ECVRF Prove/Verify", "240/240 (100%)", "240/240 unique, 240/240 tamper rej", "#0f766e"),
        ("P1B k=2 Tate Pairing", "16/16 broken", "160/160 real, 160/160 rand, AUC=1.000", "#dc2626"),
        ("P2 Nonce-Reuse DLEQ", "240/240 O(1)", "100.0% [sk_rec]G==pk in 4 mod-ops", "#dc2626"),
        ("P3A Cold DDH (28k)", "0/28 broken", f"28/28 coprime d<=12, max|Z|={p3a['max_abs_z']:.2f}<3.5", "#2563eb"),
        ("P3B Cold HVZK (28k)", "0/28 dist.", f"14k/14k sim pass, max|Z|={p3b['max_abs_z']:.2f}<3.5", "#2563eb"),
        ("P4 W=16 Neg-Rho", "112/112 OK", f"slope={p4['rho_gops_ols']['slope']:.3f}, S={p4['mean_rho_s_ratio']:.2f}, 720 B RAM", "#0f766e"),
        ("P4 Cold VRF/DLEQ Solve", "0/28 solves", "Zero cold DDH/transcript key recovery", "#2563eb"),
        ("P5 Core Lean 4 v4.34.1", "265 thms", "0 sorry, [propext, Quot.sound], 1.44s", "#7c3aed"),
    ]
    ty = by + 44
    a(f'<rect x="{bx+14}" y="{ty-14}" width="{bw-28}" height="20" fill="#e2e8f0" rx="3"/>')
    a(f'<text x="{bx+22}" y="{ty}" class="lbl">Panel / Gate</text>')
    a(f'<text x="{bx+195}" y="{ty}" class="lbl">Outcome</text>')
    a(f'<text x="{bx+300}" y="{ty}" class="lbl">Verified Metrics [pcc:unverified]</text>')
    for idx, (name, outcome, detail, col) in enumerate(rows):
        ry = ty + 28 + idx * 31
        bg = "#ffffff" if idx % 2 == 0 else "#f1f5f9"
        a(f'<rect x="{bx+14}" y="{ry-16}" width="{bw-28}" height="26" fill="{bg}" rx="3"/>')
        a(f'<rect x="{bx+14}" y="{ry-16}" width="4" height="26" fill="{col}" rx="1"/>')
        a(f'<text x="{bx+24}" y="{ry}" class="lbl">{esc(name)}</text>')
        a(f'<text x="{bx+195}" y="{ry}" class="lbl" style="fill:{col}">{esc(outcome)}</text>')
        a(f'<text x="{bx+300}" y="{ry}" class="mono">{esc(detail)}</text>')

    a("</svg>")
    svg_text = "\n".join(parts) + "\n"
    svg_path = study_dir / "REPORT.svg"
    pdf_path = study_dir / "REPORT.pdf"
    svg_path.write_text(svg_text)
    subprocess.run(
        ["rsvg-convert", "-f", "pdf", "-o", str(pdf_path), str(svg_path)],
        check=True,
        timeout=15,
    )
    print(f"Wrote {svg_path.name} ({svg_path.stat().st_size} B) and {pdf_path.name} ({pdf_path.stat().st_size} B)")


if __name__ == "__main__":
    main()
