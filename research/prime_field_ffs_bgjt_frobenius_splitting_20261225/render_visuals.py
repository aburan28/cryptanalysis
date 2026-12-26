#!/usr/bin/env python3
"""Render publication-grade 4-panel REPORT.svg and REPORT.pdf (< 64 KiB each) for Wave 95B."""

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
        / "20261225-prime-ffs-bgjt-frobenius-splitting"
        / "results.json"
    )
    d = json.loads(res_path.read_text())
    p1 = d["panel1"]
    p2 = d["panel2"]
    p3 = d["panel3"]
    p4 = d["panel4"]

    W, H = 1220, 820
    svg = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        "<style>",
        "  text { font-family: 'DejaVu Sans', Arial, Helvetica, sans-serif; fill: #18202c; }",
        "  .title { font-size: 16px; font-weight: 700; }",
        "  .sub { font-size: 11px; fill: #4a5568; }",
        "  .ptitle { font-size: 13px; font-weight: 700; fill: #1a202c; }",
        "  .lbl { font-size: 10.5px; fill: #2d3748; }",
        "  .note { font-size: 10px; fill: #2d3748; }",
        "  .tick { font-size: 9.5px; fill: #4a5568; }",
        "  .grid { stroke: #e2e8f0; stroke-width: 1; }",
        "  .axis { stroke: #4a5568; stroke-width: 1.2; }",
        "</style>",
        f'<rect width="{W}" height="{H}" fill="#ffffff"/>',
        '<text x="24" y="28" class="title">Wave 95B: Small-Characteristic FFS / BGJT Frobenius Splitting vs Prime-Field E(F_p) n=1 Collapse Wall</text>',
        '<text x="24" y="45" class="sub">PRIME-FUNCTION-FIELD-SIEVE-BGJT-FROBENIUS-SPLITTING-EC-20261225 (EXP-PFFS-001) &#8226; Zero-dep Rust + 197-theorem Core Lean 4 (0 sorry) [pcc:unverified]</text>',
    ]

    boxes = [
        (24, 62, 574, 355),   # Panel A
        (622, 62, 574, 355),  # Panel B
        (24, 438, 574, 358),  # Panel C
        (622, 438, 574, 358), # Panel D
    ]
    for bx, by, bw, bh in boxes:
        svg.append(
            f'<rect x="{bx}" y="{by}" width="{bw}" height="{bh}" rx="6" fill="#fafbfc" stroke="#cbd5e0" stroke-width="1"/>'
        )

    # =========================================================================
    # PANEL A: Panel 1 Live F_{2^n}^* Coppersmith/FFS vs W=16 Pollard Rho
    # =========================================================================
    px, py, pw, ph = boxes[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Small-Char F_(2^n)* Positive Control: Sub-Rho FFS vs W=16 Pollard Rho</text>'
    )
    svg.append(
        f'<text x="{px+14}" y="{py+37}" class="sub">12 fields (n=11..22), 12/12 FFS + 48/48 rho verified &#8226; FFS OLS {p1["ffs_trials_ols"]["slope"]:.3f} &lt;&lt; Rho {p1["rho_ops_ols"]["slope"]:.3f} ({p1["speedup_at_22b"]:.1f}x at 22b)</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 52, pw - 80, ph - 96
    x_min, x_max = 10.5, 22.5
    y_min, y_max = 3.0, 13.0

    def map_a(xv, yv):
        return (
            gx0 + (xv - x_min) / (x_max - x_min) * gw,
            gy0 + gh - (yv - y_min) / (y_max - y_min) * gh,
        )

    for yt in [4, 6, 8, 10, 12]:
        _, yy = map_a(x_min, yt)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yt}</text>')
    for xt in [11, 13, 15, 17, 19, 21, 22]:
        xx, _ = map_a(xt, y_min)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xt}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    for fit, col, dash in [
        (p1["rho_ops_ols"], "#c53030", "5,4"),
        (p1["ffs_trials_ols"], "#2b6cb0", "none"),
    ]:
        x1p, y1p = map_a(11.0, fit["intercept"] + fit["slope"] * 11.0)
        x2p, y2p = map_a(22.0, fit["intercept"] + fit["slope"] * 22.0)
        da = f' stroke-dasharray="{dash}"' if dash != "none" else ""
        svg.append(
            f'<line x1="{x1p:.1f}" y1="{y1p:.1f}" x2="{x2p:.1f}" y2="{y2p:.1f}" stroke="{col}" stroke-width="2.2"{da}/>'
        )

    for f in p1["fields"]:
        nf = float(f["n"])
        xr, yr = map_a(nf, math.log2(max(1.0, f["rho_mean_ops"])))
        xf, yf = map_a(nf, math.log2(max(1.0, f["ffs_total_trials"])))
        svg.append(f'<circle cx="{xr:.1f}" cy="{yr:.1f}" r="4.0" fill="#c53030" fill-opacity="0.88"/>')
        svg.append(f'<rect x="{xf-3.8:.1f}" y="{yf-3.8:.1f}" width="7.6" height="7.6" fill="#2b6cb0" fill-opacity="0.90"/>')

    lx, ly = gx0 + 12, gy0 + 10
    svg.append(f'<rect x="{lx}" y="{ly}" width="248" height="44" rx="4" fill="#ffffff" fill-opacity="0.92" stroke="#cbd5e0"/>')
    svg.append(f'<circle cx="{lx+14}" cy="{ly+14}" r="4" fill="#c53030"/>')
    svg.append(f'<text x="{lx+26}" y="{ly+18}" class="note">F_(2^n)* W=16 Rho (OLS {p1["rho_ops_ols"]["slope"]:.3f})</text>')
    svg.append(f'<rect x="{lx+10}" y="{ly+26}" width="8" height="8" fill="#2b6cb0"/>')
    svg.append(f'<text x="{lx+26}" y="{ly+34}" class="note">Coppersmith/FFS IC (OLS {p1["ffs_trials_ols"]["slope"]:.3f})</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">Extension degree n [F_(2^n)* bits]</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">log&#8322;(ops / trials)</text>')

    # =========================================================================
    # PANEL B: Cold Prime-Field E(F_p) W=16 Negation Rho Lock (28 curves 12b..18b)
    # =========================================================================
    px, py, pw, ph = boxes[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Cold Prime-Field E(F_p) Lock: W=16 Negation Rho vs Collapsed Probes</text>'
    )
    svg.append(
        f'<text x="{px+14}" y="{py+37}" class="sub">28 cold prime-order curves (12b..18b): 112/112 rho verified (OLS {p4["cold_ec_pollard_rho_ols"]["slope"]:.3f}) vs 0/28 FFS &amp; 0/28 Frob</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 52, pw - 80, ph - 96
    x_min, x_max = 11.4, 18.4
    y_min, y_max = 4.5, 11.5

    def map_b(xv, yv):
        return (
            gx0 + (xv - x_min) / (x_max - x_min) * gw,
            gy0 + gh - (yv - y_min) / (y_max - y_min) * gh,
        )

    for yt in [5, 6, 7, 8, 9, 10, 11]:
        _, yy = map_b(x_min, yt)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yt}</text>')
    for xt in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_b(xt, y_min)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xt}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    rfit = p4["cold_ec_pollard_rho_ols"]
    x1p, y1p = map_b(11.6, rfit["intercept"] + rfit["slope"] * 11.6)
    x2p, y2p = map_b(18.1, rfit["intercept"] + rfit["slope"] * 18.1)
    svg.append(f'<line x1="{x1p:.1f}" y1="{y1p:.1f}" x2="{x2p:.1f}" y2="{y2p:.1f}" stroke="#2f855a" stroke-width="2.2"/>')

    # Reference exact 0.50 line
    x1r, y1r = map_b(11.6, 0.5 * 11.6 + math.log2(p4["cold_ec_pollard_rho_mean_s"]))
    x2r, y2r = map_b(18.1, 0.5 * 18.1 + math.log2(p4["cold_ec_pollard_rho_mean_s"]))
    svg.append(f'<line x1="{x1r:.1f}" y1="{y1r:.1f}" x2="{x2r:.1f}" y2="{y2r:.1f}" stroke="#718096" stroke-width="1.5" stroke-dasharray="4,4"/>')

    for c in p4["curves"]:
        ln = math.log2(c["n"])
        xc, yc = map_b(ln, math.log2(max(1.0, c["rho_mean_ops"])))
        svg.append(f'<circle cx="{xc:.1f}" cy="{yc:.1f}" r="3.8" fill="#2f855a" fill-opacity="0.88"/>')

    lx, ly = gx0 + 12, gy0 + 10
    svg.append(f'<rect x="{lx}" y="{ly}" width="276" height="62" rx="4" fill="#ffffff" fill-opacity="0.93" stroke="#cbd5e0"/>')
    svg.append(f'<circle cx="{lx+14}" cy="{ly+14}" r="4" fill="#2f855a"/>')
    svg.append(f'<text x="{lx+26}" y="{ly+18}" class="note">W=16 Neg Rho: 112/112 (OLS {rfit["slope"]:.3f}, S={p4["cold_ec_pollard_rho_mean_s"]:.2f})</text>')
    svg.append(f'<line x1="{lx+8}" y1="{ly+32}" x2="{lx+20}" y2="{ly+32}" stroke="#718096" stroke-width="1.5" stroke-dasharray="4,4"/>')
    svg.append(f'<text x="{lx+26}" y="{ly+36}" class="note">Exact O(sqrt(N)) slope 0.500 (RAM: {p4["cold_ec_pollard_rho_ram_bytes"]} B)</text>')
    svg.append(f'<text x="{lx+10}" y="{ly+52}" class="note" style="fill:#c53030;font-weight:700">Digit-Poly FFS: 0/28 solves | Frob Split: 0/28 solves</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-10}" text-anchor="middle" class="lbl">log&#8322;(N) [cold prime-order curve bits]</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">log&#8322;(EC ops)</text>')

    # =========================================================================
    # PANEL C: Base-B Carry-Propagation Destruction vs Carry-Free F_2[t] Control
    # =========================================================================
    px, py, pw, ph = boxes[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Panel 3C: Carry-Propagation Mismatch (F_p Base-B vs Carry-Free F_2[t])</text>'
    )
    svg.append(
        f'<text x="{px+14}" y="{py+37}" class="sub">28,000 random (a,b) in F_p^2 per base vs 12,000 carry-free F_2[t] pairs &#8226; &gt;99.96% mul collapse</text>'
    )
    gx0, gy0, gw, gh = px + 60, py + 58, pw - 90, ph - 110
    bars = [
        ("F_2[t]\nCtrl", 0.0, 0.0, "#2b6cb0"),
    ]
    for b in p3["bases"]:
        bars.append((
            f"Base {b['base']}",
            b["carry_mul_mismatch_rate"] * 100.0,
            b["carry_add_mismatch_rate"] * 100.0,
            "#c53030",
        ))

    for yt in [0, 25, 50, 75, 100]:
        yy = gy0 + gh - (yt / 100.0) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-8}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yt}%</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    slot = gw / len(bars)
    for i, (label, mul_pct, add_pct, col) in enumerate(bars):
        cx = gx0 + (i + 0.5) * slot
        bw1 = 26
        hm = (mul_pct / 100.0) * gh
        ha = (add_pct / 100.0) * gh
        svg.append(f'<rect x="{cx - bw1 - 2:.1f}" y="{gy0 + gh - hm:.1f}" width="{bw1}" height="{max(2.0, hm):.1f}" fill="{col}" rx="2"/>')
        svg.append(f'<rect x="{cx + 2:.1f}" y="{gy0 + gh - ha:.1f}" width="{bw1}" height="{max(2.0, ha):.1f}" fill="#dd6b20" fill-opacity="0.85" rx="2"/>')
        svg.append(f'<text x="{cx - bw1/2 - 2:.1f}" y="{gy0 + gh - hm - 5:.1f}" text-anchor="middle" class="tick">{mul_pct:.2f}%</text>')
        svg.append(f'<text x="{cx + bw1/2 + 2:.1f}" y="{gy0 + gh - ha - 5:.1f}" text-anchor="middle" class="tick">{add_pct:.1f}%</text>')
        lbl_clean = label.replace("\n", " ")
        svg.append(f'<text x="{cx:.1f}" y="{gy0 + gh + 16:.1f}" text-anchor="middle" class="lbl">{esc(lbl_clean)}</text>')

    svg.append(f'<rect x="{gx0+10}" y="{gy0+gh+24}" width="12" height="10" fill="#c53030"/>')
    svg.append(f'<text x="{gx0+26}" y="{gy0+gh+33}" class="note">Mul mismatch P_a*P_b != P_(ab mod p)</text>')
    svg.append(f'<rect x="{gx0+245}" y="{gy0+gh+24}" width="12" height="10" fill="#dd6b20"/>')
    svg.append(f'<text x="{gx0+261}" y="{gy0+gh+33}" class="note">Add mismatch P_a+P_b != P_(a+b mod p)</text>')
    svg.append(f'<text x="{px+16}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+16} {gy0+gh/2:.1f})">Mismatch rate (%)</text>')

    # =========================================================================
    # PANEL D: Summary Evidence Scorecard (Panels 2, 3A, 3B, 5)
    # =========================================================================
    px, py, pw, ph = boxes[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. Unified Obstruction Scorecard: BGJT Control vs E(F_p) n=1 Wall</text>'
    )
    svg.append(
        f'<text x="{px+14}" y="{py+37}" class="sub">All empirical numbers tagged [pcc:unverified] &#8226; Clean benchrec wall: {d["wall_s"]:.3f} s</text>'
    )

    b_aucs = [b["auc_msb_k"] for b in p3["bases"]] + [b["auc_lsb_k"] for b in p3["bases"]]
    max_mi = max(b["mi_bc_bits"] for b in p3["bases"])
    cards = [
        (
            "Panel 2 — Joux / BGJT Frobenius Splitting Positive Control B (16 F_(q^n) fields)",
            f"1,280/1,280 (100.0%) exact A(t)^q - A(t) == prod(A(t)-c) splits | 0 trial divisions",
            f"16/16 full-rank F_r linear-factor matrices | 16/16 self-verified linear-factor logs",
            "#2b6cb0",
        ),
        (
            "Panel 3A — n=1 Prime-Field Frobenius Annihilation Wall (28 curves, 28,000 targets)",
            f"{p3['p3a_frob_annihilated']:,}/{p3['targets_total']:,} (100.0%) x(Q)^p - x(Q) == 0 mod p | {p3['p3a_ec_frob_identity']:,}/28,000 pi_p(Q) == Q",
            f"28/28 full product prod_(c=0)^(p-1)(x-c) == 0 mod p -> Joux identity collapses to 0 == 0",
            "#c53030",
        ),
        (
            "Panel 3B — Base-B Digit-Polynomial Lift & Leakage Audit (B in {2,3,5,7})",
            f"Non-trivial EC relations: {p3['p3b_total_valid_ec_relations']}/112,000 (0 per base) | Carry-free F_2[t] err: 0/12,000",
            f"ROC AUC (MSB/LSB k): [{min(b_aucs):.4f}, {max(b_aucs):.4f}] | max MI_bc = {max_mi:.6f} bits",
            "#805ad5",
        ),
        (
            "Panel 5 — Zero-Dep Core Lean 4 Formalization (leanprover/lean4:v4.34.1)",
            "197 public constructive theorems, 0 sorry, [propext, Quot.sound] only (3.24 s build)",
            "Proves F_q[t] deg additivity, Joux splits, FLT n=1 annih, base-B carry wall & secp256k1 2^127",
            "#2f855a",
        ),
    ]
    cy = py + 54
    ch = 64
    for title_c, l1, l2, accent in cards:
        svg.append(
            f'<rect x="{px+14}" y="{cy}" width="{pw-28}" height="{ch}" rx="5" fill="#ffffff" stroke="#e2e8f0"/>'
        )
        svg.append(
            f'<rect x="{px+14}" y="{cy}" width="5" height="{ch}" rx="2" fill="{accent}"/>'
        )
        svg.append(f'<text x="{px+28}" y="{cy+18}" class="lbl" style="font-weight:700;fill:{accent}">{esc(title_c)}</text>')
        svg.append(f'<text x="{px+28}" y="{cy+36}" class="note">{esc(l1)}</text>')
        svg.append(f'<text x="{px+28}" y="{cy+52}" class="note">{esc(l2)}</text>')
        cy += ch + 10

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
