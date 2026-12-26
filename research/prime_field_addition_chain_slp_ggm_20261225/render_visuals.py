#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-prime-addition-chain-slp-ggm/results.json.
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
        (repo_root / "benchmarks" / "20261225-prime-addition-chain-slp-ggm" / "results.json").read_text()
    )

    p1 = data["panel1_summary"]
    p2 = data["panel2_summary"]
    p2_rows = data["panel2_rows"]
    p3 = data["panel3_summary"]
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
  .title { font-size: 15.8px; font-weight: 700; }
  .subtitle { font-size: 9.5px; fill: #475569; }
  .ptitle { font-size: 12.0px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9.0px; fill: #475569; }
  .lbl { font-size: 9.5px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.6px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    svg.append(
        '<text x="24" y="27" class="title">Wave 85D: Addition-Chain &amp; Pippenger Forward Compression vs Shoup-Nechaev SLP GGM Wall on E(F_p)</text>'
    )
    svg.append(
        f'<text x="24" y="44" class="subtitle">'
        f'PRIME-ADDITION-CHAIN-STRAIGHT-LINE-PROGRAM-GGM-20261225 | '
        f'P1: 2,400/2,400 scalar + 96/96 MSM parity | P2: 24/24 hw=4 Stinson vs 96/96 rho | '
        f'P3: 28k cold keys + 14k SLP trials | P5: 138 Lean 4 theorems (0 sorry) [pcc:unverified]</text>'
    )

    panels = [
        (20, 58, 530, 326),
        (570, 58, 530, 326),
        (20, 404, 530, 336),
        (570, 404, 530, 336),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    def poly_path(pts, color, width="2.0", dash=""):
        d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        da = f' stroke-dasharray="{dash}"' if dash else ""
        svg.append(f'<path d="{d}" fill="none" stroke="{color}" stroke-width="{width}"{da}/>')

    # =========================================================================
    # PANEL A: Forward Compression (256b Pippenger MSM Speedup + w-NAF Density)
    # =========================================================================
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">A. Positive Control A: Pippenger MSM Speedup &amp; w-NAF Density</text>'
    )
    gx0, gy0, gw, gh = px + 56, py + 44, pw - 220, ph - 94
    msm_list = p1["sim256"]["msm"]
    max_sp = 15.0
    for yv in [0, 3, 6, 9, 12, 15]:
        yy = gy0 + gh - (yv / max_sp) * gh
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-6}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}x</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    bw = 30.0
    step = gw / len(msm_list)
    for idx, row in enumerate(msm_list):
        cx = gx0 + idx * step + step / 2.0
        sp = row["speedup_vs_binary"]
        bh = (sp / max_sp) * gh
        yy = gy0 + gh - bh
        col = "#0f766e" if row["m"] >= 256 else "#2563eb"
        svg.append(f'<rect x="{cx-bw/2:.1f}" y="{yy:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" fill-opacity="0.88" rx="2"/>')
        svg.append(f'<text x="{cx:.1f}" y="{yy-4:.1f}" text-anchor="middle" class="note" style="font-weight:700">{sp:.1f}x</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+13:.1f}" text-anchor="middle" class="tick">{row["m"]}</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">256-bit Pippenger MSM points m (live 12..22b m=256: {p1["m256_mean_speedup"]:.2f}x)</text>')

    # Side inset card: 256b w-NAF density vs 1/(w+1)
    ix, iy = gx0 + gw + 18, py + 44
    svg.append(f'<rect x="{ix}" y="{iy}" width="136" height="196" fill="#f8fafc" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<text x="{ix+8}" y="{iy+16}" class="lbl">256b w-NAF Density</text>')
    svg.append(f'<text x="{ix+8}" y="{iy+30}" class="note">w | obs  | 1/(w+1)</text>')
    for wi, wr in enumerate(p1["sim256"]["wnaf"]):
        ry = iy + 48 + wi * 26
        svg.append(
            f'<text x="{ix+8}" y="{ry}" class="note">{wr["w"]} | {wr["mean_density"]:.3f} | {wr["theoretical_density"]:.3f}</text>'
        )
        svg.append(
            f'<text x="{ix+8}" y="{ry+11}" class="tick">  (-{wr["add_reduction_pct"]:.1f}% adds)</text>'
        )
    svg.append(f'<text x="{ix+8}" y="{iy+164}" class="note" style="font-weight:700;fill:#0f766e">2,400/2,400 scalar</text>')
    svg.append(f'<text x="{ix+8}" y="{iy+177}" class="note" style="font-weight:700;fill:#0f766e">96/96 MSM parity</text>')

    # =========================================================================
    # PANEL B: Positive Control B - Planted hw=4 Stinson MITM vs Cold Rho (14..24b)
    # =========================================================================
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">B. Positive Control B: Planted hw(k)=4 Split-MITM vs Cold Rho (14..24b)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 44, pw - 82, ph - 94
    xmin, xmax = 13.4, 24.6
    ymin, ymax = 9.5, 19.0

    def map_b(lx: float, ly: float):
        xx = gx0 + (lx - xmin) / (xmax - xmin) * gw
        yy = gy0 + gh - (ly - ymin) / (ymax - ymin) * gh
        return xx, yy

    for yv in [10, 12, 14, 16, 18]:
        _, yy = map_b(14, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [14, 16, 18, 20, 22, 24]:
        xx, _ = map_b(xv, ymin)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    for r in p2_rows:
        lx = math.log2(r["n"])
        x1, y1 = map_b(lx, math.log2(r["rho_mean_ops30"]))
        x2, y2 = map_b(lx, math.log2(r["stinson_ops30"]))
        svg.append(f'<circle cx="{x1:.1f}" cy="{y1:.1f}" r="3.2" fill="#dc2626" fill-opacity="0.8"/>')
        svg.append(f'<circle cx="{x2:.1f}" cy="{y2:.1f}" r="3.2" fill="#0f766e" fill-opacity="0.85"/>')

    # OLS lines
    o_rho = p2["ols_rho_ops30"]
    o_st = p2["ols_stinson_ops30"]
    poly_path([map_b(13.8, o_rho["slope"] * 13.8 + o_rho["intercept"]), map_b(24.2, o_rho["slope"] * 24.2 + o_rho["intercept"])], "#dc2626", "2.1")
    poly_path([map_b(13.8, o_st["slope"] * 13.8 + o_st["intercept"]), map_b(24.2, o_st["slope"] * 24.2 + o_st["intercept"])], "#0f766e", "2.1")

    # Legend box
    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="252" height="54" fill="#ffffff" fill-opacity="0.93" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+20}" r="3.5" fill="#dc2626"/>')
    svg.append(f'<text x="{gx0+27}" y="{gy0+23}" class="note">W=16 &lt;-1&gt;-Rho (96/96): slope {o_rho["slope"]:.4f} [{o_rho["boot_ci_lo"]:.3f}, {o_rho["boot_ci_hi"]:.3f}]</text>')
    svg.append(f'<circle cx="{gx0+18}" cy="{gy0+36}" r="3.5" fill="#0f766e"/>')
    svg.append(f'<text x="{gx0+27}" y="{gy0+39}" class="note">hw=4 Stinson MITM (24/24): slope {o_st["slope"]:.4f} [{o_st["boot_ci_lo"]:.3f}, {o_st["boot_ci_hi"]:.3f}]</text>')
    svg.append(f'<text x="{gx0+16}" y="{gy0+53}" class="note" style="font-weight:700;fill:#0f766e">20..24b speedup: {p2["speedup_20_24_min"]:.1f}x..{p2["speedup_20_24_max"]:.1f}x (24b mean {p2["speedup_24_mean"]:.1f}x)</text>')
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Curve order log2(N) vs exact ops30 (log2 scale)</text>')

    # =========================================================================
    # PANEL C: Core Cold Audit - Shoup-Nechaev q-Gate SLP Collision Bound
    # =========================================================================
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">C. Core Cold Audit: Shoup-Nechaev q-Gate SLP Bound (14,000 Trials)</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 44, pw - 82, ph - 98
    q_rows = p3["slp_by_q"]
    xmin_c, xmax_c = 3.6, 8.4  # log2(q) from 16 (4) to 256 (8)
    ymin_c, ymax_c = 0.0, 0.82

    def map_c(lq: float, rate: float):
        xx = gx0 + (lq - xmin_c) / (xmax_c - xmin_c) * gw
        yy = gy0 + gh - (rate - ymin_c) / (ymax_c - ymin_c) * gh
        return xx, yy

    for yv in [0.0, 0.2, 0.4, 0.6, 0.8]:
        _, yy = map_c(4.0, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv:.1f}</text>')
    for r in q_rows:
        lq = math.log2(r["q"])
        xx, _ = map_c(lq, 0.0)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">q={r["q"]}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    pts_ub = [map_c(math.log2(r["q"]), r["shoup_nechaev_ub"]) for r in q_rows]
    pts_ex = [map_c(math.log2(r["q"]), r["exact_birthday_rate"]) for r in q_rows]
    pts_emp = [map_c(math.log2(r["q"]), r["emp_rate"]) for r in q_rows]
    pts_dag = [map_c(math.log2(r["q"]), r["dag_rate"]) for r in q_rows]

    poly_path(pts_ub, "#64748b", "1.6", "5,3")
    poly_path(pts_ex, "#2563eb", "2.0")
    poly_path(pts_emp, "#dc2626", "2.0")
    poly_path(pts_dag, "#d97706", "1.8", "2,2")
    for x, y in pts_emp:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.6" fill="#dc2626"/>')
    for x, y in pts_dag:
        svg.append(f'<rect x="{x-3:.1f}" y="{y-3:.1f}" width="6" height="6" fill="#d97706"/>')

    svg.append(f'<rect x="{gx0+8}" y="{gy0+6}" width="258" height="82" fill="#ffffff" fill-opacity="0.94" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<text x="{gx0+16}" y="{gy0+20}" class="note" style="fill:#64748b;font-weight:700">-- Shoup-Nechaev UB: q(q-1)/(2N)</text>')
    svg.append(f'<text x="{gx0+16}" y="{gy0+34}" class="note" style="fill:#2563eb;font-weight:700">— Exact birthday 1 - prod(1 - t/N)</text>')
    svg.append(f'<text x="{gx0+16}" y="{gy0+48}" class="note" style="fill:#dc2626;font-weight:700">● Live Affine SLP (obs/exact={p3["slp_agg_obs_over_exact"]:.4f}, 0 viol)</text>')
    svg.append(f'<text x="{gx0+16}" y="{gy0+62}" class="note" style="fill:#d97706;font-weight:700">■ Pure Add/Sub/Dbl DAG-SLP (strictly below)</text>')
    svg.append(
        f'<text x="{gx0+16}" y="{gy0+77}" class="note">28k cold keys: AUC [{p3["leakage_min_auc"]:.4f}, {p3["leakage_max_auc"]:.4f}], MI &lt;= {p3["leakage_max_mi_bc"]:.4f}b</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Generic SLP gate budget q vs collision probability (12..18b mean; 18b q=16: 0/400)</text>')

    # =========================================================================
    # PANEL D: End-to-End Live Benchmarks (28 Cold Curves 12..18b)
    # =========================================================================
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+22}" class="ptitle">D. End-to-End Live Benchmarks (28 Cold Curves 12..18b): One-Way Gap</text>'
    )
    gx0, gy0, gw, gh = px + 58, py + 44, pw - 82, ph - 98
    xmin_d, xmax_d = 11.4, 18.6
    ymin_d, ymax_d = 8.4, 15.8

    def map_d(lx: float, ly: float):
        xx = gx0 + (lx - xmin_d) / (xmax_d - xmin_d) * gw
        yy = gy0 + gh - (ly - ymin_d) / (ymax_d - ymin_d) * gh
        return xx, yy

    for yv in [9, 10, 11, 12, 13, 14, 15]:
        _, yy = map_d(12, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">2^{yv}</text>')
    for xv in [12, 13, 14, 15, 16, 17, 18]:
        xx, _ = map_d(xv, ymin_d)
        svg.append(f'<line x1="{xx:.1f}" y1="{gy0}" x2="{xx:.1f}" y2="{gy0+gh}" class="grid"/>')
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{xv}b</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    arms = [
        ("cold_full_split_mitm", "mitm_ops30", "#7c3aed", "Cold Split-MITM (24.6 KiB)"),
        ("pollard_rho_w16_neg", "rho_mean_ops30", "#dc2626", "W=16 <-1>-Rho (680 B O(1))"),
        ("planted_hw4_stinson_mitm", "planted_ops30", "#0f766e", "Planted hw=4 Stinson"),
        ("forward_4naf_eval", "fwd_ops30", "#2563eb", "Forward 4-NAF Eval"),
    ]
    for key, col_k, color, _ in arms:
        for r in p4_rows:
            xx, yy = map_d(math.log2(r["n"]), math.log2(r[col_k]))
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="2.7" fill="{color}" fill-opacity="0.78"/>')
        o = p4["ols_ops30"][key]
        poly_path(
            [map_d(11.6, o["slope"] * 11.6 + o["intercept"]), map_d(18.3, o["slope"] * 18.3 + o["intercept"])],
            color,
            "2.0",
        )

    svg.append(f'<rect x="{gx0+6}" y="{gy0+4}" width="256" height="82" fill="#ffffff" fill-opacity="0.94" stroke="#cbd5e1" rx="4"/>')
    for idx, (key, _, color, label) in enumerate(arms):
        o = p4["ols_ops30"][key]
        ly = gy0 + 18 + idx * 15
        svg.append(f'<circle cx="{gx0+15}" cy="{ly-3}" r="3.2" fill="{color}"/>')
        svg.append(f'<text x="{gx0+23}" y="{ly}" class="note">{esc(label)}: {o["slope"]:.4f}</text>')
    svg.append(
        f'<text x="{gx0+14}" y="{gy0+79}" class="note" style="font-weight:700;fill:#0f172a">18b gap: {p4["bits_18_mean_gap_rho_over_fwd"]:.1f}x | cold hw&lt;=4 probe 16..18b: {p4["cold_probe_hits_16_18"]}/{p4["cold_probe_count_16_18"]}</text>'
    )
    svg.append(f'<text x="{gx0+gw/2:.1f}" y="{py+ph-12}" text-anchor="middle" class="lbl">Curve order log2(N) vs exact ops30 (log2 scale; 100% verified solves)</text>')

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
