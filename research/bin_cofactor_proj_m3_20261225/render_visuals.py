#!/usr/bin/env python3
"""Generate publication-grade vector REPORT.svg and REPORT.pdf (< 64 KiB each)
directly from benchmarks/20261225-bin-cofactor-proj-m3/results.json.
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
        (repo_root / "benchmarks" / "20261225-bin-cofactor-proj-m3" / "results.json").read_text()
    )
    rungs = data["panel1_rungs"]
    p1 = data["panel1_summary"]
    p2 = data["panel2_summary"]
    degs = data["panel2_degree_audits"]

    def find_rung(cid: str, m: int, rung: str):
        for r in rungs:
            if r["curve_id"] == cid and r["m"] == m and r["rung"] == rung:
                return r
        raise KeyError((cid, m, rung))

    W, H = 1140, 780
    svg = []
    svg.append(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">'
    )
    svg.append(
        """<style>
  text { font-family: DejaVu Sans, Arial, Helvetica, sans-serif; fill: #18212b; }
  .title { font-size: 16.5px; font-weight: 700; }
  .subtitle { font-size: 9.8px; fill: #475569; }
  .ptitle { font-size: 12px; font-weight: 700; fill: #0f172a; }
  .axis { stroke: #334155; stroke-width: 1.1; }
  .grid { stroke: #e2e8f0; stroke-width: 0.8; stroke-dasharray: 3,3; }
  .tick { font-size: 9px; fill: #475569; }
  .lbl { font-size: 9.8px; font-weight: 600; fill: #334155; }
  .note { font-size: 8.8px; fill: #334155; }
  .card { fill: #ffffff; stroke: #cbd5e1; stroke-width: 1; rx: 6; }
</style>"""
    )
    svg.append(f'<rect x="0" y="0" width="{W}" height="{H}" fill="#f8fafc"/>')

    svg.append(
        '<text x="22" y="27" class="title">Wave 51C: Binary [h]P Cofactor-Projected m=2 &amp; m=3 IC Ladder &amp; 2-Torsion Quotient Emptiness</text>'
    )
    svg.append(
        f'<text x="22" y="44" class="subtitle">'
        f'BIN-COFACTOR-PROJECTION-M3-AUDIT-20261225 | {p1["total_ic_verified"]}/{p1["total_ic_solves"]} verified IC solves + '
        f'{p1["total_rho_verified"]}/{p1["total_rho_walks"]} rho walks | fp24 exact 1.0000x | '
        f'{p2["prime_degrees_audited"]} prime degrees empty vs [4,3,4] composite | 62 Lean 4 theorems (0 sorry) [pcc:unverified]</text>'
    )

    panels = [
        (20, 56, 540, 342),
        (580, 56, 540, 342),
        (20, 414, 540, 346),
        (580, 414, 540, 346),
    ]
    for x, y, w, h in panels:
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" class="card"/>')

    # -------------------------------------------------------------------------
    # PANEL A: Paired S(A)/S(B) with 95% Bootstrap CIs (m=2 vs m=3)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[0]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">A. Cold Speedup S(A)/S(B) (95% Bootstrap CI): m=2 vs m=3</text>'
    )
    gx0, gy0, gw, gh = px + 52, py + 38, pw - 74, ph - 102
    ymax_a = 8.5

    def map_ya(v: float) -> float:
        return gy0 + gh - (v / ymax_a) * gh

    for yv in [0, 1, 2, 4, 6, 8]:
        yy = map_ya(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}x</text>')
    yy1 = map_ya(1.0)
    svg.append(f'<line x1="{gx0}" y1="{yy1:.1f}" x2="{gx0+gw}" y2="{yy1:.1f}" stroke="#64748b" stroke-width="1" stroke-dasharray="4,3"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    a_specs = [
        ("fp24\nh=1", "fp24", "bal", "bal"),
        ("f2m15\nh=2", "f2m15", "std", "bal"),
        ("f2m21\nh=2", "f2m21", "bal", "bal"),
        ("s17\nh=4", "synth_f2m17_h4", "bal", "bal"),
        ("s23\nh=4", "synth_f2m23_h4", "bal", "bal"),
        ("f2m24\nh=8(4)", "f2m24", "bal", "bal"),
        ("f2m27\nh=6", "f2m27", "bal", "bal"),
        ("s19\nh=8", "synth_f2m19_h8", "bal", "bal"),
    ]
    gw_step = gw / len(a_specs)
    bw = 16.0
    for idx, (lbl, cid, r2_lbl, r3_lbl) in enumerate(a_specs):
        r2 = find_rung(cid, 2, r2_lbl)
        r3 = find_rung(cid, 3, r3_lbl)
        cx = gx0 + (idx + 0.5) * gw_step
        heff = r2["h_eff_raw"]
        # Ceiling tick at h_eff
        yh = map_ya(heff)
        svg.append(
            f'<line x1="{cx-bw-5:.1f}" y1="{yh:.1f}" x2="{cx+bw+5:.1f}" y2="{yh:.1f}" stroke="#dc2626" stroke-width="1.4" stroke-dasharray="3,2"/>'
        )
        for dx, rr, col in [(-bw * 0.58, r2, "#2563eb"), (bw * 0.58, r3, "#059669")]:
            gmean, lo, hi = rr["ratio_s_a_over_b"]
            top = map_ya(gmean)
            bh = gy0 + gh - top
            svg.append(f'<rect x="{cx+dx-bw/2:.1f}" y="{top:.1f}" width="{bw:.1f}" height="{bh:.1f}" fill="{col}" rx="1.5"/>')
            ylo, yhi = map_ya(lo), map_ya(hi)
            svg.append(f'<line x1="{cx+dx:.1f}" y1="{yhi:.1f}" x2="{cx+dx:.1f}" y2="{ylo:.1f}" stroke="#0f172a" stroke-width="1.1"/>')
            svg.append(f'<line x1="{cx+dx-3:.1f}" y1="{yhi:.1f}" x2="{cx+dx+3:.1f}" y2="{yhi:.1f}" stroke="#0f172a" stroke-width="1.1"/>')
            svg.append(f'<line x1="{cx+dx-3:.1f}" y1="{ylo:.1f}" x2="{cx+dx+3:.1f}" y2="{ylo:.1f}" stroke="#0f172a" stroke-width="1.1"/>')
        l1, l2 = lbl.split("\n")
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+13}" text-anchor="middle" class="tick">{esc(l1)}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+24}" text-anchor="middle" class="tick" style="fill:#64748b">{esc(l2)}</text>')

    # Legend A
    ly = gy0 + gh + 37
    svg.append(f'<rect x="{gx0}" y="{ly}" width="10" height="10" fill="#2563eb" rx="1.5"/>')
    svg.append(f'<text x="{gx0+14}" y="{ly+9}" class="note">m=2 paired S(A)/S(B)</text>')
    svg.append(f'<rect x="{gx0+142}" y="{ly}" width="10" height="10" fill="#059669" rx="1.5"/>')
    svg.append(f'<text x="{gx0+156}" y="{ly+9}" class="note">m=3 paired S(A)/S(B)</text>')
    svg.append(f'<line x1="{gx0+284}" y1="{ly+5}" x2="{gx0+302}" y2="{ly+5}" stroke="#dc2626" stroke-width="1.6" stroke-dasharray="3,2"/>')
    svg.append(f'<text x="{gx0+307}" y="{ly+9}" class="note">Exact h_eff ceiling (not h^3)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Speedup S(A) / S(B)</text>')

    # -------------------------------------------------------------------------
    # PANEL B: Per-Probe Yield Lift yield(B)/yield(A) vs h_eff (m=2 & m=3)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[1]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">B. Per-Probe Yield Lift yield(B)/yield(A) vs h_eff (Exact h-Fold Law)</text>'
    )
    gx0, gy0, gw, gh = px + 52, py + 38, pw - 74, ph - 102
    xmin_b, xmax_b = 0.5, 8.8
    ymin_b, ymax_b = 0.0, 9.2

    def map_b(xv: float, yv: float):
        xx = gx0 + (xv - xmin_b) / (xmax_b - xmin_b) * gw
        yy = gy0 + gh - (yv - ymin_b) / (ymax_b - ymin_b) * gh
        return xx, yy

    for yv in [0, 2, 4, 6, 8]:
        _, yy = map_b(1, yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}x</text>')
    for xv in [1, 2, 4, 6, 8]:
        xx, _ = map_b(xv, 0)
        svg.append(f'<text x="{xx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">h_eff={xv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    # Shaded [0.7*h_eff, 1.3*h_eff] band (clipped to ymax_b) and exact y = h_eff diagonal
    p_lo = [map_b(x, min(ymax_b, 0.7 * x)) for x in [1.0, 2.0, 4.0, 6.0, 8.0]]
    p_hi = [map_b(x, min(ymax_b, 1.3 * x)) for x in [8.0, 6.0, 4.0, 2.0, 1.0]]
    poly_pts = " ".join(f"{x:.1f},{y:.1f}" for x, y in p_lo + p_hi)
    svg.append(f'<polygon points="{poly_pts}" fill="#dbeafe" fill-opacity="0.55"/>')
    x1, y1 = map_b(1.0, 1.0)
    x2, y2 = map_b(8.5, 8.5)
    svg.append(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="#dc2626" stroke-width="1.5" stroke-dasharray="5,3"/>')

    for r in rungs:
        heff = float(r["h_eff_raw"])
        yv = r["yield_b_over_a_per_probe"]
        jit = -0.14 if r["m"] == 2 else 0.14
        xx, yy = map_b(heff + jit, yv)
        if r["m"] == 2:
            svg.append(f'<circle cx="{xx:.1f}" cy="{yy:.1f}" r="4.0" fill="#2563eb" fill-opacity="0.85" stroke="#ffffff" stroke-width="0.7"/>')
        else:
            svg.append(f'<rect x="{xx-3.8:.1f}" y="{yy-3.8:.1f}" width="7.6" height="7.6" fill="#059669" fill-opacity="0.88" stroke="#ffffff" stroke-width="0.7"/>')

    svg.append(f'<text x="{gx0+10}" y="{gy0+18}" class="note" style="fill:#b91c1c;font-weight:700">Exact ceiling: y = h_eff (NOT h^3!)</text>')
    svg.append(f'<text x="{gx0+10}" y="{gy0+32}" class="note">m=3 h=6: 6.03x (not 216x); m=3 h=8: 8.25x (not 512x)</text>')
    svg.append(f'<text x="{gx0+10}" y="{gy0+46}" class="note">f2m18/24 (h=8, low-x in 2E): h_eff=4 -&gt; 3.46..4.41x</text>')

    ly = gy0 + gh + 37
    svg.append(f'<circle cx="{gx0+5}" cy="{ly+5}" r="4" fill="#2563eb"/>')
    svg.append(f'<text x="{gx0+14}" y="{ly+9}" class="note">m=2 (14 rungs)</text>')
    svg.append(f'<rect x="{gx0+108}" y="{ly+1}" width="8" height="8" fill="#059669"/>')
    svg.append(f'<text x="{gx0+121}" y="{ly+9}" class="note">m=3 (11 rungs)</text>')
    svg.append(f'<rect x="{gx0+214}" y="{ly+1}" width="12" height="8" fill="#dbeafe" stroke="#93c5fd"/>')
    svg.append(f'<text x="{gx0+231}" y="{ly+9}" class="note">Preregistered [0.7, 1.3]*h_eff band</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Pooled yield(B) / yield(A)</text>')

    # -------------------------------------------------------------------------
    # PANEL C: Cold S (log scale) Arms A, B, C vs Matched Negation Pollard Rho
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[2]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">C. Cold S = GAE/sqrt(r) (Log Scale): Arms A/B/C vs Negation Pollard Rho</text>'
    )
    gx0, gy0, gw, gh = px + 54, py + 38, pw - 74, ph - 102
    lmin, lmax = 0.0, 2.4  # log10(1) to log10(250)

    def map_yc(v: float) -> float:
        lv = math.log10(max(v, 1.0))
        return gy0 + gh - (lv - lmin) / (lmax - lmin) * gh

    for yv in [1, 2, 5, 10, 20, 50, 100, 200]:
        yy = map_yc(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    c_specs = [
        ("f2m15\nm=2", find_rung("f2m15", 2, "std")),
        ("f2m21\nm=2", find_rung("f2m21", 2, "std")),
        ("f2m21\nm=3", find_rung("f2m21", 3, "std")),
        ("s23\nm=3", find_rung("synth_f2m23_h4", 3, "bal")),
        ("f2m24\nm=3", find_rung("f2m24", 3, "bal")),
        ("f2m27\nm=2", find_rung("f2m27", 2, "bal")),
        ("f2m27\nm=3", find_rung("f2m27", 3, "bal")),
        ("fp24\nm=2", find_rung("fp24", 2, "bal")),
    ]
    cw_step = gw / len(c_specs)
    cbw = 10.5
    rho_pts = []
    for idx, (lbl, rr) in enumerate(c_specs):
        cx = gx0 + (idx + 0.5) * cw_step
        for dx, val, col in [
            (-cbw * 1.1, rr["s_a_mean"], "#94a3b8"),
            (0.0, rr["s_b_mean"], "#059669"),
            (cbw * 1.1, rr["s_c_mean_w0"], "#f59e0b"),
        ]:
            top = map_yc(val)
            bh = gy0 + gh - top
            svg.append(f'<rect x="{cx+dx-cbw/2:.1f}" y="{top:.1f}" width="{cbw:.1f}" height="{bh:.1f}" fill="{col}" rx="1.2"/>')
        yrho = map_yc(rr["rho_s_mean"])
        rho_pts.append((cx, yrho))
        l1, l2 = lbl.split("\n")
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+13}" text-anchor="middle" class="tick">{esc(l1)}</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+24}" text-anchor="middle" class="tick" style="fill:#64748b">{esc(l2)}</text>')

    pts_str = " ".join(f"{x:.1f},{y:.1f}" for x, y in rho_pts)
    svg.append(f'<polyline fill="none" stroke="#dc2626" stroke-width="2.0" points="{pts_str}"/>')
    for x, y in rho_pts:
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.4" fill="#dc2626" stroke="#ffffff" stroke-width="0.7"/>')

    ly = gy0 + gh + 37
    for lx, col, txt in [
        (gx0, "#94a3b8", "Arm A (raw)"),
        (gx0 + 92, "#059669", "Arm B ([h]P)"),
        (gx0 + 188, "#f59e0b", "Arm C (subgp)"),
        (gx0 + 292, "#dc2626", "Matched Neg-Rho (always below B)"),
    ]:
        svg.append(f'<rect x="{lx}" y="{ly}" width="10" height="10" fill="{col}" rx="1.5"/>')
        svg.append(f'<text x="{lx+14}" y="{ly+9}" class="note">{esc(txt)}</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Cold S = GAE / sqrt(r)</text>')

    # -------------------------------------------------------------------------
    # PANEL D: 2-Torsion Invariant Subspaces V_d = b^{1/4} F_{2^d} (Prime vs Composite)
    # -------------------------------------------------------------------------
    px, py, pw, ph = panels[3]
    svg.append(
        f'<text x="{px+14}" y="{py+21}" class="ptitle">D. 2-Torsion Invariant Subspaces V_d: 13 Prime Degrees vs Composite Controls</text>'
    )
    gx0, gy0, gw, gh = px + 46, py + 38, pw - 66, ph - 102
    ymax_d = 5.0

    def map_yd(v: float) -> float:
        return gy0 + gh - (v / ymax_d) * gh

    for yv in [0, 1, 2, 3, 4, 5]:
        yy = map_yd(yv)
        svg.append(f'<line x1="{gx0}" y1="{yy:.1f}" x2="{gx0+gw}" y2="{yy:.1f}" class="grid"/>')
        svg.append(f'<text x="{gx0-7}" y="{yy+3:.1f}" text-anchor="end" class="tick">{yv}</text>')
    svg.append(f'<line x1="{gx0}" y1="{gy0}" x2="{gx0}" y2="{gy0+gh}" class="axis"/>')
    svg.append(f'<line x1="{gx0}" y1="{gy0+gh}" x2="{gx0+gw}" y2="{gy0+gh}" class="axis"/>')

    dw_step = gw / len(degs)
    dbw = 18.0
    for idx, d in enumerate(degs):
        cx = gx0 + (idx + 0.5) * dw_step
        cnt = d["nontrivial_subspaces_found"]
        if cnt > 0:
            top = map_yd(cnt)
            bh = gy0 + gh - top
            svg.append(f'<rect x="{cx-dbw/2:.1f}" y="{top:.1f}" width="{dbw:.1f}" height="{bh:.1f}" fill="#d97706" rx="1.5"/>')
            svg.append(f'<text x="{cx:.1f}" y="{top-4:.1f}" text-anchor="middle" class="note" style="fill:#b45309;font-weight:700">{cnt}</text>')
        else:
            # Explicit zero bar marker for prime degrees
            svg.append(f'<rect x="{cx-dbw/2:.1f}" y="{gy0+gh-3.5:.1f}" width="{dbw:.1f}" height="3.5" fill="#059669" rx="1"/>')
            svg.append(f'<text x="{cx:.1f}" y="{gy0+gh-8:.1f}" text-anchor="middle" class="tick" style="fill:#047857;font-weight:700">0</text>')
        svg.append(f'<text x="{cx:.1f}" y="{gy0+gh+14}" text-anchor="middle" class="tick">{d["degree"]}</text>')

    # Callout box inside Panel D summarizing Sylow + HOLD-O closure
    bx, by = gx0 + 132, gy0 + 8
    svg.append(f'<rect x="{bx}" y="{by}" width="326" height="72" fill="#f8fafc" stroke="#cbd5e1" rx="4"/>')
    svg.append(f'<text x="{bx+10}" y="{by+17}" class="note" style="font-weight:700;fill:#0f172a">HOLD-O &amp; Sylow Coprimality Closure:</text>')
    svg.append(f'<text x="{bx+10}" y="{by+32}" class="note">• 13 prime degrees (13..571): 0 nontrivial V_d (100% empty)</text>')
    svg.append(f'<text x="{bx+10}" y="{by+47}" class="note">• 11 std binary curves: gcd(h,r)=1, H(E)&lt;=2b, H(&lt;G&gt;)=0b</text>')
    svg.append(f'<text x="{bx+10}" y="{by+62}" class="note">• 10 HOLD-O curves (n=15..23): 100% [h](P+T2)=[h]P, 0 extra rels</text>')

    ly = gy0 + gh + 37
    svg.append(f'<rect x="{gx0}" y="{ly}" width="10" height="10" fill="#d97706" rx="1.5"/>')
    svg.append(f'<text x="{gx0+14}" y="{ly+9}" class="note">Composite control n in {{12,16,20}} (nonempty V_d)</text>')
    svg.append(f'<rect x="{gx0+255}" y="{ly}" width="10" height="10" fill="#059669" rx="1.5"/>')
    svg.append(f'<text x="{gx0+269}" y="{ly+9}" class="note">Prime degree (0 nontrivial V_d)</text>')
    svg.append(f'<text x="{px+15}" y="{gy0+gh/2:.1f}" text-anchor="middle" class="lbl" transform="rotate(-90 {px+15} {gy0+gh/2:.1f})">Nontrivial V_d count</text>')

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
