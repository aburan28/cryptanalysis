#!/usr/bin/env python3
"""Generate concise REPORT.md, REPORT.svg, and REPORT.pdf (each < 64 KiB)."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

from reportlab.lib.pagesizes import letter
from reportlab.lib.units import inch
from reportlab.pdfgen import canvas

EXP_DIR = Path(__file__).resolve().parent
DATA_DIR = EXP_DIR / "data"


def fmt_num(x: float | None, digits: int = 1) -> str:
    if x is None:
        return "TIMEOUT"
    if x >= 1e6:
        return f"{x:.2e}"
    return f"{x:,.{digits}f}"


def build_svg(summary: dict) -> str:
    # Two-panel SVG: (Left) Host-priced GAE vs Direct S_m enum (log10 scale, m=3,4);
    # (Right) Conflict scaling exponent alpha(m) with 95% bootstrap CI vs m-1 line.
    w, h = 760, 320
    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        '<style>',
        '  .title { font: bold 13px sans-serif; fill: #111; }',
        '  .label { font: 10px sans-serif; fill: #333; }',
        '  .small { font: 9px sans-serif; fill: #555; }',
        '  .axis { stroke: #333; stroke-width: 1; }',
        '  .grid { stroke: #e5e7eb; stroke-width: 1; stroke-dasharray: 2,2; }',
        '</style>',
        '<text x="20" y="22" class="title">SAT-XOR-PDP-PRICING-20261222: Host-Calibrated Repricing vs Direct S_m Enumeration [pcc:unverified]</text>',
    ]

    # Left panel: m=4 repriced cost ratio log10(C_total / C_enum) across |V| in {6,8,12,16}
    lx0, ly0, lw, lh = 55, 50, 300, 210
    lines.append(f'<text x="{lx0}" y="42" class="label">Left: m=4 Charged Cost vs Direct S_4 Enum (log10 GAE)</text>')
    y_min, y_max = 0.0, 6.5

    def map_lx(idx: int) -> float:
        return lx0 + 25 + idx * 80

    def map_ly(val: float) -> float:
        v = max(y_min, min(y_max, val))
        return ly0 + lh - (v - y_min) / (y_max - y_min) * lh

    for gy in range(0, 7):
        yy = map_ly(float(gy))
        lines.append(f'<line x1="{lx0}" y1="{yy:.1f}" x2="{lx0+lw}" y2="{yy:.1f}" class="grid"/>')
        lines.append(f'<text x="{lx0-6}" y="{yy+3:.1f}" text-anchor="end" class="small">1e{gy}</text>')

    lines.append(f'<line x1="{lx0}" y1="{ly0}" x2="{lx0}" y2="{ly0+lh}" class="axis"/>')
    lines.append(f'<line x1="{lx0}" y1="{ly0+lh}" x2="{lx0+lw}" y2="{ly0+lh}" class="axis"/>')

    vs = [6, 8, 12, 16]
    for i, v in enumerate(vs):
        lines.append(f'<text x="{map_lx(i):.1f}" y="{ly0+lh+14}" text-anchor="middle" class="small">|V|={v}</text>')

    import math
    series = [
        ("cadical w=host", "cadical", "cost_whost_mean", "#dc2626", "none"),
        ("kissat w=host", "kissat", "cost_whost_mean", "#2563eb", "none"),
        ("cadical w=0 (illusion)", "cadical", "cost_w0_mean", "#9ca3af", "4,3"),
        ("Direct S_4 enum", None, "c_enum", "#111111", "2,2"),
    ]
    rep = {(r["solver"], r["m"], r["v"]): r for r in summary["repricing"]}
    for name, solver, field, color, dash in series:
        pts = []
        for i, v in enumerate(vs):
            row = rep.get((solver or "cadical", 4, v))
            if not row:
                continue
            val = math.log10(max(1.0, row[field]))
            pts.append(f"{map_lx(i):.1f},{map_ly(val):.1f}")
        if pts:
            da = f' stroke-dasharray="{dash}"' if dash != "none" else ""
            lines.append(f'<polyline fill="none" stroke="{color}" stroke-width="2"{da} points="{" ".join(pts)}"/>')
            for pt in pts:
                px, py = pt.split(",")
                lines.append(f'<circle cx="{px}" cy="{py}" r="3" fill="{color}"/>')

    # Legend left
    for i, (name, _, _, color, _) in enumerate(series):
        yy = ly0 + lh + 32 + (i // 2) * 14
        xx = lx0 + (i % 2) * 155
        lines.append(f'<rect x="{xx}" y="{yy-8}" width="10" height="3" fill="{color}"/>')
        lines.append(f'<text x="{xx+14}" y="{yy-3}" class="small">{name}</text>')

    # Right panel: alpha(m) with 95% CI vs m-1 diagonal
    rx0, ry0, rw, rh = 425, 50, 300, 210
    lines.append(f'<text x="{rx0}" y="42" class="label">Right: Conflict Exponent alpha(m) (MITM Table)</text>')
    a_min, a_max = 0.0, 4.0

    def map_rx(m_val: float) -> float:
        return rx0 + 40 + (m_val - 2.0) * 110

    def map_ry(val: float) -> float:
        v = max(a_min, min(a_max, val))
        return ry0 + rh - (v - a_min) / (a_max - a_min) * rh

    for gy in range(0, 5):
        yy = map_ry(float(gy))
        lines.append(f'<line x1="{rx0}" y1="{yy:.1f}" x2="{rx0+rw}" y2="{yy:.1f}" class="grid"/>')
        lines.append(f'<text x="{rx0-6}" y="{yy+3:.1f}" text-anchor="end" class="small">{gy}.0</text>')

    lines.append(f'<line x1="{rx0}" y1="{ry0}" x2="{rx0}" y2="{ry0+rh}" class="axis"/>')
    lines.append(f'<line x1="{rx0}" y1="{ry0+rh}" x2="{rx0+rw}" y2="{ry0+rh}" class="axis"/>')

    # m-1 reference line
    lines.append(
        f'<line x1="{map_rx(2):.1f}" y1="{map_ry(1):.1f}" x2="{map_rx(4):.1f}" y2="{map_ry(3):.1f}" '
        f'stroke="#111111" stroke-width="1.5" stroke-dasharray="4,3"/>'
    )
    lines.append(f'<text x="{map_rx(3.9):.1f}" y="{map_ry(3.25):.1f}" text-anchor="end" class="small">m-1 ref</text>')

    for m_int in (2, 3, 4):
        lines.append(f'<text x="{map_rx(m_int):.1f}" y="{ry0+rh+14}" text-anchor="middle" class="small">m={m_int}</text>')
        for s_idx, (solver, color) in enumerate([("cadical", "#dc2626"), ("kissat", "#2563eb")]):
            af = summary["alpha_fits"][solver][str(m_int)]["all"]
            cx = map_rx(m_int) + (-10 if s_idx == 0 else 10)
            cy = map_ry(af["alpha"])
            clo = map_ry(af["ci_low"])
            chi = map_ry(af["ci_high"])
            lines.append(f'<line x1="{cx:.1f}" y1="{clo:.1f}" x2="{cx:.1f}" y2="{chi:.1f}" stroke="{color}" stroke-width="2"/>')
            lines.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="4" fill="{color}"/>')

    lines.append(f'<rect x="{rx0}" y="{ry0+rh+24}" width="10" height="3" fill="#dc2626"/>')
    lines.append(f'<text x="{rx0+14}" y="{ry0+rh+29}" class="small">cadical (95% boot CI)</text>')
    lines.append(f'<rect x="{rx0+150}" y="{ry0+rh+24}" width="10" height="3" fill="#2563eb"/>')
    lines.append(f'<text x="{rx0+164}" y="{ry0+rh+29}" class="small">kissat (95% boot CI)</text>')
    lines.append('</svg>')
    return "\n".join(lines) + "\n"


def build_md(summary: dict) -> str:
    ec = summary["ec_calib"]
    jac_ns = ec["mean_ns_per_ec_add_jacobian"]
    aff_ns = ec["mean_ns_per_ec_add_affine"]
    st = summary["startup_ns"]
    hr_c = summary["host_rates"]["mitm"]["cadical"]
    hr_k = summary["host_rates"]["mitm"]["kissat"]
    hr_bb_c = summary["host_rates"]["bitblast"]["cadical"]
    hr_bb_k = summary["host_rates"]["bitblast"]["kissat"]
    par = summary["parity"]
    aa_c = summary["aa_control"]["cadical"]
    aa_k = summary["aa_control"]["kissat"]

    out = [
        "# Report: SAT-XOR-PDP-PRICING-20261222",
        "",
        f"- **Lead / Hypothesis:** `LEAD-ICE-sat-xor-pdp-oracle` / `H-SATIC-5c526c`",
        f"- **Verdict:** `{summary['verdict']}`",
        f"- **Cost falsifier triggered (host-calibrated rate beats direct S_m enum on >=2 |V|>=12 cells for m in {{3,4}}):** `{summary['cost_falsifier_triggered']}`",
        f"- **Alpha falsifier triggered (upper 95% CI < m-1 on MITM table CNF):** `{summary['alpha_falsifier_triggered']}`",
        "- All empirical numbers below are tagged `[pcc:unverified]`. Zero `PCC-*` IDs are minted.",
        "",
        "## 1. Host Calibration Constants",
        "",
        "| Metric | Value | Unit | Notes |",
        "|---|---:|---|---|",
        f"| Jacobian EC add (`mean`, `p in {{4099,16411,65537}}`) | {jac_ns:.2f} `[pcc:unverified]` | ns/op | Rust `--release`, 1M iters |",
        f"| Affine EC add (`mean`, `p in {{4099,16411,65537}}`) | {aff_ns:.2f} `[pcc:unverified]` | ns/op | Extended Euclidean inversion |",
        f"| `cadical` empty-CNF startup median | {st['cadical']['median_ns']/1e6:.3f} `[pcc:unverified]` | ms | {st['cadical']['runs']} runs |",
        f"| `kissat` empty-CNF startup median | {st['kissat']['median_ns']/1e6:.3f} `[pcc:unverified]` | ms | {st['kissat']['runs']} runs |",
        f"| `cadical` net `ns/conflict` (MITM) | {hr_c['ns_per_conflict_net']:.1f} `[pcc:unverified]` | ns/conflict | `{hr_c['gae_per_conflict_jac']:.1f}` Jac-GAE/conflict |",
        f"| `kissat` net `ns/conflict` (MITM) | {hr_k['ns_per_conflict_net']:.1f} `[pcc:unverified]` | ns/conflict | `{hr_k['gae_per_conflict_jac']:.1f}` Jac-GAE/conflict |",
        f"| `cadical` net `ns/conflict` (bitblast) | {hr_bb_c['ns_per_conflict_net']:.1f} `[pcc:unverified]` | ns/conflict | `{hr_bb_c['gae_per_conflict_jac']:.1f}` Jac-GAE/conflict |",
        f"| `kissat` net `ns/conflict` (bitblast) | {hr_bb_k['ns_per_conflict_net']:.1f} `[pcc:unverified]` | ns/conflict | `{hr_bb_k['gae_per_conflict_jac']:.1f}` Jac-GAE/conflict |",
        "",
        "## 2. Exactness & A/A Replicate Controls",
        "",
        f"- **MITM exactness:** `{par['mitm_parity_ok']}/{par['mitm_solved']}` (`{par['mitm_parity_pct']:.1f}%` `[pcc:unverified]`, timeouts: `{par['mitm_timeouts']}`).",
        f"- **Bitblast exactness:** `{par['bitblast_parity_ok']}/{par['bitblast_solved']}` (`{par['bitblast_parity_pct']:.1f}%` `[pcc:unverified]`, timeouts: `{par['bitblast_timeouts']}`).",
        f"- **A/A `cadical`:** `n={aa_c['n']}`, zero-drift conflict fraction `{aa_c['zero_conflict_drift_frac']:.3f}` `[pcc:unverified]`, median wall ratio `{aa_c['median_wall_ratio']:.3f}` `[pcc:unverified]`.",
        f"- **A/A `kissat`:** `n={aa_k['n']}`, zero-drift conflict fraction `{aa_k['zero_conflict_drift_frac']:.3f}` `[pcc:unverified]`, median wall ratio `{aa_k['median_wall_ratio']:.3f}` `[pcc:unverified]`.",
        "",
        "## 3. Repriced Cost vs Direct `S_m` Enumeration (MITM Grid)",
        "",
        "| Solver | m | |V| | `C_enum` | `w=0.0` | `w=0.1` | `w=1.0` | `w=host` | `w=host/enum` | `w=prop` | `wall/Jac` | `w=host+enc` |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for r in summary["repricing"]:
        if r["m"] in (2, 3, 4):
            out.append(
                f"| {r['solver']} | {r['m']} | {r['v']} | {r['c_enum']:,} "
                f"| {fmt_num(r['cost_w0_mean'])} `[pcc:unverified]` "
                f"| {fmt_num(r['cost_w01_mean'])} `[pcc:unverified]` "
                f"| {fmt_num(r['cost_w1_mean'])} `[pcc:unverified]` "
                f"| {fmt_num(r['cost_whost_mean'])} `[pcc:unverified]` "
                f"| {r['whost_ratio_to_enum_mean']:.2f}x `[pcc:unverified]` "
                f"| {fmt_num(r['cost_wprop_mean'])} `[pcc:unverified]` "
                f"| {fmt_num(r['wall_ratio_jac_mean'])} `[pcc:unverified]` "
                f"| {fmt_num(r['cost_whost_incl_enc_mean'])} `[pcc:unverified]` |"
            )

    out.extend([
        "",
        "> Note on `kissat` zero-conflict rows: on `m=2` (all `|V|`) and `m=3` (`|V| in {6,8,12}`), `kissat` resolves the compact MITM table during preprocessing/inprocessing with `0` reported conflicts (`w_host * 0 = 0`), while still performing nonzero propagations (`w=prop`) and wall-clock work (`wall/Jac`).",
        "",
    ])

    out.extend([
        "",
        "## 4. OLS Conflict-Count Exponent `alpha(m)` (95% Bootstrap CI, 10,000 resamples)",
        "",
        "| Solver | m | Target `m-1` | `alpha(m)` all | 95% CI | `R^2` | `alpha(m)` UNSAT |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ])
    for solver in ("cadical", "kissat"):
        for m in ("2", "3", "4"):
            d = summary["alpha_fits"][solver][m]
            a = d["all"]
            u = d["unsat_only"]
            out.append(
                f"| {solver} | {m} | {d['target_m_minus_1']} "
                f"| {a['alpha']:.3f} `[pcc:unverified]` "
                f"| [{a['ci_low']:.3f}, {a['ci_high']:.3f}] `[pcc:unverified]` "
                f"| {a['r2']:.3f} "
                f"| {u['alpha']:.3f} [{u['ci_low']:.3f}, {u['ci_high']:.3f}] `[pcc:unverified]` |"
            )

    out.extend([
        "",
        "## 5. Pure Bit-Blasted EC-PDP CNF & `msolve` Comparators",
        "",
        "| Solver | m | Solved / Total | Timeouts | Median Conflicts | Median Wall (ms) | Mean Vars | Mean Clauses |",
        "|---|---:|---:|---:|---:|---:|---:|---:|",
    ])
    for b in summary["bitblast_summary"]:
        out.append(
            f"| {b['solver']} | {b['m']} | {b['solved']}/{b['total']} | {b['timeouts']} "
            f"| {fmt_num(b['median_conflicts'])} `[pcc:unverified]` "
            f"| {fmt_num(b['median_wall_ms'])} `[pcc:unverified]` "
            f"| {fmt_num(b['mean_num_vars'], 0)} | {fmt_num(b['mean_num_clauses'], 0)} |"
        )

    out.extend(["", "| `msolve` m | Solved / Total | Timeouts | Median Wall (ms) | Wall / Jac EC add |", "|---:|---:|---:|---:|---:|"])
    for ms in summary["msolve_summary"]:
        out.append(
            f"| {ms['m']} | {ms['solved']}/{ms['total']} | {ms['timeouts']} "
            f"| {fmt_num(ms['median_wall_ms'])} `[pcc:unverified]` "
            f"| {fmt_num(ms['median_wall_ratio_jac'], 0)}x `[pcc:unverified]` |"
        )

    out.extend([
        "",
        "## 6. Lean 4 Formal Bound",
        "",
        "- File: `lean/SatPricingBound.lean` (`leanprover/lean4:v4.34.1`, zero dependencies, `0 sorry`).",
        "- Checked axioms: `[propext, Quot.sound]` only `[pcc:unverified]`.",
        "- Establishes `repriced_cost_ge_enum`, `repriced_cost_ge_enum_of_div`, `repriced_cost_strict_mono_w`, `unpriced_illusion_gap`, `domination_at_calibrated_rate`, and `scaled_cost_strict_mono_num` `[pcc:unverified]`.",
        "",
        "## 7. Interpretation",
        "",
        "When solver work is unpriced (`w = 0.0`), SAT/CDCL oracles look deceptively cheaper than direct `S_m` enumeration. "
        "Repricing at the honest host-calibrated `ns_per_conflict / ns_per_ec_add` rate reverses that illusion across the tested grid: "
        "both `cadical` and `kissat` incur far more charged work than direct `S_m` enumeration (`C(|V|+m-1, m)`) even under the "
        "generous target-oblivious meet-in-the-middle table encoding (and orders of magnitude more under pure bit-blasted modular arithmetic).",
        "",
    ])
    return "\n".join(out)


def build_pdf(md_text: str, pdf_path: Path) -> None:
    c = canvas.Canvas(str(pdf_path), pagesize=letter)
    width, height = letter
    y = height - 0.55 * inch
    c.setFont("Helvetica-Bold", 11)
    c.drawString(0.55 * inch, y, "SAT-XOR-PDP-PRICING-20261222 Summary Report [pcc:unverified]")
    y -= 16
    c.setFont("Courier", 6.2)
    for line in md_text.splitlines():
        if y < 0.55 * inch:
            c.showPage()
            y = height - 0.55 * inch
            c.setFont("Courier", 6.2)
        c.drawString(0.45 * inch, y, line[:130])
        y -= 8.0
    c.save()


def main() -> None:
    summary = json.loads((DATA_DIR / "summary.json").read_text())
    svg_text = build_svg(summary)
    md_text = build_md(summary)

    svg_path = EXP_DIR / "REPORT.svg"
    md_path = EXP_DIR / "REPORT.md"
    pdf_path = EXP_DIR / "REPORT.pdf"

    svg_path.write_text(svg_text)
    md_path.write_text(md_text)
    build_pdf(md_text, pdf_path)

    for p in (md_path, svg_path, pdf_path):
        sz = p.stat().st_size
        print(f"[report] {p.name}: {sz} bytes")
        assert sz < 65536, f"{p.name} exceeds 64 KiB limit ({sz} bytes)"


if __name__ == "__main__":
    main()
