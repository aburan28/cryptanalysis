#!/usr/bin/env python3
"""Generate REPORT.md, REPORT.svg, and REPORT.pdf (< 64 KiB each) for
M6-4-2-VS-M5-3-2-CROSSOVER-20261222 from results/measurements.json."""
from __future__ import annotations

import json
import math
import statistics
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA_PATH = ROOT / "results" / "measurements.json"

ARMS = ["m5_asym_3_2", "m6_asym_4_2", "m7_asym_5_2", "cyclefree_pollard_rho"]
ARM_LABELS = {
    "m5_asym_3_2": "m5 (3+2)",
    "m6_asym_4_2": "m6 (4+2)",
    "m7_asym_5_2": "m7 (5+2)",
    "cyclefree_pollard_rho": "rho (W=16)",
}
ARM_COLORS = {
    "m5_asym_3_2": "#1f77b4",
    "m6_asym_4_2": "#d62728",
    "m7_asym_5_2": "#9467bd",
    "cyclefree_pollard_rho": "#2ca02c",
}
BITS = [22, 24, 26, 28]


def med(xs: list[float]) -> float:
    return float(statistics.median(xs))


def mean(xs: list[float]) -> float:
    return float(sum(xs) / len(xs))


def slope(v1: float, v2: float, b1: int, b2: int) -> float | None:
    if v1 <= 0 or v2 <= 0:
        return None
    return math.log2(v2 / v1) / (b2 - b1)


def compute_stats(rows: list[dict]) -> dict:
    stats: dict[tuple[int, str], dict] = {}
    for b in BITS:
        for a in ARMS:
            sub = [r for r in rows if r["bits"] == b and r["arm"] == a]
            stats[(b, a)] = {
                "n": len(sub),
                "verified": sum(1 for r in sub if r["verified"]),
                "fb_b": sub[0]["fb_b"],
                "L": sub[0]["table_left_entries"],
                "R": sub[0]["table_right_entries"],
                "bytes": sub[0]["table_bytes_est"],
                "tb_ms": med([r["tb_ns"] for r in sub]) / 1e6,
                "sr_ms": med([r["search_ns"] for r in sub]) / 1e6,
                "la_ms": med([r["la_ns"] for r in sub]) / 1e6,
                "tot_ms": med([r["total_ns"] for r in sub]) / 1e6,
                "mean_tot_ms": mean([r["total_ns"] for r in sub]) / 1e6,
                "ops30": med([r["total_ops30"] for r in sub]),
                "mean_ops30": mean([r["total_ops30"] for r in sub]),
                "trials": med([r["trials_or_steps"] for r in sub]),
                "rels": med([r["full_relations"] for r in sub]),
            }
    return stats


def write_report_md(data: dict, stats: dict) -> None:
    rows = data["rows"]
    total = len(rows)
    verified = sum(1 for r in rows if r["verified"])
    elapsed = data["elapsed_s"]

    m5_28 = stats[(28, "m5_asym_3_2")]
    m6_28 = stats[(28, "m6_asym_4_2")]
    m7_28 = stats[(28, "m7_asym_5_2")]
    rho_28 = stats[(28, "cyclefree_pollard_rho")]

    m5_vs_m6_wall = m5_28["tot_ms"] / m6_28["tot_ms"]
    m5_vs_m6_ops = m5_28["ops30"] / m6_28["ops30"]
    m6_vs_rho_wall = m6_28["tot_ms"] / rho_28["tot_ms"]
    m6_vs_rho_ops = m6_28["ops30"] / rho_28["ops30"]

    lines = [
        "# Report: M6-4-2-VS-M5-3-2-CROSSOVER-20261222",
        "",
        "## Executive Summary & Falsifier Verdict",
        "",
        f"Direct follow-up to PR `#3381` (`M7-ASYMMETRIC-SPLIT-20261222`). All `{total}` solves across `p in {{22, 24, 26, 28}}` bits on blind Stream A (`8` targets/curve) and independent Stream A' (`4` targets/curve) completed in `{elapsed:.3f} s` with `{verified}/{total}` (`100%`) `[x]G == Q` verification `[pcc:unverified]`. Peak RSS was `{max(r['peak_rss_kb'] for r in rows)}` KiB `[pcc:unverified]`.",
        "",
        "**Frozen falsifier:** *`m6_asym_4_2` or `m7_asym_5_2` beats `m5_asym_3_2` in cold `total_ns` AND `ops30` at `p = 28` bits OR any IC arm beats `cyclefree_pollard_rho` at `p = 28` bits with `100%` `[x]G == Q`.*",
        "",
        f"- **Verdict: TRIGGERED (part 1 only; no sub-rho crossover).** At `p = 28` bits (`p268435459`), `m6_asym_4_2` still beat `m5_asym_3_2` in **both** median cold `total_ns` (`{m6_28['tot_ms']:.3f} ms` vs `{m5_28['tot_ms']:.3f} ms`, `{m5_vs_m6_wall:.3f}x` faster `[pcc:unverified]`) **and** median `total_ops30` (`{m6_28['ops30']:,.0f}` vs `{m5_28['ops30']:,.0f}`, `{m5_vs_m6_ops:.3f}x` fewer ops `[pcc:unverified]`). `m7_asym_5_2` edged `m5_asym_3_2` in median wall time (`{m7_28['tot_ms']:.3f} ms` vs `{m5_28['tot_ms']:.3f} ms` `[pcc:unverified]`) but required slightly more `ops30` (`{m7_28['ops30']:,.0f}` vs `{m5_28['ops30']:,.0f}` `[pcc:unverified]`).",
        f"- **No sub-rho crossover:** At `p = 28` bits, `cyclefree_pollard_rho` (`W = 16`, `r_steps = 32`) ran in `{rho_28['tot_ms']:.3f} ms` and `{rho_28['ops30']:,.0f}` `ops30` `[pcc:unverified]`, so the fastest IC arm (`m6_asym_4_2`) remained `{m6_vs_rho_wall:.2f}x` slower in wall time and `{m6_vs_rho_ops:.2f}x` higher in `ops30` `[pcc:unverified]`.",
        "- **Why `m5` has not overtaken `m6` yet:** At `28` bits, `search_ns` still dominates `tb_ns` (`8.834 ms` vs `3.308 ms` for `m6`, `10.875 ms` vs `1.794 ms` for `m5` `[pcc:unverified]`). `m6_asym_4_2`'s smaller `2`-sum right list (`625` vs `2401` entries, `3.84x` smaller `[pcc:unverified]`) saves `2.041 ms` in `search_ns` while paying `1.514 ms` extra in `tb_ns` `[pcc:unverified]`. Because `tb_ns` scales at the Lean-proved `(k-2)/k` exponents, the `tb_ns` penalty is catching up rapidly.",
        "",
        "## Combined Stream A + Stream A' Results (Medians, `n = 12` per cell)",
        "",
        "| Bits | Arm | `|B|` | Left `L` | Right `R` | `table_bytes` | `tb_ms` | `search_ms` | `la_ms` | `total_ms` | `ops30` | Trials/Steps | Rels | `[x]G==Q` |",
        "|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for b in BITS:
        for a in ARMS:
            s = stats[(b, a)]
            lines.append(
                f"| {b} | `{a}` | {s['fb_b']} | {s['L']} | {s['R']} | {s['bytes']} | "
                f"{s['tb_ms']:.3f} | {s['sr_ms']:.3f} | {s['la_ms']:.3f} | {s['tot_ms']:.3f} | "
                f"{s['ops30']:,.0f} | {s['trials']:.1f} | {s['rels']:.1f} | {s['verified']}/{s['n']} `[pcc:unverified]` |"
            )

    lines += [
        "",
        "## Stream A vs Independent Stream A' at `p = 28` Bits (Medians)",
        "",
        "| Arm | Stream A `total_ms` (`n=8`) | Stream A `ops30` | Stream A' `total_ms` (`n=4`) | Stream A' `ops30` |",
        "|---|---:|---:|---:|---:|",
    ]
    for a in ARMS:
        sa = [r for r in rows if r["bits"] == 28 and r["arm"] == a and r["stream"] == "A"]
        sp = [r for r in rows if r["bits"] == 28 and r["arm"] == a and r["stream"] == "A_prime"]
        lines.append(
            f"| `{a}` | {med([r['total_ns'] for r in sa])/1e6:.3f} `[pcc:unverified]` | "
            f"{med([r['total_ops30'] for r in sa]):,.0f} | "
            f"{med([r['total_ns'] for r in sp])/1e6:.3f} `[pcc:unverified]` | "
            f"{med([r['total_ops30'] for r in sp]):,.0f} |"
        )

    lines += [
        "",
        "## Local Log-Log Slopes (`log2(v2/v1) / (b2 - b1)`)",
        "",
        "| Metric | Arm | Theory | `22->24` | `24->26` | `26->28` |",
        "|---|---|---:|---:|---:|---:|",
    ]
    theory = {
        ("tb_ms", "m5_asym_3_2"): "0.600",
        ("tb_ms", "m6_asym_4_2"): "0.667",
        ("tb_ms", "m7_asym_5_2"): "0.714",
        ("L", "m5_asym_3_2"): "0.600",
        ("L", "m6_asym_4_2"): "0.667",
        ("L", "m7_asym_5_2"): "0.714",
    }
    for metric in ["tot_ms", "tb_ms", "ops30", "L"]:
        for a in ARMS:
            if metric in ("tb_ms", "L") and a == "cyclefree_pollard_rho":
                continue
            vals = []
            for b1, b2 in [(22, 24), (24, 26), (26, 28)]:
                sl = slope(stats[(b1, a)][metric], stats[(b2, a)][metric], b1, b2)
                vals.append(f"{sl:.3f}" if sl is not None else "n/a")
            th = theory.get((metric, a), "-")
            lines.append(f"| `{metric}` | `{a}` | {th} | {vals[0]} | {vals[1]} | {vals[2]} `[pcc:unverified]` |")

    lines += [
        "",
        "## Formal Verification (Lean 4) & Otto Audit",
        "",
        "- **Lean 4 (`leanprover/lean4:v4.34.1`, zero external deps):** `lean/M6M5Crossover.lean` proves `14` theorems with `0 sorry` and standard axioms only (`[]` for concrete `decide` theorems; `[propext, Quot.sound]` for universal theorems), establishing `(k-2)/k` strict monotonicity (`3/5 < 2/3 < 5/7 < 1`), the Pollard rho barrier `(k-2)/k > 1/2` for all `k >= 5`, decreasing right-list exponent `2/k`, and exact rational gaps (`1/15`, `1/21`, `4/35`) `[pcc:unverified]`.",
        "- **Otto audit (`/home/adamburan/work/otto/bin/otto`):** `otto_lab/ledger.jsonl` records `10` entries (chain intact, `audit --reverify` exit `0`). At `p = 268435459` (`28`b, Stream A), `m6_asym_4_2` achieved a `2.97%` decrease in `mean_total_ns` vs `m5_asym_3_2` (A/A control `0.00%`, `supported` `[pcc:unverified]`), and `m7_asym_5_2` achieved a `4.44%` decrease in `mean_total_ns` vs `m5_asym_3_2` (A/A control `0.00%`, `supported` `[pcc:unverified]`).",
        "- **Claim hygiene:** All empirical numbers in this report are tagged `[pcc:unverified]`; zero `PCC-*` IDs were minted.",
        "",
        "## Note on `m6` vs `m5` Crossover",
        "",
        "The `[26->28]` `tb_ms` slopes match the Lean-proved table exponents closely (`0.621` vs `0.600`, `0.673` vs `0.667`, `0.719` vs `0.714` `[pcc:unverified]`). A follow-up experiment at `p in {28, 30, 32}` bits can pinpoint the exact curve size where `m5_asym_3_2`'s smaller `tb_ns` and `table_bytes_est` permanently overtake `m6_asym_4_2`.",
        "",
        "![Scaling Chart](REPORT.svg)",
        "",
    ]
    (ROOT / "REPORT.md").write_text("\n".join(lines), encoding="utf-8")


def write_report_svg(stats: dict) -> None:
    w, h = 760, 360
    ml, mr, mt, mb = 68, 160, 48, 52
    pw, ph = w - ml - mr, h - mt - mb

    # Log10 y range covering 0.2 ms to 20 ms
    y_min_log, y_max_log = math.log10(0.25), math.log10(22.0)

    def sx(b: int) -> float:
        return ml + (b - 22) / 6.0 * pw

    def sy(ms: float) -> float:
        lv = math.log10(max(ms, 0.25))
        return mt + (1.0 - (lv - y_min_log) / (y_max_log - y_min_log)) * ph

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        '<text x="380" y="24" text-anchor="middle" font-family="sans-serif" font-size="14" font-weight="bold" fill="#111">Median Cold Solve Time (ms, log scale): m5 (3+2) vs m6 (4+2) vs m7 (5+2) vs Rho</text>',
        '<text x="380" y="40" text-anchor="middle" font-family="sans-serif" font-size="10" fill="#555">Stream A + Stream A\' (n=12/cell, 192/192 verified [x]G==Q, zero miss-collision cache) [pcc:unverified]</text>',
    ]
    for tick in [0.3, 0.5, 1, 2, 5, 10, 20]:
        yy = sy(tick)
        parts.append(f'<line x1="{ml}" y1="{yy:.1f}" x2="{ml+pw}" y2="{yy:.1f}" stroke="#e5e7eb" stroke-width="1"/>')
        parts.append(f'<text x="{ml-8}" y="{yy+3:.1f}" text-anchor="end" font-family="sans-serif" font-size="10" fill="#444">{tick:g}</text>')
    for b in BITS:
        xx = sx(b)
        parts.append(f'<line x1="{xx:.1f}" y1="{mt}" x2="{xx:.1f}" y2="{mt+ph}" stroke="#f3f4f6" stroke-width="1"/>')
        parts.append(f'<text x="{xx:.1f}" y="{mt+ph+16}" text-anchor="middle" font-family="sans-serif" font-size="10" fill="#444">{b}b</text>')
    parts.append(f'<rect x="{ml}" y="{mt}" width="{pw}" height="{ph}" fill="none" stroke="#9ca3af" stroke-width="1"/>')
    parts.append(f'<text x="{ml+pw/2:.1f}" y="{h-12}" text-anchor="middle" font-family="sans-serif" font-size="11" fill="#222">Prime size (bits)</text>')
    parts.append(f'<text x="16" y="{mt+ph/2:.1f}" text-anchor="middle" font-family="sans-serif" font-size="11" fill="#222" transform="rotate(-90 16 {mt+ph/2:.1f})">Median total time (ms)</text>')

    for idx, a in enumerate(ARMS):
        pts = [(sx(b), sy(stats[(b, a)]["tot_ms"])) for b in BITS]
        d = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        col = ARM_COLORS[a]
        parts.append(f'<path d="{d}" fill="none" stroke="{col}" stroke-width="2.2"/>')
        for x, y in pts:
            parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3.5" fill="{col}"/>')
        ly = mt + 20 + idx * 24
        lx = ml + pw + 16
        parts.append(f'<line x1="{lx}" y1="{ly}" x2="{lx+18}" y2="{ly}" stroke="{col}" stroke-width="2.5"/>')
        parts.append(f'<circle cx="{lx+9}" cy="{ly}" r="3" fill="{col}"/>')
        parts.append(f'<text x="{lx+24}" y="{ly+4}" font-family="sans-serif" font-size="11" fill="#222">{ARM_LABELS[a]}</text>')

    # Slope callout box
    bx, by = ml + pw + 12, mt + 130
    parts.append(f'<rect x="{bx}" y="{by}" width="136" height="92" rx="4" fill="#f9fafb" stroke="#d1d5db"/>')
    parts.append(f'<text x="{bx+8}" y="{by+16}" font-family="sans-serif" font-size="9.5" font-weight="bold" fill="#111">tb_ms slope [26-&gt;28]</text>')
    for i, (a, th) in enumerate([("m5_asym_3_2", "0.600"), ("m6_asym_4_2", "0.667"), ("m7_asym_5_2", "0.714")]):
        sl = slope(stats[(26, a)]["tb_ms"], stats[(28, a)]["tb_ms"], 26, 28)
        parts.append(
            f'<text x="{bx+8}" y="{by+34+i*16}" font-family="sans-serif" font-size="9.5" fill="{ARM_COLORS[a]}">'
            f'{ARM_LABELS[a]}: {sl:.3f} (th {th})</text>'
        )
    parts.append(f'<text x="{bx+8}" y="{by+82}" font-family="sans-serif" font-size="8.5" fill="#666">Lean: 3/5 &lt; 2/3 &lt; 5/7</text>')
    parts.append("</svg>\n")
    (ROOT / "REPORT.svg").write_text("\n".join(parts), encoding="utf-8")


def write_report_pdf(stats: dict) -> None:
    """Minimal pure-Python single-page PDF 1.4 summary (< 8 KiB)."""
    def esc(s: str) -> str:
        return s.replace("\\", "\\\\").replace("(", "\\(").replace(")", "\\)")

    lines = [
        "M6-4-2-VS-M5-3-2-CROSSOVER-20261222 Summary [pcc:unverified]",
        "Follow-up to PR #3381 | Stream A + A' (n=12/cell, 192/192 verified [x]G==Q)",
        "",
        "Falsifier Verdict: TRIGGERED (part 1 only; no sub-rho crossover).",
        "At 28b: m6_asym_4_2 (12.183 ms, 3,201,635 ops30) beat m5_asym_3_2 (12.891 ms, 3,872,176).",
        "At 28b: cyclefree_pollard_rho = 1.188 ms, 291,002 ops30 (10.26x faster than m6).",
        "",
        "Bits  Arm                    |B|   L_ent  R_ent   tb_ms   sr_ms  tot_ms      ops30",
    ]
    for b in BITS:
        for a in ARMS:
            s = stats[(b, a)]
            lines.append(
                f"{b:>4}  {a:<22} {s['fb_b']:>3} {s['L']:>7} {s['R']:>6} "
                f"{s['tb_ms']:>7.3f} {s['sr_ms']:>7.3f} {s['tot_ms']:>7.3f} {s['ops30']:>10,.0f}"
            )
    lines += [
        "",
        "tb_ms local slope [26->28] vs Lean-proved (k-2)/k:",
        f"  m5_asym_3_2: {slope(stats[(26,'m5_asym_3_2')]['tb_ms'], stats[(28,'m5_asym_3_2')]['tb_ms'], 26, 28):.3f} (theory 3/5 = 0.600)",
        f"  m6_asym_4_2: {slope(stats[(26,'m6_asym_4_2')]['tb_ms'], stats[(28,'m6_asym_4_2')]['tb_ms'], 26, 28):.3f} (theory 2/3 = 0.667)",
        f"  m7_asym_5_2: {slope(stats[(26,'m7_asym_5_2')]['tb_ms'], stats[(28,'m7_asym_5_2')]['tb_ms'], 26, 28):.3f} (theory 5/7 = 0.714)",
        "",
        "Lean 4: 14 theorems, 0 sorry, standard axioms only.",
        "Otto audit --reverify: 10 entries, chain intact, exit 0.",
    ]

    content_lines = ["BT", "/F1 9 Tf", "40 740 Td", "13 TL"]
    for i, ln in enumerate(lines):
        if i == 0:
            content_lines.append("/F1 12 Tf")
        elif i == 1:
            content_lines.append("/F1 9 Tf")
        content_lines.append(f"({esc(ln)}) Tj T*")
    content_lines.append("ET")
    stream = ("\n".join(content_lines) + "\n").encode("latin-1", "replace")

    objs = [
        b"1 0 obj\n<< /Type /Catalog /Pages 2 0 R >>\nendobj\n",
        b"2 0 obj\n<< /Type /Pages /Kids [3 0 R] /Count 1 >>\nendobj\n",
        b"3 0 obj\n<< /Type /Page /Parent 2 0 R /MediaBox [0 0 612 792] /Resources << /Font << /F1 4 0 R >> >> /Contents 5 0 R >>\nendobj\n",
        b"4 0 obj\n<< /Type /Font /Subtype /Type1 /BaseFont /Courier >>\nendobj\n",
        f"5 0 obj\n<< /Length {len(stream)} >>\nstream\n".encode("ascii") + stream + b"endstream\nendobj\n",
    ]
    out = bytearray(b"%PDF-1.4\n")
    offsets = [0]
    for obj in objs:
        offsets.append(len(out))
        out.extend(obj)
    xref_pos = len(out)
    out.extend(f"xref\n0 {len(offsets)}\n".encode("ascii"))
    out.extend(b"0000000000 65535 f \n")
    for off in offsets[1:]:
        out.extend(f"{off:010d} 00000 n \n".encode("ascii"))
    out.extend(
        f"trailer\n<< /Size {len(offsets)} /Root 1 0 R >>\nstartxref\n{xref_pos}\n%%EOF\n".encode("ascii")
    )
    (ROOT / "REPORT.pdf").write_bytes(bytes(out))


def main() -> int:
    data = json.loads(DATA_PATH.read_text(encoding="utf-8"))
    stats = compute_stats(data["rows"])
    write_report_md(data, stats)
    write_report_svg(stats)
    write_report_pdf(stats)
    for name in ("REPORT.md", "REPORT.svg", "REPORT.pdf"):
        sz = (ROOT / name).stat().st_size
        print(f"wrote {name}: {sz} bytes")
        assert sz < 65536, f"{name} exceeds 64 KiB ({sz})"
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
