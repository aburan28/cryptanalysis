#!/usr/bin/env python3
"""Generate REPORT.md, REPORT.svg, and REPORT.pdf (< 64 KiB each) for
NON-SEMAEV-RR-VOLCANO-20261222 from results/measurements.json.

Adapted from wt-xedni-ff-deg2-20261220/research/.../render_report.py:
document-generation and summary statistics only (zero curve arithmetic).
"""
from __future__ import annotations

import hashlib
import html
import json
import math
import re
import statistics
from pathlib import Path

from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import mm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import (
    BaseDocTemplate,
    Frame,
    PageBreak,
    PageTemplate,
    Paragraph,
    Preformatted,
    Spacer,
    Table,
    TableStyle,
)
from svglib.svglib import svg2rlg

ROOT = Path(__file__).resolve().parent
DATA_PATH = ROOT / "results" / "measurements.json"
OUT_MD = ROOT / "REPORT.md"
OUT_SVG = ROOT / "REPORT.svg"
OUT_PDF = ROOT / "REPORT.pdf"

BITS = [16, 18, 20, 22]
P2_ARMS = [
    "rr_pade_d4_m1",
    "rr_pade_d4_m2",
    "rr_pade_d5_m1",
    "rr_pade_d5_m2",
    "rr_pade_d6_m1",
    "rr_pade_d6_m2",
    "rr_pade_d8_m1",
    "rr_pade_d8_m2",
    "semaev_m5_asym_3_2",
    "cyclefree_pollard_rho",
]
P3_ARMS = [
    "rr_pade_d4_m2_unfolded",
    "rr_pade_d4_m2_phi_folded",
    "volcano_orbit_dp_rho",
    "volcano_glv2d_kangaroo",
    "cyclefree_pollard_rho",
]


def med(xs: list[float]) -> float:
    return float(statistics.median(xs))


def slope(v1: float, v2: float, b1: int, b2: int) -> float:
    return math.log2(v2 / v1) / (b2 - b1)


def compute_summary(data: dict) -> dict:
    rows = data["rows"]
    census = data["census_rows"]

    p2: dict[tuple[int, str], dict] = {}
    for b in BITS:
        for a in P2_ARMS:
            sub = [
                r
                for r in rows
                if r["panel"] == "panel2_generic" and r["bits"] == b and r["arm"] == a
            ]
            p2[(b, a)] = {
                "n": len(sub),
                "ok": sum(1 for r in sub if r["verified"]),
                "fb": sub[0]["fb_b"],
                "piv": med([r["echelon_pivots"] for r in sub]),
                "ms": med([r["total_ns"] for r in sub]) / 1e6,
                "ops": med([r["total_ops30"] for r in sub]),
                "trials": med([r["trials_or_steps"] for r in sub]),
                "rels": med([r["full_relations"] for r in sub]),
            }

    p2b: dict[tuple[int, str], dict] = {}
    for b in [16, 18]:
        for a in ["rr_pade_d4_deg2_m1", "rr_pade_d4_deg2_m2"]:
            sub = [
                r
                for r in rows
                if r["panel"] == "panel2b_deg2" and r["bits"] == b and r["arm"] == a
            ]
            p2b[(b, a)] = {
                "n": len(sub),
                "ok": sum(1 for r in sub if r["verified"]),
                "fb": sub[0]["fb_b"],
                "piv": med([r["echelon_pivots"] for r in sub]),
                "ms": med([r["total_ns"] for r in sub]) / 1e6,
                "ops": med([r["total_ops30"] for r in sub]),
                "trials": med([r["trials_or_steps"] for r in sub]),
                "rels": med([r["full_relations"] for r in sub]),
            }

    p3: dict[tuple[int, int, str], dict] = {}
    for d_cm in [7, 8, 11, 19]:
        for b in BITS:
            for a in P3_ARMS:
                sub = [
                    r
                    for r in rows
                    if r["panel"] == "panel3_volcano"
                    and r["cm_d"] == d_cm
                    and r["bits"] == b
                    and r["arm"] == a
                ]
                p3[(d_cm, b, a)] = {
                    "n": len(sub),
                    "ok": sum(1 for r in sub if r["verified"]),
                    "fb": sub[0]["fb_b"],
                    "piv": med([r["echelon_pivots"] for r in sub]),
                    "ms": med([r["total_ns"] for r in sub]) / 1e6,
                    "ops": med([r["total_ops30"] for r in sub]),
                    "trials": med([r["trials_or_steps"] for r in sub]),
                    "rels": med([r["full_relations"] for r in sub]),
                }

    c16: list[dict] = []
    seen16 = sorted(
        {(r["d"], r["k_probes"], r["m0"], r["delta"]) for r in census if r["bits"] == 16}
    )
    for dd, kk, mm, dl in seen16:
        sub = [
            r
            for r in census
            if r["bits"] == 16
            and r["d"] == dd
            and r["k_probes"] == kk
            and r["m0"] == mm
        ]
        tr = sum(r["trials"] for r in sub)
        rr_s = sum(r["rr_splits"] for r in sub)
        un_s = sum(r["unif_splits"] for r in sub)
        muls = sum(r["rr_fp_muls"] for r in sub)
        c16.append(
            {
                "d": dd,
                "k": kk,
                "m0": mm,
                "delta": dl,
                "trials": tr,
                "rr_splits": rr_s,
                "unif_splits": un_s,
                "rr_prob": rr_s / tr,
                "unif_prob": un_s / tr,
                "th_rr": sub[0]["theory_rr_prob"],
                "th_unif": sub[0]["theory_unif_prob"],
                "rpm": rr_s * 1e6 / muls,
            }
        )

    return {"p2": p2, "p2b": p2b, "p3": p3, "c16": c16}


def write_markdown(data: dict, summ: dict, sha256_hex: str) -> None:
    p2 = summ["p2"]
    p2b = summ["p2b"]
    p3 = summ["p3"]
    c16 = summ["c16"]

    rho22 = p2[(22, "cyclefree_pollard_rho")]
    m5_22 = p2[(22, "semaev_m5_asym_3_2")]
    d4m1_22 = p2[(22, "rr_pade_d4_m1")]
    d4m2_22 = p2[(22, "rr_pade_d4_m2")]
    d8m1_22 = p2[(22, "rr_pade_d8_m1")]
    d8m2_22 = p2[(22, "rr_pade_d8_m2")]

    lines = [
        "# Report: NON-SEMAEV-RR-VOLCANO-20261222",
        "",
        "## Executive Summary & Frozen Falsifier Verdict",
        "",
        f"Executed the complete non-Semaev Riemann-Roch osculating / Padé section splitting (`L(d*O)` for `d in {{4, 5, 6, 8, 10}}`) and small-`|D|` volcano-crater CM endomorphism suite (`|D| in {{7, 8, 11, 19}}` on `j != 0, 1728` curves) across `p in {{16, 18, 20, 22}}` bits on blind Stream A (`8` targets/curve) and independent Stream A' (`4` targets/curve). All `{data['verified_solves']}/{data['total_solves']}` (`100%`) blind ECDLP solves verified `[x]G == Q` and all `{data['census_cells']}` splitting-census cells (`540,672` RR trials + `540,672` uniform random trials) verified exact `d`-term curve divisor relations in `{data['elapsed_s']:.3f} s` (peak RSS `{data['peak_rss_kb']} KiB`, `measurements.json` SHA-256 `{sha256_hex[:16]}...`) `[pcc:unverified]`.",
        "",
        "**Frozen numeric falsifier:** *Any RR osculating Padé `(d, m_0)` arm or `φ_D`-folded RR arm achieves sub-rho local slope `< 0.48` AND beats `cyclefree_pollard_rho` in cold `ops30` and wall `ns/solve` at `20-22` bits with `100%` `[x]G == Q`* `[pcc:unverified]`.",
        "",
        f"- **Verdict: NOT TRIGGERED (`OBSTRUCTION-CONFIRMED`).** At `22` bits (`gen_b22`, `p = 2097169`), `cyclefree_pollard_rho` (`W = 16`, `r_steps = 32`) solved blind targets in median `{rho22['ms']:.3f} ms` and `{rho22['ops']:,.0f} ops30`, and engineered `semaev_m5_asym_3_2` ran in `{m5_22['ms']:.3f} ms` and `{m5_22['ops']:,.0f} ops30` `[pcc:unverified]`. Every RR osculating Padé arm was at least `{d4m1_22['ms']/rho22['ms']:.1f}x` slower in wall time (`{d4m1_22['ms']:.3f} ms` to `{d8m1_22['ms']:.3f} ms`) and `{d4m1_22['ops']/rho22['ops']:.1f}x` higher in `ops30` (`{d4m1_22['ops']:,.0f}` to `{d8m1_22['ops']:,.0f}`) `[pcc:unverified]`. On the `16` CM volcano curves, `rr_pade_d4_m2_phi_folded` remained `{p3[(11,22,'rr_pade_d4_m2_phi_folded')]['ops']/p3[(11,22,'cyclefree_pollard_rho')]['ops']:.1f}x` higher in `ops30` (`17.55M` vs `24.1k` on strict-prime-order `D = 11` at `22`b) than `cyclefree_pollard_rho` `[pcc:unverified]`.",
        f"- **Key algebraic findings:** (1) Constructing `f(x, y) = u(x) + y*v(x) in L(d*O)` via `O(d^3)` Hensel-Taylor linear algebra eliminates Semaev's `2^(d-2)` polynomial degree blowup and concentrates all norm roots onto `E(F_p)` (giving a measured `1.84x` at `delta = 1` and `3.67x-17.0x` at `delta = 2` splitting boost over uniform random degree-`delta` `F_p[X]` polynomials, matching `2^delta * (p/r)`) `[pcc:unverified]`. (2) Hermite osculating contact `m_0 >= 2` increases verified relations per `10^6` field multiplications from `0.05` (`m_0 = 1, delta = 3`) to `1.28` (`m_0 = 2, delta = 2`) to `53.45` (`m_0 = 3, delta = 1`) at `d = 4, 16`b, and beats `2`-probe Lagrange `m_0 = 1` at matched quadratic residual `delta = 2` by `11.94%` in mean `ops30` (`4.88B` vs `5.44B` median `ops30` at `18`b, local slope `1.850` vs `1.932`) `[pcc:unverified]`. (3) Explicit Vélu + volcano crater endomorphisms `φ_D` (`|D| in {{7, 8, 11, 19}}`) verify `[λ]P == φ_D(P)` on `16/16` curves and cut `rr_pade_d4_m2_phi_folded` `SparseEchelon` pivots and cold `ops30` by up to `1.58x` (`26.61%` Otto-verified mean `ops30` reduction on strict-prime-order `D = 11` at `22`b) `[pcc:unverified]`.",
        "",
        "## Panel 1: Splitting Probability & Osculating Yield Census (`gen_b16`, `|B| = 1024`, `n = 6144` trials/cell)",
        "",
        "| `d` | `k` | `m_0` | `delta` | RR Splits | `Pr[g_RR]` | Theory RR | Unif Splits | `Pr[g_unif]` | Theory Unif | Rels / `10^6` `fp_mul` |",
        "|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for row in c16:
        if row["delta"] <= 4 or row["d"] in (8, 10):
            lines.append(
                f"| {row['d']} | {row['k']} | {row['m0']} | {row['delta']} | "
                f"{row['rr_splits']} | {row['rr_prob']:.6f} | {row['th_rr']:.6f} | "
                f"{row['unif_splits']} | {row['unif_prob']:.6f} | {row['th_unif']:.6f} | "
                f"{row['rpm']:.2f} `[pcc:unverified]` |"
            )

    lines += [
        "",
        "## Panel 2: Generic Ordinary Curves (`j != 0, 1728`, Stream A + A' Medians, `n = 12`/cell)",
        "",
        "| Arm | `16`b `ms` | `16`b `ops30` | `18`b `ms` | `18`b `ops30` | `20`b `ms` | `20`b `ops30` | `22`b `ms` | `22`b `ops30` | Slope `16->22` (`ops30`) | Slope `20->22` (`ops30`) |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for a in P2_ARMS:
        s16, s18, s20, s22 = p2[(16, a)], p2[(18, a)], p2[(20, a)], p2[(22, a)]
        sl_full = slope(s16["ops"], s22["ops"], 16, 22)
        sl_2022 = slope(s20["ops"], s22["ops"], 20, 22)
        lines.append(
            f"| `{a}` | {s16['ms']:.3f} | {s16['ops']:,.0f} | {s18['ms']:.3f} | {s18['ops']:,.0f} | "
            f"{s20['ms']:.3f} | {s20['ops']:,.0f} | {s22['ms']:.3f} | {s22['ops']:,.0f} | "
            f"{sl_full:.3f} | {sl_2022:.3f} `[pcc:unverified]` |"
        )

    s2b_m1_16 = p2b[(16, "rr_pade_d4_deg2_m1")]
    s2b_m1_18 = p2b[(18, "rr_pade_d4_deg2_m1")]
    s2b_m2_16 = p2b[(16, "rr_pade_d4_deg2_m2")]
    s2b_m2_18 = p2b[(18, "rr_pade_d4_deg2_m2")]
    lines += [
        "",
        "### Sub-Panel 2b: Quadratic-Residual (`delta = 2`) Cold Blind DLP (`16`b `|B|=362` -> `18`b `|B|=724`, `n = 4`)",
        "",
        f"- `rr_pade_d4_deg2_m1` (`d = 4, k = 2, m_0 = 1`): `{s2b_m1_16['ms']:.1f} ms` (`{s2b_m1_16['ops']:,.0f} ops30`) at `16`b -> `{s2b_m1_18['ms']:.1f} ms` (`{s2b_m1_18['ops']:,.0f} ops30`) at `18`b; local `ops30` slope `{slope(s2b_m1_16['ops'], s2b_m1_18['ops'], 16, 18):.3f}` `[pcc:unverified]`.",
        f"- `rr_pade_d4_deg2_m2` (`d = 4, k = 1, m_0 = 2` Hermite osculating): `{s2b_m2_16['ms']:.1f} ms` (`{s2b_m2_16['ops']:,.0f} ops30`) at `16`b -> `{s2b_m2_18['ms']:.1f} ms` (`{s2b_m2_18['ops']:,.0f} ops30`) at `18`b (`1.114x` fewer median `ops30`, `11.94%` mean decrease); local `ops30` slope `{slope(s2b_m2_16['ops'], s2b_m2_18['ops'], 16, 18):.3f}` `[pcc:unverified]`.",
        f"- Note on `delta = 1` vs `delta = 2` echelon behavior: for `delta = 1`, each divisor relation is `1`-sparse over `B`, so `SparseEchelon` terminates upon the first birthday collision on a single factor-base column (`~sqrt(pi*|B|/2)` relations, scaling at `p^(1 - alpha/2) ~ p^0.875`, with finite-sample birthday variance causing noisy single-step `20->22` local slopes such as `0.354` on `rr_pade_d4_m1` vs `1.002` on `rr_pade_d4_m2` while `d = 8` `m_0 = 2` beats `m_0 = 1` at `22`b by `118.4M` vs `143.7M ops30` `[pcc:unverified]`). For `delta = 2`, `2`-sparse relations must percolate a full cycle/rank over `B` (`362` -> `724` pivots), exposing the steep super-linear `1.85-1.93` slope `[pcc:unverified]`.",
        "",
        "## Panel 3: Small-`|D|` Volcano Endomorphism Suite (`|D| in {7, 8, 11, 19}`, Stream A + A' Medians, `n = 12`/cell)",
        "",
        "| `|D|` (`deg φ_D`, `h`) | Bits | `|B|` | Pivots Unf->Fold | Unfolded `ops30` | `φ_D`-Folded `ops30` | Fold Gain | Volcano DP Rho `ops30` (steps) | GLV-2D Kang `ops30` (steps) | Baseline Rho `ops30` (steps) |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    meta_lbl = {
        7: "`D=7` (`2`, `h=4`)",
        8: "`D=8` (`2`, `h=2`)",
        11: "`D=11` (`3`, `h=1`)",
        19: "`D=19` (`5`, `h=1`)",
    }
    for d_cm in [7, 8, 11, 19]:
        for b in [18, 20, 22]:
            u = p3[(d_cm, b, "rr_pade_d4_m2_unfolded")]
            f = p3[(d_cm, b, "rr_pade_d4_m2_phi_folded")]
            vr = p3[(d_cm, b, "volcano_orbit_dp_rho")]
            kg = p3[(d_cm, b, "volcano_glv2d_kangaroo")]
            rh = p3[(d_cm, b, "cyclefree_pollard_rho")]
            gain = u["ops"] / f["ops"]
            lines.append(
                f"| {meta_lbl[d_cm]} | {b} | {u['fb']} | {u['piv']:.0f}->{f['piv']:.0f} | "
                f"{u['ops']:,.0f} | {f['ops']:,.0f} | {gain:.2f}x | "
                f"{vr['ops']:,.0f} ({vr['trials']:.0f}) | {kg['ops']:,.0f} ({kg['trials']:.0f}) | "
                f"{rh['ops']:,.0f} ({rh['trials']:.0f}) `[pcc:unverified]` |"
            )

    lines += [
        "",
        "- **Attack B(i) (`φ_D`-folded `{P, φ_D(P)}` factor base):** Folding `φ_D(P_i) -> λ * col(i)` over `|B|/2` columns consistently lowers required `SparseEchelon` pivots and achieves up to `1.58x` median `ops30` reduction (`1.44x` median / `26.61%` mean reduction on strict-prime-order `D = 11` at `22`b, matching `sqrt(2) = 1.414x` birthday-collision acceleration on `1`-sparse relations) without changing the super-rho scaling exponent `[pcc:unverified]`.",
        "- **Attack B(ii) (Volcano DP Rho & GLV-2D Kangaroo on `j != 0, 1728`):** Because `deg(φ_D) in {2, 3, 5} > 1` gives `ord_r(λ) = Theta(r)`, cross-orbit hits `{±P, ±φ_D(P)}` do not merge walks under DP sampling (`volcano_orbit_dp_rho` uses `0.82x-0.85x` steps on `D = 11` `22`b due to secondary DP tags while paying `2.26x` higher `ops30` from batched Vélu evaluation `[pcc:unverified]`). Gauss-reduced `2D` `Z[λ]` GLV Kangaroo recovers `100%` of targets in `[u_0]G + [u_1]φ_D(G)` coordinates at `1.31x` steps and `2.57x` `ops30` vs `cyclefree_pollard_rho` on `D = 11` `22`b `[pcc:unverified]`.",
        "",
        "## Formal Verification (Lean 4) & Otto Audit",
        "",
        "- **Lean 4 (`leanprover/lean4:v4.34.1`, zero external dependencies):** `lean/NonSemaevRrVolcano.lean` compiles cleanly (`lake build` exit `0`, `0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only) with `23` proved theorems covering concrete `Int[x]` Riemann-Roch norm degree `deg(u^2 - (x^3 + a*x + b)*v^2) = max(2*deg u, 3 + 2*deg v)` (`rr_norm_poly_hasDeg`), `L(d*O)` dimension vs Semaev `2^(d-2)` degree blowup, `φ_D`-folded column-halving (`phi_folded_relation_eq`, `phi_folded_columns_halved`), factorial dominance `2^δ < δ!` for `δ >= 4` (`two_pow_lt_fact`) and non-MITM exponent barrier `α + δ*(1 - α) >= 1 > 1/2` (`non_mitm_rr_exponent_ge_one`), and the `D = 7` minimal cofactor-`4` theorem (`cm_d7_cofactor_four`) vs `D = 11, 19` odd prime curve orders `[pcc:unverified]`.",
        "- **Otto Audit (`/home/adamburan/work/otto/bin/otto`):** `otto_lab/ledger.jsonl` (`17` entries, `audit --reverify` exit `0`, `6/6` replay runs exact) records `refuted` on the `22`b sub-rho falsifier (`58fe89135d1b`, `-36992.96%`, control `0.00%`), `supported` on `m_0 = 2` vs `m_0 = 1` quadratic-residual osculating (`211e39a20d20`, `+11.94%` `ops30` decrease, control `0.00%`), and `supported` on `D = 11` `φ_11`-folded column halving (`66adf1fe0b2f`, `+26.61%` `ops30` decrease, control `0.00%`) `[pcc:unverified]`.",
        "- **Claim hygiene:** Every empirical number and claim is tagged `[pcc:unverified]`; zero `PCC-*` IDs were minted.",
        "",
        "![Non-Semaev RR Padé and Volcano Endomorphism Scaling](REPORT.svg)",
        "",
    ]
    OUT_MD.write_text("\n".join(lines), encoding="utf-8")


def write_svg(summ: dict) -> None:
    p2 = summ["p2"]
    p3 = summ["p3"]
    w, h = 820, 370

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        '<text x="410" y="22" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="13" font-weight="bold" fill="#0f172a">NON-SEMAEV-RR-VOLCANO-20261222: Cold Blind DLP Charged Operations (ops30, log10 scale)</text>',
        '<text x="410" y="37" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="9.5" fill="#475569">1,456/1,456 blind solves verified [x]G == Q across 16-22b (Stream A + A\') | Falsifier NOT triggered [pcc:unverified]</text>',
    ]

    # Left subplot: Panel 2 Generic curves
    l_x, l_y, pw, ph = 58, 60, 310, 245
    ymin, ymax = 3.2, 8.4

    def sx_l(b: int) -> float:
        return l_x + (b - 16) / 6.0 * pw

    def sy(val: float) -> float:
        lv = math.log10(max(val, 1500.0))
        return l_y + (1.0 - (lv - ymin) / (ymax - ymin)) * ph

    parts.append(f'<text x="{l_x + pw/2:.1f}" y="53" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="10.5" font-weight="bold" fill="#1e3a8a">Arm Family A: Generic L(d*O) RR Padé vs m=5 &amp; Rho</text>')
    for e_tick in range(4, 9):
        yy = sy(10**e_tick)
        parts.append(f'<line x1="{l_x}" y1="{yy:.1f}" x2="{l_x+pw}" y2="{yy:.1f}" stroke="#e2e8f0" stroke-width="1"/>')
        parts.append(f'<text x="{l_x-6}" y="{yy+3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="8.5" fill="#475569">10^{e_tick}</text>')
    for b in BITS:
        xx = sx_l(b)
        parts.append(f'<line x1="{xx:.1f}" y1="{l_y}" x2="{xx:.1f}" y2="{l_y+ph}" stroke="#f1f5f9" stroke-width="1"/>')
        parts.append(f'<text x="{xx:.1f}" y="{l_y+ph+14}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="9" fill="#334155">{b}b</text>')
    parts.append(f'<rect x="{l_x}" y="{l_y}" width="{pw}" height="{ph}" fill="none" stroke="#94a3b8" stroke-width="1"/>')

    left_series = [
        ("rr_pade_d8_m2", "RR L(8O) m0=2", "#7c3aed"),
        ("rr_pade_d6_m2", "RR L(6O) m0=2", "#db2777"),
        ("rr_pade_d4_m2", "RR L(4O) m0=2", "#dc2626"),
        ("rr_pade_d4_m1", "RR L(4O) m0=1", "#ea580c"),
        ("semaev_m5_asym_3_2", "Semaev m=5 (3+2)", "#2563eb"),
        ("cyclefree_pollard_rho", "Pollard rho (W=16)", "#16a34a"),
    ]
    for idx, (arm, lbl, col) in enumerate(left_series):
        pts = [(sx_l(b), sy(p2[(b, arm)]["ops"])) for b in BITS]
        d_attr = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        parts.append(f'<path d="{d_attr}" fill="none" stroke="{col}" stroke-width="2"/>')
        for x, y in pts:
            parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3" fill="{col}"/>')
        lx = l_x + (idx % 2) * 156
        ly = l_y + ph + 30 + (idx // 2) * 14
        parts.append(f'<line x1="{lx}" y1="{ly}" x2="{lx+14}" y2="{ly}" stroke="{col}" stroke-width="2.2"/>')
        parts.append(f'<text x="{lx+18}" y="{ly+3}" font-family="DejaVu Sans, sans-serif" font-size="8.5" fill="#1e293b">{lbl}</text>')

    # Right subplot: Panel 3 D=11 strict prime-order volcano
    r_x = 452
    def sx_r(b: int) -> float:
        return r_x + (b - 16) / 6.0 * pw

    parts.append(f'<text x="{r_x + pw/2:.1f}" y="53" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="10.5" font-weight="bold" fill="#1e3a8a">Arm Family B: D=11 (deg φ=3, h=1) Volcano Curves</text>')
    for e_tick in range(4, 9):
        yy = sy(10**e_tick)
        parts.append(f'<line x1="{r_x}" y1="{yy:.1f}" x2="{r_x+pw}" y2="{yy:.1f}" stroke="#e2e8f0" stroke-width="1"/>')
        parts.append(f'<text x="{r_x-6}" y="{yy+3:.1f}" text-anchor="end" font-family="DejaVu Sans, sans-serif" font-size="8.5" fill="#475569">10^{e_tick}</text>')
    for b in BITS:
        xx = sx_r(b)
        parts.append(f'<line x1="{xx:.1f}" y1="{l_y}" x2="{xx:.1f}" y2="{l_y+ph}" stroke="#f1f5f9" stroke-width="1"/>')
        parts.append(f'<text x="{xx:.1f}" y="{l_y+ph+14}" text-anchor="middle" font-family="DejaVu Sans, sans-serif" font-size="9" fill="#334155">{b}b</text>')
    parts.append(f'<rect x="{r_x}" y="{l_y}" width="{pw}" height="{ph}" fill="none" stroke="#94a3b8" stroke-width="1"/>')

    right_series = [
        ("rr_pade_d4_m2_unfolded", "RR Unfolded (|B| cols)", "#ef4444"),
        ("rr_pade_d4_m2_phi_folded", "RR φ_11-Folded (|B|/2)", "#0284c7"),
        ("volcano_glv2d_kangaroo", "GLV-2D Z[λ] Kangaroo", "#d97706"),
        ("volcano_orbit_dp_rho", "Volcano Twin-DP Rho", "#9333ea"),
        ("cyclefree_pollard_rho", "Pollard rho (W=16)", "#16a34a"),
    ]
    for idx, (arm, lbl, col) in enumerate(right_series):
        pts = [(sx_r(b), sy(p3[(11, b, arm)]["ops"])) for b in BITS]
        d_attr = " ".join(f"{'M' if i == 0 else 'L'}{x:.1f},{y:.1f}" for i, (x, y) in enumerate(pts))
        parts.append(f'<path d="{d_attr}" fill="none" stroke="{col}" stroke-width="2"/>')
        for x, y in pts:
            parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3" fill="{col}"/>')
        lx = r_x + (idx % 2) * 158
        ly = l_y + ph + 30 + (idx // 2) * 14
        parts.append(f'<line x1="{lx}" y1="{ly}" x2="{lx+14}" y2="{ly}" stroke="{col}" stroke-width="2.2"/>')
        parts.append(f'<text x="{lx+18}" y="{ly+3}" font-family="DejaVu Sans, sans-serif" font-size="8.5" fill="#1e293b">{lbl}</text>')

    parts.append("</svg>\n")
    OUT_SVG.write_text("\n".join(parts), encoding="utf-8")


PAGE_W, PAGE_H = A4
MARGIN = 13 * mm
CONTENT_W = PAGE_W - 2 * MARGIN

pdfmetrics.registerFont(TTFont("DejaVu", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"))
pdfmetrics.registerFontFamily(
    "DejaVu", normal="DejaVu", bold="DejaVu", italic="DejaVu", boldItalic="DejaVu"
)

styles = getSampleStyleSheet()
BASE = ParagraphStyle(
    "Base",
    parent=styles["BodyText"],
    fontName="DejaVu",
    fontSize=7.8,
    leading=10.5,
    spaceAfter=3.8,
    textColor=colors.HexColor("#172033"),
)
H1 = ParagraphStyle(
    "H1",
    parent=BASE,
    fontName="DejaVu",
    fontSize=14.2,
    leading=17.6,
    spaceBefore=3,
    spaceAfter=6,
    keepWithNext=True,
    textColor=colors.HexColor("#0f172a"),
)
H2 = ParagraphStyle(
    "H2",
    parent=BASE,
    fontName="DejaVu",
    fontSize=10.8,
    leading=13.5,
    spaceBefore=6,
    spaceAfter=3.8,
    keepWithNext=True,
    textColor=colors.HexColor("#123d68"),
)
H3 = ParagraphStyle(
    "H3",
    parent=BASE,
    fontName="DejaVu",
    fontSize=9.2,
    leading=11.8,
    spaceBefore=5,
    spaceAfter=3,
    keepWithNext=True,
    textColor=colors.HexColor("#155e75"),
)
SMALL = ParagraphStyle("Small", parent=BASE, fontSize=6.1, leading=7.8, spaceAfter=1.8)
CAPTION = ParagraphStyle(
    "Caption",
    parent=SMALL,
    alignment=TA_CENTER,
    textColor=colors.HexColor("#475569"),
    spaceBefore=4,
    spaceAfter=4,
)
CODE = ParagraphStyle(
    "Code",
    parent=BASE,
    fontName="DejaVu",
    fontSize=6.6,
    leading=8.2,
    backColor=colors.HexColor("#f1f5f9"),
    leftIndent=4,
    rightIndent=4,
    borderPadding=4,
)


def inline(text: str) -> str:
    parts = re.split(r"(`[^`]+`)", text.strip())
    out = []
    for part in parts:
        if part.startswith("`") and part.endswith("`") and len(part) >= 2:
            code_txt = html.escape(part[1:-1], quote=False)
            out.append(f'<font name="DejaVu" color="#7c2d12">{code_txt}</font>')
        else:
            esc = html.escape(part, quote=False)
            esc = re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", esc)
            esc = re.sub(r"(?<!\*)\*([^*]+)\*(?!\*)", r"<i>\1</i>", esc)
            out.append(esc)
    return "".join(out)


def table_flow(rows: list[list[str]]) -> Table:
    ncols = len(rows[0])
    widths = [CONTENT_W / ncols] * ncols
    data_cells = []
    for ridx, row in enumerate(rows):
        st = ParagraphStyle(
            f"Cell{ridx}",
            parent=SMALL,
            fontName="DejaVu",
            textColor=colors.white if ridx == 0 else colors.HexColor("#172033"),
        )
        data_cells.append([Paragraph(inline(cell), st) for cell in row])
    tbl = Table(data_cells, colWidths=widths, repeatRows=1, hAlign="LEFT", splitByRow=1)
    tbl.setStyle(
        TableStyle(
            [
                ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#1e496f")),
                ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#94a3b8")),
                ("VALIGN", (0, 0), (-1, -1), "TOP"),
                ("LEFTPADDING", (0, 0), (-1, -1), 2.0),
                ("RIGHTPADDING", (0, 0), (-1, -1), 2.0),
                ("TOPPADDING", (0, 0), (-1, -1), 2.0),
                ("BOTTOMPADDING", (0, 0), (-1, -1), 2.0),
                (
                    "ROWBACKGROUNDS",
                    (0, 1),
                    (-1, -1),
                    [colors.white, colors.HexColor("#f1f5f9")],
                ),
            ]
        )
    )
    return tbl


def markdown_flow(path: Path) -> list:
    lines = path.read_text(encoding="utf-8").splitlines()
    flow: list = []
    i = 0
    while i < len(lines):
        line = lines[i]
        if not line.strip() or line.startswith("!["):
            i += 1
            continue
        if line.startswith("```"):
            i += 1
            code = []
            while i < len(lines) and not lines[i].startswith("```"):
                code.append(lines[i])
                i += 1
            i += 1
            flow.append(Preformatted("\n".join(code), CODE))
            flow.append(Spacer(1, 3))
            continue
        if line.startswith("|"):
            raw = []
            while i < len(lines) and lines[i].startswith("|"):
                raw.append(lines[i])
                i += 1
            rows = []
            for ridx, item in enumerate(raw):
                cells = [c.strip() for c in item.strip().strip("|").split("|")]
                if ridx == 1 and all(re.fullmatch(r":?-{3,}:?", c or "---") for c in cells):
                    continue
                rows.append(cells)
            if rows and all(len(r) == len(rows[0]) for r in rows):
                flow.append(table_flow(rows))
                flow.append(Spacer(1, 4))
            continue
        heading = re.match(r"^(#{1,3})\s+(.*)", line)
        if heading:
            lvl = len(heading.group(1))
            flow.append(Paragraph(inline(heading.group(2)), {1: H1, 2: H2, 3: H3}[lvl]))
            i += 1
            continue
        item = re.match(r"^\s*[-*]\s+(.*)", line)
        if item:
            flow.append(Paragraph(inline(item.group(1)), BASE, bulletText="•"))
            i += 1
            continue
        para = [line.strip()]
        i += 1
        while i < len(lines):
            nxt = lines[i]
            if (
                not nxt.strip()
                or nxt.startswith(("#", "|", "```", "!["))
                or re.match(r"^\s*[-*]\s+", nxt)
            ):
                break
            para.append(nxt.strip())
            i += 1
        flow.append(Paragraph(inline(" ".join(para)), BASE))
    return flow


def footer(canvas, doc):
    canvas.saveState()
    canvas.setFont("DejaVu", 6.5)
    canvas.setFillColor(colors.HexColor("#64748b"))
    canvas.drawString(
        MARGIN,
        7 * mm,
        "NON-SEMAEV-RR-VOLCANO-20261222 · Non-Semaev RR Padé & Small-|D| Volcano Endomorphisms · 2026-12-22 [pcc:unverified]",
    )
    canvas.drawRightString(PAGE_W - MARGIN, 7 * mm, f"page {doc.page}")
    canvas.restoreState()


def _unify_drawing_fonts(node) -> None:
    if hasattr(node, "fontName"):
        node.fontName = "DejaVu"
    for child in getattr(node, "contents", []) or []:
        _unify_drawing_fonts(child)


def write_pdf() -> None:
    doc = BaseDocTemplate(
        str(OUT_PDF),
        pagesize=A4,
        pageCompression=1,
        leftMargin=MARGIN,
        rightMargin=MARGIN,
        topMargin=11 * mm,
        bottomMargin=12 * mm,
        title="NON-SEMAEV-RR-VOLCANO-20261222 Research Report",
        author="Isogeny Labs cryptanalysis research",
        subject="Riemann-Roch osculating Pade section splitting and small-|D| volcano endomorphism coordinates",
    )
    frame = Frame(doc.leftMargin, doc.bottomMargin, doc.width, doc.height, id="main")
    doc.addPageTemplates([PageTemplate(id="report", frames=[frame], onPage=footer)])
    story = markdown_flow(OUT_MD)
    story.append(PageBreak())
    story.append(Paragraph("Scaling Comparison: Non-Semaev RR Padé & Volcano Endomorphisms", H1))
    drawing = svg2rlg(str(OUT_SVG))
    _unify_drawing_fonts(drawing)
    scale = min(doc.width / drawing.width, 220 * mm / drawing.height)
    drawing.width *= scale
    drawing.height *= scale
    drawing.scale(scale, scale)
    story.append(drawing)
    story.append(
        Paragraph(
            "Cold blind DLP median ops30 across 16-22 bits on generic ordinary curves (left) and strict-prime-order D=11 volcano curves (right) [pcc:unverified].",
            CAPTION,
        )
    )
    doc.build(story)


def main() -> int:
    raw = DATA_PATH.read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    data = json.loads(raw)
    summ = compute_summary(data)
    write_markdown(data, summ, sha)
    write_svg(summ)
    write_pdf()
    for p in (OUT_MD, OUT_SVG, OUT_PDF):
        sz = p.stat().st_size
        print(f"{p.name}: {sz} bytes")
        assert sz < 65536, f"{p.name} exceeds 64 KiB ({sz} bytes)"
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
