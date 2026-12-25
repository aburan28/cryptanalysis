#!/usr/bin/env python3
"""Render the measured Picard fold summary as a compact text PDF."""
import json
from pathlib import Path
import sys
import textwrap

from matplotlib.backends.backend_pdf import PdfPages
import matplotlib.pyplot as plt

summary = json.loads(Path(sys.argv[1]).read_text())
out = Path(sys.argv[2])


def page(pdf, title, lines):
    fig = plt.figure(figsize=(8.27, 11.69))
    fig.text(0.07, 0.95, title, fontsize=15, weight="bold", va="top")
    y = 0.91
    for text, mono in lines:
        if not text:
            y -= 0.012
            continue
        wrapped = []
        for part in text.splitlines():
            wrapped.extend(textwrap.wrap(part, width=94 if mono else 108, replace_whitespace=False) or [""])
        for part in wrapped:
            fig.text(0.07, y, part, fontsize=7.4 if mono else 9, family="monospace" if mono else "sans-serif", va="top")
            y -= 0.017 if mono else 0.020
    fig.text(0.07, 0.035, "Picard fold scaling 20261209 - [pcc:unverified]", fontsize=8)
    pdf.savefig(fig)
    plt.close(fig)


ratio_lines = ["bits  N geomean   wall N/F   engine N/F   group-op N/F   LA-mulmod N/F   columns N/F"]
for z in summary["sizes"]:
    ratio_lines.append(
        f"{z['requested_nbits']:4d}  {z['n_geomean']:9.3g}   "
        f"{z['external_wall_seconds']['ratio_n_over_f']:8.4f}   "
        f"{z['engine_seconds_total']['ratio_n_over_f']:9.4f}   "
        f"{z['ic_group_ops']['ratio_n_over_f']:11.4f}   "
        f"{z['la_mulmods']['ratio_n_over_f']:13.4f}   "
        f"{json.loads(json.dumps(z['column_ratios_n_over_f']))['r0']:11.4f}"
    )
fit_lines = ["metric                 fold slope   no-fold slope   difference"]
for metric in ("external_wall_seconds", "engine_seconds_total", "ic_group_ops", "la_mulmods"):
    f = summary["fits"][metric]
    fit_lines.append(f"{metric:22s} {f['fold']['slope']:10.5f}   {f['nofold']['slope']:13.5f}   {f['fold_minus_nofold_slope']:10.5f}")

with PdfPages(out) as pdf:
    page(pdf, "Picard plane-quartic fold: measured scaling", [
        ("Genus-3 plane quartics y^3 = x^4 + a; order-3 cover automorphism fold versus matched --no-fold.", False),
        ("", False),
        ("Frozen protocol: 18/21/24/27-bit requested subgroup sizes, three fresh seeds, five counterbalanced repetitions per arm. Ratios are NOFOLD/FOLD; above 1 favors folding.", False),
        ("\n".join(ratio_lines), True),
        ("", False),
        ("All 120 selected runs recovered and verified the planted logarithm. The original 30 27-bit admission refusals are retained; Amendment 1 reran those exact cells with a 30,000-place cap. The original primary answer is incomplete and this is the disclosed amended analysis.", False),
        ("", False),
        ("The fold reduces LA work at every size but does not improve end-to-end wall time on the larger sizes. No end-to-end speedup is claimed.", False),
    ])
    page(pdf, "Fitted slopes and validation", [
        ("OLS on four size-level geometric means. Toy-regime measurements, not an asymptotic proof.", False),
        ("\n".join(fit_lines), True),
        ("", False),
        ("The LA-mulmod slope is 1.33314 folded versus 1.37257 unfolded. Leave-one-seed-out ranges are [1.31746, 1.34973] and [1.36183, 1.39044]. This is a phase-level scaling improvement only.", False),
        ("", False),
        ("External-wall slopes are 0.50429 folded and 0.42155 unfolded; folding scales worse in total wall on this panel.", False),
        ("", False),
        ("Validation: 120 unique selected runs, exact paired public instances, deterministic counts, fold matrix witnesses, and four semantic replays all pass. Shared cloud container; producer structural validation, not independent PCC verification.", False),
        ("", False),
        ("Evidence: PREREG.md, seeds.json, runs.jsonl, amendment1/runs.jsonl, analysis-runs.jsonl, summary.json, replay.json and VALIDATION.json.", False),
    ])
print(out)
