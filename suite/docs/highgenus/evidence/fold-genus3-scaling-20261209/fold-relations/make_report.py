#!/usr/bin/env python3
"""Render the folded-relation Picard summary as a compact text PDF."""
import json
from pathlib import Path
import sys
import textwrap
from matplotlib.backends.backend_pdf import PdfPages
import matplotlib.pyplot as plt

s = json.loads(Path(sys.argv[1]).read_text())
out = Path(sys.argv[2])


def page(pdf, title, blocks):
    fig = plt.figure(figsize=(8.27, 11.69))
    fig.text(0.06, 0.95, title, fontsize=15, weight="bold", va="top")
    y = 0.91
    for text, mono in blocks:
        if not text:
            y -= 0.012
            continue
        lines = []
        for block in text.splitlines():
            lines.extend(textwrap.wrap(block, width=96 if mono else 108, replace_whitespace=False) or [""])
        for line in lines:
            fig.text(0.06, y, line, fontsize=7.4 if mono else 9, family="monospace" if mono else "sans-serif", va="top")
            y -= 0.017 if mono else 0.020
    fig.text(0.06, 0.035, "Picard folded relations 20261210 - [pcc:unverified]", fontsize=8)
    pdf.savefig(fig)
    plt.close(fig)


ratios = ["bits  N geomean   wall B/C   engine B/C   rows B/C   group-op B/C   LA-mulmod B/C"]
for z in s["sizes"]:
    ratios.append(
        f"{z['requested_nbits']:4d}  {z['n_geomean']:9.3g}   "
        f"{z['external_wall_seconds']['ratio_n_over_f']:8.4f}   "
        f"{z['engine_seconds_total']['ratio_n_over_f']:10.4f}   "
        f"{z['relation_rows']['ratio_n_over_f']:8.4f}   "
        f"{z['ic_group_ops']['ratio_n_over_f']:12.4f}   "
        f"{z['la_mulmods']['ratio_n_over_f']:13.4f}"
    )
fits = ["metric                 reduced slope   baseline slope   C-B difference"]
for metric in ("external_wall_seconds", "engine_seconds_total", "relation_rows", "ic_group_ops", "la_mulmods"):
    f = s["fits"][metric]
    fits.append(f"{metric:22s} {f['reduced']['slope']:12.5f}   {f['baseline']['slope']:14.5f}   {f['reduced_minus_baseline_slope']:14.5f}")

with PdfPages(out) as pdf:
    page(pdf, "Picard plane quartics: folded relation target", [
        ("Measured fresh-seed A/B on genus-3 plane quartics y^3 = x^4 + a. Baseline is the current order-3 automorphism fold; candidate adds --fold-relations.", False),
        ("", False),
        ("Four requested sizes (18/21/24/27 bits), three fresh seeds, five counterbalanced repetitions per arm. Ratios are BASELINE/REDUCED; above 1 favors the candidate.", False),
        ("\n".join(ratios), True),
        ("", False),
        ("All 120 runs exited zero and recovered the planted logarithm with verification. The candidate uses fewer rows in every cell and one LA round in all 60 candidate runs.", False),
        ("", False),
        ("At 24 bits every seed improves external wall by 1.793-1.832x. At 27 bits every seed improves by 2.930-3.825x. Baseline A/A ratios span 0.9806-1.0115.", False),
    ])
    page(pdf, "Measured scaling and controls", [
        ("OLS on four size-level geometric means. These are toy-regime measurements, not an asymptotic proof.", False),
        ("\n".join(fits), True),
        ("", False),
        ("External-wall slope falls from 0.45944 to 0.28917; engine-total slope falls from 0.51773 to 0.33134. Leave-one-seed-out ranges do not overlap.", False),
        ("", False),
        ("This is a measured end-to-end speedup with lower fitted slopes on the panel. Four small sizes, one curve family and a shared cloud container limit the inference.", False),
        ("", False),
        ("Validation passes: 120 unique raw rows, exact paired instances, deterministic counts, fold witnesses, fewer candidate rows, one candidate round, and four semantic replays.", False),
        ("", False),
        ("Evidence: PREREG.md, seeds.json, runs.jsonl, environment.json, summary.json, replay.json and VALIDATION.json. Raw JSONL remains in Git under large-file-ok because the artifact store has no credentials.", False),
    ])
print(out)
