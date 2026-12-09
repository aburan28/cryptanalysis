#!/usr/bin/env python3
"""Chart (SVG) and one-page PDF for study hec-fq2-20261208. Presentation only:
every number is read from summary.json (profile_summary.py measured); nothing is
retyped and no outcome is assumed. `[pcc:unverified]` within-engine measurement,
one shared cloud container.
Usage: make_visuals.py summary.json chart.svg report.pdf"""
import json
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

S = json.load(open(sys.argv[1]))
SVG, PDF = sys.argv[2], sys.argv[3]
sizes = S["sizes"]


def ratio_series(fam, key):
    xs, ys = [], []
    for P in sizes:
        h = S["H1"].get(f"{fam}@{P}")
        if h and h["ratios"].get(key) is not None:
            xs.append(P)
            ys.append(h["ratios"][key])
    return xs, ys


fig, axes = plt.subplots(1, 2, figsize=(11, 4.4))
ax = axes[0]
for key, style in [("total", "o-"), ("seconds_total", "s-"), ("S_8", "^--"), ("fb_mul", "d:")]:
    xs, ys = ratio_series("d2", key)
    if xs:
        ax.plot(xs, ys, style, label=key)
ax.axhline(1.0, color="grey", lw=0.8, ls="--")
ax.set_xlabel("p  (field F_{p^2}, group order ~ q^3 = p^6)")
ax.set_ylabel("ratio  fb1 / fb0  (lever on / off)")
ax.set_title("d2 (decomposition + ± fold): --fast-places over F_{p^2}")
ax.legend(fontsize=8)
ax.grid(alpha=0.3)

ax = axes[1]
for arm, style in [("fb0", "o-"), ("fb1", "s-")]:
    xs, ys = [], []
    for P in sizes:
        h = S["H3"].get(str(P))
        if h and h[arm].get("total/model") is not None:
            xs.append(P)
            ys.append(h[arm]["total/model"])
    if xs:
        ax.plot(xs, ys, style, label=f"d2_{arm}")
ax.axhline(1.0, color="grey", lw=0.8, ls="--", label="rho parity")
ax.set_xlabel("p")
ax.set_ylabel("total / matched-rho model total")
ax.set_title("Distance to matched rho (rhop) — distance remaining")
ax.set_yscale("log")
ax.legend(fontsize=8)
ax.grid(alpha=0.3)

fig.suptitle(f"hec-fq2-20261208: fast degree-1 enumeration over F_(p^2)  [pcc:unverified]", fontsize=11)
fig.tight_layout(rect=(0, 0, 1, 0.96))
fig.savefig(SVG, format="svg")

with PdfPages(PDF) as pdf:
    pdf.savefig(fig)
    # a text page with the headline table
    fig2 = plt.figure(figsize=(11, 8.5))
    fig2.text(0.06, 0.95, "hec-fq2-20261208 — fast degree-1 place enumeration over F_(p^2), paired A/B", fontsize=13, weight="bold")
    lines = [f"Sizes p = {sizes};  E0 all pairs OK: {S.get('e0_all_ok')}", ""]
    lines.append("H1 (lever fb1 / fb0, median ratios), d2 = decomposition + ± fold:")
    for P in sizes:
        h = S["H1"].get(f"d2@{P}")
        if not h:
            continue
        r = h["ratios"]
        lines.append(f"  p={P} (N~{h.get('N_bits')}b): total {r.get('total')}, seconds_total {r.get('seconds_total')}, "
                     f"S_8 {r.get('S_8')}, S_32 {r.get('S_32')}, fb_inv {r.get('fb_inv')}, fb_mul {r.get('fb_mul')}; "
                     f"improves={h['improves']} robust={h['robust']}")
    lines.append("")
    lines.append("H3 (distance to matched rho rhop, d2, total / model total):")
    for P in sizes:
        h = S["H3"].get(str(P))
        if not h:
            continue
        lines.append(f"  p={P} (N~{h.get('N_bits')}b): fb0 {h['fb0'].get('total/model')}, fb1 {h['fb1'].get('total/model')}")
    lines.append("")
    lines.append("The lever is a constant-factor saving on the degree-1 factor-base enumeration")
    lines.append("(Euler criterion + one sqrt replacing the ExtPoly root finder), identity-gated;")
    lines.append("it does not change the index-calculus exponent. [pcc:unverified]")
    fig2.text(0.06, 0.88, "\n".join(lines), fontsize=9, family="monospace", va="top")
    pdf.savefig(fig2)
    plt.close(fig2)
print(f"wrote {SVG} and {PDF}")
