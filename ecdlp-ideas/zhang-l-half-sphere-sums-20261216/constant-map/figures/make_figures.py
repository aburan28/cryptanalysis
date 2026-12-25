#!/usr/bin/env python3
"""Figures for the constant map of Zhang's L[1/2] sphere-sum ECDLP algorithm.

Layout only: every number plotted is read from `tables.tsv`, which is emitted
by the tested Rust tool
`cryptanalysis/suite/src/cryptanalysis/zhang_constant.rs` through
`cargo run --release --example zhang_constant_table -- --tsv`.
This script computes no cost and no constant of its own
(AGENTS.md, "Implementation language: no Python"; research-visuals skill,
"Python here only lays out what was recorded").

Usage: python3 make_figures.py tables.tsv
"""
import sys
import math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch


def read_blocks(path):
    sizes, levers, grid, required = [], [], [], []
    for line in open(path, encoding="utf-8"):
        line = line.rstrip("\n")
        if not line or line.startswith("#"):
            continue
        f = line.split("\t")
        if f[0] == "size":
            sizes.append((int(f[1]), float(f[3]), float(f[4]), float(f[5]), float(f[6])))
        elif f[0] == "lever":
            levers.append(dict(id=f[1], e_outer=float(f[2]), e_local=float(f[3]),
                               nu=float(f[4]), kappa=float(f[5]), rho=float(f[6]),
                               alpha=float(f[7]), c=float(f[8]),
                               xover_asym=int(f[9]), xover_int=int(f[10]),
                               xover_tuned=int(f[11]), status=f[12],
                               what=f[13], source=f[14]))
        elif f[0] == "grid":
            grid.append((float(f[1]), float(f[2]), float(f[3]), int(f[4])))
        elif f[0] == "required":
            required.append((int(f[1]), float(f[2])))
    return sizes, levers, grid, required


def fig_cost(sizes, levers, grid, required, out):
    # Plot every 4th recorded size: the curves are smooth and the SVG stays small.
    sizes = [s for s in sizes if s[0] % 4 == 0]
    bits = np.array([s[0] for s in sizes])
    rho = np.array([s[1] for s in sizes])
    t_int = np.array([s[2] for s in sizes])
    t_asym = np.array([s[3] for s in sizes])
    t_tuned = np.array([s[4] for s in sizes])
    xn = t_asym / math.sqrt(12.0)          # recorded c * X_n divided by the recorded c

    fig, (ax, bx) = plt.subplots(1, 2, figsize=(13.2, 5.4))

    ax.plot(bits, rho, "k--", lw=2, label=r"matched Pollard $\rho$: $\sqrt{\pi N/4}$ group ops")
    ax.plot(bits, t_int, color="#b2182b", lw=2,
            label=r"preprint, integer rule (4.1)+(10.5), $D^*=1$")
    ax.plot(bits, t_tuned, color="#b2182b", lw=1.6, ls="--",
            label=r"preprint, searched integer parameters")
    ax.plot(bits, t_asym, color="#b2182b", lw=1.4, ls=":",
            label=r"preprint, asymptotic $\sqrt{12}\,X_n$")
    ax.plot(bits, math.sqrt(6.0) * xn, color="#1b7837", lw=2.2,
            label=r"the goal: $c=\sqrt{6}=2.449$")

    seen, palette = {}, ["#2166ac", "#4393c3", "#762a83", "#e08214", "#8c510a", "#35978f"]
    for lev in levers:
        key = round(lev["c"], 6)
        if key in seen or lev["id"] == "paper" or lev["status"] == "RuledOut" \
                or abs(lev["c"] - math.sqrt(12.0)) < 1e-9:
            continue
        seen[key] = lev
    for i, (key, lev) in enumerate(sorted(seen.items(), reverse=True)):
        col = palette[i % len(palette)]
        coincides = " (exactly the goal)" if abs(lev["c"] - math.sqrt(6.0)) < 1e-5 else ""
        ax.plot(bits, lev["c"] * xn, color=col, lw=1.6, ls="-" if not coincides else (0, (6, 3)),
                label=f"{lev['id']}: $c={lev['c']:.3f}${coincides}")
        if 0 < lev["xover_asym"] <= bits.max():
            b = lev["xover_asym"]
            j = int(np.argmin(np.abs(bits - b)))          # nearest plotted size
            ax.plot([bits[j]], [lev["c"] * xn[j]], "o", color=col, ms=5)
            dy = -12 if i % 2 == 0 else 7
            ax.annotate(f"{b}", (bits[j], lev["c"] * xn[j]),
                        textcoords="offset points", xytext=(5, dy), fontsize=7.2, color=col,
                        bbox=dict(fc="white", alpha=0.75, ec="none", pad=0.8))
    for b, lab in ((131, "ECC2K-130 /\nCerticom 131"), (256, "P-256")):
        ax.axvline(b, color="0.75", lw=0.9, ls="-.")
        ax.annotate(lab, (b, 505), fontsize=7.5, color="0.35", rotation=90,
                    ha="right", va="top")
    ax.set_xlabel("field size (bits)")
    ax.set_ylabel(r"$\log_2$ (elementary operations), $D^*=1$")
    ax.set_title("(a) cost against matched rho, by time constant")
    ax.set_xlim(16, 1024)
    ax.set_ylim(0, 520)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.2, loc="upper center", bbox_to_anchor=(0.5, -0.19),
              ncol=2, framealpha=0.95, borderaxespad=0.0)

    e_vals = sorted({g[0] for g in grid})
    r_vals = sorted({g[1] for g in grid})
    cmat = np.full((len(e_vals), len(r_vals)), np.nan)
    eidx = {v: i for i, v in enumerate(e_vals)}
    ridx = {v: i for i, v in enumerate(r_vals)}
    for e, r, c, _ in grid:
        cmat[eidx[e], ridx[r]] = c
    req = dict(required)
    im = bx.pcolormesh(np.array(r_vals), np.array(e_vals), cmat, cmap="viridis",
                       shading="nearest", vmin=0.5, vmax=6.0, rasterized=True)
    cs = bx.contour(np.array(r_vals), np.array(e_vals), cmat,
                    levels=[req[131], math.sqrt(6.0), req[256], math.sqrt(12.0)],
                    colors=["#ffffff", "#66ff99", "#ffd92f", "#b2182b"],
                    linewidths=[1.6, 2.6, 1.6, 2.2])
    bx.clabel(cs, fmt={req[131]: f"rho at 131 bits ({req[131]:.3f})",
                       math.sqrt(6.0): r"GOAL $\sqrt{6}$",
                       req[256]: f"rho at 256 bits ({req[256]:.3f})",
                       math.sqrt(12.0): r"preprint $\sqrt{12}$"},
              fontsize=7, inline_spacing=4,
              manual=[(6.9, 7.8), (5.6, 8.4), (4.0, 7.85), (2.9, 8.7)])
    # One marker per distinct (rho, e_local); levers that share a point share a
    # label, which is itself the point of section 4 (the bookkeeping levers do
    # not move c, so they sit exactly on the paper's cell).
    groups = {}
    for lev in levers:
        if lev["status"] == "RuledOut":
            continue
        groups.setdefault((lev["rho"], lev["e_local"]), []).append(lev)
    ordered = sorted(groups.items(), key=lambda kv: -kv[1][0]["c"])
    key_lines = []
    for k, (pt, group) in enumerate(ordered, start=1):
        bx.plot([pt[0]], [pt[1]], "o", ms=7, mfc="none", mec="w", mew=1.6)
        bx.annotate(str(k), pt, textcoords="offset points", xytext=(8, 4),
                    ha="left", va="bottom", fontsize=8.5, color="w",
                    fontweight="bold",
                    bbox=dict(fc="black", alpha=0.5, ec="none", pad=1.2))
        key_lines.append(f"{k}  {' = '.join(l['id'] for l in group)}"
                         f"   (c = {group[0]['c']:.3f})")
    bx.text(0.985, 0.025, "\n".join(key_lines), transform=bx.transAxes,
            ha="right", va="bottom", fontsize=6.9, color="w", linespacing=1.45,
            bbox=dict(fc="black", alpha=0.55, ec="none", pad=3.0))
    fig.colorbar(im, ax=bx, label=r"time constant $c$ ($\log_2 T \sim c\,X_n$)")
    bx.set_xlabel(r"$\rho = \kappa\nu$   (per-tuple local cost $n^{d/\nu}$, packing $\log_2 Y = n/(\kappa d)$)")
    bx.set_ylabel(r"$e_{\mathrm{local}}$   (exponent of $Y$ in the local term)")
    bx.set_title(r"(b) $c$ over the two exponents that move it ($e_{\mathrm{outer}}=10$)")
    fig.suptitle("Zhang L[1/2] sphere-sum ECDLP: the time constant and the two stage exponents that set it "
                 "[pcc:unverified]", fontsize=10.5)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(out, format="svg", dpi=160)
    fig.savefig(out.replace(".svg", ".png"), format="png", dpi=150)
    plt.close(fig)


def fig_structure(levers, out):
    fig, ax = plt.subplots(figsize=(12.6, 5.6))
    ax.set_xlim(0, 100)
    ax.set_ylim(-5, 56)
    ax.axis("off")
    paper = next(l for l in levers if l["id"] == "paper")

    def box(x, y, w, h, title, body, fc, ec):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.6",
                                    fc=fc, ec=ec, lw=1.5))
        ax.text(x + w / 2, y + h - 2.6, title, ha="center", va="top",
                fontsize=9.5, fontweight="bold")
        ax.text(x + w / 2, y + h - 7.0, body, ha="center", va="top", fontsize=8.0)

    def arrow(x1, y1, x2, y2):
        ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>",
                                     mutation_scale=13, color="0.35", lw=1.2))

    ax.text(50, 54.5, "Schedule (10.4) and the one-tape interface (10.3): which exponent each stage sets",
            ha="center", fontsize=11, fontweight="bold")

    box(1.5, 33, 22, 16, r"$G \leq D^* Y^8$",
        "outer record operations\nLemma 10.1, from $D^*K^4$\nwith $K \\leq D^*Y^2$ (5.2)\noption: fast-series",
        "#dbe9f6", "#2166ac")
    box(26, 33, 19, 16, r"$S \leq D^* Y^2$",
        "live bits the single\nhead must traverse\nLemma 10.4\noption: ram-or-multitape",
        "#dbe9f6", "#2166ac")
    box(54, 33, 19, 16, r"$N_0 \leq D^* Y^2$",
        "interpolation nodes\n(7.4) with $K \\geq 4Y^2$ (5.2)\noption: linear-degree-weight\n(in tension with 5.2)",
        "#fde0dd", "#b2182b")
    box(76, 33, 22, 16, r"$D^* Y^4$ tuples $\times\ D^* n^{d/2}$",
        "Prop. 8.1: $(B^2)^{2g}$ tuples\nshort-weight-tables KILLED (ZS-1a)\noptions: fewer-levels, tuple-pruning\n(10.2): $(1{+}X_n)^d$ -> smooth-cutoffs",
        "#fde0dd", "#b2182b")

    box(8, 15, 30, 12, r"first term: $Y^{8} \cdot Y^{2} = Y^{10}$",
        "bookkeeping; $e_{\\mathrm{outer}} = 10$", "#eef5fb", "#2166ac")
    box(58, 15, 34, 12, r"second term: $Y^{2} \cdot Y^{4} \cdot n^{d/2} = Y^{6} n^{d/2}$",
        "the sextic; $e_{\\mathrm{local}} = 6$, $\\nu = 2$", "#fff0f0", "#b2182b")

    arrow(12, 33, 18, 27.6)
    arrow(35, 33, 28, 27.6)
    arrow(63, 33, 70, 27.6)
    arrow(87, 33, 80, 27.6)
    arrow(23, 15, 35, 10.6)
    arrow(75, 15, 63, 10.6)

    box(34, 2, 32, 8.5,
        r"$\log_2 T / X_n \to \max(10/\alpha,\ 6/\alpha + \alpha/2)$",
        rf"minimised at $\alpha = \sqrt{{12}}$: $c = {paper['c']:.4f}$", "#f2f2f2", "0.3")

    ax.text(20, 13.4, "SLACK: $10 \\leq 2\\cdot 6$, so at the optimum this\n"
                      "branch is $10/\\sqrt{12} = 2.887 < \\sqrt{12}$.\n"
                      "Any reduction of it alone changes $c$ by nothing;\n"
                      "it could even grow to $Y^{12}$ for free.",
            ha="center", va="top", fontsize=8.2, color="#2166ac",
            bbox=dict(fc="white", ec="#2166ac", lw=0.9, boxstyle="round,pad=0.4"))
    ax.text(80, 13.4, "BINDING: this term alone gives\n"
                      "$\\min_\\alpha (6/\\alpha + \\alpha/2) = 2\\sqrt{6/2} = \\sqrt{12}$.\n"
                      "Only $e_{\\mathrm{local}}$ and $\\nu$ move $c$; reaching\n"
                      "$c < \\sqrt{6}$ needs smooth-cutoffs + one more.",
            ha="center", va="top", fontsize=8.2, color="#b2182b",
            bbox=dict(fc="white", ec="#b2182b", lw=0.9, boxstyle="round,pad=0.4"))
    ax.text(50, -3.4, "Derived from the preprint's own cost model; no measurement, no curve. [pcc:unverified]",
            ha="center", fontsize=7.8, color="0.3")
    fig.tight_layout()
    fig.savefig(out, format="svg")
    fig.savefig(out.replace(".svg", ".png"), format="png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    src = sys.argv[1] if len(sys.argv) > 1 else "tables.tsv"
    sizes, levers, grid, required = read_blocks(src)
    fig_cost(sizes, levers, grid, required, "constant-vs-size.svg")
    fig_structure(levers, "schedule-structure.svg")
    print(f"wrote constant-vs-size.svg and schedule-structure.svg from {src} "
          f"({len(sizes)} size rows, {len(levers)} levers, {len(grid)} grid cells)")
