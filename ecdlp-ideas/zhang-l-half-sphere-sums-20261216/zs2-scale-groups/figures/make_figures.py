#!/usr/bin/env python3
"""Figures for ZS-2: does the scale-group product of Zhang's (9.3) concentrate?

Layout only: every number plotted is read from `results.jsonl`, which is emitted
by the tested Rust instrument
`cryptanalysis/suite/src/cryptanalysis/zhang_scale_groups.rs` through
`cargo run --release --example zhang_scale_groups_run -- --jsonl`.
This script computes no concentration and no exponent of its own; the fitted
`gamma` values it plots are the ones the Rust runner printed into `tables.raw`
and are passed in on the command line by `build.sh`.

Usage: python3 make_figures.py results.jsonl gammas.tsv
"""
import sys
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def read(path):
    rows = [json.loads(line) for line in open(path, encoding="utf-8")]
    return (
        [r for r in rows if r["record"] == "cell"],
        [r for r in rows if r["record"] == "shell"],
        [r for r in rows if r["record"] == "cellb"],
    )


def read_gammas(path):
    out = []
    for line in open(path, encoding="utf-8"):
        f = line.rstrip("\n").split("\t")
        if len(f) == 5 and f[0] != "family":
            out.append(dict(family=f[0], d=int(f[1]), control=f[2] == "control",
                            gamma=float(f[3]), r2=float(f[4])))
    return out


def main(src, gsrc, out="zs2-concentration.svg"):
    cells, shells, cellsb = read(src)
    gammas = read_gammas(gsrc)
    fig, (ax, bx, cx) = plt.subplots(1, 3, figsize=(14.6, 4.6))

    # (a) needed fraction against J, telescope and control, eps = 2^-20.
    cols = {1: "#2166ac", 2: "#762a83", 3: "#b2182b"}
    for d in (1, 2, 3):
        for control, style, lab in ((False, "-o", "telescope (9.2)"),
                                    (True, "--s", "equal-mass control")):
            pts = {}
            for c in cells:
                if c["d"] == d and c["control"] == control and c["eps"] == "2^-20":
                    pts.setdefault(c["J"], []).append(c["needed_oracle"] / c["groups"])
            js = sorted(pts)
            ys = [float(np.mean(pts[j])) for j in js]
            ax.plot(js, ys, style, color=cols[d], ms=4.5, lw=1.6,
                    alpha=1.0 if not control else 0.55,
                    label=f"d = {d}, {lab}")
    ax.set_xlabel("$J$  (scales per interval, $J=\\lceil\\log_2 2A_0L\\rceil$)")
    ax.set_ylabel("fraction of the $(1+2J)^d$ groups the\nerror budget needs  ($\\varepsilon=2^{-20}$)")
    ax.set_title("(a) an oracle still needs most groups")
    ax.set_ylim(0, 1.08)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=6.6, loc="lower right", ncol=1, framealpha=0.95)

    # (b) shell profile at d = 3, L = 16.
    for control, col, lab in ((False, "#b2182b", "telescope (9.2)"),
                              (True, "#4393c3", "equal-mass control")):
        pts = [(s["shell"], s["max_abs"]) for s in shells if s["control"] == control]
        pts.sort()
        bx.semilogy([p[0] for p in pts], [max(p[1], 1e-24) for p in pts], "-o",
                    color=col, ms=3.5, lw=1.6, label=f"max $|C_g|$, {lab}")
    counts = [(s["shell"], s["count"]) for s in shells if not s["control"]]
    counts.sort()
    bx2 = bx.twinx()
    bx2.bar([p[0] for p in counts], [p[1] for p in counts], color="0.82", zorder=0, width=0.8)
    bx2.set_ylabel("groups in the shell", color="0.45")
    bx2.tick_params(axis="y", colors="0.45")
    bx2.set_zorder(0)
    bx.set_zorder(1)
    bx.patch.set_visible(False)
    a_star = [c["simplex_a"] for c in cells
              if c["d"] == 3 and c["L"] == 16 and not c["control"]
              and c["eps"] == "2^-20" and c["instance"] == 0]
    if a_star:
        bx.axvline(a_star[0], color="#1b7837", lw=2.0, ls="-.")
        bx.annotate(f"simplex radius the\nbudget needs: $A={a_star[0]}$",
                    (a_star[0], 1e-14), fontsize=7, color="#1b7837",
                    ha="right", va="bottom", rotation=90)
    bx.set_xlabel(r"shell $m=\sum_i j_i$  (scale-index sum of the group)")
    bx.set_ylabel(r"$\max\{|C_g| : \sum_i j_i = m\}$")
    bx.set_title("(b) the mass decays, the group count grows faster")
    bx.grid(alpha=0.25)
    bx.legend(fontsize=7, loc="lower left", framealpha=0.95)

    # (c) the verdict: fitted gamma against d, with H0 and H1.
    ds = np.linspace(0.8, 5.2, 50)
    cx.plot(ds, ds, color="#b2182b", lw=2.0, label=r"H0, the preprint's bound: $\gamma=d$")
    cx.plot(ds, 0.9 * ds, color="#b2182b", lw=1.1, ls=":",
            label=r"selecting every group over this $J$ range: $0.9\,d$")
    cx.plot(ds, ds / 2, color="#1b7837", lw=2.4,
            label=r"H1, what $c=\sqrt{6}$ needs: $\gamma\leq d/2$")
    marks = {("s=d", False): ("o", "#2166ac", "telescope, $s=d$"),
             ("s=d", True): ("s", "#9ecae1", "equal-mass control, $s=d$"),
             ("s=2", False): ("^", "#542788", "telescope, correlated $s=2$ (control void)"),
             ("s=2", True): ("v", "#b2abd2", "equal-mass control, $s=2$ (fails \u00a74)")}
    for key, (mk, col, lab) in marks.items():
        pts = [(g["d"], g["gamma"]) for g in gammas
               if g["family"] == key[0] and g["control"] == key[1]]
        if pts:
            cx.plot([p[0] for p in pts], [p[1] for p in pts], mk, color=col, ms=8,
                    mec="k", mew=0.6, ls="none", label=lab)
    cx.set_xlabel("$d$  (interval restrictions)")
    cx.set_ylabel(r"fitted $\gamma$ in  needed groups $\sim J^{\gamma}$")
    cx.set_title(r"(c) the verdict: $\gamma \approx d$, not $d/2$")
    cx.grid(alpha=0.25)
    cx.set_xlim(0.8, 5.2)
    cx.set_ylim(0.4, 6.8)
    cx.legend(fontsize=6.4, loc="upper left", framealpha=0.95)

    fig.suptitle("ZS-2: the $n^{d/2}$ factor of Zhang's (10.2) is the scale-group product of (9.3), "
                 "and it does not collapse  [pcc:unverified]", fontsize=10.5)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(out, format="svg", dpi=160)
    fig.savefig(out.replace(".svg", ".png"), format="png", dpi=150)
    plt.close(fig)
    print(f"wrote {out} from {src} ({len(cells)} s=d cells, {len(cellsb)} correlated cells, "
          f"{len(shells)} shell rows, {len(gammas)} fitted exponents)")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "../results.jsonl",
         sys.argv[2] if len(sys.argv) > 2 else "../gammas.tsv")
