#!/usr/bin/env python3
"""Render compact publication-grade REPORT.svg and REPORT.pdf (< 64 KiB each) for Wave 78D."""
import json
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def main() -> None:
    study_dir = Path(__file__).resolve().parent
    repo_root = study_dir.parent.parent
    res_path = repo_root / "benchmarks" / "20261225-prime-tate-curve-tropical-valuation" / "results.json"
    d = json.loads(res_path.read_text())

    p1a = d["panel1a_cusp"]
    p1b = d["panel1b_node"]
    p2 = d["panel2_tate"]
    p3 = d["panel3_cold_fp"]

    plt.rcParams.update({
        "font.size": 8.5,
        "axes.titlesize": 9.5,
        "axes.labelsize": 8.5,
        "xtick.labelsize": 7.8,
        "ytick.labelsize": 7.8,
        "legend.fontsize": 7.3,
        "svg.fonttype": "none",
    })

    fig, axes = plt.subplots(2, 2, figsize=(10.2, 6.8), dpi=120)
    fig.suptitle(
        "Wave 78D: Singular Cubics & ell-Adic Tate Curves vs Cold Prime-Order E(F_p) Tropical Collapse [pcc:unverified]",
        fontsize=10.5,
        fontweight="bold",
        y=0.98,
    )

    # Panel (a): Live DLP Scaling Trichotomy (log2 ops30 vs log2 group order)
    ax = axes[0, 0]
    def grp_mean(rows, xkey, ykey, filt=None):
        buckets = defaultdict(list)
        for r in rows:
            if filt and not filt(r):
                continue
            buckets[r["bits"]].append((np.log2(r[xkey]), np.log2(r[ykey])))
        xs, ys = [], []
        for b in sorted(buckets):
            xs.append(np.mean([t[0] for t in buckets[b]]))
            ys.append(np.mean([t[1] for t in buckets[b]]))
        return np.array(xs), np.array(ys)

    xc, yc = grp_mean(p1a["rows"], "p", "o1_mean_ops30")
    xn, yn = grp_mean(p1b["rows"], "ell", "ic_mean_ops30")
    xr, yr = grp_mean(p3["rows"], "order", "rho_mean_ops30", lambda r: r["e2e_tested"])
    xs3, ys3 = grp_mean(p3["rows"], "order", "s3_ic_mean_ops30", lambda r: r["e2e_tested"])

    ax.plot(xc, yc, "o-", color="#1b9e77", lw=1.8, ms=4.5,
            label=f"E_cusp O(1) (slope={p1a['o1_ols']['slope']:.3f})")
    ax.plot(xn, yn, "s-", color="#2b8cbe", lw=1.8, ms=4.5,
            label=f"E_node F_p* IC (slope={p1b['ic_ols']['slope']:.3f})")
    ax.plot(xr, yr, "^-", color="#d95f02", lw=1.8, ms=5.0,
            label=f"Cold E(F_p) <-1>-rho (slope={p3['rho_ols']['slope']:.3f})")
    ax.plot(xs3, ys3, "D-", color="#e7298a", lw=1.8, ms=4.5,
            label=f"Cold E(F_p) trop(S3) IC (slope={p3['s3_ic_ols']['slope']:.3f})")
    ax.set_title("(a) Live E2E DLP Scaling Trichotomy (100% Verified)")
    ax.set_xlabel("log2(group order)")
    ax.set_ylabel("log2(mean ops30)")
    ax.grid(True, ls=":", alpha=0.5)
    ax.legend(loc="upper left", frameon=True, framealpha=0.9)

    # Panel (b): Speedup / Slowdown vs Matched W=16 Pollard Rho (log scale)
    ax = axes[0, 1]
    def grp_ratio(rows, key, filt=None, invert=False):
        buckets = defaultdict(list)
        for r in rows:
            if filt and not filt(r):
                continue
            v = r[key]
            buckets[r["bits"]].append(1.0 / v if invert else v)
        bs = sorted(buckets)
        return np.array(bs), np.array([np.mean(buckets[b]) for b in bs])

    bc, sc = grp_ratio(p1a["rows"], "ops_speedup")
    bn, sn = grp_ratio(p1b["rows"], "ops_speedup")
    b3, s3 = grp_ratio(p3["rows"], "s3_ic_over_rho_ops", lambda r: r["e2e_tested"], invert=True)

    ax.axhline(1.0, color="#444444", ls="--", lw=1.1, label="Matched Pollard rho = 1.0x")
    ax.semilogy(bc, sc, "o-", color="#1b9e77", lw=1.8, ms=4.5, label="E_cusp O(1) vs E_cusp rho")
    ax.semilogy(bn, sn, "s-", color="#2b8cbe", lw=1.8, ms=4.5, label="E_node F_p* IC vs E_node rho")
    ax.semilogy(b3, s3, "D-", color="#e7298a", lw=1.8, ms=4.5, label="Cold trop(S3) IC vs <-1>-rho (<1x = loss)")
    ax.set_title("(b) Ops30 Speedup (>1x Win) vs Matched W=16 Rho")
    ax.set_xlabel("Field bit length")
    ax.set_ylabel("rho_ops30 / solver_ops30 (log scale)")
    ax.grid(True, which="major", ls=":", alpha=0.45)
    ax.minorticks_off()
    ax.legend(loc="center right", frameon=True, framealpha=0.9)

    # Panel (c): Positive Control B (Tate E_q) vs Cold E(F_p) Bad-Prime CRT Decoupling
    ax = axes[1, 0]
    cats = [
        "Tate E_q\nEq / Hom\n(320/480)",
        "Tate E_q\nO(1) k mod n\n(320/320)",
        "Cold E(F_p)\nGood Red.\n(32/32)",
        "Cold Canon\nAUC (LSB)\n(10,240)",
        "Cold CRT\nAUC (LSB)\n(10,240)",
    ]
    vals = [
        p2["total_hom_exact"] / p2["total_hom_checked"],
        p2["total_dlp_mod_n_exact"] / p2["total_dlp_checked"],
        p3["good_reduction_count"] / p3["total_curves"],
        p3["canon_auc_lsb"],
        p3["crt_auc_lsb"],
    ]
    colors = ["#1b9e77", "#1b9e77", "#7570b3", "#d95f02", "#d95f02"]
    bars = ax.bar(range(len(cats)), vals, color=colors, width=0.58, edgecolor="#222222", lw=0.6)
    ax.axhline(0.5, color="#555555", ls="--", lw=1.0, label="Random chance (AUC = 0.50)")
    for b_bar, v in zip(bars, vals):
        ax.text(b_bar.get_x() + b_bar.get_width() / 2.0, v + 0.025, f"{v:.4f}",
                ha="center", va="bottom", fontsize=7.5, fontweight="bold")
    ax.set_ylim(0.0, 1.15)
    ax.set_xticks(range(len(cats)))
    ax.set_xticklabels(cats, fontsize=7.2)
    ax.set_ylabel("Exact rate / ROC AUC")
    ax.set_title("(c) Tate E_q O(1) Leakage vs Bad-Prime CRT Decoupling")
    ax.grid(True, axis="y", ls=":", alpha=0.45)
    ax.legend(loc="lower right", frameon=True, framealpha=0.9)

    # Panel (d): CRT MI_bc & Z-scores + trop(S_3) Zero-Pruning & Lean 4 Summary
    ax = axes[1, 1]
    z_labels = [
        "Canon\nmod n |Z|",
        "Canon\nLSB |Z|",
        "CRT lift\nmod n |Z|",
        "CRT lift\nLSB |Z|",
        "trop(S3)\npruned %",
    ]
    z_vals = [
        p3["canon_max_z_mod_n"],
        p3["canon_max_z_lsb"],
        p3["crt_max_z_mod_n"],
        p3["crt_max_z_lsb"],
        100.0 * p3["total_trop_pruned"] / max(1, p3["total_trop_triples"]),
    ]
    z_colors = ["#2b8cbe", "#2b8cbe", "#7570b3", "#7570b3", "#e7298a"]
    bars2 = ax.bar(range(len(z_labels)), z_vals, color=z_colors, width=0.55, edgecolor="#222222", lw=0.6)
    ax.axhline(2.0, color="#b2182b", ls="--", lw=1.0, label="|Z| = 2.0 null threshold")
    for b_bar, v in zip(bars2, z_vals):
        ax.text(b_bar.get_x() + b_bar.get_width() / 2.0, v + 0.08, f"{v:.2f}",
                ha="center", va="bottom", fontsize=7.5, fontweight="bold")
    ax.set_ylim(0.0, 2.45)
    ax.set_xticks(range(len(z_labels)))
    ax.set_xticklabels(z_labels, fontsize=7.5)
    ax.set_ylabel("Standardized |Z| / Pruned %")
    ax.set_title("(d) Bad-Prime CRT Null |Z| & trop(S3) 0% Pruning")
    ax.grid(True, axis="y", ls=":", alpha=0.45)
    ax.text(
        0.97, 0.88,
        "MI_bc = 0.0000 bits (all 4)\ntrop(S3): 12,800/12,800 at (0,0,0)\nmin tied terms = 13 (>=6)\nLean 4: 96 thms, 0 sorry",
        transform=ax.transAxes, ha="right", va="top", fontsize=7.0,
        bbox={"boxstyle": "round,pad=0.35", "facecolor": "#f7f7f7", "edgecolor": "#999999"},
    )
    ax.legend(loc="upper left", frameon=True, framealpha=0.9)

    import re
    fig.tight_layout(rect=[0.0, 0.01, 1.0, 0.95])
    svg_path = study_dir / "REPORT.svg"
    pdf_path = study_dir / "REPORT.pdf"
    fig.savefig(svg_path, format="svg", metadata={"Date": None, "Creator": None})
    fig.savefig(pdf_path, format="pdf", metadata={"CreationDate": None})
    plt.close(fig)
    # Compact SVG whitespace, redundant id attrs, and decimal precision so REPORT.svg < 64 KiB
    svg_txt = svg_path.read_text()
    svg_txt = re.sub(r"<!--.*?-->", "", svg_txt, flags=re.S)
    svg_txt = re.sub(r"<metadata>.*?</metadata>", "", svg_txt, flags=re.S)
    svg_txt = re.sub(r"(\d+\.\d)\d+", r"\1", svg_txt)
    svg_txt = re.sub(r'\s+id="(?:matplotlib\.axis|xtick|ytick|line2d|patch|text)[^"]*"', "", svg_txt)
    svg_txt = re.sub(r"[ \t]+\n", "\n", svg_txt)
    svg_txt = re.sub(r"\n[ \t]+", "\n", svg_txt)
    svg_txt = re.sub(r"\n+", "\n", svg_txt)
    svg_path.write_text(svg_txt)
    print(f"Wrote {svg_path.name} ({svg_path.stat().st_size} B) and {pdf_path.name} ({pdf_path.stat().st_size} B)")


if __name__ == "__main__":
    main()
