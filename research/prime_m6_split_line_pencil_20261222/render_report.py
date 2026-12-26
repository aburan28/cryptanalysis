#!/usr/bin/env python3
"""Render exact frozen screen and controls; never rerun candidate trials."""
from __future__ import annotations

import csv
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent


def main():
    selection = json.loads((HERE / "selection.json").read_text())["selection"]
    panels = [json.loads((HERE / f"candidate-{phase}.json").read_text())
              for phase in ("dev", "holdout")]
    candidate = {x["p"]: x for panel in panels for x in panel["curves"]}
    controls = json.loads((HERE / "controls.json").read_text())
    audit = {x["p"]: x for x in json.loads((HERE / "audit.json").read_text())}
    out = []
    for selected in selection:
        p = selected["p"]
        row = candidate[p]
        c = [x for x in controls if x["p"] == p]
        assert len(c) == 4 and audit[p]["probes"] == 1024
        s, u = row["arms"]["structured"], row["arms"]["random"]
        source_trial = s["mean_source_ops"] + s["mean_query_ops"]
        root_free = sum(s["table_ops"].values()) + source_trial / s["p_rel"]
        out.append({
            "p": p, "r": row["r"], "N": row["N"], "K": row["K"],
            "curve_candidates": row["curve_selection_candidates"],
            "line_rejections": row["line_rejections"],
            "structured_T": s["T"], "random_T": u["T"],
            "structured_S": s["S"], "random_S": u["S"],
            "structured_p_rel": s["p_rel"], "random_p_rel": u["p_rel"],
            "structured_hits": s["hits"], "random_hits": u["hits"],
            "structured_known_rank": s["known_row_rank"],
            "structured_native_rank": s["native_augmented_rank"],
            "random_native_rank": u["native_augmented_rank"],
            "columns": s["columns"],
            "structured_base_fp_ops": sum(s["base_ops"].values()),
            "structured_table_fp_ops": sum(s["table_ops"].values()),
            "random_base_fp_ops": sum(u["base_ops"].values()),
            "random_table_fp_ops": sum(u["table_ops"].values()),
            "mean_source_fp_ops": s["mean_source_ops"],
            "structured_mean_query_fp_ops": s["mean_query_ops"],
            "random_mean_query_fp_ops": u["mean_query_ops"],
            "structured_mean_hash_lookups": s["mean_lookups"],
            "random_mean_hash_lookups": u["mean_lookups"],
            "structured_cold_one_row_fp_ops": s["optimistic_one_row_ops"],
            "random_cold_one_row_fp_ops": u["optimistic_one_row_ops"],
            "structured_root_free_one_row_fp_ops": root_free,
            "structured_cold_N_rows_fp_ops": s["optimistic_N_rows_ops"],
            "random_cold_N_rows_fp_ops": u["optimistic_N_rows_ops"],
            "sqrt_r": math.sqrt(row["r"]),
            "cold_bsgs_mean_fp_ops": sum(sum(x["bsgs"]["fp_ops"].values())
                                         for x in c) / 4,
            "cold_rho_mean_fp_ops": sum(sum(x["rho32"]["fp_ops"].values())
                                        for x in c) / 4,
            "selector_peak_rss_bytes": selected["peak_rss_bytes"],
            "screen_peak_rss_bytes": row["peak_rss_bytes"],
        })
    with (HERE / "summary.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(out[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(out)

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9,
                         "svg.hashsalt": "split-line-pencil-v1"})
    fig, ax = plt.subplots(figsize=(9.5, 5.8))
    x = range(len(out))
    ax.plot(x, [v["structured_cold_one_row_fp_ops"] for v in out],
            marker="o", linewidth=2.2, label="Split-line base, executed cold")
    ax.plot(x, [v["structured_root_free_one_row_fp_ops"] for v in out],
            marker="o", linestyle="--", linewidth=1.5,
            label="Split-line base, root table removed optimistically")
    ax.plot(x, [v["random_cold_one_row_fp_ops"] for v in out],
            marker="s", linewidth=1.5, label="Paired random base, executed cold")
    ax.plot(x, [v["cold_bsgs_mean_fp_ops"] for v in out],
            marker="D", linewidth=1.5, label="Cold BSGS, same Q")
    ax.plot(x, [v["cold_rho_mean_fp_ops"] for v in out],
            marker="^", linewidth=1.5, label="Cold rho, same Q")
    ax.plot(x, [v["sqrt_r"] for v in out],
            color="gray", linestyle=":", label="sqrt(r) scale")
    ax.set_yscale("log")
    ax.set_xticks(list(x), [str(v["p"]) for v in out])
    ax.set_xlabel("Field prime p (rightmost curve is untouched holdout)")
    ax.set_ylabel("Fp primitive operations, logarithmic scale")
    ax.set_title("Split-line fibers: certified triples, no cold six-sum gain")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(loc="upper left", fontsize=7.7)
    fig.text(0.08, 0.028,
             "Each rung: 4 natural Q, 256 masks each. One-row proxies omit sparse solve and target descent.",
             fontsize=8)
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    svg = HERE / "cost-comparison.svg"
    fig.savefig(svg)
    fig.savefig(HERE / "cost-comparison.pdf")
    plt.close(fig)
    svg.write_text("\n".join(line.rstrip() for line in svg.read_text().splitlines()) + "\n")
    print(json.dumps([{k: row[k] for k in (
        "p", "r", "N", "K", "structured_T", "structured_S", "random_S",
        "structured_cold_one_row_fp_ops", "cold_bsgs_mean_fp_ops",
        "cold_rho_mean_fp_ops")} for row in out]))


if __name__ == "__main__":
    main()
