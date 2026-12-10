#!/usr/bin/env python3
"""Render the one-page PDF report for the prime-MITM setup wall-time record.
Run with a python that has matplotlib (e.g. the repo's sage env)."""
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

OUT = sys.argv[1] if len(sys.argv) > 1 else "report.pdf"

# Size-scaling of the baseline setup build (setup gae = deterministic model).
sizes = [64, 128, 256, 512]
gae = [4160, 16512, 65792, 262656]
setup_ns_med = [102730, 454791, 2027802, 9515997]
ns_per_gae = [n / g for n, g in zip(setup_ns_med, gae)]

with PdfPages(OUT) as pdf:
    fig = plt.figure(figsize=(8.27, 11.69))  # A4 portrait
    fig.suptitle("Prime-field MITM index-calculus: pair-table setup wall time",
                 fontsize=13, y=0.985)

    ax0 = fig.add_axes([0.08, 0.70, 0.84, 0.21])
    ax0.axis("off")
    txt = (
        "Instance: ca-icx run secp256k1 --bits 20 "
        "--factor-base prime-abscissa:size=256 --oracle mitm --rho-runs 0 "
        "--seed 20260922\n"
        "Metric: decomposition.setup.wall_ns (the Montgomery-batch pair-table "
        "build; ~87% of wall).\n"
        "Invariant: the integer-count fingerprint (every non-wall int leaf of "
        "result.reports) stays\nbyte-identical and verified=true. Only wall "
        "fields may move.\n\n"
        "RESULT (null): H1 removed the per-pair temporary round-trip in "
        "flush_pairs (compute\n-> Vec<Option<u64>>+witness Vec -> "
        "insert_abscissae) in favour of a matched-once direct\ninsert. "
        "Interleaved A/B (40x20, alternating arms): min ratio tuned/baseline "
        "1.009-1.014,\nmedian ~1.005 -- neutral, inside the ~3% noise floor; "
        "fingerprint byte-identical\n(34e44f9b61d5778f). Rejected. The build is "
        "already near-optimal (batched inversion,\ntight single-word REDC, "
        "exactly-sized map, hoisted enum branch). Engine left unchanged."
    )
    ax0.text(0.0, 1.0, txt, va="top", ha="left", fontsize=9, family="monospace")

    # Scaling: setup_ns vs gae (log-log) -> ~linear in pair count.
    ax1 = fig.add_axes([0.10, 0.40, 0.80, 0.24])
    ax1.loglog(gae, setup_ns_med, "o-", color="#2b6cb0")
    for g, n, s in zip(gae, setup_ns_med, sizes):
        ax1.annotate(f"size={s}", (g, n), textcoords="offset points",
                     xytext=(6, -10), fontsize=8)
    ax1.set_xlabel("setup gae (deterministic cost model)")
    ax1.set_ylabel("setup_ns (median)")
    ax1.set_title("Setup wall scales with the pair count (~a^2)", fontsize=10)
    ax1.grid(True, which="both", alpha=0.3)

    # Per-pair cost rising with size (cache footprint of the pair map).
    ax2 = fig.add_axes([0.10, 0.09, 0.80, 0.22])
    ax2.plot(sizes, ns_per_gae, "s-", color="#c05621")
    ax2.set_xlabel("factor-base size (abscissae)")
    ax2.set_ylabel("ns per gae-unit")
    ax2.set_title("Per-pair wall rises with size (map cache pressure)",
                  fontsize=10)
    ax2.grid(True, alpha=0.3)

    pdf.savefig(fig)
    plt.close(fig)
print("wrote", OUT)
