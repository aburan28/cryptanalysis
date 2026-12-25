#!/usr/bin/env python3
"""Render recorded Rust rows only; no research arithmetic or resampling."""
from __future__ import annotations

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import landscape, letter
from reportlab.pdfgen import canvas


ROOT = Path(__file__).resolve().parent
with (ROOT / "raw.csv").open(newline="") as source:
    rows = list(csv.DictReader(source))

fig, ax = plt.subplots(figsize=(10.5, 4.1), layout="constrained")
fig.patch.set_facecolor("#fbfaf7")
ax.set_facecolor("#fbfaf7")
ys = list(range(len(rows)))
rho = [float(row["log2_sqrt_r"]) for row in rows]
floor = [float(row["log2_opt_fp_for_nplus1"]) for row in rows]
for y, left, right in zip(ys, rho, floor):
    ax.plot([left, right], [y, y], color="#9aa9ba", linewidth=2, zorder=1)
ax.scatter(rho, ys, s=90, color="#2563eb", marker="o", label="sqrt(r) scale", zorder=3)
ax.scatter(floor, ys, s=125, color="#c2410c", marker="D", label="optimistic list-decoder floor", zorder=3)
for y, left, right in zip(ys, rho, floor):
    ax.text(left + 2, y - 0.18, f"{left:.1f}", fontsize=9, color="#1d4ed8")
    ax.text(right - 2, y - 0.18, f"{right:.1f}", fontsize=9, color="#9a3412", ha="right")
ax.set_yticks(ys, [f"r={row['r']}, N={row['n_base']}" for row in rows])
ax.set_ylim(3.55, -0.75)
ax.set_xlim(0, 215)
ax.set_xticks([0, 40, 80, 120, 160, 200])
ax.grid(axis="x", color="#d8e1eb", linewidth=0.8)
ax.spines[["top", "right", "left"]].set_visible(False)
ax.set_xlabel("log₂ count (different units): orange Fp operations; blue sqrt(r) group steps", fontsize=9)
ax.set_title("Uniform received words miss the seven-zero codewords\nFour reused toy curves • record 20261222T0022Z-prime-m6-ag-list-decode-gate", loc="left", fontsize=11, pad=15)
fig.text(0.98, 0.97, "Blue: sqrt(r) group steps   Orange: Fp-operation lower bound", ha="right", fontsize=8, color="#475569")
fig.savefig(ROOT / "capture_gap.svg")
(ROOT / "capture_gap.svg").write_text(
    "\n".join(line.rstrip() for line in (ROOT / "capture_gap.svg").read_text().splitlines()) + "\n"
)
fig.savefig(ROOT / "capture_gap.png", dpi=150)
plt.close(fig)

pdf = canvas.Canvas(str(ROOT / "REPORT.pdf"), pagesize=landscape(letter))
pdf.setTitle("Elliptic-code list decoding of six-point relations")
navy = HexColor("#17202b")
pdf.setFillColor(navy)
pdf.setFont("Helvetica-Bold", 19)
pdf.drawString(36, 566, "Elliptic-code list decoding of six-point relations")
pdf.setFont("Helvetica", 10)
pdf.drawString(36, 548, "Scoped negative on four public prime-field toys • no cold ECDLP performance claim • [pcc:unverified]")
pdf.drawImage(str(ROOT / "capture_gap.png"), 42, 244, width=705, height=277, preserveAspectRatio=True, anchor="c")
pdf.setFont("Helvetica-Bold", 11)
pdf.drawString(36, 222, "Exact mechanism")
pdf.setFont("Helvetica", 9)
for index, line in enumerate([
    "C(F union {-R}, 7O) has dimension 7. A six-point relation gives a seven-zero codeword of weight n-7.",
    "The standard radius is n-ceil(sqrt(7n)); all four weights exceed it. Uniform words have capture",
    "probability at most C(N,6)(p-1) beta/r, where beta is the exact binomial match tail.",
    "The orange bound uses one Fp operation per trial; blue is a group-step scale, not a matched Fp cost.",
]):
    pdf.drawString(36, 205 - 14 * index, line)
pdf.setFont("Helvetica-Bold", 10)
pdf.drawString(36, 136, "Evidence")
pdf.setFont("Helvetica", 8)
for index, line in enumerate([
    "Protocol and unit amendment: research/prime_m6_ag_list_decode_20261222/PROTOCOL.md, AMENDMENT-20261222.md",
    "Rust source and raw: suite/examples/prime_m6_ag_list_decode_gate.rs; research/prime_m6_ag_list_decode_20261222/raw.csv",
    "Guruswami-Sudan radius: https://eprint.iacr.org/2018/795.pdf. FactorDB P statuses rechecked 2026-12-22 UTC.",
    "Exact support replay and planted identity control passed; structured words and beyond-radius decoding remain open.",
]):
    pdf.drawString(36, 121 - 12 * index, line)
pdf.setFont("Helvetica", 8)
pdf.drawRightString(754, 27, "1 / 1")
pdf.showPage()
pdf.save()
