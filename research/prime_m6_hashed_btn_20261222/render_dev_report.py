#!/usr/bin/env python3
"""Render the development-only report from derived Rust metrics."""

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from reportlab.lib.pagesizes import letter
from reportlab.pdfgen import canvas

ROOT = Path(__file__).resolve().parent
data = json.loads((ROOT / "metrics-development.json").read_text())
fields = data["fields"]
best = [min(r["cold_over_rho"] for r in f["replicates"]
            if r["cold_over_rho"] is not None) for f in fields]

fig, ax = plt.subplots(figsize=(7.2, 2.7))
bars = ax.bar([str(f["p"]) for f in fields], best, color="#2e6474", width=0.55)
ax.axhline(1, color="#a94232", linewidth=1.5, linestyle="--", label="matched rho")
ax.bar_label(bars, fmt="%.2f×", padding=3)
ax.set_ylabel("Direct cold projection / rho Fp")
ax.set_xlabel("Prime field p")
ax.set_ylim(0, max(best) * 1.17)
ax.legend(frameon=False, loc="upper left")
fig.tight_layout()
fig.savefig(ROOT / "DEV_REPORT.svg", format="svg", metadata={"Date": None})
png = ROOT / "DEV_REPORT.png"
fig.savefig(png, dpi=180, metadata={"Software": "matplotlib"})
plt.close(fig)

c = canvas.Canvas(str(ROOT / "DEV_REPORT.pdf"), pagesize=letter)
c.setTitle("Implicit hashed bases: development cost screen")
c.setFont("Helvetica-Bold", 15)
c.drawString(44, 751, "Implicit hashed bases: development screen")
c.setFont("Helvetica", 9)
lines = [
    "Fixed six slots; ordinary prime-field, full-prime-order curves; three development families.",
    "Independent full-point support audit verified every hit and miss; cold signed-point rho",
    "recovered each coordinate-only target log. Candidate produced no target log or certified rank.",
    "Primary diagnostic: setup Fp + columns x mean query Fp / exact p_rel; Fp = A + M + S.",
    "Inversion exponentiation is included once. Root and hash work and memory are separate.",
]
y = 728
for line in lines:
    c.drawString(44, y, line)
    y -= 15
c.drawImage(str(png), 43, 397, width=526, height=197)
c.setFont("Courier-Bold", 8)
c.drawString(44, 376, "p       r       rho Fp    best cold/rho  best query/rho  zero yield")
c.setFont("Courier", 8)
y = 359
for f, ratio in zip(fields, best):
    qratio = min(r["query_only_over_rho"] for r in f["replicates"]
                 if r["query_only_over_rho"] is not None)
    zeros = sum(r["p_rel_numerator"] == 0 for r in f["replicates"])
    order = {2027: 2069, 8087: 7951, 32003: 31907}[f["p"]]
    c.drawString(44, y, f"{f['p']:<7} {order:<7} {f['rho_fp']:<9} {ratio:<14.3f} {qratio:<15.3f} {zeros}/8")
    y -= 15
y -= 20
c.setFont("Helvetica-Bold", 9)
c.drawString(44, y, "Decision and cost boundary")
y -= 17
c.setFont("Helvetica", 9)
for line in [
    "Even the favorable best-of-eight direct component projection exceeds rho on all three fields.",
    "The direct table needs Theta(n^3) setup and space; Theta(n) rows need",
    "Theta(n^4/p_rel) query work, at least Omega(r^(2/3)) when n ~ r^(1/6).",
    "This is toy-only and does not estimate an exponent or make a security claim.",
    "The external Boolean tensor contraction premise was not implemented or validated.",
    "Two failed rho controls remain invalid records; the signed-point control completed.",
    "Holdout p=131111 has not been run at this freeze. Exact rows: metrics-development.json.",
]:
    c.drawString(44, y, line)
    y -= 15
c.setFont("Helvetica", 8)
c.drawString(44, 39, "Source: Rust candidate commit 0c5f0290d7; support/rho control 39420c60f2; 2026-12-22 UTC")
c.save()
png.unlink()
