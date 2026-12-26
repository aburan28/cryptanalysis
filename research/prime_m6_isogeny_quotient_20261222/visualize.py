"""Render the source-linked visual component report from the frozen raw CSV."""
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from reportlab.lib.colors import HexColor
from reportlab.lib.utils import ImageReader
from reportlab.pdfgen import canvas

HERE = Path(__file__).resolve().parent
rows = [{k: int(v) for k, v in row.items()} for row in csv.DictReader((HERE / "raw.csv").open())]
rs = [row["r"] for row in rows]

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10})
fig, axes = plt.subplots(1, 2, figsize=(10.8, 4), layout="constrained")
axes[0].plot(rs, [r["direct_trial_fp"] for r in rows], "o-", color="#a84d39", label="Paired, direct")
axes[0].plot(rs, [r["image_trial_fp"] for r in rows], "s-", color="#176c78", label="Paired, 2-isogeny")
axes[0].plot(rs, [r["flat_trial_fp"] for r in rows], "^-", color="#76729b", label="Flat control")
axes[0].set(xlabel="Prime subgroup order r (toy)", ylabel="Fp M + S + A per source", title="Complete 3+3 lookup")
axes[0].legend(frameon=False, fontsize=8)
axes[0].grid(alpha=0.2)

axes[1].plot(rs, [100 * r["paired_support"] / r["r"] for r in rows], "o-", color="#176c78", label="Exact paired support")
axes[1].plot(rs, [100 * r["image_support"] / r["r"] for r in rows], "s--", color="#e7a643", label="Image candidate support")
axes[1].plot(rs, [100 * r["flat_support"] / r["r"] for r in rows], "^-", color="#76729b", label="Flat exact support")
axes[1].set(xlabel="Prime subgroup order r (toy)", ylabel="Uniform subgroup sources (%)", title="Full point vs image")
axes[1].legend(frameon=False, fontsize=8)
axes[1].grid(alpha=0.2)
fig.suptitle("Rational 2-isogeny bucket: cheaper keys, unchanged exponent", fontsize=14, color="#18333d")
fig.savefig(HERE / "cost_and_support.svg")
fig.savefig(HERE / "cost_and_support.png", dpi=180)
plt.close(fig)

pdf = canvas.Canvas(str(HERE / "REPORT.pdf"), pagesize=(612, 792))
pdf.setTitle("Rational two-isogeny bucket: exact six-sum component gate")
pdf.setFillColor(HexColor("#18333d"))
pdf.setFont("Helvetica-Bold", 16)
pdf.drawString(42, 743, "Rational two-isogeny bucket")
pdf.setFont("Helvetica", 10)
pdf.drawString(42, 725, "Exact six-sum support on three ordinary prime-field toy curves")
pdf.drawImage(ImageReader(str(HERE / "cost_and_support.png")), 35, 418, width=542, height=201)
pdf.setFont("Helvetica-Bold", 11)
pdf.drawString(42, 386, "Decision: scoped negative for explicit 3+3 tables")
pdf.setFont("Helvetica", 9)
for y, line in zip((367, 352, 337, 322, 307), (
    "A degree-two image halves distinct triple keys in this paired panel,",
    "but generic materialization remains Theta(N^3) = Theta(r^1/2) at N = r^1/6.",
    "Image matches require a full-point and torsion check: 10, 16 and 35",
    "subgroup sources have image matches but no exact six-label sum.",
    "Toy component data only; no discrete log or attack-to-rho comparison.",
)):
    pdf.drawString(42, y, line)
pdf.setStrokeColor(HexColor("#d4e0e0"))
pdf.line(42, 287, 570, 287)
pdf.setFont("Helvetica-Bold", 9)
pdf.drawString(42, 272, "Source-linked evidence")
root = "https://github.com/isogeny-labs/cryptanalysis/blob/research/prime-m6-isogeny-quotient-20261222/"
for y, label, path in (
    (254, "Frozen protocol and dated correction", "research/prime_m6_isogeny_quotient_20261222/AMENDMENT.md"),
    (237, "Full report and exact cost boundary", "research/prime_m6_isogeny_quotient_20261222/REPORT.md"),
    (220, "Raw Fp and support census", "research/prime_m6_isogeny_quotient_20261222/raw.csv"),
    (203, "Independent Euclidean-affine replay", "research/prime_m6_isogeny_quotient_20261222/audit.rs"),
    (186, "Benchmark record", "benchmarks/records/20261222T0209Z-prime-m6-isogeny-quotient-gate.json"),
):
    pdf.setFillColor(HexColor("#176c78"))
    pdf.drawString(42, y, label)
    pdf.linkURL(root + path, (42, y - 2, 360, y + 10), relative=0)
pdf.setFillColor(HexColor("#56686f"))
pdf.setFont("Helvetica", 8)
pdf.drawString(42, 58, "[pcc:unverified]  |  Frozen 2026-12-22 UTC  |  No empirical exponent fit")
pdf.save()
