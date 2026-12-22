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
rs = [r["r"] for r in rows]

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9})
fig, ax = plt.subplots(1, 2, figsize=(10.8, 4), layout="constrained")
ax[0].plot(rs, [100*r["orbit_support"]/r["r"] for r in rows], "o-", color="#995f36", label="Orbit, all six-subsets")
ax[0].plot(rs, [100*r["half_support"]/r["r"] for r in rows], "s-", color="#176c78", label="First/second half")
ax[0].plot(rs, [100*r["even_support"]/r["r"] for r in rows], "^--", color="#519378", label="Even/odd positions")
ax[0].plot(rs, [100*r["flat_support"]/r["r"] for r in rows], "d:", color="#8881a4", label="Flat coordinate control")
ax[0].set(xlabel="Prime subgroup order r (toy)", ylabel="Uniform source support (%)", title="Exact six-sum support")
ax[0].set_xscale("log");ax[0].grid(alpha=.2);ax[0].legend(frameon=False,fontsize=7)

ax[1].plot(rs, [2*r["full_trial_fp"]*r["r"]/r["orbit_support"] for r in rows], "o-", color="#995f36", label="Unrestricted orbit")
ax[1].plot(rs, [2*r["half_trial_fp"]*r["r"]/r["half_support"] for r in rows], "s-", color="#176c78", label="First/second half")
ax[1].plot(rs, [2*r["even_trial_fp"]*r["r"]/r["even_support"] for r in rows], "^--", color="#519378", label="Even/odd positions")
ax[1].set(xlabel="Prime subgroup order r (toy)", ylabel="Nominal two-row Fp component", title="Per-test cost / exact yield")
ax[1].set_xscale("log");ax[1].grid(alpha=.2);ax[1].legend(frameon=False,fontsize=7)
fig.suptitle("Binary scalar orbit: broad support, explicit table floor",fontsize=14,color="#18333d")
fig.savefig(HERE/"support_and_cost.svg")
fig.savefig(HERE/"support_and_cost.png",dpi=180)
plt.close(fig)

pdf=canvas.Canvas(str(HERE/"REPORT.pdf"),pagesize=(612,792))
pdf.setTitle("Binary scalar-orbit six-summand component gate")
pdf.setFillColor(HexColor("#18333d"));pdf.setFont("Helvetica-Bold",16)
pdf.drawString(42,745,"Binary scalar-orbit factor base")
pdf.setFont("Helvetica",10);pdf.drawString(42,727,"Six-summand support on four ordinary prime-field toy curves")
pdf.drawImage(ImageReader(str(HERE/"support_and_cost.png")),35,415,width=542,height=201)
pdf.setFont("Helvetica-Bold",11);pdf.drawString(42,381,"Decision: component gain, scoped explicit-table negative")
pdf.setFont("Helvetica",9)
for y,s in zip((361,346,331,316,301),(
    "One seed logarithm replaces N unknown factor-base logarithms.",
    "Balanced positions reduce the largest toy's keys from 1,138 to 120,",
    "but any explicit full-scan table obeys L + 2R/p_rel >= L + 2r/L.",
    "The cold word-action floor is Omega(sqrt(r)); an implicit index remains open.",
    "No target logarithm or attack-to-rho comparison was produced.",
)):
    pdf.drawString(42,y,s)
pdf.setStrokeColor(HexColor("#d4e0e0"));pdf.line(42,281,570,281)
pdf.setFont("Helvetica-Bold",9);pdf.drawString(42,266,"Source-linked evidence")
root="https://github.com/isogeny-labs/cryptanalysis/blob/research/prime-m6-binary-orbit-20261222/"
for y,label,path in (
    (248,"Frozen protocol", "research/prime_m6_binary_orbit_20261222/PROTOCOL.md"),
    (231,"Full report and exact boundary", "research/prime_m6_binary_orbit_20261222/REPORT.md"),
    (214,"Raw Fp and support census", "research/prime_m6_binary_orbit_20261222/raw.csv"),
    (197,"Independent Euclidean-affine replay", "research/prime_m6_binary_orbit_20261222/audit.rs"),
    (180,"Benchmark record", "benchmarks/records/20261222T0436Z-prime-m6-binary-orbit-gate.json"),
):
    pdf.setFillColor(HexColor("#176c78"));pdf.drawString(42,y,label)
    pdf.linkURL(root+path,(42,y-2,360,y+10),relative=0)
pdf.setFillColor(HexColor("#56686f"));pdf.setFont("Helvetica",8)
pdf.drawString(42,58,"[pcc:unverified]  |  Frozen 2026-12-22 UTC  |  No empirical exponent fit")
pdf.save()
