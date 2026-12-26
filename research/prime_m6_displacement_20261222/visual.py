"""Regenerate the source-linked graph, diagram and one-page report."""
import json
from pathlib import Path
from math import sqrt
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from reportlab.lib.colors import HexColor
from reportlab.lib.utils import ImageReader
from reportlab.pdfgen import canvas

HERE = Path(__file__).resolve().parent
RUN = HERE / "reports" / "run-20261222T0535Z"
RUN.mkdir(parents=True, exist_ok=True)
raw = [json.loads(line) for line in (HERE / "results.jsonl").read_text().splitlines()]
rows = [(raw[i], raw[i + 1]) for i in range(0, len(raw), 2)]

fig, ax = plt.subplots(figsize=(7.4, 3.6))
rr = [b["r"] for b, _ in rows]
floor = [d["scan_floor_n_rows"] for _, d in rows]
rho_scale = [sqrt(r) for r in rr]
ax.loglog(rr, floor, "o-", lw=2, color="#b44d36", label="optimistic N-row triple probes")
ax.loglog(rr, rho_scale, "s--", lw=1.5, color="#174a78", label="sqrt(r) scale")
for b, d in rows:
    ax.annotate(f'N={b["n"]}', (b["r"], d["scan_floor_n_rows"]), xytext=(4, 5), textcoords="offset points", fontsize=8)
ax.set(xlabel="prime subgroup order r", ylabel="count (log scale)",
       title="Explicit triple lookup after four-term displacement")
ax.grid(True, which="both", alpha=.25)
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(HERE / "scan_floor.svg")
fig.savefig(RUN / "scan_floor.svg")
fig.savefig(HERE / "scan_floor.png", dpi=150)
plt.close(fig)

(HERE / "diagram.svg").write_text(
    '<svg xmlns="http://www.w3.org/2000/svg" width="840" height="120" viewBox="0 0 840 120">'
    '<rect width="840" height="120" fill="#fff"/>'
    '<g fill="#e8f0f7" stroke="#174a78" stroke-width="2">'
    '<rect x="14" y="30" width="180" height="55" rx="8"/>'
    '<rect x="225" y="30" width="180" height="55" rx="8"/>'
    '<rect x="436" y="30" width="180" height="55" rx="8"/>'
    '<rect x="647" y="30" width="180" height="55" rx="8"/></g>'
    '<g font-family="Helvetica" font-size="15" text-anchor="middle" fill="#173d63">'
    '<text x="104" y="62">pair x-kernel</text><text x="315" y="62">4-term numerator</text>'
    '<text x="526" y="62">explicit triples</text><text x="737" y="62">r^2/3 scan floor</text></g>'
    '<g stroke="#174a78" stroke-width="2"><path d="M194 58h31M405 58h31M616 58h31"/></g></svg>')

def make_pdf(path):
    c = canvas.Canvas(str(path), pagesize=(612, 792))
    c.setTitle("Quadratic displacement of elliptic addition")
    c.setFillColor(HexColor("#174a78"))
    c.setFont("Helvetica-Bold", 18)
    c.drawString(42, 745, "Quadratic displacement gate")
    c.setFillColor(HexColor("#333333"))
    c.setFont("Helvetica", 10)
    c.drawString(42, 722, "Four-term elliptic identity; explicit six-summand triple lookup remains too costly.")
    c.setFont("Helvetica-Bold", 11)
    c.drawString(42, 689, "Mechanism")
    c.setFont("Helvetica", 9.5)
    c.drawString(42, 672, "(xi-xj)^2 x(Pi+Pj) = (xi^2+a)xj + xi xj^2 + a xi + 2b - 2 yi yj.")
    c.drawString(42, 657, "Distinct x: exact. Diagonal: zero numerator, tangent handled separately.")
    c.drawString(42, 642, "Full-point six-distinct relation law; natural uniform sources, no planted successes.")
    c.setFont("Helvetica-Bold", 10)
    for x, label in [(42, "r"), (109, "N"), (150, "support/r"), (300, "triple keys"), (420, "N-row scans")]:
        c.drawString(x, 608, label)
    c.setFont("Helvetica", 9.5)
    for k, (b, d) in enumerate(rows):
        y = 591 - 19 * k
        c.drawString(42, y, f'{b["r"]:,}')
        c.drawString(109, y, str(b["n"]))
        c.drawString(150, y, f'{b["support"]:,}/{b["r"]:,}')
        c.drawString(300, y, f'{d["triple_entries"]:,}')
        c.drawString(420, y, f'{d["scan_floor_n_rows"]:,.0f}')
    c.drawImage(ImageReader(str(HERE / "scan_floor.png")), 42, 265, width=528, height=245)
    c.setFont("Helvetica-Bold", 11)
    c.drawString(42, 238, "Cost boundary")
    c.setFont("Helvetica", 9)
    for k, line in enumerate([
        "At N=r^(1/6), explicit triple setup and space cost Theta(r^(1/2)).",
        "N successful rows need Theta(r^(2/3)/p_rel) probes; even p_rel=1 fails.",
        "Pair setup, roots, failed trials, rank, descent and verification add cost.",
        "Identity checks: 0/2660 failures; independent Sage replay agrees.",
        "No held-out target log, matched rho result or end-to-end attack claim."
    ]):
        c.drawString(42, 220 - 15 * k, line)
    c.setFillColor(HexColor("#174a78"))
    c.setFont("Helvetica", 8.5)
    c.drawString(42, 108, "Sources: frozen protocol, Rust Fp counts, independent Sage, negative ledger")
    c.linkURL("https://github.com/isogeny-labs/cryptanalysis/pull/3260", (42, 101, 570, 118))
    c.drawString(42, 91, "Reference: prior full-rank x-kernel check, PR #3260")
    c.setFillColor(HexColor("#777777"))
    c.drawString(42, 50, "[pcc:unverified]  Source: visual.py + results.jsonl  Generated 2026-12-22 UTC")
    c.showPage()
    c.save()

make_pdf(HERE / "REPORT.pdf")
make_pdf(RUN / "RUN.pdf")
