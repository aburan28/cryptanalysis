"""Regenerate the moment-locator graph, diagram and one-page PDF."""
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
RUN = HERE / "reports" / "run-20261222T0548Z"
RUN.mkdir(parents=True, exist_ok=True)
rows = [json.loads(line) for line in (HERE / "results.jsonl").read_text().splitlines()]
rr = [q["r"] for q in rows]
frac = [q["d_x_roots"] / q["m_triples"] for q in rows]
floor = [q["scan_floor_n_rows"] for q in rows]

fig, (ax, bx) = plt.subplots(1, 2, figsize=(9.2, 3.45))
ax.plot(rr, frac, "o-", lw=2, color="#174a78")
ax.set_xscale("log")
ax.set_ylim(.72, 1.03)
ax.set(xlabel="prime subgroup order r", ylabel="D / triple words",
       title="Distinct poles fill triple support")
ax.grid(True, alpha=.25)
for q, y in zip(rows, frac):
    ax.annotate(f'N={q["n"]}', (q["r"], y), xytext=(3, 5), textcoords="offset points", fontsize=7)
bx.loglog(rr, floor, "o-", lw=2, color="#b44d36", label="optimistic N-row scans")
bx.loglog(rr, [sqrt(r) for r in rr], "s--", lw=1.5, color="#174a78", label="sqrt(r) screen")
bx.set(xlabel="prime subgroup order r", ylabel="count",
       title="Explicit right-triple scan floor")
bx.grid(True, which="both", alpha=.25)
bx.legend(fontsize=7)
fig.tight_layout()
fig.savefig(HERE / "degree_cost.svg")
fig.savefig(RUN / "degree_cost.svg")
fig.savefig(HERE / "degree_cost.png", dpi=150)
plt.close(fig)

(HERE / "diagram.svg").write_text(
    '<svg xmlns="http://www.w3.org/2000/svg" width="860" height="120" viewBox="0 0 860 120">'
    '<rect width="860" height="120" fill="white"/>'
    '<g fill="#e8f0f7" stroke="#174a78" stroke-width="2">'
    '<rect x="12" y="30" width="190" height="55" rx="8"/>'
    '<rect x="227" y="30" width="190" height="55" rx="8"/>'
    '<rect x="442" y="30" width="190" height="55" rx="8"/>'
    '<rect x="657" y="30" width="190" height="55" rx="8"/></g>'
    '<g font-family="Helvetica" font-size="15" text-anchor="middle" fill="#173d63">'
    '<text x="107" y="62">triple sums</text><text x="322" y="62">D-pole resolvent</text>'
    '<text x="537" y="62">Padé denominator</text><text x="752" y="62">M-point scan</text></g>'
    '<g stroke="#174a78" stroke-width="2"><path d="M202 58h25M417 58h25M632 58h25"/></g></svg>')

def make_pdf(path):
    c = canvas.Canvas(str(path), pagesize=(612, 792))
    c.setTitle("Moment and Pade triple-sum locator gate")
    c.setFillColor(HexColor("#174a78"))
    c.setFont("Helvetica-Bold", 18)
    c.drawString(42, 746, "Moment/Padé locator gate")
    c.setFillColor(HexColor("#333333"))
    c.setFont("Helvetica", 10)
    c.drawString(42, 722, "Exact pole degree nearly equals the triple count; full-point labels still need recovery.")
    c.setFont("Helvetica-Bold", 11)
    c.drawString(42, 690, "Mechanism")
    c.setFont("Helvetica", 9.5)
    c.drawString(42, 672, "R(z) = sum_x w_x/(z-x). Nonzero residues give denominator degree D.")
    c.drawString(42, 657, "Hankel = Vandermonde * diag(weights) * Vandermonde^T has rank D.")
    c.drawString(42, 642, "For each right triple S, test x(Q-S), then check sign and disjoint full-point labels.")
    c.setFont("Helvetica-Bold", 10)
    for x, label in [(42, "r"), (106, "N"), (145, "M triples"), (250, "D poles"), (350, "N-row scans"), (473, "Horner M/Q")]:
        c.drawString(x, 608, label)
    c.setFont("Helvetica", 9)
    for k, q in enumerate(rows):
        y = 590 - 19 * k
        for x, v in [(42, f'{q["r"]:,}'), (106, str(q["n"])),
                     (145, f'{q["m_triples"]:,}'), (250, f'{q["d_x_roots"]:,}'),
                     (350, f'{q["scan_floor_n_rows"]:,.0f}'),
                     (473, f'{q["horner_ops"]["m"]:,}')]:
            c.drawString(x, y, v)
    c.drawImage(ImageReader(str(HERE / "degree_cost.png")), 42, 260, width=528, height=245)
    c.setFont("Helvetica-Bold", 11)
    c.drawString(42, 235, "Cost boundary")
    c.setFont("Helvetica", 9)
    for k, line in enumerate([
        "At N=r^(1/6), M=C(N,3)=Theta(r^(1/2)); materialized D is near M on this panel.",
        "Explicit N-row scans cost Theta(r^(2/3)/p_rel), even with fast multipoint evaluation.",
        "The denominator alone stores D+1 coefficients; label recovery adds M tuples or work.",
        "Sage independently matched poles, sign failures, overlap and full-point hit counts.",
        "No arbitrary-target log, matched rho result or security extrapolation."
    ]):
        c.drawString(42, 217 - 15*k, line)
    c.setFillColor(HexColor("#174a78"))
    c.setFont("Helvetica", 8.5)
    c.drawString(42, 102, "Sources: frozen protocol, Rust Fp counts, independent Sage and negative ledger")
    c.linkURL("https://github.com/isogeny-labs/cryptanalysis/pull/3262", (42, 96, 570, 112))
    c.drawString(42, 84, "Prior component: quadratic-displacement PR #3262")
    c.setFillColor(HexColor("#777777"))
    c.drawString(42, 50, "[pcc:unverified]  Source: visual.py + results.jsonl  Generated 2026-12-22 UTC")
    c.showPage()
    c.save()

make_pdf(HERE / "REPORT.pdf")
make_pdf(RUN / "RUN.pdf")
