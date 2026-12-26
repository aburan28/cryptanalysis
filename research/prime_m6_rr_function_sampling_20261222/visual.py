"""Regenerate the exact-yield graph, diagram and source-linked PDF."""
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
RUN = HERE / "reports" / "run-20261222T0601Z"
RUN.mkdir(parents=True, exist_ok=True)
rows = [json.loads(line) for line in (HERE / "results.jsonl").read_text().splitlines()]
rr = [q["r"] for q in rows]
prob = [q["p_func_avg"] for q in rows]
trials = [q["n_row_optimistic_trials"] for q in rows]

fig, (ax, bx) = plt.subplots(1, 2, figsize=(9.1, 3.4))
ax.loglog(rr, prob, "o-", lw=2, color="#174a78")
ax.set(xlabel="prime subgroup order r", ylabel="exact full-group p_rel",
       title="Uniform conditioned-function yield")
ax.grid(True, which="both", alpha=.25)
bx.loglog(rr, trials, "o-", lw=2, color="#b44d36", label="optimistic N-row draws")
bx.loglog(rr, [sqrt(r) for r in rr], "s--", lw=1.5, color="#174a78", label="sqrt(r) screen")
bx.set(xlabel="prime subgroup order r", ylabel="draw count",
       title="Failure before root or rank costs")
bx.grid(True, which="both", alpha=.25)
bx.legend(fontsize=7)
fig.tight_layout()
fig.savefig(HERE / "yield_cost.svg")
fig.savefig(RUN / "yield_cost.svg")
fig.savefig(HERE / "yield_cost.png", dpi=150)
plt.close(fig)

(HERE / "diagram.svg").write_text(
    '<svg xmlns="http://www.w3.org/2000/svg" width="840" height="120" viewBox="0 0 840 120">'
    '<rect width="840" height="120" fill="white"/>'
    '<g fill="#e8f0f7" stroke="#174a78" stroke-width="2">'
    '<rect x="12" y="30" width="185" height="55" rx="8"/>'
    '<rect x="222" y="30" width="185" height="55" rx="8"/>'
    '<rect x="432" y="30" width="185" height="55" rx="8"/>'
    '<rect x="642" y="30" width="185" height="55" rx="8"/></g>'
    '<g font-family="Helvetica" font-size="15" text-anchor="middle" fill="#173d63">'
    '<text x="104" y="62">coordinate Q</text><text x="314" y="62">f(-Q)=0</text>'
    '<text x="524" y="62">six base zeros?</text><text x="734" y="62">verify full sum</text></g>'
    '<g stroke="#174a78" stroke-width="2"><path d="M197 58h25M407 58h25M617 58h25"/></g></svg>')

def make_pdf(path):
    c = canvas.Canvas(str(path), pagesize=(612, 792))
    c.setTitle("Random RR function sampling gate")
    c.setFillColor(HexColor("#174a78"))
    c.setFont("Helvetica-Bold", 18)
    c.drawString(42, 746, "Random RR function gate")
    c.setFillColor(HexColor("#333333"))
    c.setFont("Helvetica", 10)
    c.drawString(42, 722, "One natural six-sum word corresponds to one function among roughly p^5 choices.")
    c.setFont("Helvetica-Bold", 11)
    c.drawString(42, 690, "Exact mechanism")
    c.setFont("Helvetica", 9.5)
    c.drawString(42, 672, "L(7O) conditioned on f(-Q)=0: projective count T=1+p+...+p^5.")
    c.drawString(42, 657, "Uniform full-group yield = eligible six-word count / (r T).")
    c.drawString(42, 642, "Infinity and base-coincident targets count as failures; amendment corrects protocol.")
    c.setFont("Helvetica-Bold", 10)
    for x, label in [(42, "r"), (112, "N"), (155, "eligible words"), (290, "W_Q"), (365, "p_rel"), (493, "Fp/draw")]:
        c.drawString(x, 607, label)
    c.setFont("Helvetica", 9)
    for k, q in enumerate(rows):
        y = 590 - 19*k
        for x, v in [(42, f'{q["r"]:,}'), (112, str(q["n"])),
                     (155, f'{q["eligible_words"]:,}'), (290, str(q["w_q"])),
                     (365, f'{q["p_func_avg"]:.2e}'), (493, f'{q["mean_trial_msa"]:.0f}')]:
            c.drawString(x, y, v)
    c.drawImage(ImageReader(str(HERE / "yield_cost.png")), 42, 260, width=528, height=245)
    c.setFont("Helvetica-Bold", 11)
    c.drawString(42, 235, "Cost boundary")
    c.setFont("Helvetica", 9)
    for k, line in enumerate([
        "At N=r^(1/6), p=Theta(r), exact p_rel is at most O(r^-5).",
        "Even one Fp op per draw needs Omega(r^(31/6)) draws for N favorable rows.",
        "Direct base evaluation costs Theta(N) Fp work per draw, before roots or rank.",
        "All 16,384 draws missed; exact counting, not sample absence, decides the gate.",
        "No held-out log, matched rho result or security extrapolation."
    ]):
        c.drawString(42, 217 - 15*k, line)
    c.setFillColor(HexColor("#174a78"))
    c.setFont("Helvetica", 8.5)
    c.drawString(42, 102, "Sources: frozen protocol, dated amendment, Rust Fp counts, Sage divisor audit")
    c.linkURL("https://www.jmilne.org/math/Books/EC2.pdf", (42, 96, 570, 112))
    c.drawString(42, 84, "Theory: Milne, Elliptic Curves, divisor criterion")
    c.setFillColor(HexColor("#777777"))
    c.drawString(42, 50, "[pcc:unverified]  Source: visual.py + results.jsonl  Generated 2026-12-22 UTC")
    c.showPage()
    c.save()

make_pdf(HERE / "REPORT.pdf")
make_pdf(RUN / "RUN.pdf")
