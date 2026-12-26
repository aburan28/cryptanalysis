#!/usr/bin/env python3
"""mapping.svg / mapping.pdf / mapping.png for research/djpt2611-leads-20261209.

Desk-evaluation diagram: contributions of arXiv:2611.41585 (Doran, Jones,
Pichon-Pharabod, Thompson) mapped onto the cryptanalysis/crypto prime-field
ECDLP index-calculus record. Edges carry numbered badges E1-E7; the full
bridge (gap) text for each edge is in the bottom legend and in README.md §3.
Dashed edge = speculative (S5). No measurement is encoded.
Generated 2026-12-09 by make_visuals.py (matplotlib); see README.md §7.
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

FIG_W, FIG_H = 13.6, 9.6

PAPER = "#dbeafe"   # blue: paper side
LAB = "#dcfce7"     # green: lab record side
SPEC = "#fef3c7"    # amber: speculative

paper = [
    ("P1  Certified NS forcing — Prop 2.3 / 2.6 / 2.8",
     "numerical candidate + rank sandwich + irreducible\nmonodromy piece V  ⇒  NS = V⊥ ∩ H²  exactly"),
    ("P2  Tardigrade certification — §2.4",
     "Picard rank = 11: 11 explicit classes (lower bound);\ncertified period-map rank (upper bound); V⊥ pins the lattice"),
    ("P3  Certified monodromy toolchain — Ex 2.12, §2.4",
     "Picard–Fuchs + certified integration [Kou10, Mez16];\nbraid route when PF is too large [GL26 Rust, DW06, DK23]"),
    ("P4  Explicit certified families — Tables A.1–A.3",
     "Weierstrass a_t(u), b_t(u) + Q-points + MW groups\n(1, Z/2, Z/3, Z/4, Z×Z/2) + Kodaira fibre types + loci Eq. (2)"),
    ("P5  Mirror symmetry verified — Prop 3.20, Thm 3.22",
     "Tyurin degenerations ⟨2⟩, ⟨4⟩, H classified; [GT24, Conj 5.10]\nchecked; coupling groups Q(L) = L/⟨L₁, L₂⟩ (Cor 3.24–3.26)"),
]

lab = [
    ("L1  Lifting obligation 3 — open interface",
     "crypto:research/prime_field_ic_closure_20261112/finish/lifting/PROOF.md\nMW packing: separation λ, torsion fibres, positive-definite height"),
    ("L2  XEDN section lattices — forced vs informative",
     "H-XEDN-906489 (E₈ root dichotomy; max|coeff| = 1 forced);\natlas LEAD-ICP-xedni-function-field-sections (open_next_step)"),
    ("L3  Null arms + fibre-point distributions",
     "H-XEDN-2945b2 (M/N tests on E_{t₀}(F_p), random null arm);\nC4 interval predicate pseudo-generic (closed at predicate level)"),
    ("L4  Semaev factorization-law certification",
     "RPAPER semaev conservation/specialization: geometric = arithmetic\nmonodromy; exact factorization law over finite fields"),
    ("L5  Prime IC ladder fixtures",
     "crypto:research/prime_field_ic_lab_20261205 (CM j=0 generator);\nIC/rho > 1 on every leaderboard row; fixtures need controlled diversity"),
    ("L6  DLP transfer routes (speculative)",
     "ecdb dlp_transfer: ghs_weil_descent, cover_descent, subgroup_factor;\nno coupling↔transfer-loss dictionary exists"),
]

edges = [
    # (badge, paper idx, lab idx, style)
    ("E1", 0, 0, "-"),
    ("E2", 0, 1, "-"),
    ("E3", 1, 0, "-"),
    ("E4", 2, 3, "-"),
    ("E5", 3, 2, "-"),
    ("E6", 3, 4, "-"),
    ("E7", 4, 5, "--"),
]

legend = [
    ("E1", "P1→L1: obligation 3 needs a numerical candidate + rank sandwich; XEDN toy scale is already exhaustive", "-"),
    ("E2", "P1→L2: Weyl/orbit invariance checkable on explicit sections; generic instances lack a large invariant group (C4, GL)", "-"),
    ("E3", "P2→L1: sandwich pattern: explicit lower bound + certified numerical upper bound", "-"),
    ("E4", "P3→L4: GL26 applicability to non-surface (summation) families = open feasibility question", "-"),
    ("E5", "P4→L3: good-prime reduction (Assumption 2.1(3) ⇒ explicit p-condition); specialization lemmas to F_p not in paper", "-"),
    ("E6", "P4→L5: fixtures only: certified torsion/j data; no DLP claim", "-"),
    ("E7", "P5→L6: speculative (S5) — no dictionary exists; no experiment proposed", "--"),
]

def box(ax, x, y, w, h, title, body, face, edge):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.012",
                                fc=face, ec=edge, lw=1.4, mutation_scale=1))
    ax.text(x + w / 2, y + h - 0.026, title, ha="center", va="top",
            fontsize=9.6, fontweight="bold", color="#111827")
    ax.text(x + w / 2, y + h - 0.072, body, ha="center", va="top",
            fontsize=7.8, color="#1f2937", linespacing=1.35)

fig, ax = plt.subplots(figsize=(FIG_W, FIG_H))
ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")

ax.text(0.5, 0.988, "arXiv:2611.41585 (Doran–Jones–Pichon–Pharabod–Thompson) → prime-field ECDLP index-calculus record",
        ha="center", va="top", fontsize=12.5, fontweight="bold")
ax.text(0.5, 0.962, "desk evaluation 2026-12-09 — no measurements, no claims; edges carry named bridges (gaps), full text in README.md §3.",
        ha="center", va="top", fontsize=8.6, style="italic", color="#374151")

lx, lw = 0.015, 0.365
rx, rw = 0.62, 0.365
ly = [0.790, 0.645, 0.500, 0.345, 0.195]   # paper box bottoms
lh = [0.115, 0.115, 0.115, 0.125, 0.125]
ry = [0.825, 0.690, 0.555, 0.420, 0.285, 0.150]
rh = [0.105] * 6

for i, ((t, b), y, h) in enumerate(zip(paper, ly, lh)):
    box(ax, lx, y, lw, h, t, b, PAPER, "#1d4ed8")
for i, ((t, b), y, h) in enumerate(zip(lab, ry, rh)):
    spec = (i == 5)
    box(ax, rx, y, rw, h, t, b, SPEC if spec else LAB,
        "#b45309" if spec else "#15803d")

ax.text(lx + lw / 2, 0.930, "PAPER (arXiv:2611.41585v1, read in full)", ha="center",
        fontsize=10, fontweight="bold", color="#1d4ed8")
ax.text(rx + rw / 2, 0.930, "LAB RECORD (cryptanalysis / crypto / atlas via KB)", ha="center",
        fontsize=10, fontweight="bold", color="#15803d")

for badge, pi, li, style in edges:
    x0, y0 = lx + lw, ly[pi] + lh[pi] / 2
    x1, y1 = rx, ry[li] + rh[li] / 2
    color = "#b45309" if style == "--" else "#334155"
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), connectionstyle="arc3,rad=0.05",
                                 arrowstyle="-|>", mutation_scale=13, lw=1.3,
                                 linestyle=style, color=color))
    mx, my = (x0 + x1) / 2, (y0 + y1) / 2
    ax.add_patch(plt.Circle((mx, my), 0.0135, fc="white", ec=color, lw=1.1, zorder=5))
    ax.text(mx, my, badge, ha="center", va="center", fontsize=7.2,
            fontweight="bold", color=color, zorder=6)

ax.text(0.015, 0.128, "Edge legend — named bridges / gaps:", fontsize=8.6, fontweight="bold")
for i, (badge, text, style) in enumerate(legend):
    y = 0.112 - i * 0.0155
    color = "#b45309" if style == "--" else "#334155"
    ax.text(0.015, y, badge, fontsize=7.4, fontweight="bold", color=color, va="center")
    ax.text(0.045, y, text, fontsize=7.2, color="#111827", va="center")

ax.text(0.015, 0.008, "Standing of every local statement: [pcc:unverified]. Paper results attributed, not re-verified. Sources: README.md §6.",
        va="center", fontsize=7.4, style="italic", color="#374151")

fig.savefig("mapping.svg", bbox_inches="tight")
fig.savefig("mapping.pdf", bbox_inches="tight")
fig.savefig("mapping.png", dpi=110, bbox_inches="tight")
print("wrote mapping.svg, mapping.pdf, mapping.png")
