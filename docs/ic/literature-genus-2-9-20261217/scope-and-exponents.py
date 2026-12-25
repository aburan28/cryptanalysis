"""Render the published theorem scopes and their derived q exponents.

Values are substitutions into Diem 2011, Diem 2012, and sqrt(r) with r~q^g.
They represent asymptotic exponents, not measured costs or security bits.
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.size": 15, "svg.fonttype": "none", "pdf.fonttype": 42})

HERE = Path(__file__).resolve().parent
GENERA = list(range(2, 10))
GENERAL = [1, 4 / 3, 3 / 2, 8 / 5, 5 / 3, 12 / 7, 7 / 4, 16 / 9]
RHO = [1, 3 / 2, 2, 5 / 2, 3, 7 / 2, 4, 9 / 2]
PLANE_G = [3, 4, 5, 6, 7, 8, 9]
PLANE = [1, 4 / 3, 4 / 3, 4 / 3, 3 / 2, 3 / 2, 3 / 2]


def box(ax, x, y, label, color):
    ax.text(
        x,
        y,
        label,
        ha="center",
        va="center",
        fontsize=14,
        linespacing=1.35,
        bbox={"boxstyle": "round,pad=0.65", "facecolor": color,
              "edgecolor": "#425466", "linewidth": 1.2},
    )


fig = plt.figure(figsize=(12, 5.7), layout="constrained")
gs = fig.add_gridspec(1, 2, width_ratios=[0.96, 1.42])
left = fig.add_subplot(gs[0])
right = fig.add_subplot(gs[1])

left.set_xlim(0, 1)
left.set_ylim(0, 1)
left.axis("off")
left.set_title("Which published theorem applies?", fontsize=17, weight="bold", pad=18)
box(left, 0.5, 0.84, "Curve C over Fq\nwith genus g", "#e7f1fb")
box(left, 0.5, 0.62, "Degree-zero class group\nPic⁰(C)", "#e7f1fb")
box(left, 0.23, 0.34, "All fixed g ≥ 2\n[D11]", "#e2f3e7")
box(left, 0.77, 0.34, "Suitable plane model\n[D12]", "#fff0d8")
box(left, 0.23, 0.10, "Õ(q^(2−2/g))", "#e2f3e7")
box(left, 0.77, 0.10, "Õ(q^(2−2/(d−2)))\nif its conditions hold", "#fff0d8")
for start, end in [((0.5, 0.77), (0.5, 0.69)),
                   ((0.43, 0.56), (0.25, 0.41)),
                   ((0.57, 0.56), (0.75, 0.41)),
                   ((0.23, 0.27), (0.23, 0.17)),
                   ((0.77, 0.27), (0.77, 0.18))]:
    left.annotate("", xy=end, xytext=start,
                  arrowprops={"arrowstyle": "->", "lw": 1.6, "color": "#425466"})

right.plot(GENERA, RHO, marker="s", linewidth=2.2, color="#607080",
           label="Pollard rho if r ≈ q^g [P78]")
right.plot(GENERA, GENERAL, marker="o", linewidth=2.5, color="#198754",
           label="All fixed genera [D11]")
right.scatter(PLANE_G[1:], PLANE[1:], marker="o", s=88, linewidths=1.7,
              facecolors="white", edgecolors="#e38b2c", zorder=5,
              label="Qualifying plane model [D12]")
right.scatter([3], [1], marker="o", s=90, color="#e38b2c", zorder=6,
              label="All non-hyperelliptic genus 3 [D12]")
right.set_xticks(GENERA)
right.set_xlabel("Genus g")
right.set_ylabel("Exponent of q")
right.set_ylim(0.75, 4.8)
right.grid(axis="y", color="#d7dfe6")
right.spines[["top", "right"]].set_visible(False)
right.set_title("Published upper bounds, fixed genus", fontsize=17, weight="bold", pad=18)
right.legend(loc="upper left", fontsize=11.5, frameon=True)

fig.savefig(HERE / "scope-and-exponents.svg", bbox_inches="tight")
fig.savefig(HERE / "scope-and-exponents.pdf", bbox_inches="tight")
plt.close(fig)

# Matplotlib writes spaces at the ends of multi-line path data. Keep the
# checked-in vector image free of diff whitespace errors.
svg_path = HERE / "scope-and-exponents.svg"
svg_path.write_text(
    "\n".join(line.rstrip() for line in svg_path.read_text().splitlines()) + "\n"
)
