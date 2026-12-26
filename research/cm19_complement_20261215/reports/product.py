"""Plot recorded degree multipliers for the two normalizations."""
import json
from pathlib import Path
import matplotlib.pyplot as plt
plt.rcParams.update({"svg.fonttype": "none", "font.size": 9})
rows = [json.loads(line[line.index("{"):]) for line in
        Path("../ah2/tests.stdout").read_text().splitlines() if '"mixed"' in line]
fig, ax = plt.subplots(figsize=(6.6, 2.6))
fig.subplots_adjust(left=.11, right=.98, bottom=.2, top=.8)
for key, label, color, offset in [("diagonal", "Separate factors", "#203852", -.19),
                                  ("mixed", "Mixed factor", "#007264", .19)]:
    bars = ax.bar([r["residue"]+offset for r in rows], [r[key] for r in rows],
                  width=.36, color=color, label=label)
    ax.bar_label(bars, padding=2, fontsize=8, color=color)
ax.set(xticks=[r["residue"] for r in rows], xlabel="Normalizing residue modulo eleven",
       ylabel="Degree multiplier", ylim=(0, 140))
ax.legend(loc="lower center", bbox_to_anchor=(.5, 1), frameon=False, ncol=2)
ax.spines[:].set_visible(False)
ax.tick_params(length=0)
ax.set_axisbelow(True)
ax.grid(axis="y", color="#dfe6ef")
for fmt in ["png", "pdf", "svg"]:
    fig.savefig("product."+fmt, dpi=150)
p = Path("product.svg")
p.write_text("".join(line.rstrip()+"\n" for line in p.read_text().splitlines()))
