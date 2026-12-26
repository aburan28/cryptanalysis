"""Render recorded multiplication counts without deriving performance metrics."""
import json
from pathlib import Path
import matplotlib.pyplot as plt
plt.rcParams.update({"svg.fonttype": "none", "font.size": 9})
rows = {}
for line in Path("../ae2/tests.stdout").read_text().splitlines():
    if '"accepted"' in line:
        row = json.loads(line[line.index("{"):])
        rows[row["arm"]] = row
fig, axes = plt.subplots(1, 2, figsize=(6.6, 2.55))
fig.subplots_adjust(left=.22, right=.97, top=.79, bottom=.2, wspace=.24)
for ax, field, title, ticks in zip(axes, ["accepted", "rejected"],
        ["33 accepted", "330 rejected"], [[0, 40000, 80000], [0, 350000, 700000]]):
    ax.barh(range(4), [r[field][0] for r in rows.values()],
            color=["#203852", "#647b94", "#007264", "#b75822"], height=.58)
    ax.invert_yaxis()
    ax.set_title(title, color="#203852")
    ax.set_yticks(range(4), ["Scalar", "Trace + scalar", "Trace + quotient", "Quotient"]
                  if ax == axes[0] else [""] * 4)
    ax.set_xticks(ticks, [f"{x:,}" for x in ticks])
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0)
    ax.set_axisbelow(True)
    ax.grid(axis="x", color="#dfe6ef")
fig.text(.59, .025, "Extension-field multiplications", ha="center")
for fmt in ["png", "pdf", "svg"]:
    fig.savefig("admit."+fmt, dpi=150)
p = Path("admit.svg")
p.write_text("".join(line.rstrip()+"\n" for line in p.read_text().splitlines()))
