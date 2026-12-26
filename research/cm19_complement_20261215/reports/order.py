"""Show the measured query counts and separately recorded agreements."""
import json
from pathlib import Path
import matplotlib.pyplot as plt

def records(run):
    rows = (Path("..") / run / "tests.stdout").read_text().splitlines()
    return [json.loads(row[row.index("{"):]) for row in rows if "{" in row]

counts = {(r["order"], r["panel"]): r["cost"][0]
          for r in records("ai2") if r.get("word") == "01010"}
matches = records("aj")
plt.rcParams.update({"svg.fonttype":"none","font.size":9})
fig, (left, right) = plt.subplots(1, 2, figsize=(6.6, 2.9),
                                  gridspec_kw={"width_ratios":[1.45, 1]})
fig.subplots_adjust(left=.11, right=.98, top=.69, bottom=.18, wspace=.35)
for i, (method, color) in enumerate(zip(["Before","After","Fast"],
                                        ["#007264","#203852","#b75822"])):
    left.bar([p+.24*(i-1) for p in range(4)],
             [counts[method, p] for p in range(4)], width=.23, color=color, label=method)
left.set_yticks([0,150000,300000,450000], ["0","150,000","300,000","450,000"])
left.set_title("Multiplications for 01010", fontsize=10)
for i,(key,label,color) in enumerate([("raw","Raw","#203852"),("projected","Projected","#007264")]):
    right.bar([p+.32*(i-.5) for p in range(2)], [r[key] for r in matches[:2]],
              width=.3, color=color, label=label)
right.set_title("Agreements", fontsize=10)
right.set_yticks([0, 60, 121])
right.set_xticks([0,1],["Rational","Translated"])
left.set_xticks(range(4),["R","T","X","Y"])
for ax in (left,right):
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#dfe6ef")
    ax.tick_params(length=0)
    ax.spines[:].set_visible(False)
    ax.legend(loc="lower center", bbox_to_anchor=(.5, 1.15), ncol=3,
              frameon=False, handlelength=1, columnspacing=.8)
for fmt in ["pdf","png","svg"]:
    fig.savefig("order."+fmt,dpi=150)
p=Path("order.svg")
p.write_text("".join(line.rstrip()+"\n" for line in p.read_text().splitlines()))
