"""Rebuild the quantitative graph from the frozen raw JSON."""
import json
import sys
from collections import Counter
from pathlib import Path
import matplotlib.pyplot as plt

raw = json.loads(Path(sys.argv[1]).read_text())
out = Path(sys.argv[2])
data = []
for c in raw["curves"]:
    direct = Counter()
    incidence = Counter()
    for t in c["targets_raw"]:
        direct.update(t["direct_cost"])
        incidence.update(t["incidence_cost"])
    tests = 64*256 + c["hit_count"]
    data.append((c["r"], c["N"], c["feature_setup"]["M"],
                 c["direct_setup"]["M"] + direct["M"]/64,
                 incidence["M"]/tests*c["N"]**6))

fig, ax = plt.subplots(figsize=(7.5, 4.5))
ax.loglog([d[0] for d in data], [d[2] for d in data], "o-", lw=2,
          label="Wedge triple-feature preparation")
ax.loglog([d[0] for d in data], [d[3] for d in data], "s-", lw=2,
          label="Direct 3+3 prep + one search M")
ax.loglog([d[0] for d in data], [d[4] for d in data], "^-", lw=2,
          label="Full wedge dot scan, projected M")
ax.set(xlabel="Prime subgroup order r", ylabel="Fₚ multiplications (M)",
       title="Explicit wedge incidence versus direct matching")
ax.grid(True, which="both", alpha=.25)
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(out / "cost-graph.svg")
fig.savefig(out / "cost-graph.png", dpi=180)
