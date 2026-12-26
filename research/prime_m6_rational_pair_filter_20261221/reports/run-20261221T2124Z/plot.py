"""Regenerate the cost-bound graph from frozen raw data."""
import json
import math
import sys
from pathlib import Path
import matplotlib.pyplot as plt

data = json.loads(Path(sys.argv[1]).read_text())["curves"]
out = Path(sys.argv[2])
rs = [d["r"] for d in data]
fixed = []
best = []
universal = []
for d in data:
    n, r, m = d["N"], d["r"], d["rational_sizes"]
    t = m[0]*m[1]
    fixed.append(t + 6*n*r/t)
    best.append(min(m[i]*m[j] + 6*n*r/(m[i]*m[j])
                    for i in range(3) for j in range(i+1, 3)))
    universal.append(2*math.sqrt(6*n*r))

fig, ax = plt.subplots(figsize=(7.5, 4.5))
ax.loglog(rs, fixed, "o-", lw=2, label="Measured-list fixed orientation")
ax.loglog(rs, best, "s-", lw=2, label="Best pair-table orientation")
ax.loglog(rs, universal, "^-", lw=2, label="Any table size: AM-GM lower bound")
ax.loglog(rs, [r**.5 for r in rs], "--", label="sqrt(r) reference")
ax.loglog(rs, [r**(1/3) for r in rs], ":", label="r^(1/3) goal")
ax.set(xlabel="Prime subgroup order r", ylabel="Optimistic group additions",
       title="Pair filtering loses the relation-yield budget")
ax.grid(True, which="both", alpha=.25)
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(out / "cost-bound.svg")
fig.savefig(out / "cost-bound.png", dpi=180)
