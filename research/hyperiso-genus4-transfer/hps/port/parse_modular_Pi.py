"""Parse the hard-coded 300-digit big period matrix out of
data/Example-Modular.m and store it as data/modular_Pi.txt (32 lines, re im)."""
import re, os

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "..", "data", "Example-Modular.m")
OUT = os.path.join(HERE, "..", "data", "modular_Pi.txt")

src = open(SRC).read()
i0 = src.index("Pi := ")
i1 = i0 + src[i0:].index("];")
blk = src[i0:i1]

entries = re.findall(r"(-?[\d.]+)p300\s*([+-])\s*([\d.]+)p300\*I", blk)
assert len(entries) == 32, len(entries)
rows = []
for k in range(0, 32, 8):
    row = []
    for (re_, sgn, im_) in entries[k:k + 8]:
        row.append((re_, ("-" if sgn == "-" else "") + im_))
    rows.append(row)

with open(OUT, "w") as f:
    for row in rows:
        for (re_, im_) in row:
            f.write("%s %s\n" % (re_, im_))
print("wrote", OUT, "with", sum(len(r) for r in rows), "entries")
print(rows[0][0], rows[0][1])
