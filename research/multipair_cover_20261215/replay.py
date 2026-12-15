"""Check deterministic artifacts, resource limits and the scope boundary."""
from pathlib import Path
import json
import resource
import subprocess
import sys


def measure(label, command):
    child = subprocess.run(command, capture_output=True, timeout=120, check=True)
    peak = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    if peak > 512 * 1024:
        raise RuntimeError(f"{label} exceeded RSS limit")
    print(label, "cumulative child peak KiB", peak)
    return child.stdout


def boundaries(r):
    B = r["B"]
    # An exclusion for each middle value is a row of YZ, with unbounded
    # multiplicity per residue. Every chain increasing strictly in both
    # coordinates hits each row at most once.
    rows = {j: {(j,k) for k in range(j+1,B)} for j in range(1,B-1)}
    universal = set().union(*rows.values())
    assert len(rows)==r["row"] and r["unrestricted"]==1
    for i in range(B):
        for j in range(i+1,B):
            for k in range(j+1,B):
                assert (j,k) in rows[j] and (j,k) in universal
    # Any fixed-slot projection of successive triples increases in both
    # coordinates, giving a matching lower bound for height-one sets.
    for a,b in [(0,1),(0,2),(1,2)]:
        chain = [(i+a,i+b) for i in range(B-2)]
        assert all(x<u and y<v for (x,y),(u,v) in zip(chain,chain[1:]))
    n = B-2
    cut = r["cut"]*r["h"]
    assert r["extraction_pairs"] == cut*(cut+1)//2 + (n-cut)*(n-cut+1)//2
    assert r["extraction_pairs"] >= r["singleton"]


if not __debug__:
    raise SystemExit("assertions required")
for panel in ("tiny","fresh"):
    artifact = Path(panel+".json")
    data = measure(panel, [sys.executable, "panel.py", panel])
    if data != artifact.read_bytes():
        raise ValueError(f"{panel} artifact drift")
    for row in json.loads(data)["rows"]:
        boundaries(row)
    print(measure("audit", ["node", "--max-old-space-size=256", "audit.mjs",
                            str(artifact)]).decode().strip())
