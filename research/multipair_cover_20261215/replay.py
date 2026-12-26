"""Check deterministic artifacts, resource limits and the scope boundary."""
from pathlib import Path
from itertools import combinations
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


def capacity_control(r):
    """Check the scope of the three published minima without residue uniqueness."""
    B, h = r["B"], r["h"]
    width, cap = B-2, h*h
    cut = width//2
    batches = []
    for slot, block in enumerate((range(cut), range(cut, width))):
        pairs = [(x,y) for x in block for y in block if x <= y]
        for start in range(0, len(pairs), cap):
            batches.append((slot, set(pairs[start:start+cap])))
    assert all(0 < len(ps) <= cap for _,ps in batches)
    # Ensure these witnesses actually violate the hypothesis being dropped.
    assert any(len({(x%h,y%h) for x,y in ps}) < len(ps) for _,ps in batches)
    triples = [(i,j-1,k-2) for i,j,k in combinations(range(B),3)]
    for t in triples:
        assert sum(t[s:s+2] in ps for s,ps in batches) == 1
    projections = [(0,1), (1,2), (0,2)]
    aps = [t for t in triples if t[0]+t[2] == 2*t[1]]
    possible = [{(t[i],t[j]) for t in aps} for i,j in projections]
    assert all(len(ps) == len(aps) for ps in possible)
    assert len(aps) == r["singleton"]
    lower = (len(aps)+cap-1)//cap
    if B == 13:
        # At nine full batches every listed pair must cover a progression.
        assert lower*cap == len(aps) == 36
        forced = [set() for _ in projections]
        for t in triples:
            options = [(s,(t[i],t[j])) for s,(i,j) in enumerate(projections)
                       if (t[i],t[j]) in possible[s]]
            if len(options) == 1:
                s,p = options[0]
                forced[s].add(p)
        assert [len(ps) for ps in forced] == [15,15,0]
        assert all(y < 5 for _,y in forced[0])
        assert all(y > 5 for y,_ in forced[1])
        # For middle value 5 there are six choices of each endpoint.
        # Each remaining adjacent pair covers one row or column.
        for left in range(4,6):
            for right in range(4,lower-left+1):
                missing = (6-(left*cap-15)) * (6-(right*cap-15))
                assert missing > (lower-left-right)*cap
        lower += 1
    assert lower == len(batches) < r["guards"]
    print(f"B={B} capacity={cap} size-only={lower} residue={r['guards']}")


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
        if panel == "fresh":
            capacity_control(row)
    print(measure("audit", ["node", "--max-old-space-size=256", "audit.mjs",
                            str(artifact)]).decode().strip())
