"""Independent Sage arithmetic replay of the copied cold-control outputs."""

import json
from pathlib import Path

from sage.all import EllipticCurve, GF, matrix

here = Path(__file__).resolve().parent
panel = json.loads((here / "CONTROL_PANEL.json").read_text())
challenges = json.loads((here / "challenges.json").read_text())
solves = {v["name"]: v for v in map(json.loads, (here / "raw-controls.jsonl").read_text().splitlines())}
for row in panel["curves"]:
    name = row["name"]
    E = EllipticCurve(GF(row["p"]), [row["a"], row["b"]])
    G = E((row["gx"], row["gy"]))
    Q = E(tuple(challenges[name]["Q"]))
    assert E.cardinality() == row["h"] * row["r"]
    assert not E.is_supersingular()
    assert row["r"] * G == E(0) and row["r"] * Q == E(0)
    result = solves[name]
    assert result["ic"]["log"] == result["rho"]["log"]
    assert result["ic"]["log"] * G == Q
    base = [E(tuple(P)) for P in result["ic"]["base_points"]]
    assert len(base) == row["B"]
    A = []
    for rec in result["ic"]["rank_records"]:
        ids = rec["ids"]
        assert len(ids) == len(set(ids)) == 6
        assert sum((base[i] for i in ids), E(0)) == rec["a"] * G
        A.append([int(j in ids) for j in range(row["B"])])
    assert matrix(GF(row["r"]), A).rank() == row["B"]
    target = result["ic"]["target_relation"]
    assert sum((base[i] for i in target["ids"]), E(0)) == Q + target["a"] * G
    print(name, "independent-replay-ok", "rank", row["B"])
