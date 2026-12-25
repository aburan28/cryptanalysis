#!/usr/bin/env python3
"""Replay control of PROTOCOL.md section 5.

Re-runs of one instance of each arm are compared field by field with the
primary run's records.  Every wall-clock field is excluded by name; everything
else must be identical.  Prints a JSON verdict and exits non-zero on a
mismatch."""
import json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
TIME_KEYS = {"wall_s", "analyze_s", "eds_sequence_s", "point_search_s",
             "mean_wall_ms", "median_wall_ms", "min_wall_ms", "max_wall_ms",
             "wall_ms", "elapsed_s", "seconds"}


def strip(x):
    if isinstance(x, dict):
        return {k: strip(v) for k, v in x.items() if k not in TIME_KEYS}
    if isinstance(x, list):
        return [strip(v) for v in x]
    return x


def diff(a, b, path=""):
    out = []
    if type(a) is not type(b):
        return [f"{path}: type {type(a).__name__} vs {type(b).__name__}"]
    if isinstance(a, dict):
        for k in sorted(set(a) | set(b)):
            if k not in a or k not in b:
                out.append(f"{path}.{k}: present in only one record")
            else:
                out += diff(a[k], b[k], f"{path}.{k}")
    elif isinstance(a, list):
        if len(a) != len(b):
            out.append(f"{path}: length {len(a)} vs {len(b)}")
        else:
            for i, (x, y) in enumerate(zip(a, b)):
                out += diff(x, y, f"{path}[{i}]")
    elif a != b:
        out.append(f"{path}: {a!r} vs {b!r}")
    return out


def jsonl(p):
    return [json.loads(l) for l in open(p, encoding="utf-8") if l.strip()]


res = []

# arm A: the two replayed cells against the same labels in the primary file
prim = {r["label"]: r for r in jsonl(os.path.join(HERE, "results/arm_a_primary.jsonl"))}
for r in jsonl(os.path.join(HERE, "replay/arm_a_replay.jsonl")):
    d = diff(strip(prim[r["label"]]), strip(r), f"A[{r['label']}]")
    res.append({"arm": "A", "instance": r["label"], "identical_ignoring_wall": not d,
                "differences": d})

# arm B: p = 1009, rep 0
pb = [r for r in jsonl(os.path.join(HERE, "results/arm_b_eds.jsonl"))
      if r["p"] == 1009 and r["rep"] == 0][0]
rb = jsonl(os.path.join(HERE, "replay/arm_b_replay.jsonl"))[0]
d = diff(strip(pb), strip(rb), "B[p=1009,rep=0]")
res.append({"arm": "B", "instance": "p=1009 rep=0",
            "identical_ignoring_wall": not d, "differences": d})

# arm R: the whole runs=3 report, which is one invocation of the ladder
pr = json.load(open(os.path.join(HERE, "results/arm_r_rho.json"), encoding="utf-8"))
rr = json.load(open(os.path.join(HERE, "replay/arm_r_replay.json"), encoding="utf-8"))
d = diff(strip(pr), strip(rr), "R")
res.append({"arm": "R", "instance": "prime 10,12,14,16 + koblitz 13,17,19, runs=3",
            "identical_ignoring_wall": not d, "differences": d})

verdict = {"control": "replay", "protocol": "PROTOCOL.md section 5",
           "time_keys_excluded": sorted(TIME_KEYS),
           "arms": res,
           "pass": all(a["identical_ignoring_wall"] for a in res)}
print(json.dumps(verdict, indent=1))
json.dump(verdict, open(os.path.join(HERE, "replay/REPLAY.json"), "w"), indent=1)
sys.exit(0 if verdict["pass"] else 1)
