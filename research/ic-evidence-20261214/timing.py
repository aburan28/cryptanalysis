"""Paired resampling of published n=83 timings. Run with assertions enabled."""

import base64
import json
import math
import random
import statistics
from collections import defaultdict
from pathlib import Path

repo = Path(__file__).resolve().parents[2]
panel = repo / "experiments/koblitz-n83-fo2d4-20261108"
run = panel / "run_github_42450569196/panel"


def load(path):
    raw = path.read_bytes()
    if path.suffix == ".txt":
        assert raw.startswith(b"raw_b64=")
        raw = base64.b64decode(raw.splitlines()[0].split(b"=", 1)[1])
    return json.loads(raw)


stats = load(run / "result.json")["statistics"]
schedule = load(panel / "schedule.json")
matched = {}
for segment in schedule["segments"]:
    for spec in segment["runs"]:
        if spec["arm"] != "rT":
            continue
        name = f"{spec['serial']:05}.stdout.txt"
        row = load(run / "runs" / name)
        assert (
            row["point"] == spec["point"] and row["arm"] == "rT" and not row["issues"]
        )
        assert spec["point_id"] not in matched
        matched[spec["point_id"]] = {
            k: row["fields"][k] for k in ("setup_ms", "online_ms")
        }
st = stats
rho = {n: sum(t.values()) for n, t in matched.items()}
ic = defaultdict(list)
for p in st["per_pair"]:
    ic[p["unit"]].append(p["e2e_B_ms"])
assert set(rho) == set(ic) and len(rho) == 12 and all(len(p) == 3 for p in ic.values())
assert math.isclose(statistics.mean(rho.values()), st["rho_mean_cold_ms"])
pts = [(statistics.mean(ic[n]), rho[n]) for n in sorted(ic)]


def ratio(sample):
    return sum(x for x, y in sample) / sum(y for x, y in sample)


g = ratio(pts)
assert math.isclose(g, st["e2e_cold_gap_over_rT"]["B"])
rng = random.Random(20261214)
draws = sorted(ratio(rng.choices(pts, k=12)) for _ in range(50000))
leave = [ratio(pts[:i] + pts[i + 1 :]) for i in range(12)]
print(
    "IC/rho",
    g,
    "95% point-bootstrap",
    draws[1249],
    draws[48749],
    "leave-one-out range",
    min(leave),
    max(leave),
)
print("IC slower on", sum(x > y for x, y in pts), "of 12 points")
m = st["mean_per_side"]["B"]
t = m["e2e"]
ref = statistics.mean(rho.values())
assert math.isclose(t, statistics.mean(x for x, y in pts))
assert math.isclose(t, m["rank_stage"] + m["cold"])
print("IC ms", t, "rho ms", ref, "overall saving required", 1 - 1 / g)
for key in ("rank_stage", "index_build"):
    print(key, m[key] / t, "zero-cost ratio", (t - m[key]) / ref)
both = m["index_build"] + m["rank_stage"]
print(
    "Combined share",
    both / t,
    "time reduction needed",
    (t - ref) / both,
    "common speedup",
    both / (both - t + ref),
)
