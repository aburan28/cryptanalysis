#!/usr/bin/env python3
"""L3 correction (2026-12-03): cost ratios with the known steps' construction charged.

fbwalk.py's docstring says the construction of the known steps c P + d Q is
charged, but main() resets the operation counter after building them, so the
reported `ops` (and summary.json) cover the walk and its starts only.  This
script replays fbwalk.py's seeded setup (curve, known steps, targets), counts
the group operations of each known step's construction (two double-and-add
scalar multiplications and one addition, counted by fbwalk's own Curve), and
recomputes each arm's ratio over r = 0 with arm r charged for the 32 - r
known steps it uses (known[: 32 - r], as solve_one takes them).  Generating
the target Q = kP is not charged.  It asserts that the replayed setup equals
each cell's recorded `setup_ops`.

Bootstrap: analyze.py's percentile bootstrap (10,000 resamples), on its
analysis stream with the name "l3-bootstrap-known-steps-charged".
Writes summary_charged.json next to this script.
"""
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import analyze as A  # noqa: E402
import fbwalk as F  # noqa: E402


def main():
    res = json.load(open(HERE / "results.json"))
    arms = res["arms_r"]
    rng = A.stream("l3-bootstrap-known-steps-charged")
    out = {"schema": "rel-leads-l3-charged/v1", "charge": "arm r pays for its 32 - r known steps; Q = kP not charged",
           "instances": []}
    for inst in res["instances"]:
        name = inst["instance"]
        E, q, P = F.prime_order_curve(int(name[1:]), F.stream(1, name, "walk", "curve"))
        assert q == inst["q"] and list(P) == inst["P"]
        srng = F.stream(1, name, "walk", "steps")
        known = [(srng.randrange(q), srng.randrange(q)) for _ in range(F.NSTEPS)]
        trng = F.stream(1, name, "walk", "targets")
        ntargets = len({c["target_index"] for c in inst["cells"]})
        ks = [trng.randrange(1, q) for _ in range(ntargets)]
        costs = []
        for ti, k in enumerate(ks):
            E.ops = 0
            Q = E.mul(k, P)
            q_ops = E.ops
            per = []
            for c, d in known:
                E.ops = 0
                E.add(E.mul(c, P), E.mul(d, Q))
                per.append(E.ops)
            for c in inst["cells"]:
                if c["target_index"] == ti:
                    assert c["setup_ops"] == q_ops + sum(per), (name, ti)
            costs.append(per)
        base = {c["target_index"]: c["ops"] for c in inst["cells"] if c["r"] == 0}
        rows, xs, ys = [], [], []
        for r in arms:
            cs = sorted((c for c in inst["cells"] if c["r"] == r), key=lambda c: c["target_index"])
            logs = [math.log((c["ops"] + sum(costs[c["target_index"]][:F.NSTEPS - r]))
                             / (base[c["target_index"]] + sum(costs[c["target_index"]])))
                    for c in cs]
            gm = math.exp(sum(logs) / len(logs))
            lo, hi = A.boot(logs, rng) if r else (1.0, 1.0)
            rows.append({"r": r, "ratio_geomean": gm, "ratio_ci95": [lo, hi],
                         "ratio_over_sqrt_r_plus_1": gm / math.sqrt(r + 1), "cheaper_than_r0": hi < 1.0,
                         "mean_known_step_ops_charged": sum(sum(cc[:F.NSTEPS - r]) for cc in costs) / len(costs)})
            if r:
                xs.append(math.log(r + 1))
                ys.append(math.log(gm))
        mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
        slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
        out["instances"].append({"instance": name, "q": q, "arms": rows,
                                 "mean_r0_walk_ops": sum(base.values()) / len(base),
                                 "slope_log_ratio_vs_log_r_plus_1": slope})
    out["arms_cheaper_than_rho"] = [(i["instance"], a["r"]) for i in out["instances"] for a in i["arms"]
                                    if a["r"] and a["cheaper_than_r0"]]
    out["prediction_sqrt_within_30pct"] = all(0.7 <= a["ratio_over_sqrt_r_plus_1"] <= 1.3
                                              for i in out["instances"] for a in i["arms"] if a["r"])
    (HERE / "summary_charged.json").write_text(json.dumps(out, indent=1) + "\n")
    for i in out["instances"]:
        print(f"{i['instance']} q={i['q']} slope={i['slope_log_ratio_vs_log_r_plus_1']:.3f} "
              f"r0 walk ops {i['mean_r0_walk_ops']:.0f}")
        for a in i["arms"][1:]:
            print(f"   r={a['r']:2d} ratio={a['ratio_geomean']:5.2f} [{a['ratio_ci95'][0]:.2f}, "
                  f"{a['ratio_ci95'][1]:.2f}] /sqrt(r+1)={a['ratio_over_sqrt_r_plus_1']:.2f} "
                  f"steps charged {a['mean_known_step_ops_charged']:.0f}")
    print("arms cheaper than rho:", out["arms_cheaper_than_rho"],
          " prediction within ±30%:", out["prediction_sqrt_within_30pct"])


if __name__ == "__main__":
    main()
