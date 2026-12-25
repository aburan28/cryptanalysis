#!/usr/bin/env python3
"""Read results-summary.json and emit Otto metrics to $OTTO_METRICS."""
import json
import os
import sys
from pathlib import Path

arm = "rho"
for i, a in enumerate(sys.argv):
    if a == "--arm" and i + 1 < len(sys.argv):
        arm = sys.argv[i + 1]

data_path = Path(__file__).resolve().parent.parent / "results-summary.json"
data = json.loads(data_path.read_text())
r20 = [r for r in data["rungs"] if r["p"] == 1048583][0]
slopes = data["scaling_exponents"]

if arm == "rho" or arm == "aa":
    ops = int(round(r20["median_ops_rho"]))
    slope_milli = int(round(slopes["cyclefree_pollard_rho"]["slope"] * 1000))
elif arm == "gd_n3":
    ops = int(round(r20["median_ops_gd_n3"]))
    slope_milli = int(round(slopes["minors_guess_determine_direct_n3"]["slope"] * 1000))
elif arm == "scan_n3":
    ops = int(round(r20["median_ops_scan_n3"]))
    slope_milli = int(round(slopes["minors_cofactor_scan_n3"]["slope"] * 1000))
else:
    raise SystemExit(f"unknown arm: {arm}")

payload = {
    "ops_20b": ops,
    "slope_milli": slope_milli,
    "falsifier_fired": 1 if data["falsifier"]["fired"] else 0,
}

metrics_path = os.environ.get("OTTO_METRICS")
if metrics_path:
    Path(metrics_path).write_text(json.dumps(payload))
print(json.dumps(payload))
