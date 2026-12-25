#!/usr/bin/env python3
import json, os, subprocess, sys
here = os.path.dirname(os.path.abspath(__file__))
bin_path = os.path.join(here, "..", "native", "target", "release", "lattice_ic_lemmat")
arm = sys.argv[1]
seed = os.environ.get("OTTO_SEED", "2026122101")
res = subprocess.run([bin_path, "--mode", "otto", "--arm", arm, "--seed", seed], check=True, text=True, capture_output=True)
data = json.loads(res.stdout.strip())
metrics_path = os.environ.get("OTTO_METRICS")
if metrics_path:
    with open(metrics_path, "w") as fh:
        json.dump(data, fh)
print(res.stdout.strip())
