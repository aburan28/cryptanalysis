#!/usr/bin/env python3
"""B5 verification driver: run b5_verify_kernel.py on every search candidate.

Reads the candidate JSON lines from search_full.json (the orbit-scan filter
output), runs the independent point-level verifier on each, and writes one
JSON line per candidate to verify_results.jsonl. The verifier is the ground
truth for the kernel of the 6-step composition; the scan is only a superset
filter (it counts all x in F_p, curve or not, and its kernel_x is an upper
bound on the true kernel x-count).
"""
import json
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).parent
cands = []
p_search = None
with open(HERE / "search_full.json") as f:
    for line in f:
        line = line.strip()
        if line.startswith('{"x0"'):
            cands.append(json.loads(line))
        elif line.startswith('{"p":'):
            p_search = json.loads(line)["p"]
assert p_search is not None, "search summary line missing"

print(f"verifying {len(cands)} candidates", file=sys.stderr)
out = open(HERE / "verify_results.jsonl", "w")
for i, c in enumerate(cands):
    r = subprocess.run(
        [sys.executable, str(HERE / "b5_verify_kernel.py"),
         str(p_search), str(c["x0"]), str(c["a"]), str(c["b"])],
        capture_output=True, text=True, timeout=300,
    )
    if r.returncode != 0:
        out.write(json.dumps({"error": r.stderr[-200:], **c}) + "\n")
        out.flush()
        continue
    v = json.loads(r.stdout)
    v.update({"scan_kernel_x": c["kernel_x"], "E": c["E"]})
    out.write(json.dumps(v) + "\n")
    out.flush()
    if (i + 1) % 20 == 0:
        print(f"  {i+1}/{len(cands)}", file=sys.stderr)
out.close()
print("done", file=sys.stderr)