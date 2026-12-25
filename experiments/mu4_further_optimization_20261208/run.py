#!/usr/bin/env python3
"""Bounded paired diagnostic; records failures before stopping."""
import hashlib
import json
import os
from pathlib import Path
import statistics
import subprocess
import sys
import time

old, new, expected_new, output = sys.argv[1:]
expected_old = "f9c4fe92354c3f42792e469b52b8161432c0af6848ef4bae77338d6c9af867c1"
for binary, expected in [(old, expected_old), (new, expected_new)]:
    if hashlib.sha256(Path(binary).read_bytes()).hexdigest() != expected:
        raise SystemExit("binary hash mismatch")
out = Path(output)
out.mkdir()
arms = [("native-a", new, "enumerate"), ("old-native", old, "enumerate"),
        ("old-fast", old, "mu4-enumerate-fast"),
        ("prepared", new, "mu4-enumerate-fast"), ("native-b", new, "enumerate")]
rows = []
for round_no in range(6):
    for arm, binary, solver in (arms if round_no % 2 == 0 else reversed(arms)):
        cmd = [binary, "run", "--json", "--degree", "9", "--curve-a", "0", "--subfield", "1",
               "--curve-b", "1", "--known-log", "3", "--seed", "42", "--factor-index", "0",
               "--summands", "2", "--max-trials", "5000", "--solver", solver, "--batch", "1"]
        stem = out / f"round-{round_no:02}-{arm}"
        start = time.monotonic()
        try:
            result = subprocess.run(cmd, capture_output=True, timeout=30,
                                    env={**os.environ, "RAYON_NUM_THREADS": "1"})
            stdout, stderr, code = result.stdout, result.stderr, result.returncode
        except subprocess.TimeoutExpired as exc:
            stdout, stderr, code = exc.stdout or b"", exc.stderr or b"", 124
        wall = time.monotonic() - start
        stem.with_suffix(".stdout.json").write_bytes(stdout)
        stem.with_suffix(".stderr.txt").write_bytes(stderr)
        stem.with_suffix(".meta.json").write_text(json.dumps({"command": cmd, "exit": code, "wall_s": wall}))
        if code:
            raise SystemExit(f"{stem}: exit {code}")
        data = json.loads(stdout)
        assert data["status"] == "complete" and data["result"]["verified"] is True
        assert data["result"]["expected"] == "3" and data["result"]["recovered"] == "3"
        assert data["parameters"]["point"] == {"x": "0x6e", "y": "0x12f"}
        counts = data["counts"]
        assert counts["inconsistent_relations"] == 0 and counts["verification_failures"] == 0
        assert (counts["trials"], counts["relations"], counts["factor_base_points"], counts["columns"]) == (3, 3, 55, 3)
        if arm == "prepared":
            assert counts["mu4_fast_attempts"] > 0 and counts["mu4_fallback_attempts"] == 0
        rows.append({"round": round_no, "arm": arm, "wall_s": wall,
                     "cpu_s": data["resources"]["cpu_seconds"],
                     "relation_s": data["timing_seconds"]["relation_collection"],
                     "counts": counts})
medians = {arm: {key: statistics.median(r[key] for r in rows if r["round"] and r["arm"] == arm)
                 for key in ("wall_s", "cpu_s", "relation_s")}
           for arm, _, _ in arms}
summary = {"old_sha256": expected_old, "new_sha256": expected_new, "rows": rows, "medians": medians}
(out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
print(json.dumps(medians, indent=2))
