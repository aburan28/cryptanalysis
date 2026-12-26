#!/usr/bin/env python3
"""Merge the six per-prime replay outputs into the full-panel JSON and
require byte-identity with the sequential run-1 output.

The driver processes primes sequentially and is deterministic per prime;
the replay runs each prime as an independent process (same inputs, same
binary).  This script reassembles the per-prime regime rows and target
rows in prime order, recomputes the driver's summary with the same logic,
serializes with the same pretty format (verified byte-exact by round-trip)
and compares against run 1.  A mismatch is a real non-determinism or a
merge defect -- investigate, never paper over.
"""
import json
import sys
from pathlib import Path

PRIMES = [43, 101, 131, 353, 461, 563]
OUT_DIR = Path("/tmp/opencode")
RUN1 = OUT_DIR / "regime-run1.json"

rows = []
targets = []
for p in PRIMES:
    d = json.loads((OUT_DIR / f"replay2-{p}-out.json").read_bytes())
    assert d["schema"] == "cheon-widening-regime.compact-evidence/v1", f"p={p}: schema"
    assert len(d["regime"]) == 1, f"p={p}: expected one regime row"
    assert len(d["target_controls"]) == 1, f"p={p}: expected one target row"
    rows.append(d["regime"][0])
    targets.append(d["target_controls"][0])

# Recompute the driver's summary with the same logic.
p1 = all(
    r["relations_identical_box_vs_selector_bound8"]
    and r["targets_identical_box_vs_selector_bound8"]
    for r in rows
)
counts_per_prime = [
    [a["summary"]["certified_global_relations"] for a in r["bounds"]] for r in rows
]
p2_monotone = all(
    all(c[i] <= c[i + 1] for i in range(len(c) - 1)) for c in counts_per_prime
)
p2_strict = any(
    any(c[i] < c[i + 1] for i in range(len(c) - 1)) for c in counts_per_prime
)
p3 = any(
    a["bound"] >= 16 and a["summary"]["rank_beyond_degree_through_three"] > 0
    for r in rows
    for a in r["bounds"]
)
p4 = all(
    t["box"]["all_returned_candidates_correct"]
    and t["selector"]["all_returned_candidates_correct"]
    for t in targets
)
new_relations = [
    next(
        a["summary"]["certified_global_relations"]
        for a in r["bounds"]
        if a["bound"] == 8
    )
    for r in rows
    if r["role"].startswith("new")
]
p5 = bool(new_relations) and sum(new_relations) <= 4 and 0 in new_relations
all_valid = all(
    a["summary"]["valid"] for r in rows for a in r["bounds"]
)

doc = {
    "schema": "cheon-widening-regime.compact-evidence/v1",
    "study_id": "CHEON-WIDENING-REGIME-20261215",
    "source_curve": "y^2=x(x^2-x+16)",
    "screen_primes": [1009, 1013],
    "bounds": [8, 16, 32],
    "summary": {
        "P1_arms_identical_holds": p1,
        "P1_frozen_continuity": "delegated to the committed validation script against the frozen selector+screen results",
        "P2_monotonicity_holds": p2_monotone,
        "P2_strict_increase_somewhere": p2_strict,
        "P3_non_alias_positive_holds": p3,
        "P4_targets_correct": p4,
        "P5_starvation_holds": p5,
        "new_prime_bound8_relations": new_relations,
        "primes": len(rows),
        "all_valid": all_valid,
    },
    "regime": rows,
    "target_controls": targets,
    "scope": "Deterministic widening-regime successor to the merged cost line; the screen changes cost, never relation output; not an asymptotic or deployed-target claim.",
    "standing": "[pcc:unverified]",
}
merged = (json.dumps(doc, sort_keys=True, indent=2) + "\n").encode()
run1 = RUN1.read_bytes()
if merged == run1:
    print("MERGED REPLAY: BYTE-IDENTICAL to run 1")
    sys.exit(0)
else:
    print("MERGED REPLAY DIFFERS from run 1")
    # locate the first difference for diagnosis
    for i, (a, b) in enumerate(zip(merged, run1)):
        if a != b:
            print(f"first diff at byte {i}:")
            print("merged:", merged[max(0, i - 60):i + 60])
            print("run1:  ", run1[max(0, i - 60):i + 60])
            break
    print("len merged:", len(merged), "len run1:", len(run1))
    sys.exit(1)