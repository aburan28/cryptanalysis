#!/usr/bin/env python3
"""Validate the widening-regime rows.

Producer-side validation glue over already-produced rows (permitted
non-arithmetic glue); not independent verification.  Checks:

1. byte-identical replay (results.json vs results-replay.json);
2. schema and summary invariants (P1 arms identical, P4 targets correct,
   all_valid);
3. P1 frozen continuity: on p=43 and p=101 the bound-8 selector+screen
   arm's certified relation rows equal the frozen selector+screen panel's
   rows (deep, ordered equality);
4. P2 monotonicity and P3/P5 verdicts are recomputed independently from
   the rows and must match the driver's summary.
"""
from pathlib import Path
import hashlib
import json

ROOT = Path(__file__).resolve().parent
SELECTOR = ROOT.parent / "cheon_silent_selector_20261214" / "results.json"
LIFTING = ROOT.parent / "cheon_lifting" / "results.json"


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


raw_path = ROOT / "results.json"
replay_path = ROOT / "results-replay.json"
raw_bytes = raw_path.read_bytes()
replay_bytes = replay_path.read_bytes()
raw = json.loads(raw_bytes)
selector = json.loads(SELECTOR.read_bytes())

assert raw["schema"] == "cheon-widening-regime.compact-evidence/v1"
assert raw["standing"] == "[pcc:unverified]"
assert raw["summary"]["all_valid"] is True, "a cell control failed"
assert raw["summary"]["P1_arms_identical_holds"] is True, "P1 arms disagree"
assert raw["summary"]["P4_targets_correct"] is True, "a target candidate was wrong"

replay_identical = raw_bytes == replay_bytes

# Frozen reference rows, by prime.  The selector panel's dev-phase rows are
# flag-only; the p=43 relation rows live in the frozen lifting panel (the
# selector driver asserts its p=43 rows equal the box rows there).  The
# p=101 rows are in the selector panel's held-out cells.
selector = json.loads(SELECTOR.read_bytes())
lifting = json.loads(LIFTING.read_bytes())
frozen_rows = {}
for row in lifting["cells"]:
    frozen_rows[row["p"]] = row["relations"]
for row in selector["cells"]:
    cell = row.get("cell", row)
    frozen_rows[cell["p"]] = cell["relations"]

continuity_ok = True
for row in raw["regime"]:
    p = row["p"]
    if p not in (43, 101):
        continue
    bound8 = next(a for a in row["bounds"] if a["bound"] == 8)
    frozen = frozen_rows.get(p)
    assert frozen is not None, f"no frozen selector rows for p={p}"
    if bound8["relations"] != frozen:
        continuity_ok = False

# Independent recomputation of P2/P3/P5.
p2_monotone = True
p2_strict = False
p3_positive = False
for row in raw["regime"]:
    counts = [a["summary"]["certified_global_relations"] for a in row["bounds"]]
    if any(counts[i] > counts[i + 1] for i in range(len(counts) - 1)):
        p2_monotone = False
    if any(counts[i] < counts[i + 1] for i in range(len(counts) - 1)):
        p2_strict = True
    if any(
        a["bound"] >= 16 and a["summary"]["rank_beyond_degree_through_three"] > 0
        for a in row["bounds"]
    ):
        p3_positive = True
new_relations = [
    next(a["summary"]["certified_global_relations"] for a in row["bounds"] if a["bound"] == 8)
    for row in raw["regime"]
    if row["role"].startswith("new")
]
p5 = bool(new_relations) and sum(new_relations) <= 4 and 0 in new_relations

summary = raw["summary"]
verdicts_match = (
    bool(p2_monotone) == summary["P2_monotonicity_holds"]
    and bool(p2_strict) == summary["P2_strict_increase_somewhere"]
    and bool(p3_positive) == summary["P3_non_alias_positive_holds"]
    and bool(p5) == summary["P5_starvation_holds"]
    and new_relations == summary["new_prime_bound8_relations"]
)

validation = {
    "schema": "cheon-widening-regime.producer-validation/v1",
    "valid": bool(replay_identical and continuity_ok and verdicts_match),
    "independent": False,
    "standing": "[pcc:unverified]",
    "checks": [
        "byte replay comparison",
        "schema and summary invariants (all_valid, P1 arms, P4 targets)",
        "P1 frozen continuity: bound-8 rows equal the frozen references on p=43 (lifting panel) and p=101 (selector panel)",
        "independent recomputation of P2/P3/P5 verdicts matches the driver summary",
    ],
    "raw_sha256": digest(raw_path),
    "replay_sha256": digest(replay_path),
    "replay_byte_identical": replay_identical,
    "frozen_selector_reference_sha256": digest(SELECTOR),
    "frozen_lifting_reference_sha256": digest(LIFTING),
    "P1_frozen_continuity_holds": bool(continuity_ok),
    "verdicts_recomputed_match": bool(verdicts_match),
    "P2_monotonicity": bool(p2_monotone),
    "P2_strict_increase_somewhere": bool(p2_strict),
    "P3_non_alias_positive": bool(p3_positive),
    "P5_starvation": bool(p5),
    "new_prime_bound8_relations": new_relations,
    "regime_compact": [
        {
            "p": row["p"],
            "role": row["role"],
            "bound8_relations": next(
                a["summary"]["certified_global_relations"]
                for a in row["bounds"] if a["bound"] == 8
            ),
            "bound8_non_alias": next(
                a["summary"]["rank_beyond_degree_through_three"]
                for a in row["bounds"] if a["bound"] == 8
            ),
            "relations_by_bound": {
                str(a["bound"]): a["summary"]["certified_global_relations"]
                for a in row["bounds"]
            },
            "non_alias_by_bound": {
                str(a["bound"]): a["summary"]["rank_beyond_degree_through_three"]
                for a in row["bounds"]
            },
            "tail_by_bound": {str(a["bound"]): a["tail_rational_ops"] for a in row["bounds"]},
        }
        for row in raw["regime"]
    ],
}
(ROOT / "validation.json").write_text(json.dumps(validation, indent=2) + "\n")
print(json.dumps({k: validation[k] for k in
                  ("valid", "replay_byte_identical", "P1_frozen_continuity_holds",
                   "verdicts_recomputed_match", "P2_monotonicity",
                   "P3_non_alias_positive", "P5_starvation",
                   "new_prime_bound8_relations", "raw_sha256")}, indent=1))
for c in validation["regime_compact"]:
    print(f"p={c['p']} ({c['role'][:12]}): relations by bound {c['relations_by_bound']}, "
          f"non-alias {c['non_alias_by_bound']}, tails {c['tail_by_bound']}")