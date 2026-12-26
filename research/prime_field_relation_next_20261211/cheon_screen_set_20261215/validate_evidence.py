#!/usr/bin/env python3
"""Validate the screen-set rows.

Producer-side validation glue over already-produced rows (permitted
non-arithmetic glue); not independent verification.  Checks:

1. byte-identical replay (results.json vs results-replay.json);
2. schema and summary invariants (P1 arms identical, P5 targets, all_valid);
3. P1 frozen continuity: arm A's ordered relation rows equal the frozen
   tail-screen panel's rows on every held-out prime (59..109) and the
   frozen lifting panel's rows on the dev primes (31, 43), plus arm A's
   rational tail and screen statistics equal the frozen tail-screen
   values on the held-out primes;
4. row-level losslessness: arms D, E and F (provenance field stripped)
   equal arm A on every prime;
5. independent recomputation of P2 (subset monotonicity), P3 (per-arm
   tail reduction), P4 (the stack) and the dev-phase rational
   re-certification control from the rows; the recomputed verdicts must
   match the driver's summary.
"""
from pathlib import Path
import hashlib
import json

ROOT = Path(__file__).resolve().parent
TAIL = ROOT.parent / "cheon_tail_screen_20261214" / "results.json"
LIFTING = ROOT.parent / "cheon_lifting" / "results.json"

HELD_OUT = [59, 83, 101, 103, 107, 109]
DEV = [31, 43]


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


raw_path = ROOT / "results.json"
replay_path = ROOT / "results-replay.json"
raw_bytes = raw_path.read_bytes()
replay_bytes = replay_path.read_bytes()
raw = json.loads(raw_bytes)
tail = json.loads(TAIL.read_bytes())
lifting = json.loads(LIFTING.read_bytes())

assert raw["schema"] == "cheon-screen-set.compact-evidence/v1"
assert raw["standing"] == "[pcc:unverified]"
assert raw["summary"]["all_valid"] is True, "a cell control failed"
assert raw["summary"]["P1_arms_identical_holds"] is True, "P1 arms disagree"
assert raw["summary"]["P5_targets_identical_holds"] is True, "target sets differ"

replay_identical = raw_bytes == replay_bytes

# Frozen reference rows, by prime.
tail_rows = {}
for row in tail["cells"]:
    tail_rows[row["cell"]["p"]] = row
lifting_rows = {}
for row in lifting["cells"]:
    lifting_rows[row["p"]] = row

# P1 frozen continuity: arm A equals the frozen references.
continuity_ok = True
continuity_detail = {}
for row in raw["per_prime"]:
    p = row["p"]
    mine = row["arm_a_relations"]
    if p in HELD_OUT:
        frozen = tail_rows.get(p)
        assert frozen is not None, f"no frozen tail-screen cell for p={p}"
        ok = mine == frozen["cell"]["relations"]
        ok = ok and row["arm_a"]["tail_rational_ops"] == frozen["tail_rational_ops"]
        ok = ok and row["arm_a"]["screen_rejections"] == frozen["screen_stats"]["cells_rejected"]
        ok = ok and row["arm_a"]["screen_passed"] == frozen["screen_stats"]["cells_passed"]
    elif p in DEV:
        frozen = lifting_rows.get(p)
        assert frozen is not None, f"no frozen lifting cell for p={p}"
        ok = mine == frozen["relations"]
    else:
        ok = False
    continuity_ok = continuity_ok and ok
    continuity_detail[p] = bool(ok)

# Row-level losslessness (P1's second half), recomputed from the rows.
lossless = True
for row in raw["per_prime"]:
    a = row["arm_a_relations"]
    lossless = lossless and row["arm_d_relations_stripped"] == a
    lossless = lossless and row["arm_e_relations_stripped"] == a
    lossless = lossless and row["arm_f_relations_stripped"] == a

# Independent recomputation of P2/P3/P4 and the dev re-certification.
p2 = True
p3 = True
p4 = True
for row in raw["per_prime"]:
    rej_a = row["arm_a"]["screen_rejections"]
    rej_d = row["arm_d"]["screen_rejections"]
    rej_e = row["arm_e"]["screen_rejections"]
    tail_a = row["arm_a"]["tail_rational_ops"]
    tail_d = row["arm_d"]["tail_rational_ops"]
    tail_e = row["arm_e"]["tail_rational_ops"]
    tail_f = row["arm_f"]["tail_rational_ops"]
    fires = row["arm_f"]["cert"]["fires"]
    # P2: theorem-backed subset monotonicity.
    if rej_d < rej_a or rej_e < rej_a:
        p2 = False
    # P3: per-arm tail inequalities.
    if not (tail_d <= tail_a and (rej_d == rej_a or tail_d < tail_a)):
        p3 = False
    if not (tail_e <= tail_a and (rej_e == rej_a or tail_e < tail_a)):
        p3 = False
    if not ((fires == 0 and tail_f == tail_d) or (fires > 0 and tail_f < tail_d)):
        p3 = False
    # P4: the stack vs the frozen pair on active primes.
    active = rej_a > 0 or rej_d > 0 or fires > 0
    if active:
        if not tail_f < tail_a:
            p4 = False
    else:
        if tail_f != tail_a:
            p4 = False

# Dev-phase rational re-certification control.
recheck_ok = True
for row in raw["per_prime"]:
    if row["p"] in DEV:
        cert = row["arm_f"]["cert"]
        if cert["dev_rational_rechecks"] != cert["dev_rational_agreements"]:
            recheck_ok = False

# P5: target rows identical and correct on both arms.
p5 = True
for row in raw["target_controls"]:
    p5 = p5 and row["identical"] is True
    p5 = p5 and row["arm_a"]["all_returned_candidates_correct"] is True
    p5 = p5 and row["arm_f"]["all_returned_candidates_correct"] is True

summary = raw["summary"]
verdicts_match = (
    p2 == summary["P2_subset_monotonicity_holds"]
    and p3 == summary["P3_tail_reduction_holds"]
    and p4 == summary["P4_stack_holds"]
    and p5 == summary["P5_targets_identical_holds"]
)

validation = {
    "schema": "cheon-screen-set.producer-validation/v1",
    "valid": bool(
        replay_identical and continuity_ok and lossless and recheck_ok and verdicts_match
    ),
    "independent": False,
    "standing": "[pcc:unverified]",
    "checks": [
        "byte replay comparison",
        "schema and summary invariants (all_valid, P1 arms, P5 targets)",
        "P1 frozen continuity: arm A rows equal the frozen tail-screen (held-out) and lifting (dev) references, with matching tails and screen statistics",
        "row-level losslessness: arms D, E and F equal arm A on every prime",
        "independent recomputation of P2/P3/P4 verdicts matches the driver summary",
        "dev-phase rational re-certification agrees on every recheck",
    ],
    "raw_sha256": digest(raw_path),
    "replay_sha256": digest(replay_path),
    "replay_byte_identical": replay_identical,
    "frozen_tail_screen_reference_sha256": digest(TAIL),
    "frozen_lifting_reference_sha256": digest(LIFTING),
    "P1_frozen_continuity_holds": bool(continuity_ok),
    "continuity_by_prime": continuity_detail,
    "row_level_losslessness": bool(lossless),
    "dev_rational_recertification_agrees": bool(recheck_ok),
    "P2_subset_monotonicity": bool(p2),
    "P3_tail_reduction": bool(p3),
    "P4_stack": bool(p4),
    "verdicts_recomputed_match": bool(verdicts_match),
    "per_prime_compact": [
        {
            "p": row["p"],
            "phase": row["phase"],
            "relations": row["arm_a"]["relations"],
            "tail": {"A": row["arm_a"]["tail_rational_ops"], "D": row["arm_d"]["tail_rational_ops"],
                     "E": row["arm_e"]["tail_rational_ops"], "F": row["arm_f"]["tail_rational_ops"]},
            "rejections": {"A": row["arm_a"]["screen_rejections"], "D": row["arm_d"]["screen_rejections"],
                           "E": row["arm_e"]["screen_rejections"], "F": row["arm_f"]["screen_rejections"]},
            "passed": {"A": row["arm_a"]["screen_passed"], "D": row["arm_d"]["screen_passed"],
                       "E": row["arm_e"]["screen_passed"], "F": row["arm_f"]["screen_passed"]},
            "cert": row["arm_f"]["cert"],
        }
        for row in raw["per_prime"]
    ],
}
(ROOT / "validation.json").write_text(json.dumps(validation, indent=2) + "\n")
print(json.dumps(
    {k: validation[k] for k in
     ("valid", "replay_byte_identical", "P1_frozen_continuity_holds",
      "row_level_losslessness", "dev_rational_recertification_agrees",
      "P2_subset_monotonicity", "P3_tail_reduction", "P4_stack",
      "verdicts_recomputed_match", "raw_sha256")}, indent=1))
for c in validation["per_prime_compact"]:
    print(f"p={c['p']} ({c['phase'][:4]}): relations={c['relations']} "
          f"tails A/D/E/F={c['tail']['A']}/{c['tail']['D']}/{c['tail']['E']}/{c['tail']['F']} "
          f"rejections A/D/E/F={c['rejections']['A']}/{c['rejections']['D']}/{c['rejections']['E']}/{c['rejections']['F']} "
          f"cert fires={c['cert']['fires']}/{c['cert']['cells_screened']} "
          f"rechecks={c['cert']['dev_rational_rechecks']}")
