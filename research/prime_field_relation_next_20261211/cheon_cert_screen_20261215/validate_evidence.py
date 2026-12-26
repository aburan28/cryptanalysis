#!/usr/bin/env python3
"""Validate the certification-screen rows.

Producer-side validation glue over already-produced rows (permitted
non-arithmetic glue); not independent verification.  Checks:

1. byte-identical replay (results.json vs results-replay.json);
2. schema and summary invariants (P1 arms identical, P5 targets, all_valid);
3. P1 frozen continuity: arm A's ordered relation rows equal the frozen
   tail-screen panel's rows on every held-out prime (59..109) and the
   frozen lifting panel's rows on the dev primes (31, 43), plus arm A's
   rational tail and screen statistics equal the frozen tail-screen
   values on the held-out primes;
4. row-level losslessness: arms B and C (provenance field stripped) equal
   arm A on every prime;
5. independent recomputation of P2 (firing rate), P3 (tail reduction),
   P4 (third prime) and the dev-phase rational re-certification control
   from the rows; the recomputed verdicts must match the driver's summary.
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

assert raw["schema"] == "cheon-cert-screen.compact-evidence/v1"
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
        # Tail and screen statistics must also match.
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
    lossless = lossless and row["arm_b_relations_stripped"] == a
    lossless = lossless and row["arm_c_relations_stripped"] == a

# Independent recomputation of P2/P3/P4 and the dev re-certification.
p2 = True
p3 = True
p4_everywhere = True
for row in raw["per_prime"]:
    cert = row["arm_b"]["cert"]
    screened = cert["cells_screened"]
    fires = cert["fires"]
    if screened > 0 and fires * 10 < screened * 9:
        p2 = False
    tail_a = row["arm_a"]["tail_rational_ops"]
    tail_b = row["arm_b"]["tail_rational_ops"]
    if fires > 0:
        if not tail_b < tail_a:
            p3 = False
    elif tail_b != tail_a:
        p3 = False
    rej_a = row["arm_a"]["screen_rejections"]
    pass_a = row["arm_a"]["screen_passed"]
    rej_c = row["arm_c"]["screen_rejections"]
    pass_c = row["arm_c"]["screen_passed"]
    screened_a = rej_a + pass_a
    screened_c = rej_c + pass_c
    if screened_a == 0 or screened_c == 0:
        if rej_c < rej_a:
            p4_everywhere = False
    elif rej_c * screened_a < rej_a * screened_c:
        p4_everywhere = False
p4_103 = False
for row in raw["per_prime"]:
    if row["p"] == 103:
        rej_c = row["arm_c"]["screen_rejections"]
        pass_c = row["arm_c"]["screen_passed"]
        screened = rej_c + pass_c
        p4_103 = screened > 0 and rej_c * 10 >= screened * 6

# Dev-phase rational re-certification control.
recheck_ok = True
for row in raw["per_prime"]:
    if row["p"] in DEV:
        cert = row["arm_b"]["cert"]
        if cert["dev_rational_rechecks"] != cert["dev_rational_agreements"]:
            recheck_ok = False

# P5: target rows identical and correct on both arms.
p5 = True
for row in raw["target_controls"]:
    p5 = p5 and row["identical"] is True
    p5 = p5 and row["arm_a"]["all_returned_candidates_correct"] is True
    p5 = p5 and row["arm_b"]["all_returned_candidates_correct"] is True

summary = raw["summary"]
verdicts_match = (
    p2 == summary["P2_cert_screen_fires_holds"]
    and p3 == summary["P3_tail_reduction_holds"]
    and (p4_everywhere and p4_103) == summary["P4_third_prime_holds"]
    and p5 == summary["P5_targets_identical_holds"]
)

validation = {
    "schema": "cheon-cert-screen.producer-validation/v1",
    "valid": bool(
        replay_identical
        and continuity_ok
        and lossless
        and recheck_ok
        and verdicts_match
    ),
    "independent": False,
    "standing": "[pcc:unverified]",
    "checks": [
        "byte replay comparison",
        "schema and summary invariants (all_valid, P1 arms, P5 targets)",
        "P1 frozen continuity: arm A rows equal the frozen tail-screen (held-out) and lifting (dev) references, with matching tails and screen statistics",
        "row-level losslessness: arms B and C equal arm A on every prime",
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
    "P2_cert_screen_fires": bool(p2),
    "P3_tail_reduction": bool(p3),
    "P4_third_prime_everywhere": bool(p4_everywhere),
    "P4_third_prime_at_103": bool(p4_103),
    "verdicts_recomputed_match": bool(verdicts_match),
    "per_prime_compact": [
        {
            "p": row["p"],
            "phase": row["phase"],
            "relations": row["arm_a"]["relations"],
            "tail_a": row["arm_a"]["tail_rational_ops"],
            "tail_b": row["arm_b"]["tail_rational_ops"],
            "tail_c": row["arm_c"]["tail_rational_ops"],
            "cert": row["arm_b"]["cert"],
            "screen_rejections_a": row["arm_a"]["screen_rejections"],
            "screen_passed_a": row["arm_a"]["screen_passed"],
            "screen_rejections_c": row["arm_c"]["screen_rejections"],
            "screen_passed_c": row["arm_c"]["screen_passed"],
        }
        for row in raw["per_prime"]
    ],
}
(ROOT / "validation.json").write_text(json.dumps(validation, indent=2) + "\n")
print(json.dumps(
    {k: validation[k] for k in
     ("valid", "replay_byte_identical", "P1_frozen_continuity_holds",
      "row_level_losslessness", "dev_rational_recertification_agrees",
      "P2_cert_screen_fires", "P3_tail_reduction",
      "P4_third_prime_everywhere", "P4_third_prime_at_103",
      "verdicts_recomputed_match", "raw_sha256")}, indent=1))
for c in validation["per_prime_compact"]:
    print(f"p={c['p']} ({c['phase'][:4]}): relations={c['relations']} "
          f"tails A/B/C={c['tail_a']}/{c['tail_b']}/{c['tail_c']} "
          f"cert fires={c['cert']['fires']}/{c['cert']['cells_screened']} "
          f"rechecks={c['cert']['dev_rational_rechecks']}")
