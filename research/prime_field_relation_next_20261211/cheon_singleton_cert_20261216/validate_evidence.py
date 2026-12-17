#!/usr/bin/env python3
"""Validate the singleton-cert rows.

Producer-side validation glue over already-produced rows (permitted
non-arithmetic glue); not independent verification.  Checks:

1. byte-identical replay (results.json vs results-replay.json);
2. schema and summary invariants (P1 arms identical, P5 targets, all_valid);
3. P1 frozen continuity: arm A's ordered relation rows equal the frozen
   tail-screen panel's rows on every held-out prime (59..109) and the
   frozen lifting panel's rows on the dev primes (31, 43), plus arm A's
   rational tail and screen statistics equal the frozen tail-screen
   values on the held-out primes;
4. P1 cross-study continuity: arm F reproduces the screen-set study's
   frozen arm-F numbers exactly on every prime (relation count, rational
   tail, rejection and pass counts, and the full certification-screen
   statistic block);
5. row-level losslessness: arms F, G and H (provenance field stripped)
   equal arm A on every prime;
6. independent recomputation of P2 (subset monotonicity), the exact
   cross-study rejection equalities against the frozen screen-set
   arm-D/arm-E counts, P3a (tail shape), P3b (the dominance bet), P4
   (the stack) and the dev-phase rational re-certification control from
   the rows; the recomputed verdicts must match the driver's summary.
"""
from pathlib import Path
import hashlib
import json

ROOT = Path(__file__).resolve().parent
TAIL = ROOT.parent / "cheon_tail_screen_20261214" / "results.json"
LIFTING = ROOT.parent / "cheon_lifting" / "results.json"
SCREEN_SET = ROOT.parent / "cheon_screen_set_20261215" / "results.json"

HELD_OUT = [59, 83, 101, 103, 107, 109]
DEV = [31, 43]
# Arm-name case map: verdict letters are uppercase, JSON keys lowercase.
lower = {"A": "a", "F": "f", "G": "g", "H": "h"}
# Primes where the screen-set study measured tail(E) < tail(D) (the
# dominance bet of P3b is strict there) and where it measured equality.
P3B_STRICT = [101, 103, 107]
P3B_EQUAL = [31, 43, 59, 83, 109]


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


raw_path = ROOT / "results.json"
replay_path = ROOT / "results-replay.json"
raw_bytes = raw_path.read_bytes()
replay_bytes = replay_path.read_bytes()
raw = json.loads(raw_bytes)
tail = json.loads(TAIL.read_bytes())
lifting = json.loads(LIFTING.read_bytes())
screen_set = json.loads(SCREEN_SET.read_bytes())

assert raw["schema"] == "cheon-singleton-cert.compact-evidence/v1"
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
screen_set_rows = {}
for row in screen_set["per_prime"]:
    screen_set_rows[row["p"]] = row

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

# P1 cross-study continuity: arm F equals the frozen screen-set arm F.
cross_study_ok = True
cross_study_detail = {}
for row in raw["per_prime"]:
    p = row["p"]
    frozen = screen_set_rows.get(p)
    assert frozen is not None, f"no frozen screen-set row for p={p}"
    ff = frozen["arm_f"]
    mf = row["arm_f"]
    ok = mf["relations"] == ff["relations"]
    ok = ok and mf["tail_rational_ops"] == ff["tail_rational_ops"]
    ok = ok and mf["screen_rejections"] == ff["screen_rejections"]
    ok = ok and mf["screen_passed"] == ff["screen_passed"]
    ok = ok and mf["cert"] == ff["cert"]
    cross_study_ok = cross_study_ok and ok
    cross_study_detail[p] = bool(ok)

# Row-level losslessness (P1's second half), recomputed from the rows.
lossless = True
for row in raw["per_prime"]:
    a = row["arm_a_relations"]
    lossless = lossless and row["arm_f_relations_stripped"] == a
    lossless = lossless and row["arm_g_relations_stripped"] == a
    lossless = lossless and row["arm_h_relations_stripped"] == a

# Independent recomputation of P2, the exact cross-study equalities,
# P3a/P3b, P4 and the dev re-certification.
p2 = True
p2_equalities = True
p3a = True
p3b = True
p4 = True
for row in raw["per_prime"]:
    p = row["p"]
    rej_a = row["arm_a"]["screen_rejections"]
    rej_f = row["arm_f"]["screen_rejections"]
    rej_g = row["arm_g"]["screen_rejections"]
    rej_h = row["arm_h"]["screen_rejections"]
    tail_a = row["arm_a"]["tail_rational_ops"]
    tail_f = row["arm_f"]["tail_rational_ops"]
    tail_g = row["arm_g"]["tail_rational_ops"]
    tail_h = row["arm_h"]["tail_rational_ops"]
    fires = row["arm_g"]["cert"]["fires"]
    frozen = screen_set_rows[p]
    # P2: theorem-backed subset monotonicity.
    if rej_f < rej_a or rej_g < rej_a or rej_h < rej_a:
        p2 = False
    # Exact cross-study equalities: the cert screen runs after the
    # dependency screen, so the rejection counts must match the frozen
    # screen-set arm-D/arm-E counts exactly.
    if rej_f != frozen["arm_d"]["screen_rejections"]:
        p2_equalities = False
    if rej_g != frozen["arm_e"]["screen_rejections"]:
        p2_equalities = False
    if rej_h != frozen["arm_e"]["screen_rejections"]:
        p2_equalities = False
    # P3a: per-arm tail inequalities.
    if not (tail_g <= tail_a and (rej_g == rej_a or tail_g < tail_a)):
        p3a = False
    if not (tail_h <= tail_a and (rej_h == rej_a or tail_h < tail_a)):
        p3a = False
    # P3b: the measured dominance bet.
    if p in P3B_STRICT:
        if not tail_g < tail_f:
            p3b = False
    elif p in P3B_EQUAL:
        if not tail_g == tail_f:
            p3b = False
    else:
        p3b = False
    # P4: the stack vs the frozen pair on active primes.
    active = rej_a > 0 or rej_g > 0 or fires > 0
    if active:
        if not tail_g < tail_a:
            p4 = False
    else:
        if tail_g != tail_a:
            p4 = False

# Dev-phase rational re-certification control on all three cert arms.
recheck_ok = True
for row in raw["per_prime"]:
    if row["p"] in DEV:
        for arm in ("arm_f", "arm_g", "arm_h"):
            cert = row[arm]["cert"]
            if cert["dev_rational_rechecks"] != cert["dev_rational_agreements"]:
                recheck_ok = False

# P5: target rows identical and correct on both arms.
p5 = True
for row in raw["target_controls"]:
    p5 = p5 and row["identical"] is True
    p5 = p5 and row["arm_a"]["all_returned_candidates_correct"] is True
    p5 = p5 and row["arm_g"]["all_returned_candidates_correct"] is True

summary = raw["summary"]
verdicts_match = (
    p2 == summary["P2_subset_monotonicity_holds"]
    and (p3a and p3b) == summary["P3_tail_reduction_holds"]
    and p3a == summary["P3a_tail_shape_holds"]
    and p3b == summary["P3b_dominance_bet_holds"]
    and p4 == summary["P4_stack_holds"]
    and p5 == summary["P5_targets_identical_holds"]
)

validation = {
    "schema": "cheon-singleton-cert.producer-validation/v1",
    "valid": bool(
        replay_identical
        and continuity_ok
        and cross_study_ok
        and lossless
        and recheck_ok
        and verdicts_match
        and p2_equalities
    ),
    "independent": False,
    "standing": "[pcc:unverified]",
    "checks": [
        "byte replay comparison",
        "schema and summary invariants (all_valid, P1 arms, P5 targets)",
        "P1 frozen continuity: arm A rows equal the frozen tail-screen (held-out) and lifting (dev) references, with matching tails and screen statistics",
        "P1 cross-study continuity: arm F equals the frozen screen-set arm-F numbers exactly, including the full certification statistic block",
        "row-level losslessness: arms F, G and H equal arm A on every prime",
        "independent recomputation of P2/P3a/P3b/P4 verdicts matches the driver summary",
        "exact cross-study rejection equalities against the frozen screen-set arm-D/arm-E counts",
        "dev-phase rational re-certification agrees on every recheck",
    ],
    "raw_sha256": digest(raw_path),
    "replay_sha256": digest(replay_path),
    "replay_byte_identical": replay_identical,
    "frozen_tail_screen_reference_sha256": digest(TAIL),
    "frozen_lifting_reference_sha256": digest(LIFTING),
    "frozen_screen_set_reference_sha256": digest(SCREEN_SET),
    "P1_frozen_continuity_holds": bool(continuity_ok),
    "continuity_by_prime": continuity_detail,
    "P1_cross_study_continuity_holds": bool(cross_study_ok),
    "cross_study_by_prime": cross_study_detail,
    "row_level_losslessness": bool(lossless),
    "dev_rational_recertification_agrees": bool(recheck_ok),
    "P2_subset_monotonicity": bool(p2),
    "P2_exact_cross_study_equalities": bool(p2_equalities),
    "P3a_tail_shape": bool(p3a),
    "P3b_dominance_bet": bool(p3b),
    "P4_stack": bool(p4),
    "verdicts_recomputed_match": bool(verdicts_match),
    "per_prime_compact": [
        {
            "p": row["p"],
            "phase": row["phase"],
            "relations": row["arm_a"]["relations"],
            "tail": {k: row[f"arm_{lower[k]}"]["tail_rational_ops"] for k in "AFGH"},
            "rejections": {k: row[f"arm_{lower[k]}"]["screen_rejections"] for k in "AFGH"},
            "passed": {k: row[f"arm_{lower[k]}"]["screen_passed"] for k in "AFGH"},
            "cert_f": row["arm_f"]["cert"],
            "cert_g": row["arm_g"]["cert"],
            "cert_h": row["arm_h"]["cert"],
        }
        for row in raw["per_prime"]
    ],
}
(ROOT / "validation.json").write_text(json.dumps(validation, indent=2) + "\n")
print(json.dumps(
    {k: validation[k] for k in
     ("valid", "replay_byte_identical", "P1_frozen_continuity_holds",
      "P1_cross_study_continuity_holds", "row_level_losslessness",
      "dev_rational_recertification_agrees", "P2_subset_monotonicity",
      "P2_exact_cross_study_equalities", "P3a_tail_shape",
      "P3b_dominance_bet", "P4_stack", "verdicts_recomputed_match",
      "raw_sha256")}, indent=1))
for c in validation["per_prime_compact"]:
    print(f"p={c['p']} ({c['phase'][:4]}): relations={c['relations']} "
          f"tails A/F/G/H={c['tail']['A']}/{c['tail']['F']}/{c['tail']['G']}/{c['tail']['H']} "
          f"rejections A/F/G/H={c['rejections']['A']}/{c['rejections']['F']}/{c['rejections']['G']}/{c['rejections']['H']} "
          f"cert G fires={c['cert_g']['fires']}/{c['cert_g']['cells_screened']} "
          f"skips={c['cert_g']['skips']} inconc={c['cert_g']['inconclusive']} "
          f"cert H fires={c['cert_h']['fires']}/{c['cert_h']['cells_screened']} "
          f"skips={c['cert_h']['skips']} inconc={c['cert_h']['inconclusive']} "
          f"rechecks F/G/H={c['cert_f']['dev_rational_rechecks']}/{c['cert_g']['dev_rational_rechecks']}/{c['cert_h']['dev_rational_rechecks']}")