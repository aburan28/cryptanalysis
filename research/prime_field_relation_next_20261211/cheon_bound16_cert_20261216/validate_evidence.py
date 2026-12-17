#!/usr/bin/env python3
"""Validate the bound-16 rows.

Producer-side validation glue over already-produced rows (permitted
non-arithmetic glue); not independent verification.  Checks:

1. byte-identical replay (results.json vs results-replay.json);
2. schema and summary invariants (P1 arms identical, P5 targets, all_valid);
3. row-level losslessness: arms F, G and H (provenance field stripped)
   equal arm A on every prime;
4. bound monotonicity against the frozen bound-8 singleton-cert evidence
   (box containment + exhaustive enumeration; subset monotonicity of the
   witness box): per arm and per prime, relations(bound 16) >=
   relations(bound 8) and rejections(bound 16) <= rejections(bound 8);
5. independent recomputation of P2 (subset monotonicity), P3 (tail
   shape), P4 (the stack) and the dev-phase rational re-certification
   control from the rows; the recomputed verdicts must match the
   driver's summary;
6. the interaction measurement (tail(G) versus tail(F) and the
   inconclusive counts per prime) is recorded, not judged.
"""
from pathlib import Path
import hashlib
import json

ROOT = Path(__file__).resolve().parent
SINGLETON_CERT = ROOT.parent / "cheon_singleton_cert_20261216" / "results.json"

ARM_LOWER = {"A": "a", "F": "f", "G": "g", "H": "h"}


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


raw_path = ROOT / "results.json"
replay_path = ROOT / "results-replay.json"
raw_bytes = raw_path.read_bytes()
replay_bytes = replay_path.read_bytes()
raw = json.loads(raw_bytes)
bound8 = json.loads(SINGLETON_CERT.read_bytes())

assert raw["schema"] == "cheon-bound16-cert.compact-evidence/v1"
assert raw["standing"] == "[pcc:unverified]"
assert raw["relation_coefficient_bound"] == 16
assert raw["summary"]["all_valid"] is True, "a cell control failed"
assert raw["summary"]["P1_arms_identical_holds"] is True, "P1 arms disagree"
assert raw["summary"]["P5_targets_identical_holds"] is True, "target sets differ"

replay_identical = raw_bytes == replay_bytes

# Frozen bound-8 reference, per prime and per arm.
b8_rows = {}
for row in bound8["per_prime"]:
    b8_rows[row["p"]] = {k: row[f"arm_{ARM_LOWER[k]}"] for k in "AFGH"}

# Row-level losslessness (P1's second half), recomputed from the rows.
lossless = True
for row in raw["per_prime"]:
    a = row["arm_a_relations"]
    lossless = lossless and row["arm_f_relations_stripped"] == a
    lossless = lossless and row["arm_g_relations_stripped"] == a
    lossless = lossless and row["arm_h_relations_stripped"] == a

# Bound monotonicity against the frozen bound-8 evidence, per arm.
bound_monotone = True
bound_detail = {}
for row in raw["per_prime"]:
    p = row["p"]
    assert p in b8_rows, f"no frozen bound-8 row for p={p}"
    per_arm = {}
    for arm in "AFGH":
        rel8 = b8_rows[p][arm]["relations"]
        rel16 = row[f"arm_{ARM_LOWER[arm]}"]["relations"]
        rej8 = b8_rows[p][arm]["screen_rejections"]
        rej16 = row[f"arm_{ARM_LOWER[arm]}"]["screen_rejections"]
        ok = rel16 >= rel8 and rej16 <= rej8
        per_arm[arm] = {
            "relations_bound8": rel8,
            "relations_bound16": rel16,
            "rejections_bound8": rej8,
            "rejections_bound16": rej16,
            "monotone": bool(ok),
        }
        bound_monotone = bound_monotone and ok
    bound_detail[p] = per_arm

# Independent recomputation of P2/P3/P4 and the dev re-certification.
p2 = True
p3 = True
p4 = True
interaction = {}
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
    fires_h = row["arm_h"]["cert"]["fires"]
    # P2: theorem-backed subset monotonicity.
    if rej_f < rej_a or rej_g < rej_a or rej_h < rej_a:
        p2 = False
    # P3: per-arm tail inequalities.
    if not (tail_f <= tail_a and (rej_f == rej_a or tail_f < tail_a)):
        p3 = False
    if not (tail_g <= tail_a and (rej_g == rej_a or tail_g < tail_a)):
        p3 = False
    if not (tail_h <= tail_a and (rej_h == rej_a or tail_h < tail_a)):
        p3 = False
    # P4: the adopted stack vs the frozen pair on active primes.
    active = rej_a > 0 or rej_h > 0 or fires_h > 0
    if active:
        if not tail_h < tail_a:
            p4 = False
    else:
        if tail_h != tail_a:
            p4 = False
    # The interaction measurement (recorded, not judged).
    interaction[p] = {
        "tail_G_minus_tail_F": tail_g - tail_f,
        "inconclusive_F": row["arm_f"]["cert"]["inconclusive"],
        "inconclusive_G": row["arm_g"]["cert"]["inconclusive"],
        "inconclusive_H": row["arm_h"]["cert"]["inconclusive"],
        "skips_F": row["arm_f"]["cert"]["skips"],
        "skips_G": row["arm_g"]["cert"]["skips"],
        "skips_H": row["arm_h"]["cert"]["skips"],
    }

# Dev-phase rational re-certification control on all three cert arms.
recheck_ok = True
for row in raw["per_prime"]:
    if row["phase"] == "development":
        for arm in ("arm_f", "arm_g", "arm_h"):
            cert = row[arm]["cert"]
            if cert["dev_rational_rechecks"] != cert["dev_rational_agreements"]:
                recheck_ok = False

# P5: target rows identical and correct on both arms.
p5 = True
for row in raw["target_controls"]:
    p5 = p5 and row["identical"] is True
    p5 = p5 and row["arm_a"]["all_returned_candidates_correct"] is True
    p5 = p5 and row["arm_h"]["all_returned_candidates_correct"] is True

summary = raw["summary"]
verdicts_match = (
    p2 == summary["P2_subset_monotonicity_holds"]
    and p3 == summary["P3_tail_reduction_holds"]
    and p4 == summary["P4_stack_holds"]
    and p5 == summary["P5_targets_identical_holds"]
)

validation = {
    "schema": "cheon-bound16-cert.producer-validation/v1",
    "valid": bool(
        replay_identical and lossless and bound_monotone and recheck_ok
        and verdicts_match
    ),
    "independent": False,
    "standing": "[pcc:unverified]",
    "checks": [
        "byte replay comparison",
        "schema and summary invariants (all_valid, P1 arms, P5 targets)",
        "row-level losslessness: arms F, G and H equal arm A on every prime",
        "bound monotonicity against the frozen bound-8 singleton-cert evidence: relations(bound 16) >= relations(bound 8) and rejections(bound 16) <= rejections(bound 8), per arm and per prime",
        "independent recomputation of P2/P3/P4 verdicts matches the driver summary",
        "dev-phase rational re-certification agrees on every recheck",
        "the interaction (tail(G) vs tail(F), inconclusive counts) is recorded, not judged",
    ],
    "raw_sha256": digest(raw_path),
    "replay_sha256": digest(replay_path),
    "replay_byte_identical": replay_identical,
    "frozen_bound8_reference_sha256": digest(SINGLETON_CERT),
    "row_level_losslessness": bool(lossless),
    "bound_monotonicity_holds": bool(bound_monotone),
    "bound_monotonicity_by_prime": bound_detail,
    "dev_rational_recertification_agrees": bool(recheck_ok),
    "P2_subset_monotonicity": bool(p2),
    "P3_tail_shape": bool(p3),
    "P4_stack": bool(p4),
    "verdicts_recomputed_match": bool(verdicts_match),
    "interaction_measurement": interaction,
    "per_prime_compact": [
        {
            "p": row["p"],
            "phase": row["phase"],
            "relations": row["arm_a"]["relations"],
            "tail": {k: row[f"arm_{ARM_LOWER[k]}"]["tail_rational_ops"] for k in "AFGH"},
            "rejections": {k: row[f"arm_{ARM_LOWER[k]}"]["screen_rejections"] for k in "AFGH"},
            "passed": {k: row[f"arm_{ARM_LOWER[k]}"]["screen_passed"] for k in "AFGH"},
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
     ("valid", "replay_byte_identical", "row_level_losslessness",
      "bound_monotonicity_holds", "dev_rational_recertification_agrees",
      "P2_subset_monotonicity", "P3_tail_shape", "P4_stack",
      "verdicts_recomputed_match", "raw_sha256")}, indent=1))
for c in validation["per_prime_compact"]:
    print(f"p={c['p']} ({c['phase'][:4]}): relations={c['relations']} "
          f"tails A/F/G/H={c['tail']['A']}/{c['tail']['F']}/{c['tail']['G']}/{c['tail']['H']} "
          f"rejections A/F/G/H={c['rejections']['A']}/{c['rejections']['F']}/{c['rejections']['G']}/{c['rejections']['H']} "
          f"interactions tailG-tailF={validation['interaction_measurement'][c['p']]['tail_G_minus_tail_F']:+d} "
          f"inconc F/G/H={c['cert_f']['inconclusive']}/{c['cert_g']['inconclusive']}/{c['cert_h']['inconclusive']}")