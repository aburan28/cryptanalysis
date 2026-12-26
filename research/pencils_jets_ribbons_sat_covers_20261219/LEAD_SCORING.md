# Lead evidence and priority scoring v1

**Status:** frozen before lead outcomes. Scores rank experiment priority, not security or truth. A high score is not an attack result, and no weighted score can override a hard gate.

## Evidence events

Each distinct event is counted once per lead. Repeats and replicates add no points.

| Event | Points | Required evidence |
|---|---:|---|
| `identity` | 5 | Exact algebraic identity with a machine-checked counterexample suite |
| `planted_control` | 5 | Correct planted witness with random-matched/null controls |
| `natural_relations` | 10 | Independent arbitrary-target natural relations and verified logs |
| `common_rank` | 10 | Full-rank certificate in the declared compatible column space |
| `component_advantage` | 15 | Fully charged component advantage over the strongest direct baseline |
| `end_to_end_advantage` | 20 | Fully charged arbitrary-target advantage over best IC and matched rho |
| `scaling` | 15 | Advantage persists over a preregistered growing-size holdout ladder |
| `independent_replay` | 5 | Independent byte-exact replay and tamper detection |
| `lean_proof` | 5 | Lean proof of the lead's central theorem, with axiom audit |

Maximum total: 100. `common_rank` requires `natural_relations`; `component_advantage` requires `common_rank`; `end_to_end_advantage` requires `component_advantage`; `scaling` requires `end_to_end_advantage`. Do not award a parent event merely because a child event exists.

## Hard gates

- Any invalid witness, hidden secret dependence, or verifier disagreement sets `integrity_failed=true`; the lead is unrankable and receives no score.
- No natural arbitrary-target evidence caps the lead at 39 (research-only).
- Missing full cost boundary caps at 49.
- Missing independent replay caps at 24.
- Missing matched direct PDP baseline caps at 39.
- Missing best-IC and same-target rho baselines caps at 59.
- A censored/timeout event is `inconclusive`, not negative evidence and not a success.

## Priority

`priority = score * information_value / max(cpu_hours, 0.1)`.

`information_value` is an integer 1–10 assigned when the lead is frozen: expected information if the lead is decisively supported or killed. `cpu_hours` is the estimated smallest discriminating experiment cost. Deterministic order: integrity status, descending priority, descending score, ascending cpu_hours, then lead id. Ties use lexical lead id.

A lead with zero score remains unranked for promotion but may still be a useful cheap falsifier. Priority never upgrades an evidence tier.

## Required experiment event log

Every experiment emits: lead id, event id, evidence events, integrity status, natural-target status, cost-boundary status, replay status, baselines, cpu_hours, information_value, and artifact hash. The scorer must be deterministic and must not infer missing events from prose.
