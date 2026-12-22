# Resume: deduplicated triple-sum table gate

## Goal
Advance the persistent classical cold single-target prime-field ECDLP goal by testing whether materialized 3+3 triple-sum support can instantiate the missing six-summand oracle at cube-root total cost. This is a component gate, not a DLP solver.

## Lead / hypothesis
Workspace PR #354 leaves non-indexed structure-exploiting sparse 3SUM open after ordinary binary splits, bucketing and dense transforms fail. This study tests a distinct deduplicated explicit triple-sum table. The exact inclusion S6 subseteq A3+A3 gives |A3|^2>=r*p_rel; coupled to N+1 one-row-per-query relations it predicts cold cost at least (r*(N+1))^(1/3)=r^(7/18) when N~r^(1/6), even before query matching. A scalar progression base is a low-doubling control whose relation yield shrinks.

## Spec
Frozen protocol: research/prime_m6_triple_sum_materialization_20261222/PROTOCOL.md, commit de4674929c. Frozen PANEL.json and SEEDS.json beside it. Draft PR #3243, Conductor T-14067. Four reused ordinary prime-order toy curves. Exact three- and six-distinct-subset support, 32 coordinate-only upper-third query checks per arm, full Fp and hash/mask ledgers. FactorDB P statuses checked 2026-12-22 UTC.

## State
Protocol and panel pushed before outcomes. Standalone Rust source suite/examples/prime_m6_triple_sum_gate.rs passes four rustc -D warnings controls. Optimized binary /tmp/prime_m6_triple_sum_gate compiled. The benchrec run completed under benchmarks/records/20261222T0109Z-prime-m6-triple-sum-gate.json. Raw path research/prime_m6_triple_sum_materialization_20261222/raw.csv has eight complete rows: flat A3 sizes 84,363,455,967 and S6 supports 84,2926,4972,26007; progression A3 sizes 19,34,37,49 and S6 supports 19,49,55,79. The table bound passes on all rows. The record is open pending audit and report. No target scalar or log input.

## Next steps
Run scripts/checkpoint.sh gate and the optimized binary via tools/benchrec.py run. Independently replay support and target flags, produce source-linked report, quantitative SVG/PNG/PDF, exact scoped negative ledger, close the record, and run lint/prepush/diff checks. Commit/push to PR #3243, mark ready and enable auto-merge, update PR heartbeat.

## Runs in flight
None. The benchrec run finished on this Mac in under one second; no detached or remote process. Exact paths are in State.

## Stop and success conditions
Stop the cycle after the frozen component gate, full cost and memory ledger, and PR. An interrupted census is censored. Do not claim end-to-end performance without cold arbitrary-target log recovery against matched Fp-counted rho and strongest direct/resultant IC. Persistent cube-root goal remains active unless a fully verified solver exists.

## Open questions
Can a symbolic nonmaterialized, non-indexed coordinate-structure 3SUM algorithm avoid one word per distinct triple sum? Can it return natural full-point relations in O(N^(1+o(1))) per query with all setup and recovery charged?
