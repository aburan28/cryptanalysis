# Protocol — prime-orbit relation lookup negative filter

Frozen before timing outcomes: 2026-12-19. Study `PRIME-ORBIT-NEGATIVE-FILTER-20261219`.
Seeds: `SEEDS.json`. Public synthetic toy curves only. Every result is `[pcc:unverified]`.

## Question

Can a word-blocked Bloom filter in front of the exact abscissa hash table reduce wall time in
`prime_orbit_index_calculus` without changing any decomposition, relation, charged operation,
certified logarithm, or recovered target? Nearly every candidate abscissa is absent from the
factor base. The filter rejects definite misses from one cache-resident word; every pass still
uses the exact hash table, so false positives cannot change semantics and false negatives are a
correctness defect.

The baseline is the protocol/instrumentation commit of this branch before the filter implementation.
The candidate changes only `OrbitFactorBase` lookup routing. The source revision and executable
hash of each arm are recorded before the paired panel.

## Cells and controls

- Curve kinds: `generic`, `j0`, `j1728`; field sizes 20 and 24 bits.
- Explicit instance seeds: 11, 29, 47 for each kind/size.
- Relation modes: full two-decomposition and single-large-prime collection.
- Base size: `auto_orbits(curve, 2.0)` in both arms; two known-answer targets per end-to-end check.
- One invocation generates the instance outside the timed interval, then times factor-base
  selection plus `solve_logs`. It fingerprints the solved database and independently invokes
  `run_known_answer` with the same options to recover both targets.
- A/A: baseline versus the identical baseline executable on `generic/24/full`,
  `j0/24/full`, and `generic/24/large-prime`, seed 11, using the same paired schedule.
- Paired schedule for every cell: `ABBA` repeated three times (six baseline and six candidate
  invocations). Repeats of a seed measure timing noise; the three instance seeds are the
  independent replicates. No failed or slow cell may be rerolled or dropped.

Commands use one pinned CPU selected before the formal panel and recorded in the hardware manifest.
Process launch and curve generation are outside the primary interval. The end-to-end wall is
reported separately. Limit: 120 s per invocation, 4 GiB RSS, and 30 min for the formal panel;
timeouts and failures remain rows.

## Correctness gates

P1: For every paired cell, all non-timing fields match: curve identity, database digest, trials,
relations, full/combined relations, large-prime counts, collection rounds, restarts, oracle and
probe operations, two-term-system statistics, certified/uncertified columns, and rejected rows.
Every certified database logarithm must satisfy `[log]G = P`; every end-to-end target must be
recovered exactly and satisfy the module's existing `[k]G = Q` check.

Unit controls must prove that every exact-table key passes the filter, restricted factor bases
preserve that property, and filtered lookup agrees with direct hash lookup on present and absent
keys. Existing decomposition and known-answer tests must pass.

## Performance decision

For each cell take the median candidate/baseline ratio over the six paired ratios of primary
`relation_wall_s`. Summarize the 36 cell ratios by geometric mean and a two-sided 95% t interval
of their log ratios; also report each kind/mode subgroup and all paired raw values.

- Positive engineering result: no correctness failure, pooled upper 95% confidence bound below
  1.0, pooled geometric mean at most 0.90, and no kind/mode subgroup geometric mean above 1.0.
- Negative-for-this-protocol: pooled geometric mean at least 1.0 or any subgroup above 1.05.
- Inconclusive: anything else, including an A/A band that overlaps the candidate effect.

This is a constant-factor relation-stage measurement on the existing generic/orbit collector.
Charged operation counts must remain identical. No exponent, sub-rho, or deployed-curve claim is
in scope. A stage win does not become an end-to-end speedup unless the separately reported
end-to-end interval also improves under the same correctness gates.

## Artifacts

`suite/examples/prime_orbit_relation_filter.rs` emits one JSON object per invocation. The paired
runner retains every JSON row, command, exit status, source and binary hash, hardware manifest,
and analysis output. Raw output goes under this directory with an artifact manifest when required;
benchmark records use `tools/benchrec.py`. `REPORT.md`, an editable SVG, and a PDF summarize the
outcome and the cross-repository lead review. No `PCC-*` identifier is minted by this change.
