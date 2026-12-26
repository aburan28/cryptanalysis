# Frozen M31 3+1 cold full-pipeline comparison

This follow-up compares the pilot's signed triple x table against the current
pair-index four-summand collector with `M31_PAIRED_FILTER=1`. Both arms use the
same target-curve arithmetic, first 195 liftable-x factor-base points, 64-lane
walk, relation validation, sparse elimination, complete certificate replay and
generator verification. The candidate enumerates sorted triples with first
sign positive, both signs for the other two entries, retains the first payload
per x, then probes both signs of each outer base point. A candidate must pass
explicit opposite-index cancellation and full point-sum checks. This is a
generic table time/memory trade-off, not a new complexity bound.

Use the five public coordinates in `pilot.rs`, in that order, with three seeds
per target derived as the first eight bytes (big endian) of SHA-256 over
`m31-three-one-full/v1:<target-index>:<replicate>`. The source is frozen in
the commit preceding measurement. Run 30 arms in deterministic shuffled block
order, with arm order alternating by replicate parity. Each arm is a fresh
process; compile once before timing. Charge process launch, factor-base
generation, index or triple-table setup, walk, collection, elimination,
certificate verification, output parse and exit to wall and child CPU time.
The in-process setup and total clocks diagnose phase cost. No retries or
replacements; retain failures, timeouts and exhausted solves. A 12-second
process cap applies to each arm.

Admission: run target 0/replicate 0 in both arms before the frozen panel,
check the returned scalar independently by Python group arithmetic, and
record both outputs. For every completed panel arm, independently multiply
the returned scalar by the public generator and compare the exact target.
Match target, seed and basis construction; relation and query counts may differ
because the methods visit different decompositions. Report median paired
control/candidate wall and CPU ratios separately, success counts, all failures,
and peak memory. Claim a local selection only if both ratios are at least
1.20 on every target, at least 12/15 pairs favor candidate in both metrics,
and all arms verify. The primary scientific comparator remains a matched cold
rho path; no IC/rho crossover claim follows from this IC/IC panel.

Host scheduling and OS cache state are uncontrolled. Compiled source, binary
SHA-256, rustc, host, raw JSONL and every timing boundary must be recorded.
