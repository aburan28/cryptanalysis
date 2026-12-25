# Prospective amendment after independent review — 2026-12-22

This amendment is frozen before the corrected measurements. It does not alter
closed record `20261223T0030Z-mw-lattice-lift`, its raw files, or its numerical
contents. That record remains historical evidence whose cold-slope gate is
**UNDECIDED**: closure enumeration and output certificates were outside its
timed intervals, and U=7 discovery was inserted as zero at unresolved precision.
Its 1.4012600242 value is only the OLS slope of its discovery-inclusive
lower-bound medians.

The caps conversion `(5/12)*1.4012600242 = 0.583858` is only a three-cell
lower-bound-fit proxy. It is not an asymptotic exponent bound. No growing-d
argument covering rank/section-count growth and complete cold cost has been
established. The same distinction applies to the corrected three-cell fit.

## Corrected complete-work interval

For every arm, the measured work is

`T_complete = T_discovery + T_setup + T_closure + T_target_enumeration +
T_output_certificates`.

The runner must time closure enumeration and execute every returned section's
surface/degree/fibre certificate inside the measured target interval. It must
serialize each component separately. Cold medians and slopes use the complete
sum, never a subset.

At U=7, section discovery is repeated in Rust using exhaustive polynomial-X
enumeration and exact polynomial square extraction at nanosecond-resolution
`Instant` readings. The discovered signed section set must equal the archived
set. Its fresh measured value replaces the old unresolved 0.00 placeholder.
U=12/17 retain the exact archived discovery values 11.92/38.67 s with their
historical provenance.

## Corrected panel and independence

The corrected seed manifest is `seeds-complete-v2.json`; the original
`seeds.json` is unchanged. Replicates r0 through r7 are all executed. For each
cell and target kind, a target equal to an earlier target is marked
`repeatability`, names `repeat_of`, and is excluded from independent analysis.
The first three replicates whose planted and honest targets are both
first-occurring are the independent analysis replicates. Additional unique
replicates are reserve controls and are not silently added to the frozen
analysis set.

Each target runs and serializes three arms in this order:

1. `aa`;
2. `structured`;
3. `structured_replay`.

Canonical coordinates, matches, and counters must be identical across arms.
Wall times need not agree. A/A is a repeatability control, not an independent
sample.

Every row includes matching-section lattice coordinates and all protocol
counters: recursion nodes, exact form evaluations, height leaves, represented
and unrepresented vectors, target comparisons, closure coverage, fibre group
operations, output certificates, and output-certificate operations. Setup
counters include parsed sections, polynomial multiplication/GCD work, Gram,
Bareiss, rational, Hermite, and LDL work. Closure counters are serialized
separately.

The first off-surface one-coefficient mutation and each off-fibre invalid target
are explicit result rows with witnesses. U=17 negative rows state both full
affine coverage and that the original protocol's literal kill clause triggers:
the required non-liftable negative control cannot be constructed. The negative
arm's `inapplicable` label does not harmonize that conflict. No retrospective
amendment of the kill clause is made.

## Corrected analysis gate

Primary rows are the `structured` planted/honest rows from the three selected
independent replicates per cell. For each cell, report the median complete-cold,
solver, and node values and the three-cell OLS log2 slope against U.

Draw 2,000 bootstrap iterations with the corrected manifest's domain-separated
analysis stream. Within each cell independently, sample three of its three
selected independent replicate IDs with replacement. Each sampled replicate
contributes both its planted and honest structured rows; form the cell median
and then the three-cell OLS slope. Repeatability and reserve rows do not enter.
Report the percentile 2.5%/97.5% interval.

`COLD_SLOPE_BELOW_1_2` requires both OLS and the bootstrap upper endpoint below
1.2. `COLD_SLOPE_AT_OR_ABOVE_1_2` requires both OLS and the bootstrap lower
endpoint at or above 1.2. Otherwise the cold slope is `UNDECIDED`. This is a
three-cell gate diagnostic, not an asymptotic exponent estimate.

Independently of the cold result, the U=17 literal kill clause prevents a
reopening-success declaration. A future harmonization of that clause must be
prospective and cannot reclassify this run.

## Provenance and reporting

Before the corrected run, commit the implementation and this amendment, then
execute and retain:

`CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh push`
`CHECKPOINT_TRANSPORT=git scripts/checkpoint.sh gate`

The exact snapshot and commands are serialized in the new run evidence. The
corrected run uses a new benchmark record and new raw paths. The old record is
excluded from decision-grade progress by an additive integrity-exclusion entry;
neither it nor its raw files is edited.

The generic msolve figures remain historical context only: 329 s at (53,18),
328/796 s at (71,18), and censoring above 5,400 s at the actual structured cell
(17,18). Different primes, targets, section populations, solver versions, and
accounting prevent a same-target comparison or ratio claim.
