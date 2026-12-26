# Tracked multi-base 2LP walks: protocol v1

Date: 2026-12-26. Branch: `research/multibase-2lp-walk-20261226`.
Parent: corrected dense PR #3535 at `5a0894b489`; stacked draft PR to be opened before outcomes.
Only public synthetic curves are used. `docs/ACTIVE.md` remains untouched under its reservation.
Every empirical result is `[pcc:unverified]`.

## Question and acceptance

Let a walk track public coefficients, not discrete logs:

`R = aG + bQ + sum_j d_j P_j`.

On a natural signed pair-table hit `R=P_i+s_uL_u+s_vL_v`, emit the exact partial relation

`aG+bQ = (P_i - sum_j d_jP_j) + s_uL_u+s_vL_v`.

The existing single-base partial is extended with `extra_base_coefficients={(j,-d_j)}`.
The signed LP graph, relation normalization, exact replay, and mod-r echelon system then see
multi-base rows. No factor-base logarithm is supplied to the collector; d_j is only the known
count of public base-point walk steps.

The hypothesis is greater independent rank per natural 2LP hit. Raw row width is not evidence.
The primary endpoint is charged complete work to rank B+1 with correct coordinate-only target
recovery. Secondary endpoints are natural hits per independent row, projected-row width,
duplicates, replay/LA work, and admitted OLS slopes. Any replay error kills correctness.
A constant-factor result is not a subquadratic or sub-rho claim.

## Frozen inputs and pairing

Reuse `residual_walk::generate_instance(bits,seed)` for bits 12,14,16,18 and seeds 11,23,37.
`B=ceil(r^(1/3))`, `L=ceil(B^1.10)`, and the corrected dense factor-base/pool/table/graph/
replay/LA implementations. The planted scalar remains in the evaluator. Arms receive only
public curve/G/Q/base/pool coordinates and their own tracked public coefficients.

All arms use the same initial G/Q walk state and dense natural stream, residual order, canonical
negation, caps, and null streams. M2/M4 use a separate base-selection stream so base choices do
not consume the G/Q stream. One identical repeat per cell requires mathematical and replay JSON
byte equality; it is not an independent replicate.

## Arms

### D0

Run corrected dense2lp unchanged with four G/Q increments and no tracked base coefficients.
Its measurements must reproduce corrected PR #3535 exactly.

### M2 and M4

At walk step t (one-based), take a base step exactly when t mod 2=0 for M2 or t mod 4=0 for M4.
All other steps use the original randomly selected G/Q increment.

For base step output `z=SplitMix64(base_stream)`, choose `j=z mod B` and sign +1 when bit 63
of z is zero, otherwise -1. Add `sign*P_j` through counted curve arithmetic, set
`d_j <- d_j+sign`, and increment base_steps. Negation and point addition are charged. G/Q
coefficients do not change on a base step. Base point coordinates are reused from the public
factor base; no hidden scalar multiplication or known logarithm is used.

After each accepted natural partial in M2/M4, scan all B tracked coefficients, charge one filter
operation per scanned entry, and attach every nonzero `(j,-d_j)` as an extra base coefficient.
Scalar normalization inside Relation::new remains charged. Record total and maximum extra width.
Do not graft or manufacture additional partials.

## Controls

Rust controls must cover:

- exact replay of a planted multi-base relation with positive, negative, repeated, and cancelling
  base steps, including a nonzero coefficient on the hit base index;
- independent residual_walk replay of every extra coefficient;
- mutation of an extra index/coefficient rejected before rank insertion;
- D0 empty-extra behavior and corrected-panel measurement reproduction;
- exact base-step schedule and separate stream determinism;
- rank rejection when tracked coefficients are deliberately misreported;
- existing signed-cycle, cap, wrong-target/permutation, and final target replay controls.

`MultiBaseWalk.lean` must prove the coefficient-sign identity in an additive commutative group.

## Accounting and analysis

Use corrected dense raw counters and complete work, inversion weight 16 and sensitivities 0/32.
Charge table setup, all G/Q/base steps, tracked-coefficient scans, graph/DSU/path work, every
partial/projected relation replay including all extra terms, echelon/LA, target recovery, and
failed/capped attempts. Null-analysis work is separate. Cap per process: 100,000,000 complete
work, 120 CPU seconds, 2 GiB.

Admission requires rank B+1, correct target, no timeout, work within cap, zero producer or
independent replay failures, complete partial/relation/target replay, and both repeat checks.
Report natural steps/base steps, accepted partials, extra-width totals/maxima, independent rows,
duplicates/trivial rows, work per independent row, and complete work. Fit admitted log(work)/log(B)
only at two or more distinct B. Report paired M2/D0 and M4/D0 median ratios, ranges, win/loss
counts, and exact two-sided sign tests. Retain all capped/failed cells.

## Evidence and stop

Commit protocol and seeds before implementation outcomes. Push Git and GCS checkpoints before
controls/runs. Store raw logs, JSONL, replay documents, manifests, source/binary hashes, and
analysis under `gs://clyde-frog/artifacts/multibase-2lp-walk-20261226/`; do not commit bulk data.
Generate Markdown/SVG/PDF and obtain independent review before promotion. A negative result closes
this schedule, not other relation-yield mechanisms.

## Sources checked

- `cryptanalysis:problems/collision-relation-harvest-birthday-bound.md`: generic base-adding
  collision walks pay the birthday bound; this candidate instead uses the representation-dependent
  2LP residual table, which that record explicitly leaves open.
- `crypto-autoresearcher:knowledge/leads/ecdlp/ic-prime/LEAD-ICP-residual-partial-relations.yaml`.
- `crypto-autoresearcher:knowledge/leads/ecdlp/ic-engine/LEAD-ICE-relation-graph-rank-large-prime.yaml`.
- Corrected dense PR #3535 and deterministic-grafting control null PR #3540.
No novelty or prior-art absence claim is made for base-adding walks themselves.
