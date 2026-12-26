# Corrected near-linear relation panel: protocol v3

Date: 2026-12-25. Branch: `research/quasilinear-relations-20261224`.
This protocol supersedes the admission and accounting rules for new measurements only.
Protocol v1, its amendments, and every v1/v2 raw row, record, and manifest remain frozen
as invalid/corrected history. All new observations are `[pcc:unverified]`.

## Frozen panel and primary question

The public synthetic instances, seeds, factor-base schedules, four arms, and resource
limits are inherited from `PROTOCOL.md` and `SEEDS.json`: 200 cells, five seeds at
16/20/24/28 bits, beta 1/3 and 0.4, plus beta 0.25 and 0.45 at 24 bits. Every arm is
rerun from the same corrected source and binary. A repeated invocation is a deterministic
repeatability check, never an independent replicate.

The primary metric is TOTAL charged `F_mul_eq`, including factor-base setup and
reconstruction, candidate generation, relation bookkeeping, independent relation replay,
rank insertion, SGE, Wiedemann, Berlekamp--Massey, back substitution, recovery, final
target replay, and all failed attempts. Collection work is total work minus charged LA
work. No row with an uncharged required phase is admissible.

## Corrected algorithms and controls

- A3 partial residuals satisfy `rest = R - si*P_i` and store coefficient `(i,si)`.
  Both signs, equal-state trivial collisions, and distinct-state nontrivial collisions
  have focused controls. Every pool-generated relation must replay exactly. A rejected
  pool candidate marks `candidate_generation_defect` and excludes the cell.
- A0 uses trace variant `s3_generic_sqrt_v1`; A3 uses `s3_on_curve_factored_v2`.
  A1/A2 use `none_v1`. These algorithm tags are deliberately retained while the row and
  protocol versions advance to v3. Any other per-arm schema/trace combination is invalid.
- A2 and the A3 pool are single-large-prime (1LP) schemes. Record accepted residuals,
  occupancy, components, graph cycle rank, trivial and nontrivial collisions, full-relation
  yield, independent-rank yield, and pool-cycle yield separately. No 2LP successor is part
  of this panel.
- Split discriminants are an on-curve identity control. Root-base membership, full
  relations, independent rows, and pool cycles are separate observables under the actual
  smallest-x-base and walked-query sampling model. There is no fitted or measured
  `p/B^m` splitting-wall predictor.
- Every multipoint cell compares product/remainder results with direct evaluation on all
  identical walked inputs. A mismatch marks `control_failed` and excludes the cell.
- A separate same-collector trace ablation uses full base, no hub, and no pool for both
  generic and factored traces on identical query streams. It is a stage diagnostic and
  is never substituted for the whole-pipeline A0/A3 comparison.
- Coordinate-only target custody and rank B+1 target-column semantics are unchanged.

## Work cap and terminal status

The cap is 2,000,000,000 `F_mul_eq` per arm, checked during collection, candidate replay,
SGE, every Wiedemann projection, Berlekamp--Massey, back substitution, and recovery.
A row exceeding the cap has status `cap_exceeded`; it is never complete and has no ratio
or fit point. Noninvertible Wiedemann constants consume one projection and retry the
remaining projections. Exhaustion, singularity, inconsistency, recovery failure, control
failure, replay failure, and candidate-generation defects have explicit non-complete
statuses. CPU/address-space timeouts remain separate censors.

## Clean-status admission

A fit or paired ratio row must satisfy all of the following in both invocations:

1. exact cell coordinates and arm; row schema `quasilinear-relations-row/v3`, the frozen
   per-arm trace variant, protocol/seed hashes, and the arm's single binary hash;
2. two completed process exits, mathematical JSON equality, and replay JSON equality;
3. status `complete`, rank B+1, correct coordinate recovery, `total_work <= cap`, and
   `collection_work + la_work == total_work`;
4. zero raw replay failures, zero independent replay failures, all emitted relations
   independently replayed, final target replay true, and no candidate-generation defect;
5. all applicable identity/multipoint controls pass, and LA status is `ok`.

Over-cap rows, timeouts, missing reports, repeatability mismatches, and defect statuses
are retained as censored/invalid outcomes and excluded. Complete-cell selection is
reported explicitly as censoring; absence of admitted 28-bit rows limits growing-r fits
to a censored 16--24-bit complete-cell subset.

## Paired aggregate and fits

Whole-pipeline A3/A0 admission is paired on `(bits,seed,beta)`: both rows must satisfy
clean-status admission independently and have the same cap and accounting version.
Report the number of admitted pairs, wins/losses/ties, and candidate/baseline total-work
ratio median and range. The aggregate measured-scope comparison gate requires at least five
pairs, median ratio below 1, at least two-thirds wins, and a one-sided exact sign-test
p-value below 0.05. One favorable cell has no decision force. The isolated trace ablation
is reported separately and cannot satisfy this whole-pipeline rule.

Growing-r fits use clean admitted eligible beta=1/3 cells and regress log(total work) on
log(B), with slope standard error and 95% confidence interval and complete-cell censoring
counts. Collection/LA fits are supplementary. Fixed-p fits are separate within each
`(arm,bits,seed)` instance and require more than two distinct admitted B values; pooling
across primes or seeds is forbidden. Report uncensored total-work/rho gaps by arm with
count, median, and range. No asymptotic splitting-wall proof or subquadratic claim is
inferred from these toy, censored fits.

## Evidence and reproducibility

Each corrected run has a new output directory, run manifest schema v3, source and binary
SHA-256 values, exact commands, hardware manifest, both repeats, all failures and censors,
and a new benchmark record. Raw data is uploaded to `clyde-frog`; versioned `ARTIFACTS`
manifests bind source, binary, raw outputs, fits, and remote locations. Git checkpoint
custody is pushed before the panel and whenever its state changes. The PR remains draft
pending independent re-review.
