# Frobenius-shifted geometric charts: prospective control

Question: do adjacent Frobenius translates of one polynomial-basis geometric
seed retain useful algebraic structure for two-point decomposition? Can this
reduce the degree reached by the existing Boolean Macaulay resolver at matched
base dimension, without losing more in chart coverage than it saves?

Candidate: on K_0 let `V = span(z, ..., z^ell)`, `V_delta = V^(2^delta)`;
search labelled charts `x_1 in V`, `x_2 in V_delta` for delta 0, 1, 2.
Their simultaneous Frobenius translates belong to an invariant union, but
searching only these relative shifts does not cover every pair of the union.
The exact 131-bit curve uses `z^131 + z^13 + z^2 + z + 1`. This is a candidate,
not a novel-result or lower-degree claim.

Before outcomes, freeze a deterministic n=7, ell=2 exhaustive coordinate
control: use `z^7+z+1`, all 128 target x coordinates, all 16 Boolean
assignments, and delta 0, 1, 2. Compare every symbolic equation evaluation
with direct field arithmetic. At every target retain the existing resolver's
first refutation/linear-pinning degree through degree 4 and its unsolved
results. Do not call this theoretical regularity or equate timeouts to degrees.
Print every paired target and all three chart outcomes; no seed or timing is
involved. No sample is treated as an independent challenge-sized result.

Also check the actual n=131, ell=16 product and sum span dimensions, by
independent exponent-set calculations and Rust field linear algebra. The
candidate predicts 24 for `dim(V+V^2)` and 46 for `dim(span(V V^2))`;
this is a structural check, not a solver-degree or attack-cost result.

Success is an independently checked, repeatable lowering of a defined degree against the
same-dimensional geometric baseline on ordinary subgroup targets, then on
held-out field sizes, with all chart costs, coverage, point lifting, subgroup
membership, valid witnesses, rank, memory, and same-target rho charged.
This first control cannot establish that success. If no reduction appears,
retain the negative result and revise the candidate. Raw outputs and commands
are kept in this directory; no result is added to the live campaign.

## Point-coordinate control amendment

After the all-coordinate run, but before the following point control, check
all non-identity subgroup points on `K_0/F_(2^7)` as public coordinate inputs.
For shifts 0, 1, 2 and ell 2, enumerate all chart masks and both rational
lifts, retain only points in the prime subgroup, and compare exact point
sums with the candidate's S3-filtered, lifted, subgroup-checked witnesses.
Record every target and each shift's recovered/not-recovered outcome and
resolver degree. A false positive or missed pair fails this control. This is
a finite correctness check, not an independent performance measurement or
an extrapolation to n=131.

## Positive-control repair

The ell=2 point control had no subgroup relation in any chart. Before examining
any wider-chart outcome, add ell=4 on the same exact subgroup, targets and
three shifts. Enumerate 256 assignments per target/chart, require at least one
actual nonidentity subgroup decomposition, and check S3-filtered lifted
witnesses against exhaustive group addition as before. This post-control
addition repairs a vacuous correctness control; it is not a held-out degree
comparison or a basis-selection experiment.

## Exploratory control outcome

The exact-field dimension test and the complete n=7 equation-versus-field
control passed at b6488f8a4; see `control-n7.log`. The subsequent ell=2
point-coordinate control found no subgroup decompositions, so it is vacuous
as a positive witness control; see `point-control-n7-ell2.log`.
[pcc:unverified]

The ell=4 repair passed against exact subgroup point addition at d57004f9d;
its raw output is `point-control-n7-ell4.log`. Out of 28 nonidentity subgroup
targets, the shift 0, 1 and 2 charts found 6, 16 and 14 targets respectively.
For each shifted chart, all 10 targets resolved within the degree cap for both
that shift and the unshifted chart had degree 4 for both; the other 18 pairs
were unresolved by this particular resolver/cap. These are overlapping target
counts, not independent samples; successful polynomial roots still require
point lifting, subgroup checks and group replay. [pcc:unverified]

Decision: no general lowering of solver degree has been demonstrated. The
nominally greater toy coverage does not establish a challenge-sized yield or an
end-to-end advantage. The full union requires all relative shifts, and the
existing `mixed_s3` symbolic backend is limited to at most 63 field bits. An
ordinary-coordinate evaluator with independently replayed witnesses, actual
wide-field encoding, larger held-out controls and charged chart enumeration
are still needed before using this method in the ECC2K-130 campaign.

## Wide-field and held-out chart control, frozen before execution

Use the exact n=131 polynomial `z^131+z^13+z^2+z+1` and the published
ECC2K-130 point coordinates. Implement coefficient descent independently of
the <=63-bit symbolic field backend. On toy fields n=7,11,13 compare every
coefficient equation against that backend and direct field arithmetic on the
frozen assignments 0..63, shifts 0,1,2 and target abscissae 1,3,11,21.
On the exact challenge field compare direct arithmetic at assignments
0,1,2,2^15,2^16,2^31,0xa5a55a5a,0xffffffff and shifts 0,1,2,65,130.
Verify a manufactured two-generator witness only as a positive replay
control; the evaluator receives coordinates and no scalar.

For degree and chart accounting use MatrixF4 capped at degree 3, lowest-free
splitting, maximum 50000 nodes per chart and no intentional root cap. Search
all labelled ordered chart pairs on K_0 at n=7 for every nonidentity subgroup
point, and on n=11 for points generated for custody by indices
3,5,7,11,13,17,19,23. The evaluator receives only coordinates. Compare to a
separately enumerated union of subgroup point pairs; test that a zero-chart
limit does not certify a negative. Preserve each target outcome, chart count,
roots checked, max degree actually built, reductions, splits, construction,
solver, replay and total time. The latter is observational, unisolated and
must not be advertised as an end-to-end speed comparison. On ECC2K-130
perform only the five stated charts with ell=4 as a small correctness/degree
control; these are not a complete 131^2-chart run. Save all outputs and
failures and report cutoff or unresolved systems as inconclusive. This frozen
control is not a full-size yield measurement or a claim of lower regularity.

### Fixture repair after initial run

The first frozen run reached the n=7 controls and five n=131 chart queries,
but both held-out tests failed before running n=11 because `KoblitzCurve::new`
returned `None` for K_0 at n=11. The raw, interleaved failure output is retained
as `wide-control-initial-failure.log`. Before examining any n=9 outcomes,
replace that unavailable fixture with the existing K_0/n=9 constructor used
by the suite; retain every other input and solver setting. The n=9 outcomes
are a replacement control chosen after the initial run and are labelled as
such; the originally frozen n=11 experiment was not completed.

### Full chart accounting control, declared after the five-chart pilot

The first run returned five n=131 chart results, so those inputs are not
held out. To measure the requested chart enumeration, run the ignored
`public_ecc2k130_full_union_control` on the same public point with ell=4,
all 131² labelled ordered shifts, and the frozen MatrixF4 limits above.
Stop early only for a point-verified witness. Report every aggregated chart,
cutoff, solver and replay counter and all phase times. Any limit-hit chart
makes a no-witness scan inconclusive. This is a deliberately small-base
accounting control; even an exhaustive negative gives no evidence against
other bases or against challenge solvability. Do not treat its result as a
held-out yield estimate or as a performance comparison to rho. [pcc:unverified]

### Wide control outcome at eb9c5fb95

The eight focused Rust tests passed. The exact-field coefficient checks and
manufactured point replay passed; the repaired n=9 and original n=7 chart
scans agreed with explicit subgroup point-pair enumeration. The n=7 union
contains the entire nonzero subgroup, so this is a correctness control rather
than a meaningful yield result. Among the eight frozen n=9 replacement
points, seven had a decomposition and one produced an exhaustive negative.
The five n=131 pilot charts each reported an exhaustive negative at maximum
built degree 2; those five results do not cover the union. The serial rerun is
`wide-controls-serial.log`; initial failed fixture output remains recorded
above. Time fields are unisolated execution observations. [pcc:unverified]

### Correction: rejected roots are inconclusive

The prior paragraph's statement that the n=9 chart scan produced an
"exhaustive negative" was an evaluator misclassification. The independent
point-pair enumeration found no witness for that input, but the Boolean solver
returned roots that failed point verification, and it may collapse free
variables to one representative. Other assignments in such a family were
not shown to have been checked. The evaluator now treats a no-witness chart
with any returned polynomial root as inconclusive; only an untruncated solve
with zero polynomial roots is classified as an exhaustive negative. This
correction is required before interpreting a complete union scan.

### Full small-seed public-point chart control at db0dd2b6c

The ignored public-point control ran all 17,161 labelled ordered charts and
returned no polynomial roots. It built at most degree-2 matrices, performed
17,161 reductions and no splits, and reported 0 incomplete charts. Total
unisolated wall time was 10.45 seconds; coefficient construction and solver
time were approximately 0.630 and 0.484 seconds respectively, with chart setup
and input validation included in the total. No point replay occurred because
there were no roots. The raw output is `public-full-union.log`. The earlier
rejected-root classification defect does not affect this particular output
because no chart returned a polynomial root. This result concerns only the
ell=4 seed and this one public point; it is not a wider-base yield result,
regularity proof or attack advantage. [pcc:unverified]

### Matched-size degree-two control, frozen before execution

Compare ell=16 mixed S3 systems on the exact n=131 field at three public
point-coordinate inputs: the published challenge target, and synthetic
control points generated for custody as [3]G and [11]G. The evaluator takes
only their coordinates. Compare three arms: the geometric seed against
itself, against its first Frobenius shift, and a pair of deterministic
unrelated bases. Construct the latter from SHAKE256 bytes, interpreted little
endian in 17-byte blocks with the high five bits cleared, using the exact
ASCII domain strings `crax/frob-chart/dreg-control/v1/left` and
`crax/frob-chart/dreg-control/v1/right`; require both bases to have F2 rank
16. Fix degree cap 2 and report actual matrix rows, columns, rank, refutation,
pinned variables, product dimensions and the full construction/profile time.
An unresolved matrix is not a measured higher solving degree if the builder
was capped or the result is otherwise inconclusive. These nine cells compare
particular two-point charts and are not a Frobenius-union yield, a blind
challenge-solution experiment, or a measured end-to-end advantage. Timing is
unisolated and descriptive only.

### Matched-size degree-two outcome

The nine-cell matched control completed at a38edec3e; raw results are in
`matched-degree-n131.log`. For each of the challenge point and two synthetic
points, both geometric arms were refuted at degree 2, while the unrelated arm
was unresolved at the degree-2 cap. This is an observed property of these
specific encoded systems, not a determination of theoretical regularity or
complete relation-collection cost. The shifted arm did not lower the measured
degree against the unshifted geometric arm. [pcc:unverified]

The corrected focused controls passed; see `wide-controls-corrected.log`.
Their n=9 no-witness result has 12 inconclusive charts, as required after
the free-variable correction above. [pcc:unverified]

### All-shift matched-size degree-two comparison, frozen before execution

On the exact public ECC2K-130 point, compare ell=16 Frobenius orbit unions of
(1) the geometric polynomial seed and (2) the SHAKE256 `left` basis frozen
in the matched-size comparison above. Both have rank 16 and nominally 131
charts. For every ordered pair of chart indices `(i,j)`, normalize by the
invertible Frobenius action: solve the degree-two relaxation for the target
`pi^(-i)(Q)` with summands in `V` and `pi^(j-i)(V)`. Count every one of
131² ordered charts for each arm. First check that normalization against
actual point addition for all i,j on the n=7 control. For each relative
shift record sum and product span dimensions and the number of the 131 target
frames refuted, fully pinned, unresolved or unable to build the matrix;
record the total count and aggregate construction and profile elapsed time.
Unresolved or capped systems remain inconclusive; a pinned algebraic solution
is not a verified subgroup relation. This is an exploratory comparison on one
public target, not a blind holdout, a total IC campaign, or proof of degree
of regularity. The random-orbit union may overlap its charts differently;
charge distinct usable subgroup points before drawing any yield conclusion.
The previous n=131 control has already observed shifts 0 and 1, so the
comparison is not prospectively blind on those cells. [pcc:unverified]
