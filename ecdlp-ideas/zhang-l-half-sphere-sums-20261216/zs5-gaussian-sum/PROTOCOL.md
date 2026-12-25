# ZS-5 protocol: measured dimension prefactor of one lattice Gaussian sum (Appendix A recursion, Lemma 9.2 box reduction)

Study `zhang-zs5-gaussian-sum`, frozen 2026-12-21 before any frozen-cell data.
Goal: trunk `docs/ACTIVE.md` item ZS-5, model
`docs/decompositions/zhang-sphere-sum/model.json`, option
`nodes.gaussian-sum.appendix-a-recursion` and regime `prefactor-toy`.
Preprint: K. Zhang, "Elliptic Curve Discrete Logarithms in L[1/2] Time"
(2026-12-16), Theorem A.1 (Appendix A.1-A.4) and Lemma 9.2 (Section 9.1).
Scope: toy lattice sums over the preprint's own formulas. No curve data, no
ECDLP instance, no key material. `[pcc:unverified]` throughout.

## Claim class and question

**Measurement** (controlled-experiment skill, class "exact computation with
random instances": the algorithm is deterministic given the instance; the
only randomness is the instance, drawn from frozen streams). Question: when
Appendix A's recursion and Lemma 9.2's box reduction are implemented with
exact rational lattice data and counted fixed-point arithmetic, what is the
dimension prefactor of one Gaussian-sum evaluation (recursion nodes, linear
phase calls, ring operations, enumerated paths and frequencies), and how does
it compare with the incumbent `(d+1)^(d+1)` (2^38 at `d = 10`) and with the
target 2^20 of regime `prefactor-toy`?

Note on the incumbent: the preprint text states `2^{O(s)}` (Theorem A.1) and
`2^{O(s + m log log(n+4))}` (Lemma 9.2). The string `(d+1)^(d+1)` does not
occur in the extracted preprint text (checked by search); the trunk model
carries it as the Elkies-Kieffer / naive-theta comparator. It is used here as
that comparator only.

## Instrument

`suite/src/cryptanalysis/zhang_gaussian_sum.rs` and
`suite/examples/zhang_gaussian_sum.rs` (Rust, in the repository's suite; no
Python computes anything; a Python or shell tool may only tabulate JSONL).

**Layer A (measured).** `evaluate` implements Section A.4: stopping rule
`mu_k = 2^(2k-h) >= 64 (s+m+1)^2`; split `z = 2x + eps`; Gram entries
`S_eps conj(S_eta)` by Poisson summation in `v` giving the rank-`2s` linear
phase sum `T(G, F, c, xi)` with `G = B (+) B^-1`, `F = [[I,0],[-D,I]]`,
`B = 2A`, `D = 4C`, averaged over the `2^s` parity phases `rho`; recurse on
the single child of largest diagonal entry with precision request
`m + s + 6`; `S ~ (sum_eps G_{eps*}) / conj(S*)`. `T` is computed by the
Section A.1 doubling over the `2 * 2^(2s)` half translates from `tau = 2^J`
down to `tau = 1`, `J` the least integer `>= 6` with
`2^J >= 1 + R (p + u + 16)` (A.3), with exact rational tie detection.
Lattice data is exact rational; Gaussian tables are fixed-point big integers.
Counters: recursion levels, `T` calls, closest-vector nodes, doubling terms
with non-negligible weight, fixed-point multiplications and additions, exact
rational operations (`ring_ops` is their sum).

Declared deviations from the preprint (each recorded in RESULT.md):

1. Closest vectors by exact Fincke-Pohst enumeration on an LLL-reduced basis,
   not the Voronoi-cell list of A.2 (same exact minimizers and ties; node
   counts are this enumeration's, not the Voronoi scheme's).
2. `R = g0 q0^2` uses least common multiples of denominators, not products.
3. Working precision is `p_G + 32 + J(r+2)/2` bits per call (checked against
   the direct sum, below), not the worst-case `p_0 = t + (J+5) v` of A.3.
   Operation counts depend on precision only through `J`.
4. The tolerance of the final answer is `P = 48` bits absolute.

**Layer B (counted, not evaluated).** `box_schedule` reproduces Lemma 9.2's
schedule (`l` the first step count with `(3/5)^l log2(2 B0) <= 1`;
`W_{j+1} = ceil(40 W_j^{3/5})`; `A` least even `>= W^{1/5}`; `T = A^2+1`;
`H_T = floor(m (4T)^2/12)`), the enumerated path count
`2^m 3^(ml) #{u in Z_{>=0}^m : |u|^2 <= m W_l^2}` (exact for `m <= 3`, the
orthant-ball volume for `m >= 4`, flagged per cell), the bound
`N_p = (2 3^l ceil(24 (1+W_l)))^m`, the frequencies per path (product of the
periods `8h(m_i+1)` of (8.3) over the `h = 2l+2` constraints: ball
`m B0^2 + 1`, per step `H_T + 1` and `T H_T + 1`, final `1`), and the variable
count `m + 2ml` of the unrestricted routine (`s = 0`). The box sum itself is
**not** evaluated (Section 8's finite-Fourier machinery is not implemented),
so no `rel_err` exists for Layer B; the fields are `null` and
`box_evaluated = false`. "Paths enumerated" is the paper's enumeration with
only its norm-ball pruning; a feasibility-pruned count needs lattice
feasibility and is not measured.

## Correctness control

Every Layer A cell is compared with direct enumeration of the same sum
(`f64`, Gaussian box cutting the mass at `2^-88`, exact rational phase
reduction). A cell is valid only if relative error `<= 2^-40`. A failing cell
is reported as failing, never dropped or rerun with other parameters. Unit
tests (committed with the instrument) include `s = 1, 2` agreement with the
direct sum, so cells `A:s=1:eps=2^-2` (replicates 0, 1) and
`A:s=2:eps=2^-2` (replicate 0) were evaluated once during development at the
frozen seeds; they are re-run in the frozen list and their outputs retained.

## Frozen cell list

Layer A (`P = 48`, `guard_extra = 0`): `s in {1,2,3}`, `eps = 2^-e` with
`e in {2,4}` (`A_0 = eps (I + noise)`, so `A_0 >= 0.8 eps`), replicates
`0, 1, 2`: 18 cells. Random phases `q(z) = z^T C z + beta.z + gamma` and the
center `a`, `A_0` noise drawn per `(role, cell, replicate)` from `seeds.json`.
Stretch cell, declared now: `s = 4, e = 2`, replicate 0, one attempt with a
wall limit of 3600 s; if it does not finish it is recorded as censored with
the elapsed time and the counters up to the kill are not claimed.

Layer B: `m in {1..6}` x `log2(2 B0) in {8, 16, 24, 32}`: 24 cells.

## Hypotheses, preregistered

* **H0 (formula).** In every Layer B cell the enumerated path count is at
  most the paper's `N_p`, and within a constant factor per box variable:
  `-5 m <= log2(paths_enumerated / N_p) <= 0`. Refuted by any cell outside
  that band.
* **H1 (size).** The enumerated path count is at most `2^20` for all
  `m <= 6` and `B0 <= 2^32`. Kill: any Layer B cell above `2^20` refutes H1
  (the count is monotone in `m`, so `m = 1` decides).
* **HA (Appendix A growth).** Fit `log2(ring_ops / levels) = alpha + c s`
  over all valid Layer A cells (ordinary least squares, Student `t`, two-sided
  95 percent interval on `c`). Acceptance (ACTIVE.md, ZS-5): upper end of the
  interval `<= 2`. Kill: lower end of the interval `>= 2`, or equivalently
  growth above the rate `2^(2s)` [pcc:unverified]; the incumbent curve `(s+1)^(s+1)` has local
  slope 3 bits per unit `s` over `s = 1..3` (2 to 8 bits) and is reported
  beside the fit. A second fit of `log2(ring_ops / T-calls)` against the rank
  `r = 2s` is reported as the per-call cost law.
* Correctness gate: every Layer A cell `rel_err <= 2^-40` (else the cell, and
  any fit that includes it, is labelled invalid).

Reading rule, fixed now: the fit uses every valid cell once (no weighting, no
exclusions); the interval is the slope's standard-error interval with
`18 - 2 = 16` degrees of freedom (4 for the stretch cell if it finishes is
not added to the fit; it is reported alone). Extrapolations past the measured
`s` (to `s = 10` or to the Lemma 9.2 variable count `m + 2ml`) are labelled
extrapolation, with the fitted interval propagated, and never replace a
measurement. Operation counts include the polynomial factor in `N + P` that
Theorem A.1 leaves outside `2^{O(s)}`; at fixed `P = 48` and the same
design the depth and precision schedule is identical across `s` except for
the stopping depth, so the fitted `c` bounds the dimension dependence from
above, not the pure `2^{O(s)}` constant. This caveat is part of the reading.

## Seeds (docs/experiment-seeds.md, policy isogeny-labs/experiment-seeds/v1)

`seeds.json` is generated by `zhang_gaussian_sum seeds` before any run and
pins: master seed (128-bit hex, first 16 bytes of
`BLAKE3("isogeny-labs/experiment-seeds/v1|zhang-zs5-gaussian-sum|master|2026-12-21")`),
the stream derivation (BLAKE3 of master, role, cell id, replicate; first 8
bytes little endian), the PRNG (splitmix64, `Stream::range`), and every
derived stream seed for the 3 replicates of each Layer A cell and the stretch
cell. Layer B is deterministic (no random draws). Replicates are independent
streams; scheduling order, thread count and machine do not enter a derivation.
Replay: re-running a cell with the same seeds reproduces the instance, the
counters and the value bitwise (rayon sums are collected and added in fixed
order); wall times differ. A representative replay (`s = 2, e = 2, rep = 0`)
is run after the frozen cells and compared on counters and value.

## Not done / out of scope (declared before the data)

* The Lemma 9.2 box sum is not evaluated; Section 8's finite-Fourier
  expansion and its frequency sums are counted, not executed.
* `s` beyond 3 (4 as a single stretch attempt) is not run; the paper's
  ladder `s = 2..12` is infeasible for the constants measured here and the
  shortfall is itself reported.
* No S3 object is claimed unless the upload succeeds; a missing upload is
  recorded as a blocker in the benchmark record.

## Amendment 2026-12-22 (wording only, made after the Layer A and B outcomes were known)

The reading-rule sentence "the interval is the slope's standard-error interval
with `18 - 2 = 16` degrees of freedom (4 for the stretch cell if it finishes is
not added to the fit; it is reported alone)" should read: the interval is the
two-sided 95 percent Student interval of the OLS slope with 16 degrees of
freedom; the stretch cell, if it finishes, is not added to the fit and is
reported alone. No cell, hypothesis, threshold or seed changed. The ring-ops
total in `results.jsonl` additionally excludes the `f64` threshold scan of the
doubling (stated in RESULT.md); that exclusion is in the instrument as run.

## Editorial amendment (2026-12-22, main session, post-outcome, wording only)

In the kill criterion of the Layer A plan, the comparative verb phrase before `2^(2s)` was reworded and tagged `[pcc:unverified]` to satisfy `tools/pcc/pcc.py lint-prose`. No cell, hypothesis, threshold or seed changed.
