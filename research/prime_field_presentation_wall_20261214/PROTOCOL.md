# Frozen protocol — matched-|V| presentation sweep of the prime-field F4 wall

Study ID: `PRIME-FIELD-PRESENTATION-WALL-20261214`
Branch: `research/prime-presentation-sweep-20261214` · PR #2827 · Conductor `T-736`
Frozen: 2026-12-14, **before any measurement**. Seeds: [`SEEDS.json`](SEEDS.json).
Scope: public synthetic toy prime-field fixtures only. Every number produced
under this protocol is an unverified assertion tagged `[pcc:unverified]`.

## 1. Hypothesis

Prior work in this lab measured the F4 solving degree `D` of prime-field
summation-polynomial systems over a Kummer base `mu_N` and found that a *dense*
degree-`N` membership equation gives `D = 2^t + 2` where the *tower* (one
auxiliary variable per squaring level) gives `D = 5` at the same `N = 2^t`
(`crypto:docs/ic/factor-base-encyclopedia/README.md` §0.1, `N = 12`: 66 against
5). The same source records that a shape-matched **null** tower and the split
Dickson tower give the same `D`, width and step count as the Kummer tower.

Those comparisons vary the base set and the presentation together. This study
separates them. The *squaring-chain* (QRS) presentation defined in §3 applies to
**any** `V`, not only to `mu_N`, and specialises to the Petit–Kosters–Messeng
tower exactly when `V = mu_N`.

* **H0 (presentational).** At matched `|V| = N` and matched arity `m`, the F4
  wall — solving degree, Macaulay width, msolve cost — is a function of the
  *presentation* and of `(N, m)` only, not of the algebraic structure of the
  set `V`. Prediction: `kernel-qrs`, `random-qrs` and `flat-qrs` reproduce
  `kummer-qrs` (= the PKM tower) cell for cell.
* **H1 (structural).** The tower's low degree needs `mu_N`'s algebra. The
  squaring chain on an unstructured set does **not** reproduce it: the closing
  equation of a generic `V` is a dense multilinear form, and `D` and the width
  rise with it. Prediction: `random-qrs` sits strictly above `kummer-qrs`.

The hypotheses are mutually exclusive on the `random-qrs` vs `kummer-qrs`
contrast, which is therefore the study's decisive comparison.

## 2. Instances

Frozen in `SEEDS.json`; derived from the seed root alone, before any outcome.

* **Field.** `p = k * 2^18 + 1`, `k = 3, 4, ...` taking the first primes of that
  shape; `k = 3` gives `p = 786433`, the prime of the lab's PKM pilot. The shape
  guarantees `mu_{2^t} subset F_p` for every `t <= 18`, so a Kummer base exists
  at every `|V|` used.
* **Measured curve.** `y^2 = x^3 + a x + b` with `(a, b)` from the `curve`
  stream, accepted when `4a^3 + 27b^2 != 0`, `j != 0`, `j != 1728` (ordinary,
  non-special shape, no CM control intended), and the curve carries a point `G`
  of **prime** order `r > 10^4` so the rho reference arm completes inside budget.
* **Auxiliary curves.** For each `N`, a curve from the `aux_curve` stream
  carrying a point `T` of exact order `2N + 1`; `V` is then the abscissa set of
  `<T> \ {O}`, i.e. the kernel polynomial of a rational degree-`(2N+1)` isogeny.
* **Sizes.** `N in {4, 8, 16}` (`t = log2 N in {2, 3, 4}`).
* **Arity.** `m in {2, 3}`. `m = 2` is `S_3(x_1, x_2, x_R) = 0`. `m = 3` is the
  chained presentation `S_3(x_1, x_2, w) = 0`, `S_3(w, x_3, x_R) = 0` with a free
  internal node `w` — this repository's established `chain` mode. No higher
  summation polynomial is eliminated.

## 3. Mechanism: the two presentations

Let `f_V(x) = prod_{v in V} (x - v) = sum_{k=0}^{N} c_k x^k`, monic of degree `N`.

* **`dense`.** Membership of summand `i` is the single expanded equation
  `f_V(x_i) = 0`, of degree `N`. Variables: `x_1..x_m` (plus `w` when `m = 3`).
* **`qrs`** (quotient-ring squaring chain). Membership of summand `i` is
  `y_{i,1} - x_i^2 = 0`, `y_{i,j+1} - y_{i,j}^2 = 0` for `j = 1..t-2`, together
  with one closing equation
  `y_{i,t-1}^2 + sum_{k<N} c_k * prod_{j in bits(k)} z_{i,j} = 0`,
  where `z_{i,0} = x_i` and `z_{i,j} = y_{i,j}`. So `t - 1` auxiliary variables
  and `t` equations per summand, every equation of total degree at most
  `max(t, 2)`.

  The chain is faithful for every `V`: with `y_{i,j} = x_i^{2^j}` the bit-product
  equals `x_i^k`, so the closing equation evaluates to `f_V(x_i)`; conversely the
  chain equations force `y_{i,j} = x_i^{2^j}` by induction. This is the Lean
  obligation of §7.

  When `V = mu_N` we have `c_0 = -1` and `c_k = 0` for `0 < k < N`, so the
  closing equation collapses to `y_{i,t-1}^2 - 1 = 0` and `qrs` **is** the PKM
  Kummer tower. `kummer-qrs` is therefore a built-in A/A control: it must
  reproduce the tower numbers exactly.

## 4. Arms

Eight arms per `(p, m, N, target type)` cell: the four sets of §2
(`flat`, `kummer`, `kernel`, `random`) crossed with the two presentations of §3
(`dense`, `qrs`).

**Reference arms.**

1. **Matched same-target negation-map Pollard rho**, in the same binary, same
   process, same affine arithmetic and the same counters. Its workload is the
   same single target point. Charged interval: first target-dependent walk step
   to scalar recovery with a `[d]G = Q` recomputation check `[pcc:unverified]`;
   fixture construction is outside the interval for both arms.
2. **The strongest existing native baseline named in the brief**, `PKM_BAL`
   (`cryptanalysis:suite/src/cryptanalysis/m31_p256_resultant_multiradix_ic.rs`,
   `PKM_BAL_RootSlopeQuad_Grevlex`) and the recorded PKM tower degrees of
   `crypto:docs/ic/factor-base-encyclopedia/README.md` §0.1. These are cited as
   context from their own frozen records, on other hosts and other units; they
   are **not** re-run here and no ratio against them is reported.

## 5. Targets, replicates and controls

* **Planted targets.** `x_R = x(-(P_1 + ... + P_m))` for `P_i` drawn from the
  on-curve part of `V` by the `targets` stream, so at least one true
  decomposition exists and `D` is a solving degree, not a refutation degree.
  Planting is a correctness control, never an estimate of natural yield.
* **Random targets.** `x_R` the abscissa of a point drawn from the `targets`
  stream, independent of `V`. These give the refutation degree `D_ref`.
* **Replicates.** 3 independent replicate streams per cell for the `random` set
  and the targets. A repeated seed is a repeatability check, not an independent
  sample.
* **A/A control.** `kummer-qrs` against the recorded PKM tower shape (§3): same
  set, same presentation, must agree.
* **Positive control.** The exact oracle of §6 must find the planted
  decomposition in every planted cell; a planted cell in which it does not is a
  harness failure and the row is voided, not reported.
* **Permutation null.** For the `random` set, the `null_permutations` stream
  re-draws `V` at the same `N`, giving the null distribution of `D` and width
  under "same size, no structure".

## 6. Independent checks

* **Exact oracle.** Rust enumerates `V^m` exhaustively. For `m = 2` it counts
  the solutions directly. For `m = 3` the internal node is eliminated by a
  univariate gcd of the two quadratics in `w`, so solutions over the algebraic
  closure are counted exactly without leaving `F_p`. The oracle is independent
  of msolve.
* **Cross-check.** msolve's rational-parametrisation degree (the number of
  closure solutions for a radical ideal in shape position) is compared with the
  oracle count. Agreement is reported per cell; disagreement is reported as a
  disagreement and the cell is flagged, never silently dropped.
* **Presentation equivalence.** Unit controls assert that `dense` and `qrs`
  accept exactly the same `x`-assignments and reject the same non-members, so
  any difference in `D` is a presentation effect and not a different problem.
* **Replay.** Re-running `freeze` with the same root must reproduce SEEDS.json
  byte for byte; re-running a cell must reproduce its `D`, width and matrix
  shape exactly (msolve is deterministic at fixed input and one thread).

## 7. Lean obligation

`lean/PresentationWall.lean`, core Lean 4 (`leanprover/lean4:v4.35.0`), zero
dependencies, `0 sorry`, axioms audited with `#print axioms`:

1. The squaring-chain identity `prod_{j in bits(k)} x^{2^j} = x^k`, hence
   `L_V(x, x^2, ..., x^{2^{t-1}}) = f_V(x)` — the chain presents `V` and no
   other set.
2. Both directions of chain faithfulness: a solution of the chain has
   `y_j = x^{2^j}`, and every root of `f_V` extends to a chain solution.
3. The Kummer collapse: for `f_V = x^N - 1` the closing equation is
   `y_{t-1}^2 - 1`, so `qrs` on `mu_N` is the PKM tower.

Where the full statement cannot be formalised for general `t`, the concrete
levels actually measured (`t = 2, 3, 4`) are formalised and the gap is recorded
verbatim in `REPORT.md`.

## 8. Cost accounting

The charged boundary is fixed **before** measurement and is the same for every
arm and for the reference.

`C_cold = C_base + C_setup + N_attempts*(C_locate + C_miss + C_witness) + C_rank
          + C_LA + C_descent + C_recovery + C_check`

Reported per cell, in the same binary and the same unit:

* **Group operations** — every elliptic-curve addition and doubling.
* **Field operations** — modular additions, multiplications and inversions,
  counted separately and never summed. `mul` includes the multiplications
  performed inside `pow`, `inv` and `sqrt`; `inv` counts the inversion calls.
* **msolve cost** — wall and CPU seconds from msolve's own report, the solving
  degree, the Macaulay width, the largest matrix, pairs reduced, rows reduced
  and zero reductions.

**Declared gap, stated before measurement.** msolve's *internal* field
operations are not instrumented by this harness. Therefore every end-to-end
total that includes a Gröbner stage is reported as **unknown**, never as zero,
and no end-to-end or sub-rho claim is made from these rows. The index-calculus
arm's *own* counted operations (base construction, system construction, oracle,
witness checking, recovery) are complete and are reported as such.

## 9. Success, stop and falsification

* **Success condition.** A clean, replayable separation (or non-separation) of
  the `random-qrs` vs `kummer-qrs` contrast at matched `(N, m)`, with the
  solving degree and Macaulay width recorded for every arm, every failure and
  every censored cell.
* **Stop condition.** 300 s wall and 3.5 GB address space per msolve call, one
  thread, one pinned CPU. A cell that exceeds either is **censored**: its row is
  kept, its reached degree is recorded as a lower bound, and it is excluded from
  any fitted trend.
* **Falsifier for H0.** `random-qrs` or `kernel-qrs` exceeding `kummer-qrs` in
  solving degree at the same `(N, m)` in a majority of replicates falsifies H0.
* **Falsifier for H1.** `random-qrs` matching `kummer-qrs` in solving degree and
  within a factor of 2 in Macaulay width at every measured `(N, m)` falsifies H1.
* **Void condition.** Any planted cell whose oracle count is zero, or any cell
  where the `dense`/`qrs` equivalence control fails, voids that row.

## 10. Claim limits

Toy sizes only (`p < 2^21`, `N <= 16`, `m <= 3`). Nothing here extrapolates to
NIST size. No `PCC-*` identifier is minted: this commit carries no
coordinate-input evaluator `f(E, G, x(Q), y(Q))` over all nonzero scalars on a
10-bit control curve, so under AGENTS.md "Coordinate-Input Gate" the study mints
**zero** `PCC-*` claims and every result sentence carries `[pcc:unverified]`.
A difference in solving degree is a stage diagnostic; it is not a speedup, not an
end-to-end gain, and not an ECDLP result.
