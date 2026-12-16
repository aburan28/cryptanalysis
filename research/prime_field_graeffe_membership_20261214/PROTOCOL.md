# PROTOCOL — Graeffe membership for Kummer / Dickson tower factor bases (frozen before any measurement)

Frozen: 2026-12-14 (session UTC date; `docs/session-logs/2026-12-14.md` carries the clock time).
This file and `SEEDS.json` are committed and pushed **before** any cell is run. Later changes are
dated amendments in the section "Amendments" at the end, never silent edits.

Every number produced under this protocol is an unverified assertion tagged `[pcc:unverified]`.
No `PCC-*` id is minted: this lead builds **no** coordinate-input evaluator `f(E, G, x(Q), y(Q))`
(AGENTS.md "Coordinate-Input Gate"), so it is entitled to zero `PCC-*` claims and every result
sentence carries the literal tag `[pcc:unverified]`.

## 0. Scope and standing

Public synthetic toy fixtures and one published curve prime only. Ordinary curves, `j != 0, 1728`,
prime group order. The object measured here is a **membership test on a univariate polynomial over
`F_p`**: it is one inner step of index-calculus relation collection, not a pipeline. No ratio measured
under this protocol is an end-to-end, pipeline or sub-rho claim, and none is extrapolated to NIST size.

## 1. Hypothesis

Let `p` be an odd prime and let the tower map be

- **Kummer**: `M_0(x) = x`, `M_{k+1}(x) = M_k(x)^2`, i.e. `M_t(x) = x^(2^t)`; admissible when `2^t | p-1`.
- **Dickson**: `M_0(x) = x`, `M_{k+1}(x) = M_k(x)^2 - 2`, i.e. `M_t = D_(2^t)`; admissible when `2^t | p+1`.

Let the factor base be `V = {x in F_p : M_t(x) = c_top}` with `c_top` chosen so that `V` has exactly
`2^t` elements (so `M_t - c_top` splits completely over `F_p`).

The adjacent lead `research/prime_field_qrs_tower_split_20261213/` (PROTOCOL.md section 2, M1) uses the
**quotient-ring** membership test: all roots of a monic `C` of degree `m` lie in `V` iff
`C | M_t - c_top` iff the tower `R^(0) = x`, `R^(k+1) = (R^(k))^2 (-2) mod C` ends at the constant
`c_top`. This lead is that test's **cost question**.

**H (candidate).** The same membership is decided by `t` **Graeffe** steps on `C` itself, in
`O(t m^2)` field operations and in strictly fewer field multiplications than the quotient-ring tower:

- Graeffe (Kummer) step: `G(C)` is the monic polynomial of degree `m` with `G(C)(x^2) = (-1)^m C(x) C(-x)`;
  its roots are the squares of the roots of `C`.
- Graeffe (Dickson) step: `H(C)(x) = G(C)(x + 2)` (a Taylor shift by `+2` after the squaring step);
  its roots are `r^2 - 2` for each root `r` of `C`.
- Accept iff after `t` steps the polynomial equals `(x - c_top)^m`.

**H2 (symbolic).** With the coefficients of `C` taken as unknowns
(`C = x^m + e_{m-1} x^(m-1) + ... + e_0`), the Graeffe tower's symbolic system shares the
quotient-ring tower's degree growth: the total degree in `(e_0, ..., e_{m-1})` doubles per level in
both presentations.

## 2. Exact mechanism (all built in Rust, `native/graeffe-membership`, zero dependencies)

All three arms consume the *same* monic `C` and the *same* `(p, t, c_top)` and return a boolean.
Every `F_p` operation goes through one counted field type; `mul`, `inv` and `add/sub` are counted
separately and exactly, in the same binary and the same process.

- **A `graeffe` (candidate).** `t` steps as above, then compare against `(x - c_top)^m`.
  The Graeffe step is computed as the coefficient convolution of `C(x) C(-x)`, keeping only the
  even-index coefficients (the odd ones are identically zero and are **asserted** zero, not assumed).
  The Dickson shift is a Taylor shift computed by synthetic division (Horner folding).
  The target `(x - c_top)^m` is recomputed on **every call** (cold per-call accounting), never cached.
- **B `qring` (strongest existing native baseline; the adjacent lead's test).** `R^(0) = x mod C`,
  `R^(k+1) = (R^(k))^2 (-2) mod C` for `t` steps, with reduction by the monic `C` (no inversion).
  Accept iff `R^(t)` is the constant `c_top`.
- **C `rootfind`.** Split `C` over `F_p` by Cantor-Zassenhaus (seeded, stream `rootfind`): test
  complete splitting with `gcd(C, x^p - x)`, then recover the roots by repeated
  `gcd(C_i, (x + delta)^((p-1)/2) - 1)` splitting; accept iff `C` splits completely into linear
  factors **and** `M_t(r) = c_top` for every root `r` (`t` field squarings per root, with the
  Dickson `-2` where applicable). Multiplicity is ignored by this arm by construction.

### Reference arm (required, context anchor only)

- **`rho`**: matched same-target negation-map Pollard rho on the instance's curve, in the same binary
  and the same process, with the same counters: 32 seeded targets per instance (stream `rho`),
  reporting group operations and field multiplications per recovered-and-verified DLP.
  This is the required matched same-target reference. The membership test is one inner step of
  relation collection, so **no ratio between a membership-test cost and a rho DLP cost is a speedup
  claim**; the row fixes the scale of the surrounding problem and nothing else.

## 3. Instances (public synthetic toy fixtures; `a = 3`, `j != 0, 1728`, prime order)

Reused verbatim from the adjacent lead so the two leads are directly comparable.

| id | kind | p | curve | order n | admissible t |
|:--|:--|:--|:--|:--|:--|
| K1 | Kummer | 12289 (`= 3*2^12 + 1`) | `y^2 = x^3 + 3x + 9` | 12143 | `t <= 12` |
| D1 | Dickson | 8191 (`= 2^13 - 1`) | `y^2 = x^3 + 3x + 2` | 8219 | `t <= 13` |
| K3 (hold-out) | Kummer | 40961 (`= 5*2^13 + 1`) | `a = 3`, smallest `b` in `1..=499` with `j != 0, 1728` and prime group order `!= p` | derived | `t <= 13` |

`b` and `n` for K3 are **derived by the binary after this commit** and are not written here.
The binary must reproduce `b = 9` for K1 and `b = 2` for D1 from the same rule, as a unit test.

**Factor base `c_top` selection** (deterministic, identical to the adjacent lead's rule):
- Kummer: `zeta = g^((p-1)/2^t)` with `g` the least primitive root; candidate `c_top = s^(2^t)` for
  shift `s` scanned `1..=499` in order; dedup by `c_top`; rank by (on-curve abscissae desc, `s` asc);
  take rank 0.
- Dickson: bucket `x -> D_(2^t)(x)` over all of `F_p`; keep every `c_top` with exactly `2^t`
  preimages; rank by (on-curve abscissae desc, `c_top` asc); take rank 0.

Factor-base construction is target-independent setup. It is reported **separately** for every cell and
is never netted out of, or amortized into, any arm's per-call cost.

## 4. Panel (frozen; no cell is added after outcomes are seen)

Degrees `m in {2, 3, 4, 5, 6, 8}`; depths `t in {1, 2, 3, 4, 6, 8}`. A cell `(instance, m, t)` is
registered iff `t` is admissible for the instance and `2^t >= m` (the pigeonhole bound needed for `m`
distinct roots in `V`). Every registered cell is run for all five input classes below, or censored with
its reason recorded.

Input classes per cell (drawn from the frozen streams, never reordered or rerolled):

| class | n | construction | registered prediction |
|:--|:--|:--|:--|
| `sat_squarefree` | 24 | `C = prod_{i=1..m} (x - r_i)`, `r_i` distinct, drawn without replacement from `V` | all three arms **accept** |
| `unsat_one_violator` | 24 | `m-1` distinct roots from `V` and one from `F_p \ V` | all three arms **reject** |
| `unsat_generic` | 12 | all `m` coefficients uniform in `F_p` | all three arms **reject** |
| `sat_repeated` | 12 | `C = (x - r_1)^2 * prod_{i=3..m}(x - r_i)`, all roots in `V`, `r_1` and the rest distinct (needs `m >= 2`, `2^t >= m-1`) | `graeffe` and `rootfind` **accept**, `qring` **rejects** |
| `sat_perturbed` (power control) | 12 | a `sat_squarefree` input with `delta` uniform in `F_p^*` added to one uniformly chosen coefficient | all three arms **reject** |

`sat_squarefree` is the positive control; `sat_perturbed` is the power control (a test family that
accepted everything would fail it). A `sat_perturbed` sample that accidentally lands on another
member of `V^m` is recorded as such, not discarded.

**A/A repeatability.** Cell `(K1, m=4, t=4)`, class `sat_squarefree`, is replayed from the identical
seed; counters and verdicts must be bitwise identical. This is a repeatability check, **not** an
independent sample.

**Ordering null.** For every `sat_squarefree` sample the root list is also permuted by the
`null_permutations` stream and `C` rebuilt; `C`, the verdicts and all counters must be invariant
(the construction is symmetric, so any variation is an implementation defect).

### Symbolic stage

For `m in {2, 3, 4, 5}` and levels `k = 0, 1, 2, ...`, both towers are expanded symbolically over
`F_p[e_0, ..., e_{m-1}]` (sparse multivariate, exact), recording per level: total degree, monomial
count, and `F_p` multiplication count. A level is censored at 120 s wall or 4 GiB RSS, whichever comes
first; the censored level and its reason are recorded and the sequence stops there for that `m`.

### Secondary msolve stage

For `m in {2, 3}` and the smallest registered `t` at which the quotient-ring tower has begun reducing,
the membership system is emitted in both presentations and solved with
`msolve -g 2 -v 2 -t 1` (msolve 0.9.4, `/usr/bin/msolve`), one thread, `taskset -c 22`, `ulimit -v`
4 GiB, 60 s timeout. Recorded: status, `#vars`, `#eqs`, max input degree, F4 max degree `D`,
max matrix rows x cols. A timeout is a **censored cell that is kept**, never dropped. This stage is
secondary: the degree-growth question is answered by the exact symbolic expansion above, not by msolve.

## 5. Registered predictions

- **P1 (agreement on squarefree inputs).** On `sat_squarefree`, `unsat_one_violator`,
  `unsat_generic` and `sat_perturbed`, arms A, B and C agree on 100 % of samples.
- **P2 (the quotient-ring test is strictly stronger).** On `sat_repeated`, A accepts and C accepts
  while B rejects, on 100 % of samples.
- **P3 (cost law).** `mul_graeffe(m, t)` is affine in `t`; the fitted exponent of its per-step slope
  in `m` lies in `[1.8, 2.2]`; and `mul_graeffe < mul_qring` in every registered cell, with median
  `mul_qring / mul_graeffe` in `[1.5, 4.0]`.
- **P4 (root-finding is dearer).** Median `mul_rootfind / mul_graeffe > 5` in every registered cell.
- **P5 (shared symbolic degree growth).** The Graeffe tower's total degree after level `k` is exactly
  `2^k`; for `m = 2` the quotient-ring tower's is exactly `2^k - 1`; and for every `m in {2,3,4,5}`
  both sequences double per level once reduction has started (ratio `-> 2`), i.e. the symbolic system
  **does** share the quotient-ring tower degree growth.

## 6. Falsifiers

- **F1 (kills the lead).** Any `graeffe` vs `rootfind` disagreement on any squarefree input: the
  Graeffe membership identity as stated is then false.
- **F2.** The fitted per-step `m`-exponent of `mul_graeffe` falls outside `[1.8, 2.2]`: the
  `O(t m^2)` cost claim fails.
- **F3.** The two symbolic degree sequences do not share the doubling growth: H2 is false.
- **F4.** B accepts a `sat_repeated` input, or rejects a `sat_squarefree` one: the claimed strictness
  (P2) is false.

F2, F3 and F4 each close their own prediction; only F1 closes the lead.

## 7. Success condition and decision

Success condition: every registered cell is run or censored, each of P1-P5 is resolved by measurement,
and the outcome is recorded as exactly one of **positive** (H and H2 both hold as stated),
**negative-for-this-protocol**, **obstructed** (a tool or resource limit prevented resolution) or
**inconclusive**. A component multiplication-count win is reported as a component win and nothing more.

Stop condition: the panel above, once. No cell added, no seed rerolled, no censored cell rerun for a
better number. Every failure, timeout and censored cell is kept in `data/` and in `results-summary.json`.

## 8. Cost accounting boundary

Counted inside the membership call, cold, per call, identically for all three arms: `F_p`
multiplications, inversions and additions/subtractions, plus wall nanoseconds. No memoization between
calls; the `(x - c_top)^m` target is recomputed per call and charged to A.

Reported separately and never netted out: factor-base construction (the `O(p)` bucket scan or coset
scan), curve setup, and fixture construction (drawing roots, building `C`).

Reference costs are reported in the same units from the same binary and process: `qring`, `rootfind`
and matched same-target negation-map Pollard rho (group operations and field multiplications per
recovered DLP). A missing counter makes a total **unknown**, never zero.

Cold single-target decomposition `C_cold = C_base + C_setup + N_attempts*(C_locate + C_miss +
C_witness) + C_rank + C_LA + C_descent + C_recovery + C_check` is **not** instantiated by this lead:
only `C_witness` (the membership witness check) is measured here. The remaining terms are recorded as
`unknown` in `results-summary.json`, not as zero, and the report says so.

## 9. Related work (cited, not re-implemented)

- `research/prime_field_qrs_tower_split_20261213/` (this repository): the quotient-ring tower test,
  the `M1` monic Riemann-Roch norm quotient, and the `c_top` selection rule reused above.
- `isogeny-labs/crypto#8125`, `research/prime-ic-novel-leads-20261213` (Conductor `T-13997`):
  adjacent, not duplicate. It covers Riemann-Roch rational-graph bases `g(x)y = h(x)` via
  Miller-divisor trees, the `m=2` all-4 bijection, the same-sign `m=3` parabola quotient-Horner
  (`same2`, `deg_w = d-1`), the `S_7` 3|3 bond rank and the Miller-cocycle closure. None of its leads
  is re-implemented here.

## Amendments

Dated, never silent. A1-A6 were fixed in the binary **before** any panel cell was run (commit
`cfe253079` precedes the first run, 2026-12-15T03:55Z); A7 is a record.

- **A1 (2026-12-14, before any run) — dense counting.** Section 2 says "the full coefficient
  convolution". The binary charges every coefficient product of the written algorithm whatever the
  values of the coefficients: no arm skips work because a coefficient is zero. With value-dependent
  skips the count would depend on the planted structure of the input (for `t = 1` every root lies
  in a two-element `V`, so half the coefficients of `C` vanish) and the A-versus-B comparison would
  measure that structure, not the algorithms. Degree-dependent control flow (the Euclidean loop of
  `gcd`, making a polynomial monic) is kept. Closed forms, pinned by unit tests: `mul_graeffe(m,t) =
  t(m+1)^2 + m(m+1)/2` for Kummer plus `t m(m+1)/2` Taylor-shift work for Dickson;
  `mul_qring(m,t) = t(3m^2 - m)/2` in both towers.
- **A2 (2026-12-14, before any run) — supplementary arm A' `graeffe_sym`.** Reported alongside arm
  A: the same decision from the symmetric recurrence (about half the work of the full convolution).
  It is **not** a registered arm: every prediction in section 5 is evaluated on A, B, C only; A'
  is supplementary and its verdict must equal A's on every sample (a check on both).
- **A3 (2026-12-15, before any run) — symbolic guard.** A level is abandoned from inside the
  expansion at the 120 s wall limit, and at 3 GiB resident set size rather than the 4 GiB of
  section 4 (stricter, to respect the shared-host rule); the value applied is recorded in
  `results-summary.json` under `symbolic_growth.limits`.
- **A4 (2026-12-15, before any run) — CPU pin of the msolve stage.** Section 4 pins msolve to CPU 22;
  this session was allocated CPU 21 and pinned every process, msolve included, to CPU 21
  (`GRAEFE_PIN_CPU=21`). One thread, 4 GiB address-space cap and the 60 s timeout are unchanged.
- **A5 (2026-12-15, fixed in `src/tables.rs` before any run) — P3's fitted exponent.** Per-step
  slope `= (mul_graeffe(m, t_max) - mul_graeffe(m, t_min)) / (t_max - t_min)` over the registered
  depths of one instance per tower (the two Kummer instances have identical counts), then
  least squares of `log slope` against `log m` over `m in {2, 3, 4, 5, 6, 8}`.
- **A6 (2026-12-15, before any run) — median convention.** Every median in `results-summary.json`
  and in the tables is `v[n/2]` of the sorted per-sample counts (the upper median for even `n`).
- **A7 (2026-12-16) — run record.** Four full runs of the frozen pipeline were made, all from the
  frozen seeds: run 1 (`cfe253079`, 2026-12-15T03:55Z; the guard overshot one level to 521 s
  because it was consulted only between coefficient products), run 2 (`7632272ae`, 04:20Z, guard
  inside the product: 120.7 s / 120.0 s), run 3 (`390b24438`) and the published run 4
  (`36d72d72e`, 2026-12-16T02:57Z, which also carries the replay check). Verdicts, counters and
  msolve results are identical in all four (compared with the timing fields removed); degrees and
  monomial counts are identical on every completed level. Wall times differ, and so does one
  boundary level: Graeffe-Dickson `m = 5` level 5 takes almost exactly 120 s and was the abandoned
  level in runs 1-3 but completed in run 4 (which abandoned level 6 instead); Graeffe-Dickson
  `m = 4` level 6 was abandoned in every run. No cell was added, no seed rerolled, no abandoned
  level rerun for a better number: the published run is the last one made, not a selected one.
