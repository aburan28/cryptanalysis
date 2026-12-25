# ZS-5 result: Appendix A's recursion costs 2^(6.18 s) per level on the ladder s = 1..3, so the "c <= 2" acceptance is killed; Lemma 9.2's enumerated paths already exceed 2^20 at one box variable

Study `zhang-zs5-gaussian-sum`, run 2026-12-21/22 from the protocol frozen in
`PROTOCOL.md` (this directory). Instrument
`suite/src/cryptanalysis/zhang_gaussian_sum.rs`, runner
`suite/examples/zhang_gaussian_sum.rs`. Raw data `results.jsonl` (42 rows: 18
Appendix A cells, 24 box-schedule cells; SHA-256
`48e5a1c03d16fbecfb968c4782e98699910f2970ebdf7c29122560873d7c1864`), seeds
`seeds.json` (SHA-256
`e33d8d23d8e74cc918e0e91818725894884b4dc701ece5347d6e8a763a0e546b`), replay
`replay-s2-e2-rep0.jsonl`, stretch attempt `results-s4-stretch.jsonl` (see
below). Bench records `20261221T2330Z-zhang-zs5-gaussian-sum` and
`20261222T0041Z-zhang-zs5-gaussian-sum-s4-stretch`. Trunk model
`docs/decompositions/zhang-sphere-sum`, option
`nodes.gaussian-sum.appendix-a-recursion`, regime `prefactor-toy`.
Every claim below is `[pcc:unverified]`: one session, one host, no independent
validator, no pcc claim id.

## What was measured

Layer A runs Appendix A.4's recursion for real (exact rational lattice data,
fixed-point big-integer Gaussian tables, Section A.1 doubling over the
`2 * 2^(2s)` half translates, single-child recursion with the Gram trick) and
compares the answer with direct enumeration of the same sum. Layer B
reproduces Lemma 9.2's schedule and path counts but does **not** evaluate the
box sum (Section 8's finite-Fourier machinery is not implemented), so no
`rel_err` exists for Layer B. Deviations from the preprint are listed in
`PROTOCOL.md`: Fincke-Pohst closest vectors on an LLL basis instead of the
Voronoi lists; `R` from lcm of denominators; working precision
`p_G + 32 + J(r+2)/2` bits per call; `P = 48`.

## Layer A: the recursion (18 cells, every one valid)

Correctness gate: every cell has relative error at most `4.3e-15` against the
direct sum (gate `2^-40 = 9.1e-13`); the smallest `|direct sum|` is 0.193, so
the relative errors are not inflated by a vanishing sum.

| s | eps | cells | depth | levels | T calls | closest-vector nodes (mean) | doubling terms (mean) | fixed-point mul (mean) | fixed-point add (mean) | rational ops (mean) | ring ops (mean) | log2 ring ops per level (mean) | direct points | max rel err | wall s (mean) |
|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 1 | 2^-2 | 3 | 11 | 11 | 66 | 2822 | 43038 | 1.263e6 | 6.20e5 | 3.33e4 | 1.916e6 | 17.41 | 18 | 5.1e-16 | 0.2 |
| 1 | 2^-4 | 3 | 13 | 13 | 78 | 3322 | 52450 | 1.551e6 | 7.62e5 | 3.93e4 | 2.352e6 | 17.47 | 32 | 3.0e-16 | 0.1 |
| 2 | 2^-2 | 3 | 12 | 12 | 336 | 139860 | 1948287 | 1.149e8 | 5.60e7 | 2.09e6 | 1.730e8 | 23.78 | 323 | 2.6e-15 | 6.3 |
| 2 | 2^-4 | 3 | 13 | 13 | 364 | 160020 | 2312921 | 1.293e8 | 6.31e7 | 2.42e6 | 1.948e8 | 23.84 | 1056 | 2.1e-15 | 7.1 |
| 3 | 2^-2 | 3 | 12 | 12 | 1440 | 4552480 | 75981960 | 7.223e9 | 3.50e9 | 8.88e7 | 1.081e10 | 29.74 | 6460 | 1.1e-15 | 518 |
| 3 | 2^-4 | 3 | 13 | 13 | 1560 | 5229040 | 90401160 | 8.367e9 | 4.06e9 | 1.04e8 | 1.253e10 | 29.84 | 41440 | 4.3e-15 | 733 |

(`levels` and `T calls` are identical across replicates of a cell; wall times
are from runs that overlapped with `nice`d clippy and cargo builds, so they are
indicative only; the six `s = 3` cells took 474 to 1044 s each on 4 cores.) The `T calls` per level are
exactly `2^s (2^(s+1) - 1)`: `2^s` diagonal Gram entries and `2^s - 1` column
entries, each averaged over the `2^s` parity phases `rho` (6, 28, 120).

**Fit (reading rule of the protocol, all 18 cells, OLS, two-sided 95 percent
interval):**

```
log2(ring_ops / level)  = 11.325 + 6.177 s     slope half-width 0.075  (n = 18, 16 df)
log2(ring_ops / T call) = 10.881 + 2.008 r     slope half-width 0.030  (r = 2s, n = 18)
```

The per-call slope is 2 bits per unit rank, i.e. `4^r`, the doubling scan
over the `2 * 2^r` translates times the `2^r` shifts `b` of (A.2); the per
level slope is that `4^r = 2^(4s)` plus the `~4^s` Gram entries per level:
`4 + 2 = 6`, matching the fitted 6.18. The structure is the paper's, not an
artifact of the implementation choices: both factors are in A.1 and A.4 as
written (the paper only asserts "`2^{O(r)}`").

![log2 of ring operations per recursion level against s (dots: the 18 cells; red: the fit; dashed: (s+1)^(s+1) in bits)](figures/zs5-ring-ops-per-level.svg)

* **HA (acceptance `c <= 2`): not met. Kill (`c >= 2` at the lower end of
  the interval): met**, lower end `6.10`. Per unit `s` the incumbent
  `(s+1)^(s+1)` grows by about 3 bits over `s = 1..3` (2 to 8 bits); the
  measured per-level cost grows by 6.18 bits per unit `s`, twice as fast, and
  its curve lies above `(s+1)^(s+1)` at every `s` measured, with the
  polynomial base (intercept 11.3 bits at `s = 0`) included in the measured
  numbers.
* Extrapolated (labelled extrapolation; only `s = 1..3` measured, no
  validation beyond): `s = 10`, i.e. `d = 10` with `s = d`, costs
  `2^(11.3 + 61.8) = 2^73` ring operations per recursion level (slope
  interval alone gives 2^72.3 to 2^73.8; intercept and model error not
  included), times the 11-13 levels (+3.6 bits) for a whole evaluation. The
  growth above `s = 1` alone is `2^(6.18 * 9) = 2^55.6` against
  `(11^11) / 2^2 = 2^36.0` for the incumbent. Both the 2^38 incumbent and the
  2^20 target are exceeded by this implementation of the paper's algorithm at
  `d = 10` by roughly 35 and 53 bits.

What the count does and does not include. `ring_ops` counts fixed-point
multiplications and additions and exact rational operations; the cheap `f64`
threshold scan that skips doubling terms with negligible weight (about
`2 * 4^r * J` comparisons per call) is not counted, so the counted growth is a
lower bound for the work actually done. The terms that do survive the weight threshold per call are 652, 5799 and
52765 at `s = 1, 2, 3` (`doubling terms / T calls`, eps 2^-2), a factor 8.9
and 9.1 per unit `s` (`~2^(1.6 r)`), so a smarter scan could cut the scan
but not the surviving-term growth. Exact rational operations are 0.8 to 1.7
percent of the counted work (s = 3 down to s = 1), so the
closest-vector substitution (Fincke-Pohst for the Voronoi lists) does not move
the fit. The polynomial factor in `N + P` is included, not separated:
`levels` is 11-13 for every `s` (the stopping depth is set by `P = 48` and
`mu_k >= 64 (s+m+1)^2`), the same schedule at each `s`, so it adds a constant
~3.6 bits and not slope.

## Layer B: the box reduction counts (24 cells, counted not evaluated)

`paths` is `2^m 3^(ml) #u` with `#u = #{u in Z_(>=0)^m : |u|^2 <= m W_l^2}`;
`N_p` is the paper's bound `(2 3^l ceil(24 (1 + W_l)))^m`; `freq/path` is the
product of the finite-Fourier periods `8h(m_i + 1)` of (8.3) over the
`h = 2l + 2` constraints (ball `m B0^2 + 1`; per step `H_T + 1` and
`T H_T + 1`; final `1`); `vars` is `m + 2ml`, the variable count of the
unrestricted routine for one (path, frequency) pair.

| m | log2(2B0) | l | W_l | log2 paths | log2 N_p | log2 ratio to N_p | #u | log2 freq per path | vars |
|--:|--:|--:|--:|--:|--:|--:|:--|--:|--:|
| 1 | 8 | 5 | 7605 | 21.8 | 26.4 | -4.58 | exact | 222 | 11 |
| 1 | 16 | 6 | 11042 | 23.9 | 28.5 | -4.58 | exact | 314 | 13 |
| 1 | 24 | 7 | 12454 | 25.7 | 30.3 | -4.58 | exact | 411 | 15 |
| 1 | 32 | 7 | 14545 | 25.9 | 30.5 | -4.58 | exact | 464 | 15 |
| 2 | 8 | 5 | 7605 | 44.3 | 52.8 | -8.52 | exact | 233 | 22 |
| 2 | 16 | 6 | 11042 | 48.5 | 57.1 | -8.52 | exact | 327 | 26 |
| 2 | 24 | 7 | 12454 | 52.0 | 60.6 | -8.52 | exact | 426 | 30 |
| 2 | 32 | 7 | 14545 | 52.5 | 61.0 | -8.52 | exact | 479 | 30 |
| 3 | 8 | 5 | 7605 | 66.9 | 79.2 | -12.31 | exact | 239 | 33 |
| 3 | 16 | 6 | 11042 | 73.3 | 85.6 | -12.31 | exact | 335 | 39 |
| 3 | 24 | 7 | 12454 | 78.5 | 90.9 | -12.31 | exact | 435 | 45 |
| 3 | 32 | 7 | 14545 | 79.2 | 91.5 | -12.31 | exact | 488 | 45 |
| 4 | 8 | 5 | 7605 | 89.6 | 105.6 | -16.04 | volume | 244 | 44 |
| 4 | 16 | 6 | 11042 | 98.1 | 114.1 | -16.04 | volume | 340 | 52 |
| 4 | 24 | 7 | 12454 | 105.1 | 121.1 | -16.04 | volume | 441 | 60 |
| 4 | 32 | 7 | 14545 | 106.0 | 122.0 | -16.04 | volume | 494 | 60 |
| 5 | 8 | 5 | 7605 | 112.3 | 132.0 | -19.72 | volume | 247 | 55 |
| 5 | 16 | 6 | 11042 | 122.9 | 142.6 | -19.72 | volume | 344 | 65 |
| 5 | 24 | 7 | 12454 | 131.7 | 151.4 | -19.72 | volume | 446 | 75 |
| 5 | 32 | 7 | 14545 | 132.8 | 152.5 | -19.72 | volume | 499 | 75 |
| 6 | 8 | 5 | 7605 | 135.0 | 158.4 | -23.39 | volume | 250 | 66 |
| 6 | 16 | 6 | 11042 | 147.8 | 171.2 | -23.39 | volume | 348 | 78 |
| 6 | 24 | 7 | 12454 | 158.3 | 181.7 | -23.39 | volume | 450 | 90 |
| 6 | 32 | 7 | 14545 | 159.7 | 183.0 | -23.39 | volume | 503 | 90 |

* **H0 (formula): holds.** `paths <= N_p` in all 24 cells and
  `log2(paths / N_p) in [-23.4, -4.6]`, inside the preregistered band
  `[-5m, 0]`: the paper's `24 (1 + W_l)` for the `e^pi (1 + W_l)` orthant
  count is loose by a factor between `2^3.9` and `2^4.6` per box variable (the
  orthant-ball count is `(pi^(m/2) / Gamma(m/2+1)) (sqrt(m) W_l / 2)^m` against
  `(24 W_l)^m`).
* **H1 (size): refuted.** `2^21.8` paths at `m = 1`, `log2(2B0) = 8`
  (`W_l = 7605`, `l = 5`: `2 * 3^5 * 7606 = 3.7e6 = 2^21.8`), `2^25.9` at
  `log2(2B0) = 32`; `2^135` to `2^160` at `m = 6`. Per box variable that is
  `2^22.5` to `2^26.6` at `m = 6` over the four box sizes: nothing near 2^20.
  `W_l` lies between 7605 (`l = 5`) and 14545 (`l = 7`) whatever `B0` is
  (the recurrence's fixed point is `40^(5/2) = 10119`), so the path count
  depends on `B0` only through `l` and the `3^(ml)` term.
* The frequencies per path are `2^222` to `2^503` (growing with `log2(2B0)`;
  this is the `(2 B0)^(O(1))` factor that the paper bounds by `n^(O(1))`) and
  they are generated per path, so the box
  reduction's total prefactor is `paths * freq * (cost of the unrestricted
  routine on m + 2ml variables)`. With the measured `2^(6.18 per variable)`
  extrapolated to `vars = 11` (m = 1, smallest cell) the third factor alone
  is `2^(11.3 + 68) = 2^79` per (path, frequency) pair, at `vars = 90`
  (m = 6, `B0 = 2^31`) `2^568` (extrapolation far outside the measured `s`;
  only the order of magnitude is meaningful). The first two factors alone
  already exceed `2^20` at the smallest cell. These totals are not a
  "dimension prefactor" in the model's sense (the frequency count is a
  polynomial in `B0`), so they are reported beside, not added to, the
  Appendix A fit.

## Stretch cell s = 4

The declared single attempt (`s = 4`, `eps = 2^-2`, replicate 0, wall limit
3600 s, started 2026-12-22T00:41:07Z) was **killed by the limit
(exit 124, 2026-12-22T01:41:07Z) with no output**: `results-s4-stretch.jsonl`
is empty and the cell is **censored**, not measured (bench record
`20261222T0041Z-zhang-zs5-gaussian-sum-s4-stretch`, closed `censored`). It was
run on 4 threads while the machine was partly shared with a build, so the 3600 s
is not a clean wall-time bound. Extrapolation (labelled as such, from the
`s = 1..3` fit, not a measurement): `s = 4` is about `2^36.0` ring operations
per level, about `2^39.7` for 13 levels, i.e. roughly 4.4e4 s (12 hours) at the
`s = 3` rate of about 2.1e7 counted operations per second; the ladder
`s = 4..12` is therefore out of reach of this implementation, which is itself
the measured shape of the result.

## Reproducibility

Seeds: `seeds.json` pins the master seed
`41d68c68f0ebd501699288b1c2085ab3`, the derivations, and every stream seed of
the 24 Layer A replicates it lists (s = 1..4, two eps, three replicates): 18
were run, and `s = 4, eps = 2^-2`, replicate 0 was the stretch attempt; the
other five `s = 4` entries were not run. Replay: the cell `A:s=2:eps=2^-2` replicate 0 was re-run with
the binary rebuilt after lint-only edits of the module and gave bitwise
identical counters (`levels`, `tcalls`, `cvp_nodes`, `dbl_terms`, `fx_mul`,
`fx_add`, `rat_ops`), the value, the direct sum and the absolute error
(`replay-s2-e2-rep0.jsonl`); this is a plumbing and determinism check, not an
independent replication. Replicates are independent streams (three per cell);
the fit pools them.

Commands (all from `suite/`, `--commit a2540a3bfa8a2e68e46ecc5077cfd879f70649f3+dirty`):

```
cargo build --release --example zhang_gaussian_sum
target/release/examples/zhang_gaussian_sum seeds --s 1,2,3,4 --eps-exp 2,4 --reps 3 > seeds.json
target/release/examples/zhang_gaussian_sum b --m 1,2,3,4,5,6 --log2 8,16,24,32 --out results.jsonl
target/release/examples/zhang_gaussian_sum a --s 1,2 --eps-exp 2,4 --reps 3 --out results.jsonl
target/release/examples/zhang_gaussian_sum a --s 3 --eps-exp 2,4 --reps 3 --out results.jsonl
target/release/examples/zhang_gaussian_sum fit --input results.jsonl
```

Tests and lint: ```
$ cargo test --release --lib zhang_gaussian_sum        (suite/, after the lint-only edits)
test cryptanalysis::zhang_gaussian_sum::tests::fixed_point_primitives ... ok
test cryptanalysis::zhang_gaussian_sum::tests::lll_and_cvp_two_dim ... ok
test cryptanalysis::zhang_gaussian_sum::tests::fit_line_exact ... ok
test cryptanalysis::zhang_gaussian_sum::tests::orthant_counts_and_volume ... ok
test cryptanalysis::zhang_gaussian_sum::tests::seeds_are_order_independent_and_distinct ... ok
test cryptanalysis::zhang_gaussian_sum::tests::box_schedule_small ... ok
test cryptanalysis::zhang_gaussian_sum::tests::recursion_matches_direct_s1 ... ok
test cryptanalysis::zhang_gaussian_sum::tests::recursion_matches_direct_s2 ... ok
test result: ok. 8 passed; 0 failed; 0 ignored; 0 measured; 4604 filtered out; finished in 14.60s
```

Clippy. `cargo clippy --release --lib --all-targets -- -D warnings` fails on the
lib (47 errors) in files that are not this study's (characteristic_search.rs,
ic_fp2.rs, prime_fp_trail_truth.rs, isogeny/velu.rs, isogeny/attack.rs,
ecc/p256_field.rs, zhang_degeneration.rs, prime_fp_m3_ir.rs, isd.rs, cli/tools/ic/mod.rs,
and others); the first run also flagged three lints in
`zhang_gaussian_sum.rs` (never-read field, two `is_multiple_of`, one redundant
closure), which were fixed. The follow-up `cargo clippy --release --all-targets`
(no `-D`, all targets: lib, lib tests, examples) reports no diagnostic whose
location is `zhang_gaussian_sum.rs` (module or example). Because the lib fails
the `-D warnings` gate for other files, the gate as written does not pass in
this checkout and the example and test targets could not be linted under
`-D warnings` by that command; the no-`-D` run is the substitute.

## Caveats (each limits the reading)

1. The ladder is `s = 1..3`, not the model's `s = 2..12`; the growth law is
   a three-point exponential fit plus the structural argument above, and
   `s = 10` is an extrapolation. The two quantities in the fit are
   whole-routine ring-operation counts (including the polynomial factor in
   `N + P`), not the paper's `2^{O(s)}` constant alone; the 11.3-bit
   intercept is that base.
2. Two substitutions change counts: Fincke-Pohst for the Voronoi cell lists
   (about 1 percent of counted work, so it cannot explain the slope), and
   `R` from lcm of denominators rather than the product (the paper's `R` is
   larger, hence `J` is larger and the count here is a lower bound).
   Working precision is far below the paper's `p_0`; counts of operations do
   not depend on it except through `J`, but bit complexity does and is not
   measured.
3. Optimizations that were not tried and are untested hypotheses only: the
   `h = 0` half of the tables (`M_tau(0, a)`) does not depend on `c`, `xi` and
   could be shared across the `4^s` calls of a level; the diagonal Gram
   entries are real; the average over `rho` could reuse closest-vector data.
   Savings of this kind are constant factors; reaching `c <= 2` would have
   to remove both the `4^r` scan and the `4^s` Gram count, which are the
   structure of A.1 and A.4.
4. Layer B is a count, not an evaluation. "Paths enumerated" uses the
   paper's norm-ball pruning only. For `m >= 4`, `#u` is the orthant-ball
   volume (exact counts for `m <= 3` agree with the volume formula to 1e-3
   in `log2` at `W_l = 1e4` in the unit test).
5. One host; the six s = 3 cells used 4 rayon threads; the machine was
   shared with a build for part of the session; wall times are not
   benchmark-grade. The recorded S3 upload did not happen (no AWS
   credentials in this session): raw files are small and are in Git; the
   benchmark records say so.
6. During development the tests ran `A:s=1` (reps 0, 1), `A:s=2` (rep 0) and
   one exploratory `A:s=3:eps=2^-2` (rep 0) evaluation at the frozen seeds
   before the frozen run (disclosed in `PROTOCOL.md` for the first three; the
   fourth was a timing probe, its output is the same as the frozen cell's).
   All frozen cells are retained as run; none was rerolled.
7. No visual report beyond `figures/zs5-ring-ops-per-level.svg` and the PDF
   built from this file; the leaderboard and `benchmarks/` rows are not
   touched: the validation gate (replay certificate, validator report,
   matched rho reference) is not met, so nothing here is a leaderboard row.

## Reading for the model

Option `nodes.gaussian-sum.appendix-a-recursion` / regime `prefactor-toy`:
the kill criterion "growth consistent with (s+1)^(s+1) or faster on the
ladder" is met on `s = 1..3` (faster: 6.18 bits per `s` against about 3) [pcc:unverified], and
the acceptance `c <= 2` is not. The unconditional reading is about this
implementation of the paper's algorithm as written; whether a different
route (a better closest-vector oracle, Elkies-Kieffer-style evaluation at the
`d` of interest, or restructuring A.4 to avoid `4^s` Gram entries) can reach
the `2^20` target is untested here.

## Red-team review and corrections applied (2026-12-22, main session, post-outcome)

An independent red-team review (`REVIEW.md`, findings C1-C13) returned
"kill holds with corrections". The frozen artifacts above are unchanged; this
section records the corrected reading. Every statement here is
`[pcc:unverified]`.

1. **Outcome restated (C1, C4, C8).** The result is: for the Appendix A.4
   recursion as written, at `s = 1..3`, the counted constant is about 6.2 bits
   per unit `s` over a floor of 4.16 bits per unit `s` that follows from the
   paper's own counts with no fit (`2^s (2^(s+1) - 1)` T-calls per level, each
   over `2^(2s+1)` half translates, one operation per translate: 5.58, 9.81,
   13.91 bits at `s = 1, 2, 3`, 42.0 bits at `s = 10`). The registered
   acceptance `c <= 2` is therefore excluded by construction, not only by the
   measurement. The model option's own kill wording ("growth consistent with
   `(s+1)^(s+1)` or above on the ladder `s = 2..12`") is NOT claimed: the
   ladder is partial (`s = 1..3`), and the `(s+1)^(s+1)` comparator is a
   formula in no stated unit.
2. **Extrapolations withdrawn (C3).** The figures `2^73` per level at
   `s = 10`, "35 and 53 bits above", and "about 12 hours for `s = 4`" rest on
   three distinct `s` values with a significant lack of fit (F(1,15) = 25.5;
   increments 6.37 then 5.96 bits) and on the mapping `s = d`, which the paper
   does not give (its routine runs on `s + 2d(1 + 2l)` variables, Section 9.4
   and Lemma 9.2). They are replaced by the derived floor above. The repo's
   four-sizes rule is not met by this ladder.
3. **Incumbent unpriced (C2).** `(d+1)^(d+1)` is the model's comparator, not a
   quantity in the paper, and it has no unit. The in-repo direct sum is
   counted in the same rows (`direct_count`) but not priced in ring
   operations per point here; no external theta evaluator is installed in
   this runtime. Open.
4. **Instrument identity and replay (C6, C7).** The committed source
   `suite/src/cryptanalysis/zhang_gaussian_sum.rs` has sha256
   `8acf70c43f287a54069d69eb879aedf7a969f560c673a00e7ee61195e0d937e2`, the
   example `suite/examples/zhang_gaussian_sum.rs`
   `fc097a09598bad5282f483c90bc5b40e7d45ad260803e902bfff36270d5e8ee9`, the
   rebuilt binary
   `47a1ff446fe39b24634f91b66b3213cef7db620bb8153f840fbc3252eadc121c`, and
   `PROTOCOL.md` as committed
   `a0c57ec05558e85b71bfdb367558d7d1a40bf71ce1a3badc01d4b823e74e523b`. All 12
   cells with `s <= 2` were re-run under that binary by the main session
   (`replay-s-le-2-final-binary.jsonl`): every field except `wall_ms` and
   `commit` is identical to the frozen rows (12 compared, 0 differing). The
   `s = 3` cells were not replayed (about 25 minutes each). The post-outcome
   protocol amendments listed at the end of `PROTOCOL.md` stand as written;
   the one of substance (standard-error interval to a 95 percent Student
   interval) widens the interval and does not change the kill decision.
5. **Limitation outside the frozen range (C5).** The reviewer's probes report
   silent wrong values for `eps <= 2^-11` (relative error 1.0 in 8 of 12
   runs at `s = 1`, 0.56 at `s = 2`, `eps = 2^-12`), unaffected by extra
   guard bits. The frozen cells (`eps = 2^-2, 2^-4`) are inside the range
   where direct enumeration agrees; the instrument must not be used below
   `eps = 2^-10` until this is diagnosed. Recorded in
   `problems/zhang-zs5-gaussian-sum-ladder-and-precision.md`.
6. **Layer B wording (C9).** Layer B applies the paper's closed-form counts
   with norm-ball pruning; "enumerated" overstates it. H1 was decidable by
   hand and H0 is arithmetic. The rows stand as a counted table.
7. **Precision sentence (C10).** "Counts depend on precision only through J"
   is wrong as stated: absolute ring operations grow 1.7-1.8x from
   `P = 16` to `P = 160` in the reviewer's sweep, while the slope in `s`
   stays 6.34-6.42. The slope is precision-neutral; the intercept is not.
8. **Not done here.** The sampled T-call ladder at `s = 4, 5` (about 7
   minutes) and the direct-arm pricing are left as the next discriminating
   steps in the problems record.
9. **Interval with only three distinct `s` (PR review, pseudo-replication).** The 18-cell fit treats
   replicates and the two `eps` values as independent points, which they are
   not for the slope in `s`. Fitting the three per-`s` means (17.438, 23.809,
   29.792 bits) gives the same slope 6.18 with one residual degree of freedom,
   standard error 0.112 and a 95 percent Student half-width of 1.42 (t = 12.706),
   so the interval is `[4.76, 7.60]`; the two increments are 6.37 and 5.98 bits.
   The lower end stays above 2, and above the derived floor of 4.16; the
   headline half-width 0.075 is the within-cell precision, not the slope's.
   The record's metric `fit_slope_log2_ring_ops_per_level_per_s` and the units
   `count` on the slopes and the relative error stand as recorded because a
   closed record is immutable here; the correct reading is this paragraph.
