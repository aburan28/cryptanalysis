# Pre-Registered Predictions (`PRIME-QUADRATIC-SIEVE-PERIODICITY-VS-EC-20261225`)

All quantitative thresholds and expected intervals below are frozen before implementation or measurement (`[pcc:unverified]`).

- **P1 (Positive Control A — Live `QS` Sub-`sqrt(M)` Factoring & `100%` `q`-Stride Persistence):** Across all `24` balanced synthetic semiprimes (`24..48b`, `4` per rung at `24, 28, 32, 36, 42, 48`), `qs_polynomial_sieve_control` recovers exact nontrivial factors (`24/24`, `100.0%`) with OLS log-log `ops` slope `< 0.30` (expected `[0.18, 0.28]`) versus `[0.47, 0.53]` for `odd_trial_division`, beating odd trial division by `50x..2,000x+` in `ops` at the `48b` top rung, with `100.0%` (`0` misses) exact `q`-stride divisibility persistence `q | Q(r + j*q)` across all `q <= B` (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any failed factorization, any `q`-stride divisibility miss, or `QS` `ops` slope `>= 0.32` `[pcc:unverified]`.

- **P2 (Positive Control B — `q`-Stride Log-Sieve Acceleration vs Per-Candidate Trial Division):** Across all `16` `(L, B)` cells (`L in {1024, 4096, 16384, 65536}`, `B in {64, 128, 256, 512}`), `q_stride_log_sieve` achieves `100.0%` exact smooth-set recall (`0` false negatives, `0` false positives after check) with `5x..30x+` operation reduction (`op_reduction >= 5.0x` at `B >= 128` and `>= 10.0x` at `B = 512`, scaling with `|B| / log log B`) (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any recall `< 100.0%` or `B = 512` `op_reduction < 5.0x` `[pcc:unverified]`.

- **P3 (Core Cold `E(F_p)` Zero `q`-Periodicity & Zero Stride Autocorrelation):**
  - **P3A:** Across `28` cold prime-order `E(F_p)` curves (`12..18b`) and `10` primes `q in {3, 5, 7, 11, 13, 17, 19, 23, 29, 31}` (`280` pairs, `> 500,000` stride checks), pooled empirical persistence `P(q | x([k+q]G) | q | x([k]G))` matches `1/q` (`obs / (1/q) in [0.95, 1.05]`, pooled-by-`q` `max |Z| < 2.5`), separating from `QS` (`1.0000`) by `> 100 sigma` (`[pcc:unverified]`).
  - **P3B:** Across lags `d = 1..32`, pooled smooth-`x` and small-`x` indicators show `max |r_d| < 0.03`, `AUC in [0.493, 0.507]`, and `MI_bc <= 0.0002` bits (`[pcc:unverified]`).
  - *Falsification of obstruction / positive lead:* Pooled `obs / (1/q) > 1.10` with `Z > 4.0`, or `|r_d| > 0.05` with `AUC > 0.52` on cold prime-order `E(F_p)` `[pcc:unverified]`.

- **P4 (Smooth-`x` `F_2` Kernel Non-Transfer on Prime-Order `E(F_p)`):** Across all `28` cold curves (`12..18b`), harvesting `|B| + 10` exact `B`-smooth `x([k_i]G)` points yields `>= 280` linearly independent `F_2` kernel vectors with `100.0%` exact integer-square products `prod_{i in S} x([k_i]G) = Y^2`, yet `0/28` curves (`0.0%`, matching `1/N` random chance) produce valid elliptic-curve group relations (vs `24/24 = 100.0%` exact `X^2 == Y^2 mod M` relations in `QS`) (`[pcc:unverified]`).
  - *Falsification of obstruction / positive lead:* `>= 3/28` curves yielding genuine elliptic-curve group relations directly from `F_2` smooth-`x` kernels `[pcc:unverified]`.

- **P5 (End-to-End Live Benchmarks — `<-1>`-Rho Dominates All Cold EC Arms):** Across `28` cold prime-order curves (`12..18b`), `cold_ec_pollard_rho_w16_neg` verifies `112/112` (`28 x 4` seeds) solves at OLS `ops30` slope in `[0.45, 0.55]` (`O(1)` RAM `< 2 KiB`), beating `ec_s3_unsievable_harvest_ic` (`28/28` verified `m = 2` `S_3` IC solves, OLS `ops30` slope `[0.72, 1.05]`, centered `~0.80..0.95`) on `28/28` curves, while `ec_qs_smooth_x_f2_probe` recovers `0/28` cold targets (`[pcc:unverified]`).

- **P6 (Zero-Dependency Core Lean 4 Formalization):** `lean/QuadraticSievePeriodicityVsEc.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 105` public theorems, `0 sorry`, `0` custom axioms, and `0 native_decide`, machine-checking Polynomial Sieve `q`-Periodicity, `QS` Congruence-of-Squares Splitting, Mod-`p` Wrap-Around `q`-Periodicity Destruction, and Elliptic Smooth-`x` Kernel Decoupling (`[pcc:unverified]`).
