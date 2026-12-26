# Pre-Registered Predictions (`PRIME-WEIL-DELIGNE-BOMBIERI-EXPONENTIAL-SUM-CANCELLATION-EC-20261225`)

All thresholds and expected intervals below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Positive Control A — Exact `O(p)` Coherent Fourier Resonance on `F_p^+`):** Across all `24` primes (`p in [101, 2003]`), our exact complex character-sum engine achieves `24/24` (`100.0%`) exact secret-multiplier recovery `a_hat == c`, exact coherent peak `|S(c)| == p` (`max_peak_err < 1e-9`, `|S(c)|/sqrt(p) == sqrt(p)`), and exact off-peak cancellation `max_{a != c} |S(a)| < 1e-9` (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any recovery failure (`< 24/24`) or peak/off-peak numerical error `>= 1e-9` `[pcc:unverified]`.

- **P2 (Positive Control B — Live Exact Kloosterman Sums, Weil's `2*sqrt(p)` Bound & Parseval Identity):** Across all `24` primes (`p in [101, 1009]`, `~12,500` exact Kloosterman evaluations), `100.0%` (`0` violations) satisfy Weil's sharp bound `|K(a, 1; p)| <= 2 * sqrt(p)`, `max |Im(K(a, 1; p))| < 1e-10`, `max |K|/sqrt(p) in [1.90, 2.00]`, and `24/24` (`100.0%`) satisfy the exact Parseval/Plancherel identity `sum_{a=1}^{p-1} |K(a, 1; p)|^2 == p^2 - p - 1` with `max_rel_err < 1e-11` (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any Weil bound violation or Parseval relative error `>= 1e-11` `[pcc:unverified]`.

- **P3 (Panel 3A — Exhaustive Bombieri–Weil Square-Root Cancellation Wall on Prime-Order `E(F_p)`):** Across all `16` prime-order curves (`p in [101, 509]`):
  - `100.0%` of `S_x(a)` satisfy Bombieri–Weil `|S_x(a)| <= 3 * sqrt(p)` (`0` violations), with `mean |S_x|/sqrt(p) in [0.80, 1.35]` (vs `sqrt(p) in [10.05, 22.56]` on `F_p^+`) and `16/16` exact Parseval energy `sum_{a=1}^{p-1} |S_x(a)|^2 == (N - 1)(2p - N + 1)` (`max_rel_err < 1e-11`) `[pcc:unverified]`;
  - `100.0%` of `S_y(b)` satisfy `|S_y(b)| <= 4 * sqrt(p)` AND exact negation-involution vanishing `max |Im(S_y(b))| < 1e-11` on `16/16` curves `[pcc:unverified]`;
  - `100.0%` of all `4,096` 2D sums `S_{xy}(a, b)` satisfy `|S_{xy}(a, b)| <= 4 * sqrt(p)` (`0` violations, `mean |S_{xy}|/sqrt(p) in [0.80, 1.50]`) `[pcc:unverified]`;
  - `100.0%` of half-orbit partial sums `S_{N/2}(a)` obey Kohel–Shparlinski `O(sqrt(p) log p)` cancellation with `max |S_{N/2}(a)| / (sqrt(p) * ln p) < 2.0` (`0` coherent `O(p)` spikes) `[pcc:unverified]`.
  - *Falsification of obstruction / positive lead:* Any coherent `O(p)` resonance peak (`|S| > 4*sqrt(p)`) on full-curve sums `[pcc:unverified]`.

- **P4 (Panel 3B — Cold `E(F_p)` Consecutive-Step `(x(Q), y(Q), x(Q+G))` Phase Independence):** Across all `28` cold prime-order curves (`12..18b`, `28,000` cold targets, `336` feature-target tests across `6` phase features $\times$ `{LSB(k), MSB(k)}`), `0/28` cold curves leak (Bonferroni threshold `|Z| > 3.80`), grand mean `AUC` falls in `[0.495, 0.505]`, grand mean `MI_bc < 0.002` bits, and `max |Z| < 3.80` (expected `< 3.5`), with `0/28` cold character-phase solves (`[pcc:unverified]`).
  - *Falsification of obstruction / positive lead:* `>= 2` cold curves leaking at `|Z| > 4.0` or `>= 1` cold phase solve `[pcc:unverified]`.

- **P5 (Panel 4 — Head-to-Head ECDLP Scaling):** Across all `28` cold curves (`12..18b`), `W = 16` negation Pollard $\rho$ (`pollard_rho_w16_neg`) achieves `112/112` (`100.0%`) verified cold solves (`[k_rec]G == Q`) with `O(1)` working memory (`< 2 KiB`) and OLS `ops30` scaling slope in `[0.44, 0.56]`, decisively beating both `bw_dft_single_freq` (`0/28` solves, OLS `ops30` slope in `[0.96, 1.04]`) and `bw_orbit_char_scan` (`28/28` brute-force solves, OLS `ops30` slope in `[0.92, 1.08]`), while `fp_additive_fourier_peak` (`24/24` on `F_p^+`) and `cold_char_phase_probe` achieve `0/28` cold solves (`[pcc:unverified]`).

- **P6 (Panel 5 — Zero-Dependency Core Lean 4 Formalization):** `lean/WeilDeligneBombieriExpSumEcWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 150` public constructive theorems, `0 sorry`, and standard axioms `[propext, Quot.sound]` only, formally certifying negation-involution odd-sum vanishing, exact `x`-multiplicity `2`, Kloosterman & `S_x` Parseval identities, coherent-vs-square-root separation, `Omega(p)` sample-complexity lower bounds, and concrete `secp256k1` bias/sample margins (`>= 2^{253}` samples for `C = 2`, `+125..+126` bits worse than `2^{128}` Pollard $\rho$) (`[pcc:unverified]`).
