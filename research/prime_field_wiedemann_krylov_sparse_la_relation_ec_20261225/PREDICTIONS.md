# Pre-Registered Predictions (`PRIME-WIEDEMANN-KRYLOV-SPARSE-LA-VS-RELATION-BOTTLENECK-EC-20261225`)

All quantitative ranges, counts, ratios, slopes, and falsification thresholds below are frozen in Commit 1 prior to implementation and execution (`[pcc:unverified]`).

- **P1 (Panel 1 — Positive Control A: Sparse Wiedemann Krylov + BM vs Dense `O(B^3)` GE):**
  - Across all `24/24` (`100.0%`) singular weight-`4` `B x B` sparse systems (`B in {16, 32, 48, 64, 96, 128}`, `4` systems per `B`) over `60`-bit primes `N`, the live zero-dep Rust Wiedemann Krylov + Berlekamp–Massey solver recovers an exact nonzero nullvector satisfying `M * v_ker == 0 mod N` (`[pcc:unverified]`).
  - Wiedemann `fmuls` scales with OLS log-log slope in `[1.85, 2.15]` in `log2(B)` (`O(w * B^2)`) with `O(B)` working RAM, while exact dense Gaussian elimination scales with OLS slope in `[2.75, 3.15]` (`O(B^3)`) and `O(B^2)` RAM, so Wiedemann strictly beats dense GE at BOTH `B = 96` (`> 1.5x` fewer `fmuls`) and `B = 128` (`> 2.0x` fewer `fmuls` and `> 4x` less RAM) (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any failed nullvector check (`< 24/24`) or Wiedemann failing to beat dense GE at `B = 128` invalidates the sparse linear-algebra engine (`[pcc:unverified]`).

- **P2 (Panel 2 — Positive Control B: Live End-to-End Sub-Rho `F_p^*` Index Calculus Powered by Sparse Wiedemann):**
  - Across all `16/16` (`100.0%`) prime-order multiplicative subgroups of `F_p^*` (`14..22b`, `b in {14, 16, 18, 20, 22}` with `[3, 3, 3, 3, 4]` safe primes `p = 2q + 1`), live rational-reconstruction relation finding + live Sparse Wiedemann recovers `g^{k_rec} == h mod p` (`16/16`) alongside `64/64` verified `W = 16` `F_p^*` Pollard rho solves (`[pcc:unverified]`).
  - BOTH `wiedemann_fmuls` and `ic_total_mod_ops` (`rel_mulmods + wiedemann_fmuls`) exhibit sub-rho OLS log-log slope `< 0.38` vs `log2(q)` (strictly below `F_p^*` Pollard rho's `[0.45, 0.56]`), and beat matched `F_p^*` Pollard rho at `22b` (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any unverified `F_p^*` discrete log (`< 16/16`) or `ic_total_mod_ops` OLS slope `>= 0.42` invalidates the positive control (`[pcc:unverified]`).

- **P3 (Panel 3A — Exact Relation-Finding vs Linear-Algebra Bottleneck Separation on Cold `E(F_p)`):**
  - Across `28` cold prime-order `E(F_p)` curves (`12..18b`, `4` curves per bit-length), live Sparse Wiedemann LA at `m = 4, B = ceil(N^{1/5})` verifies `28/28` (`100.0%`) exact nullvectors with OLS slope `OLS_la` in `[0.32, 0.46]` (`< 0.50`, strictly sub-rho) (`[pcc:unverified]`).
  - Live cold `E(F_p)` relation finding exhibits OLS slope `>= 0.65` (`>> 0.50`) for `m = 3` at `B = ceil(N^{1/3})`, OLS slope `>= 0.65` (`>> 0.50`) for `m = 4` `2+2` MITM at `B = ceil(N^{1/3})`, and OLS slope in `[0.72, 0.88]` (`Omega(N^{4/5})`) for `m = 4` `2+2` MITM forced to `B = ceil(N^{1/5})` (`[pcc:unverified]`).
  - On `28/28` (`100.0%`) cold curves, BOTH `m = 3` and `m = 4` relation finding exceed BOTH Wiedemann LA (`> 10x` in `fmuls` at `18b`) AND matched `W = 16` negation Pollard rho (`> 5x` in EC ops at `18b`) (`[pcc:unverified]`).
  - *Falsification of barrier / positive lead:* If live cold `E(F_p)` `m = 3` or `m = 4` relation finding achieves OLS slope `< 0.50` or beats `W = 16` negation Pollard rho at `18b` (`[pcc:unverified]`).

- **P4 (Panel 3B & Panel 4 — Full-Rank Audit & E2E Head-to-Head Benchmarks):**
  - On all `16/16` (`100.0%`) small prime-order `E(F_p)` curves (`p in [101, 509]`), real `m = 3` relation matrices (`B = ceil(p^{1/3})`) achieve exact full rank `B - 1` (`0` rank collapse) and live Sparse Wiedemann recovers `100.0%` of exact factor-base discrete logs `[L_i]G == P_i` (`16/16` curves) (`[pcc:unverified]`).
  - On all `28` main-ladder curves (`12..18b`), all `112/112` (`100.0%`) cold `W = 16` negation Pollard rho solves verify `[k_rec]G == Q` with `O(1)` RAM and OLS slope in `[0.45, 0.56]`, strictly beating real cold `E(F_p)` `m = 3` and `m = 4` MITM + Wiedemann IC on `28/28` (`100.0%`) curves (`[pcc:unverified]`).

- **P5 (Panel 5 — Zero-Dependency Core Lean 4 Formalization):**
  - `lean/WiedemannKrylovSparseLaRelationBottleneckEcWall.lean` compiles under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 150` public constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only, certifying `wiedemann_nullvec_from_minpoly`, idealized `W^5 >= N^2` vs realistic `4 * (B^2 + N / B)^3 >= 27 * N^2`, general `(k, m - k)` MITM `W^{2k-1} >= N^k`, and `secp256k1` (`2^{106}` LA vs `> 2^{171}` MITM vs `2^{128}` rho) (`[pcc:unverified]`).
