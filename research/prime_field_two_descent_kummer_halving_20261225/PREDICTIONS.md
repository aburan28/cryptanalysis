# Pre-Registered Predictions (`PRIME-TWO-DESCENT-KUMMER-HALVING-TREE-20261225`)

All thresholds and expected ranges below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Live Positive Control A — Even-Order `2^e | #E(F_p)` Kummer Map & `2^e`-Sylow Halving Pohlig--Hellman):**
  - Across `18` cyclic even-order curves (`e in {1..6}`, `12..20b`, `E(F_p)[2] = {O, (e_1, 0)}`), `delta(P + Q) == delta(P) * delta(Q)` holds on `3,600 / 3,600` (`100.0%`) pairs, `O(1)` `LSB(k)` extraction succeeds on `9,000 / 9,000` (`100.0%`) targets with exact `MI = 1.000000` bit and `AUC = 1.000000`, and `1,800` halving queries split into `0` halves when `delta(P) = -1` and exactly `2` halves when `delta(P) = +1` (with `0` vs `4` halves on the `2` full-`2`-torsion controls) `[pcc:unverified]`.
  - Live `2^e`-Sylow halving Pohlig--Hellman recovers `72 / 72` (`100.0%`) exact `k mod 2^e` in `O(e)` steps and `72 / 72` full verified scalars `[k_rec]G == Q`, beating matched `<-1>`-rho on `group_ops` by `~2^{e/2}x` (mean speedup `>= 5.0x` at `e = 6` and monotonically increasing with `e`) `[pcc:unverified]`.
  - *Instrument failure threshold:* Any failed homomorphism check, `< 100%` `LSB(k)` accuracy, or `< 72/72` verified `2^e`-Sylow solves `[pcc:unverified]`.

- **P2 (Live Positive Control B — Exact Char-0 `2`-Descent Quartic `C_d` Height Compression on `E(Q)`):**
  - Across `12` explicit rational curves `E/Q: y^2 = x(x^2 + A x + B)` with nontrivial coprime `(U, V)` on `C_d: w^2 = d u^4 + A u^2 + B/d`, `12/12` (`100.0%`) satisfy exact `BigInt` identities `pi_d(u, w) in E(Q)`, `phi(pi_d(u, w)) in E'(Q)`, and `[2]pi_d(u, w) in E(Q)`, achieving mean height compression `h(x(P))/h(u) in [1.7, 2.6]` (`~2x`) and `h(X(phi(P)))/h(u) in [3.2, 4.8]` (`~4x`, and `h(x([2]P))/h(x(P)) in [3.2, 4.8]`), whereas modular reduction across `12` good-reduction primes (`16..20b`) collapses modular bit-length ratio to `[0.90, 1.10]` (`~1.00x`) `[pcc:unverified]`.
  - *Instrument failure threshold:* Any failed exact rational curve identity or mean `h(X(phi(P)))/h(u) < 2.5` `[pcc:unverified]`.

- **P3 (Core Cold Prime-Field `E(F_p)` Irreducibility & Exact Algebraic Point-Halving Oracle):**
  - On all `36 / 36` (`100.0%`) prime-order curves (`12..20b`), `x^3 + A x + B` has `0` roots in `F_p` (`E(F_p)[2] = {O}`, `E(F_p)/2E(F_p) = {0}`) `[pcc:unverified]`.
  - The coordinate-only Cantor--Zassenhaus halving quartic solver `half(P)` (with zero knowledge of `N` or `k`) achieves `10,800 / 10,800` (`100.0%`) exact `[2]half(P) == P`, `10,800 / 10,800` unique `1` `F_p`-rational halving point, and `0 / 10,800` roots of the remaining cubic factor `[pcc:unverified]`.
  - *Falsification / invalidation:* Any prime-order curve with rational `2`-torsion or any halving query with `!= 1` rational half or `[2]half(P) != P` `[pcc:unverified]`.

- **P4 (Multi-Step Halving Chain Statistical Leakage Audit, `j = 1..16`, `18,000` Cold Targets):**
  - Across `18,000` cold targets (`36` curves x `500` targets, `288,000` verified iterated halvings), all `6` observables (`x_q1_parity`, `legendre_x_q1`, `y_q1_half_range`, `rem_cubic_root_count`, `quartic_disc_leg`, `chain_parity_8`) tested against `LSB(k)`, `k mod 4`, `k mod 8`, and `MSB(k)` satisfy:
    - Miller--Madow bias-corrected `MI_bc < 0.002` bits (`0.0000` bits to `3` decimal places on binary channels; identically `0.000000` on constant algebraic invariants `rem_cubic_root_count` and `quartic_disc_leg`),
    - Binary `AUC in [0.49, 0.51]`,
    - Pooled `max |Z| < 2.5` (expected `< 2.0` on primary binary channels) `[pcc:unverified]`.
  - *Falsification of null / positive lead:* Any observable achieving `MI_bc >= 0.01` bits or `|AUC - 0.50| >= 0.02` with `|Z| >= 4.0` against `LSB(k)`, `k mod 4`, `k mod 8`, or `MSB(k)` `[pcc:unverified]`.

- **P5 (End-to-End Live ECDLP Benchmarks, `12b..18b`, `336` Verified Solves):**
  - All `192/192` prime-order solves (`64` each for `neg_rho_w16`, `halving_step_rho`, `halving_chain_bsgs`) and `144/144` even-order control solves verify `[k_rec]G == Q` (`336/336 = 100.0%`) `[pcc:unverified]`.
  - All three prime-order arms scale as `Omega(sqrt(N))` with OLS `alpha_gops in [0.42, 0.58]`, while `halving_step_rho` incurs **`15x..80x` higher `fmul`** (and strictly slower wall-clock `ns`) than matched `neg_rho_w16` due to degree-4 Cantor--Zassenhaus factorization per halving, and `halving_chain_bsgs` requires both `O(sqrt(N))` RAM and `15x..80x` higher `fmul` than `neg_rho_w16` `[pcc:unverified]`.
  - *Falsification of null / positive lead:* Either `halving_step_rho` or `halving_chain_bsgs` achieving OLS `alpha_gops < 0.42` or beating `neg_rho_w16` on `fmul` or wall-clock `ns` at `16..18b` `[pcc:unverified]`.

- **P6 (Core Lean 4 Formalization):**
  - `lean/PrimeTwoDescentKummerHalving.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 80` constructive theorems, `0 sorry`, zero external dependencies, and standard axioms only `[pcc:unverified]`.
