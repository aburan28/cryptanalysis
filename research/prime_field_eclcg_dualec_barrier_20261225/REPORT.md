# Wave 55B Report: `EC-LCG` Lattice State-Recovery vs Translation-Invariant ECDLP & `Dual_EC_DRBG` Trapdoor Equivalence Audit (`PRIME-ECLCG-DUALEC-BARRIER-20261225`)

- **Study ID:** `PRIME-ECLCG-DUALEC-BARRIER-20261225` (`EXP-ECDB-001`)
- **Branch:** `research/prime-eclcg-dualec-barrier-20261225` (base commit `90d8b167a9`)
- **Benchrec Record:** [20261225T2016Z-prime-eclcg-dualec-barrier.json](file:///home/adamburan/work/wt-prime-eclcg-dualec-barrier-20261225/benchmarks/records/20261225T2016Z-prime-eclcg-dualec-barrier.json) (`commit_dirty: false`, wall time `7.307 s` `[pcc:unverified]`)
- **Raw Data:** [results.json](file:///home/adamburan/work/wt-prime-eclcg-dualec-barrier-20261225/benchmarks/20261225-prime-eclcg-dualec-barrier/results.json)
- **Visuals:** [REPORT.svg](file:///home/adamburan/work/wt-prime-eclcg-dualec-barrier-20261225/research/prime_field_eclcg_dualec_barrier_20261225/REPORT.svg) | [REPORT.pdf](file:///home/adamburan/work/wt-prime-eclcg-dualec-barrier-20261225/research/prime_field_eclcg_dualec_barrier_20261225/REPORT.pdf)
- **Lean 4 Formalization:** [EcLcgDualEcBarrier.lean](file:///home/adamburan/work/wt-prime-eclcg-dualec-barrier-20261225/research/prime_field_eclcg_dualec_barrier_20261225/lean/EcLcgDualEcBarrier.lean) (`63` theorems, `leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only `[pcc:unverified]`)
- **Otto Verification:** [otto_lab/ledger.jsonl](file:///home/adamburan/work/wt-prime-eclcg-dualec-barrier-20261225/research/prime_field_eclcg_dualec_barrier_20261225/otto_lab/ledger.jsonl) (`otto audit --reverify` exit `0`, V0-certificate `accept` `[pcc:unverified]`)
- **Hygiene:** Zero `PCC-*` claims minted; every empirical count, ratio, exponent, or finding is tagged `[pcc:unverified]`.

---

## 1. Executive Summary

Both classical elliptic-curve PRNG breaks — (1) Hess–Shparlinski / Riemann–Roch `EC-LCG` LLL state recovery on truncated $x$-coordinates and (2) the `Dual_EC_DRBG` $[e^{-1} \bmod N]$ backdoor — reproduce at **`100.0%` positive-control fidelity**, yet yield **clean, decisive negative results** for coordinate-only prime-order $E(\mathbb{F}_p)$ ECDLP `[pcc:unverified]`:

1. **Panel 1A (Live `EC-LCG` LLL Positive Control — `24` curves `20..32b`, `72` instances `[pcc:unverified]`):**
   - Because all `15` multilinear monomials of degree $\le 3$ in $(x_0, x_1, x_2, x_3)$ lie in the `8`-dimensional Riemann–Roch space $\mathcal{L}(2\mathcal{O} + 2(-G) + 2(-2G) + 2(-3G))$, public $(E, G)$ trajectories uniquely determine `7` universal multilinear identities modulo $p$ (`rr_nullity = 7` on `24/24` curves, `72/72` exact $S_3$ identities `[pcc:unverified]`).
   - Feeding only truncated MSBs $\tilde{x}_i$ into the exact `15 x 15` weighted `i128` kernel LLL lattice achieves **`24/24` (`100.0%`) exact LSB and exact point $P_0 = (x_0, y_0)$ recovery at $\ell = 2$** (`mean ||v_0||/||v_1|| = 0.0022`) and **`24/24` (`100.0%`) exact recovery at $\ell = 4$** (`mean ||v_0||/||v_1|| = 0.0353`), with the exact Minkowski phase transition $\ell = b/4 + 1$ observed at $\ell = 6$ (`21/24` overall: failing only on `3` curves at `20..21b` and recovering `19/19` across `22..32b`, `10/10` at `>= 27b` `[pcc:unverified]`).

2. **Panel 1B (ECDLP Translation-Invariance & Full-Coordinate Trajectory LLL Audit — `32` curves `14..22b`, `2048` targets `[pcc:unverified]`):**
   - Across `m in {4, 8, 12}`, both the simultaneous-Diophantine trajectory lattice $\Lambda_{\text{traj}}(Q, m)$ and the $S_3$ consecutive-difference lattice $\Lambda_{\text{diff}}(Q, m)$ are statistically indistinguishable from `random_fp_vector_null` (`max |Z_pooled| = 0.664 << 2.5`; all geometric-mean norm ratios inside `[0.9881, 0.9973]` `[pcc:unverified]`).
   - On `256/256` (`100.0%`) shifted pairs $(Q, Q + [\Delta]G)$, the `EC-LCG` Riemann–Roch recurrence ideal is identically invariant — yielding **`0.000000` exact algebraic bits** of mutual information with $k = \log_G(Q)$ — and empirical Miller–Madow bias-corrected MI across `2048` targets stays at the finite-sample zero floor (`<= 0.002958` bits, `3/6` cells identically `0.000000` bits, all permutation-null `|Z| <= 2.18 < 2.5` `[pcc:unverified]`).

3. **Panel 2 (Live `Dual_EC_DRBG` Trapdoor Control vs Trapdoor-Free Audit — `24` curves `14..22b` `[pcc:unverified]`):**
   - **Positive Control (`e = log_P(Q)` known):** Exploiting exact $\pm y$ sign-invariance $x([d](-R)) = x([d]R)$, the $[e^{-1} \bmod N]$ trapdoor achieves **`96/96` (`100.0%`) exact internal state $s_2$ recovery and exact next-output $r_4$ prediction** across `t in {0, 2, 4, 6}` using strictly `<= 2^t` trapdoor scalar multiplications on `96/96` runs (`mean = 1.00, 1.42, 3.54, 10.58` for `t = 0, 2, 4, 6` `[pcc:unverified]`).
   - **Trapdoor-Free Audit (`e` unknown):** `L = 64`-block streams (`t = 2`) match `random_stream_null` on bit-bias (`Z = +0.082`), lag-1 autocorrelation (`Z = -1.834`), and 6-bit collisions (`Z = +0.029`, `max |Z| = 1.834 < 2.5`); matched $W = 16$ cycle-free Pollard $\rho$ solves **`96/96` (`100.0%`, `0` restarts)** targets including **`24/24`** unknown Dual_EC backdoors `e = log_P(Q)` at `mean S_rho = 2.253` (`1.855` at `22b`); and live trapdoor-free state exhaustion on `14b` curves averages `3332.3` group ops (`~0.31 N`, `13.1x` slower than Pollard $\rho$ and `~2000x` slower than the `t = 2` trapdoor `[pcc:unverified]`).

4. **Panel 3 (Core Lean 4 Formalization):**
   - [EcLcgDualEcBarrier.lean](file:///home/adamburan/work/wt-prime-eclcg-dualec-barrier-20261225/research/prime_field_eclcg_dualec_barrier_20261225/lean/EcLcgDualEcBarrier.lean) compiles in `1.85 s` with zero external dependencies under `leanprover/lean4:v4.34.1`, establishing **`63` theorems** (`0 sorry`, `0 axiom`, `0 native_decide`, standard core axioms only `[pcc:unverified]`).

---

## 2. Pre-Registered Prediction Scorecard

| ID | Pre-Registered Prediction | Measured Outcome (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `EC-LCG` LLL recovers `24/24` at `l=2, 4`; phase transition at `l=6` (`>= 80%` for `>= 27b`) | `l=2`: `24/24`, `l=4`: `24/24`, `l=6`: `21/24` (`0/2` at `20b`, `1/2` at `21b`, `19/19` at `22..32b`, `10/10` at `>= 27b`) | **Supported `[pcc:unverified]`** |
| **P2** | Trajectory & `S_3`-diff LLL match `random_fp_vector_null` (`|Z| < 2.5`, geom ratio `[0.95, 1.05]`) | `max |Z| = 0.664`; all 6 geometric-mean ratios in `[0.9881, 0.9973]` across `m in {4, 8, 12}` | **Supported `[pcc:unverified]`** |
| **P3** | `100%` shift invariance (`0.000000` alg. bits) & empirical MM MI `<= 0.02` bits (`|Z| < 2.5`) | `256/256` exact shift invariance (`0.000000` alg. bits); `max_empirical_mi_mm = 0.002958` bits (`3/6` cells `0.000000`, `max perm |Z| = 2.18`) | **Supported `[pcc:unverified]`** |
| **P4** | Dual_EC trapdoor achieves `96/96` exact `s_2` & `r_4` in `<= 2^t` trapdoor scalar muls | `96/96` exact (`100.0%`), `96/96` strictly `<= 2^t` (`max = 1, 3, 7, 23` vs `1, 4, 16, 64`) | **Supported `[pcc:unverified]`** |
| **P5** | Trapdoor-free stream `|Z| < 2.5`; `96/96` Pollard $\rho$ (`S_rho in [1.2, 2.5]`); `14b` exhaustion `Theta(N)` | `max stream |Z| = 1.834`; `96/96` rho (`24/24` backdoors, `0` restarts, `S_rho = 2.253`); `14b` exhaustion `3/3` exact (`mean 3332.3` ops `~ 0.31 N`, `13.1x` > rho at `14b`, diverging as `sqrt(N)`) | **Supported `[pcc:unverified]`** |
| **P6** | Core Lean 4 builds `< 5 s` under `v4.34.1`, `>= 35` theorems, `0 sorry`, standard axioms only | `1.85 s` build, `63` theorems, `0 sorry`, standard core axioms only | **Supported `[pcc:unverified]`** |

---

## 3. Panel 1: Live `EC-LCG` LLL State Recovery vs ECDLP Translation Invariance

### 3.1 Part 1A — Positive Control (`24` Prime-Order Curves, `20..32b` `[pcc:unverified]`)

| LSBs Dropped $\ell$ | Exact $P_0$ Recovered | Exact LSBs Recovered | Failed Bit-Lengths | Mean LLL Gap $\|v_0\|/\|v_1\|$ (Recovered) | Theoretical Boundary $\ell < b/4 + 1$ |
|---:|---:|---:|---|---:|---|
| `2` | `24 / 24` (`100.0%`) | `24 / 24` (`100.0%`) | none | `0.0022` | Holds for all $b \ge 20$ (`2 < 6.0`) |
| `4` | `24 / 24` (`100.0%`) | `24 / 24` (`100.0%`) | none | `0.0353` | Holds for all $b \ge 20$ (`4 < 6.0`) |
| `6` | `21 / 24` (`87.5%`) | `21 / 24` (`87.5%`) | `20b, 20b, 21b` | `0.3562` | Crosses at $b = 20..21$; `19/19` for $b \ge 22$ |

### 3.2 Part 1B — Full-Coordinate Trajectory & $S_3$-Difference LLL + MI Audit (`32` Curves `14..22b`, `2048` Targets `[pcc:unverified]`)

| Window $m$ | Mean Traj $\|v_1\|/p^{1/m}$ | Mean Diff $\|v_1\|/p^{1/m}$ | Mean Null $\|v_1\|/p^{1/m}$ | Geom Ratio (Traj / Diff) | Pooled $Z$ (Traj / Diff) | MI `v0 mod 4` (MM / Perm $Z$) | MI Norm-Bin (MM / Perm $Z$) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `4` | `0.7007` | `0.6990` | `0.7026` | `0.9905` / `0.9881` | `-0.17` / `-0.32` | `0.0030 b` (`+2.18`) | `0.0000 b` (`-0.89`) |
| `8` | `0.8543` | `0.8553` | `0.8596` | `0.9930` / `0.9947` | `-0.66` / `-0.55` | `0.0000 b` (`-1.01`) | `0.0016 b` (`+1.25`) |
| `12` | `0.9914` | `0.9931` | `0.9938` | `0.9959` / `0.9973` | `-0.41` / `-0.12` | `0.0000 b` (`-1.13`) | `0.0005 b` (`+0.48`) |

*Why `EC-LCG` LLL cannot touch ECDLP:* Every rational identity among $x(P_0), x(P_0 + G), \dots, x(P_0 + [m]G)$ lives in the Riemann–Roch space of $E$ and depends solely on $(E, G)$ (`256/256` exact invariance under $P_0 \mapsto P_0 + [\Delta]G$, `0.000000` algebraic bits of MI `[pcc:unverified]`). Given truncated $\tilde{x}_i$, the lattice solves for the **missing coordinate bits** of $P_0$; once full coordinates of $Q = [k]G$ are already public ($\ell = 0$), the recurrence is satisfied identically for every $k \in \mathbb{Z}/N\mathbb{Z}$, leaving coordinate-only linear relations indistinguishable from uniform $\mathbb{F}_p^m$ vectors `[pcc:unverified]`.

---

## 4. Panel 2: Live `Dual_EC_DRBG` Trapdoor Control vs Trapdoor-Free Audit

### 4.1 Part 2A — Positive Control: Live `[e^{-1} mod N]` Trapdoor (`24` Curves, `14..22b` `[pcc:unverified]`)

| Top Bits Dropped $t$ | Prefix Cap $2^t$ | Exact `s_2` & `r_4` Recovered | Mean Trapdoor Scalar Muls | Max Trapdoor Scalar Muls | All $\le 2^t$ | Mean Total Muls (incl. verify) |
|---:|---:|---:|---:|---:|---:|---:|
| `0` | `1` | `24 / 24` (`100.0%`) | `1.00` | `1` | Yes | `6.00` |
| `2` | `4` | `24 / 24` (`100.0%`) | `1.42` | `3` | Yes | `7.25` |
| `4` | `16` | `24 / 24` (`100.0%`) | `3.54` | `7` | Yes | `13.62` |
| `6` | `64` | `24 / 24` (`100.0%`) | `10.58` | `23` | Yes | `34.83` |

### 4.2 Part 2B — Trapdoor-Free Stream Indistinguishability & Matched `W = 16` Pollard $\rho$ (`14..22b` `[pcc:unverified]`)

- **Output-Stream Pseudorandomness (`L = 64` blocks per curve, `t = 2`, `32` `random_stream_null` replicates/curve):**
  - Pooled Stouffer $Z$ across all `24` curves: bit-bias `Z = +0.082`, lag-1 autocorrelation `Z = -1.834`, 6-bit bucket collisions `Z = +0.029` (`max |Z| = 1.834 < 2.5` `[pcc:unverified]`).
- **Matched `W = 16` Cycle-Free Pollard $\rho$ (`96/96` checked, `24/24` backdoors `e = log_P(Q)` recovered, `0` restarts `[pcc:unverified]`):**

| Bits | Curves | Solves Checked | Backdoors `e` Checked | Mean Order $N$ | Mean Rho Ops | Mean $S_\rho = \text{ops}/\sqrt{N}$ | `14b` Live Exhaustion Ops (`t=2`) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 14b | 3 | 12/12 | 3/3 | 10,668 | 249.9 | 2.438 | `3,332.3` (`841, 6375, 2781`) |
| 15b | 3 | 12/12 | 3/3 | 24,900 | 339.5 | 2.158 | — |
| 16b | 3 | 12/12 | 3/3 | 42,956 | 436.3 | 2.128 | — |
| 17b | 3 | 12/12 | 3/3 | 109,098 | 658.8 | 1.996 | — |
| 18b | 3 | 12/12 | 3/3 | 177,365 | 812.7 | 1.926 | — |
| 19b | 3 | 12/12 | 3/3 | 307,349 | 1,490.2 | 2.686 | — |
| 20b | 3 | 12/12 | 3/3 | 969,716 | 2,386.1 | 2.413 | — |
| 21b | 2 | 8/8 | 2/2 | 1,438,658 | 2,996.0 | 2.497 | — |
| 22b | 1 | 4/4 | 1/1 | 4,097,299 | 3,754.0 | 1.855 | — |

---

## 5. Panel 3: Zero-Dependency Core Lean 4 Formalization (`63` Theorems, `0 sorry`)

File: [EcLcgDualEcBarrier.lean](file:///home/adamburan/work/wt-prime-eclcg-dualec-barrier-20261225/research/prime_field_eclcg_dualec_barrier_20261225/lean/EcLcgDualEcBarrier.lean) (`leanprover/lean4:v4.34.1`, zero external dependencies, `lake build` in `1.85 s`, `#print axioms` checked to standard core axioms `[propext, Classical.choice, Quot.sound]` only `[pcc:unverified]`):

- **Abelian Group & Scalar Multiplication Algebra:** `add_left_cancel`, `add_right_cancel`, `neg_add_distrib`, `smul_add_left`, `smul_add_right`, `smul_mul`, `smul_comm`, `smul_neg`, `smul_mod_order`, `smul_congr_mod_order`.
- **Exact `EC-LCG` Shift Equivariance & Translation Invariance:** `eclcg_step`, `eclcg_add_shift`, `eclcg_shift_equivariance`, `eclcg_shift_equivariance_comm`, `eclcg_dlog_shift`, `eclcg_difference_invariant`, `eclcg_universal_relation_translation_invariant` (0 axioms!), `shift_invariant_functional_constant` (0 axioms!), `shift_invariant_functional_equal_all_dlogs`, `eclcg_trajectory_differences_independent_of_seed`, `eclcg_any_step_determines_seed`.
- **Exact `Dual_EC_DRBG` Trapdoor Equivalence & Converse Uniqueness:** `dual_ec_trapdoor_inverse_base`, `dual_ec_trapdoor_recovery` (`[d]([s]Q) = [s]P` for all `s`), `dual_ec_trapdoor_xcoord_recovery`, `dual_ec_sign_invariance` (`x([d](-R)) = x([d]R)`), `dual_ec_trapdoor_predicts_next_state`, `dual_ec_trapdoor_predicts_next_output`, `dual_ec_converse_recover_pair`, `dual_ec_converse_unique_trapdoor` (a single nontrivial pair `([s]P, [s]Q)` with `gcd(s, N) = 1` uniquely fixes `e = log_P(Q) mod N`), `mod_inverse_unique`, `trunc_recompose`, `trunc_prefix_bound`, `trunc_prefix_uniqueness`.
- **Exact $\Omega(\sqrt{N})$ Birthday Barrier & Cost Separation:** `birthdayPairs_succ`, `two_mul_birthdayPairs`, `two_mul_birthdayPairs_le_sq`, `birthdayPairs_lt_half_N`, `birthday_requires_sqrt_queries`, `trapdoor_beats_rho_separation`, `rho_beats_state_exhaustion_separation`, `three_regime_cost_hierarchy` (`(2^t)^2 < 2^b < (2^(b-t))^2`), `truncation_product_conservation`.

---

## 6. Reproducibility & Verification Commands

```bash
export PATH=$HOME/.rustup/toolchains/1.98.0-x86_64-unknown-linux-gnu/bin:$HOME/.elan/bin:$HOME/.local/bin:$PATH
expspec validate research/prime_field_eclcg_dualec_barrier_20261225/EXP-ECDB-001.yaml
(cd research/prime_field_eclcg_dualec_barrier_20261225/native && cargo clippy --all-targets -- -D warnings && cargo test --release)
(cd research/prime_field_eclcg_dualec_barrier_20261225/lean && lake build)
/home/adamburan/work/otto/bin/otto --lab research/prime_field_eclcg_dualec_barrier_20261225/otto_lab audit --reverify
/home/adamburan/work/otto/bin/otto lint-prose research/prime_field_eclcg_dualec_barrier_20261225/{PROTOCOL,PREDICTIONS,REPORT}.md
python3 tools/prepush_research_gate.py --base 90d8b167a9
```
