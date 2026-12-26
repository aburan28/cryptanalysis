# FROBENIUS-CHAIN-MOD-N-20261222

- **Lead:** `LEAD-ICE-subspace-frobenius-chain-mod-n`
- **Branch:** `research/prime-frob-chain-modn-20261222`
- **Verdict:** **FALSIFIED** (fails pre-registered falsifier against `flat_sym_poly`) `[pcc:unverified]`
- **Commits:** Commit 1 freeze `bd57c07a1f`, Commit 2 implement `c38c26772b`

## Executive Summary

We tested whether encoding factor-base membership (*"all roots of $N(X) = \prod_{i=1}^m (X - x_i)$ lie in $V$"*) via a degree-2 Frobenius/squaring chain modulo $N(X)$ (`frob_chain_mod_n`) reduces F4 matrix column width or growth slope compared with both eliminated symmetric remainder equations (`flat_sym_poly`) and an $x_i$-indexed squaring chain (`point_level_chain`). Across $p \in \{65537, 131713\}$ ($32 \mid p - 1$), $m \in \{2, 3\}$, $k \in \{3, 4, 5\}$ ($|V| = 2^k \in \{8, 16, 32\}$), and $10$ planted SAT + $10$ checked UNSAT targets per cell ($240$ instances, $720$ exact `msolve -v 2 -t 1` runs, $720/720$ exit `0`) `[pcc:unverified]`:

1. **Pre-registered falsifier: FAILED.** At $m = 3, k = 5$ pooled across both primes, `frob_chain_mod_n` uses `947.35` mean max F4 columns versus `144.00` for `flat_sym_poly` (`6.579x`, failing `< 0.50x`) and `15493.00` for `point_level_chain` (`0.061x`, passing `< 0.50x` and `32.8x` faster wall time) `[pcc:unverified]`.
2. **Growth slope in $\log_2(\text{max\_f4\_cols})$ vs $k$ at $m = 3$:** `frob_chain_mod_n = 2.4283`, `flat_sym_poly = 1.7403` (`-39.5%` reduction, failing `> 15%`), `point_level_chain = 2.7080` (`+10.3%` reduction, failing `> 15%`) `[pcc:unverified]`.
3. **Solving degree trade-off:** `frob_chain_mod_n` keeps $D_{\mathrm{wall}}$ much lower than `flat_sym_poly` (`7.00` vs `19.00` at $m = 3, k = 5$; `9.00` vs `31.00` at $m = 2, k = 5$), yet introduces $m(k - 2)$ auxiliary variables at $m = 3$, inflating F4 matrix width over the 2-variable post-elimination system of `flat_sym_poly` `[pcc:unverified]`.
4. **Squarefree-divisor obstruction:** `frob_chain_mod_n` and `flat_sym_poly` agree on `240/240` (`100%`) instances, while `point_level_chain` matches multiset ground truth on `240/240` (`100%`) instances `[pcc:unverified]`. All `13` differences (`694/720` raw multiset bijection across the `720` runs) occur on SAT targets whose only solutions in $V^m$ contain repeated roots ($x_i = x_j$). Because $X^{2^k} - c_V$ is separable in odd characteristic, $N(X) \mid (X^{2^k} - c_V)$ enforces both *"all roots in $V$"* and *"distinct roots"* `[pcc:unverified]`.

![Mean Max F4 Columns and D_wall](REPORT.svg)

## Pooled Benchmark Results

All values are means over `40` runs per row (`2` primes $\times$ (`10` SAT + `10` UNSAT) targets), total suite time `99.259 s` `[pcc:unverified]`.

| $m$ | $k$ | $|V|$ | Arm | Mean $D_{\mathrm{wall}}$ | Mean Max Cols | Mean Wall (ms) |
|---:|---:|---:|---|---:|---:|---:|
| 2 | 3 | 8 | `frob_chain_mod_n` | 5.075 `[pcc:unverified]` | 17.550 `[pcc:unverified]` | 36.012 `[pcc:unverified]` |
| 2 | 3 | 8 | `flat_sym_poly` | 7.000 `[pcc:unverified]` | 22.875 `[pcc:unverified]` | 34.875 `[pcc:unverified]` |
| 2 | 3 | 8 | `point_level_chain` | 5.850 `[pcc:unverified]` | 25.575 `[pcc:unverified]` | 34.938 `[pcc:unverified]` |
| 2 | 4 | 16 | `frob_chain_mod_n` | 7.450 `[pcc:unverified]` | 66.250 `[pcc:unverified]` | 35.510 `[pcc:unverified]` |
| 2 | 4 | 16 | `flat_sym_poly` | 15.000 `[pcc:unverified]` | 78.425 `[pcc:unverified]` | 36.378 `[pcc:unverified]` |
| 2 | 4 | 16 | `point_level_chain` | 5.975 `[pcc:unverified]` | 62.075 `[pcc:unverified]` | 34.708 `[pcc:unverified]` |
| 2 | 5 | 32 | `frob_chain_mod_n` | 9.000 `[pcc:unverified]` | 260.000 `[pcc:unverified]` | 35.361 `[pcc:unverified]` |
| 2 | 5 | 32 | `flat_sym_poly` | 31.000 `[pcc:unverified]` | 288.000 `[pcc:unverified]` | 35.529 `[pcc:unverified]` |
| 2 | 5 | 32 | `point_level_chain` | 6.000 `[pcc:unverified]` | 235.525 `[pcc:unverified]` | 36.658 `[pcc:unverified]` |
| 3 | 3 | 8 | `frob_chain_mod_n` | 6.100 `[pcc:unverified]` | 32.700 `[pcc:unverified]` | 35.385 `[pcc:unverified]` |
| 3 | 3 | 8 | `flat_sym_poly` | 5.100 `[pcc:unverified]` | 12.900 `[pcc:unverified]` | 34.831 `[pcc:unverified]` |
| 3 | 3 | 8 | `point_level_chain` | 7.000 `[pcc:unverified]` | 362.900 `[pcc:unverified]` | 44.184 `[pcc:unverified]` |
| 3 | 4 | 16 | `frob_chain_mod_n` | 7.000 `[pcc:unverified]` | 170.875 `[pcc:unverified]` | 37.401 `[pcc:unverified]` |
| 3 | 4 | 16 | `flat_sym_poly` | 10.000 `[pcc:unverified]` | 45.000 `[pcc:unverified]` | 34.245 `[pcc:unverified]` |
| 3 | 4 | 16 | `point_level_chain` | 7.000 `[pcc:unverified]` | 2797.500 `[pcc:unverified]` | 153.712 `[pcc:unverified]` |
| 3 | 5 | 32 | `frob_chain_mod_n` | 7.000 `[pcc:unverified]` | 947.350 `[pcc:unverified]` | 52.145 `[pcc:unverified]` |
| 3 | 5 | 32 | `flat_sym_poly` | 19.000 `[pcc:unverified]` | 144.000 `[pcc:unverified]` | 39.955 `[pcc:unverified]` |
| 3 | 5 | 32 | `point_level_chain` | 7.000 `[pcc:unverified]` | 15493.000 `[pcc:unverified]` | 1708.161 `[pcc:unverified]` |

## Falsifier Evaluation

| Criterion ($m = 3$, pooled) | `frob_chain_mod_n` vs `flat_sym_poly` | `frob_chain_mod_n` vs `point_level_chain` | Combined |
|---|---|---|---|
| $\log_2(\text{max\_f4\_cols})$ slope | `2.4283` vs `1.7403` (`-39.5%`) `[pcc:unverified]` | `2.4283` vs `2.7080` (`+10.3%`) `[pcc:unverified]` | Fail `[pcc:unverified]` |
| $k = 5$ max F4 cols ratio | `6.579x` (`947.35 / 144.00`) `[pcc:unverified]` | `0.061x` (`947.35 / 15493.00`) `[pcc:unverified]` | Fail vs `flat_sym_poly` `[pcc:unverified]` |
| Pass arm (`>15%` slope OR `<0.50x` cols) | `false` `[pcc:unverified]` | `true` `[pcc:unverified]` | **FALSIFIED** `[pcc:unverified]` |

## Prediction Check

- **P1 (exact bijection):** Partially confirmed; `point_level_chain` got `240/240` (`100%`), while `frob_chain_mod_n` and `flat_sym_poly` agreed on `240/240` (`100%`) and differed from multiset truth on `13` repeated-root-only targets (`694/720` total) due to separability of $X^{2^k} - c_V$ `[pcc:unverified]`.
- **P2 (vs `point_level_chain`):** Confirmed; `0.061x` max F4 columns and `32.8x` faster at $m = 3, k = 5$ `[pcc:unverified]`.
- **P3 ($D_{\mathrm{wall}}$ vs `flat_sym_poly`):** Confirmed; `D=7.00` vs `19.00` at $m = 3, k = 5$ and `D=9.00` vs `31.00` at $m = 2, k = 5$ `[pcc:unverified]`.
- **P4 (falsifier vs `flat_sym_poly`):** Confirmed; `frob_chain_mod_n` fails `< 0.50x` at $m = 3, k = 5$ (`6.579x`) `[pcc:unverified]`.
- **P5 / P6 (SAT/UNSAT & prime invariance):** Confirmed; both primes show the same arm ordering (`cells.csv`) `[pcc:unverified]`.

## Binary $\mathbb{F}_2$ Linear Subspace Probe

Exact `msolve -v 2 -t 1` probe over $\mathbb{F}_2$ with linearized polynomial $L_V(X) = X^{2^k} + X$ and target $e_1 = 1$ (`gf2_probe.csv`) `[pcc:unverified]`:

| $m$ | $k$ | `frob_chain_mod_n` | `flat_sym_poly` | `point_level_chain` |
|---:|---:|---|---|---|
| 2 | 3 | `D=3`, `12x16`, `28.689 ms` `[pcc:unverified]` | `D=7`, `19x21`, `34.862 ms` `[pcc:unverified]` | `D=2`, `5x8`, `39.139 ms` `[pcc:unverified]` |
| 2 | 4 | `D=3`, `16x23`, `24.660 ms` `[pcc:unverified]` | `D=15`, `51x54`, `24.079 ms` `[pcc:unverified]` | `D=2`, `5x8`, `39.784 ms` `[pcc:unverified]` |

Over $\mathbb{F}_2$, the Frobenius map is linear, so `point_level_chain` stays at `5x8` (`D=2`) while `frob_chain_mod_n` holds $D_{\mathrm{wall}} = 3$ vs $D_{\mathrm{wall}} = 15$ for `flat_sym_poly` `[pcc:unverified]`.

## Analytical Macaulay Comparison vs `chained_s3`

Exact variable/equation counts and binomial Macaulay column estimates $\binom{n + D_{\mathrm{reg}}}{D_{\mathrm{reg}}}$ across $m \in \{2, 3, 4\}$ and $k \in \{3, 4, 5\}$ are recorded in `macaulay_analytical.csv` `[pcc:unverified]`.

## Verification & Artifacts

- **Rust harness:** `native/` (zero-dep, `#![forbid(unsafe_code)]`, `cargo test --release` 6/6 pass, `cargo clippy --all-targets -- -D warnings` clean).
- **Lean 4 proof:** `lean/FrobChainModN.lean` (`leanprover/lean4:v4.34.1`, zero-dep, `0 sorry`, standard axioms only, proving `divides_iff_rem_eq_zero`, `frobChain_equiv_pow2`, `coset_chain_iff_divides`, `linearComb_equiv`, and concrete checks for $32 \mid (65537 - 1)$ and $32 \mid (131713 - 1)$).
- **Otto audit:** `otto_lab/` passes `/home/adamburan/work/otto/bin/otto audit --reverify` exit `0` (`3` entries, chain intact).
- **Data:** `cells.csv`, `results-summary.json`, `gf2_probe.csv`, `macaulay_analytical.csv`, `REPORT.svg`, `REPORT.pdf`.
- **Disk hygiene:** `native/target/` and `lean/.lake/` deleted before commit/PR.

## Limitations

- Single host, single-threaded `msolve -v 2 -t 1`, small toy primes $p \in \{65537, 131713\}$, target equation $e_1 - t = 0$ rather than full elliptic-curve Semaev $S_{m+1}$ summation equations `[pcc:unverified]`.
- At $m = 3$, `flat_sym_poly` substitutes $e_1 = t$ prior to remainder expansion to avoid huge symbolic strings in `e_1`; for `frob_chain_mod_n`, `msolve` eliminates the linear equation $e_1 - t$ during preprocessing `[pcc:unverified]`.
- `frob_chain_mod_n` wins decisively over `point_level_chain` at $m = 3$ and holds $D_{\mathrm{wall}}$ flat in $k$, so it remains useful as a symmetric quotient technique when $D_{\mathrm{wall}}$ (not variable count) is the bottleneck — it does **not** beat `flat_sym_poly` in F4 column width at $m = 3, k \in \{3, 4, 5\}$ `[pcc:unverified]`.
