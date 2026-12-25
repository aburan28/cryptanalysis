# Report: Kummer-Mobius Bases (`KUMMOB-20261220`)

- **Study ID:** `KUMMOB-20261220`
- **Branch:** `research/prime-kummer-mobius-20261220`
- **Origin:** Experiment `KUMMOB` (`research/prime_field_open_leads_registry_20261217/EXPERIMENTS/KUMMOB.md`), addressing draft `#2994` and open lead `#2827` (`prime_field_presentation_wall_20261214`).
- **Decision:** **Closure (no new advantage over single Kummer coset; neither falsifier fired)** `[pcc:unverified]`.
- **Standing:** Public synthetic toy curves only (`p in {12289, 786433, 5767169}`). Every empirical measurement carries `[pcc:unverified]`. Zero `PCC-*` identifiers are minted.

## 1. Headline Findings

1. **Part 1 (`msolve` 0.11.0 first-Gröbner-basis width and degree at `m = 2`, `|V| in {8, 16, 32}`):**
   - Across all `108` runs (`3` primes x `3` sizes x `6` arms x `2` planted targets, `0` censored, `0/108` bijection mismatches against exhaustive `V x V` ground truth, exact A/A replay `true`), the first-GB metrics are **100% invariant across all three primes and all four Mobius conjugates** `[pcc:unverified]`:
     - **Solving degree `D`:** Both `kummer-qrs` and `mobius-0..3` hold constant **`D = 6`** across `|V| = 8, 16, 32`, far below dense 2-variable `random-qrs` (`D = 11, 19, 35 = |V| + 3`) `[pcc:unverified]`.
     - **First-GB max columns (`first_gb_max_cols`):** Introducing the bilinear Mobius coupling `(c u_i + d) x_i = a u_i + b` adds 2 variables (`u_1, u_2`) and **widens** the first-GB F4 matrix by **`1.74x-2.52x`** relative to `kummer-qrs`: `320` vs `127` at `|V| = 8` (`2.52x`), `569` vs `281` at `|V| = 16` (`2.02x`), and `1046` vs `600` at `|V| = 32` (`1.74x`) `[pcc:unverified]`.
     - **Note on `random-qrs` column count:** Because `random-qrs` here uses the 2-variable univariate vanishing polynomials `P_V(x_1) = 0, P_V(x_2) = 0` (`2` variables vs `2t` for `kummer-qrs` and `2t + 2` for `mobius-0..3`), `random-qrs` has higher solving degree (`D = 11, 19, 35`) but fewer first-GB columns (`45, 93, 189`) at `m = 2` `[pcc:unverified]`. Thus **P1 is partially refuted on column width** (Mobius conjugation preserves `D = 6` but pays a `1.74x-2.52x` column-width overhead over `kummer-qrs` rather than staying within `+-10%`), and **Falsifier 1 does not fire** (`>= 25%` fewer columns than `kummer-qrs` at 3 sizes: `false`) `[pcc:unverified]`.

2. **Part 2 (MITM pair-table independent relation rank per `10^6` charged field multiplications):**
   - Across `160` runs (`p in {12289, 786433}`, `4N in {64, 128}`, `10` seeds per cell, `4` arms, `0` invalid elliptic-curve relations), the union of 4 disjoint Mobius conjugates (`four-conjugates`) yields **no structural gain** over a single Kummer coset (`single-coset`) of matched total size `4N` or over `random-matched` `[pcc:unverified]`:
     - `p = 12289, 4N = 64`: `four-conjugates` = `2046.7` vs `single-coset` = `2227.6` (`0.919x`), `four-conjugates-aa` = `2159.0` (`1.055x`), `random-matched` = `2004.0` `[pcc:unverified]`.
     - `p = 12289, 4N = 128`: `four-conjugates` = `2568.1` vs `single-coset` = `2680.3` (`0.958x`), `four-conjugates-aa` = `2554.7` (`0.995x`), `random-matched` = `2651.8` `[pcc:unverified]`.
     - `p = 786433, 4N = 64`: `four-conjugates` = `123.8` vs `single-coset` = `89.2` (`1.388x`, sparse-hit shot noise with mean rank `4.1` vs `3.0`; `four-conjugates-aa` = `93.1` (`0.753x`), `random-matched` = `123.7`) `[pcc:unverified]`.
     - `p = 786433, 4N = 128`: `four-conjugates` = `244.6` vs `single-coset` = `256.4` (`0.954x`), `four-conjugates-aa` = `275.9` (`1.128x`), `random-matched` = `255.9` `[pcc:unverified]`.
   - **P2 is supported** in all well-sampled cells (`0.919x-0.958x`, within `+-10%` of `single-coset`), and **Falsifier 2 does not fire** (`>= 2x` independent rank per charged op: `false`) `[pcc:unverified]`.

3. **Otto Harness (`research/prime_field_kummer_mobius_20261220/otto_lab`):**
   - Hypothesis (`four-conjugates` >= +25% over `single-coset` on `p = 12289, 4N = 64`, 10 seeds) judged **`refuted`** (`effect_ppm = -145115`, i.e., `-14.51%`, A/A negative control passed at `effect_ppm = -1203`, `-0.12%`); `otto audit` passed (`33` ledger entries, chain intact, every decision re-derived) `[pcc:unverified]`.

4. **Core Lean 4 Formalization (`lean/MobiusTower.lean`, `leanprover/lean4:v4.34.1`):**
   - Zero external dependencies, `0 sorry`, standard axioms only (`propext`, `Quot.sound`; Mobius bijectivity uses zero axioms). Proves `mobius_inv_left`, `mobius_inv_right`, `mobius_inj`, `sqChain_iff_pow_eq_one`, `conjugated_chain_iff_membership`, and `conjugated_chain_unique_witness` `[pcc:unverified]`.

![KUMMOB-20261220 First-GB Width and MITM Independent Rank per 10^6 Field Muls](REPORT.svg)

## 2. Part 1 Table: First-GB Width, Solving Degree, and Wall Time (`m = 2`)

Every cell averages 2 planted targets (`8` runs per `(p, |V|)` for `mobius-0..3`, `2` each for `kummer-qrs` and `random-qrs`). All `108` cells completed uncensored with `0` bijection mismatches `[pcc:unverified]`.

| `p` | `|V|` | `kummer` cols (D) | `mobius-0..3` cols (D) | `random` cols (D) | Mobius / Kummer | `kummer` ms | `mobius` ms | `random` ms |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 12289 | 8 | 127 (6) | 320 (6) | 45 (11) | 2.520x | 50.0 | 57.5 | 50.0 |
| 12289 | 16 | 281 (6) | 569 (6) | 93 (19) | 2.025x | 50.0 | 50.0 | 40.0 |
| 12289 | 32 | 600 (6) | 1046 (6) | 189 (35) | 1.743x | 50.0 | 51.2 | 50.0 |
| 786433 | 8 | 127 (6) | 320 (6) | 45 (11) | 2.520x | 40.0 | 47.5 | 45.0 |
| 786433 | 16 | 281 (6) | 569 (6) | 93 (19) | 2.025x | 50.0 | 45.0 | 40.0 |
| 786433 | 32 | 600 (6) | 1046 (6) | 189 (35) | 1.743x | 45.0 | 57.5 | 55.0 |
| 5767169 | 8 | 127 (6) | 320 (6) | 45 (11) | 2.520x | 60.0 | 42.5 | 40.0 |
| 5767169 | 16 | 281 (6) | 569 (6) | 93 (19) | 2.025x | 45.0 | 43.8 | 40.0 |
| 5767169 | 32 | 600 (6) | 1046 (6) | 189 (35) | 1.743x | 45.0 | 57.5 | 45.0 |

## 3. Part 2 Table: MITM Independent Relation Rank per `10^6` Charged Ops

Selected ordinary prime-order curves: `p = 12289, E: y^2 = x^3 + 3x + 9, #E = 12143`; `p = 786433, E: y^2 = x^3 + 3x + 28, #E = 785333`. Mean over `10` seeds per cell; `0` invalid relations across all `160` runs `[pcc:unverified]`.

| `p` | `4N` | `single-coset` rank/1e6 muls | `four-conj` rank/1e6 muls | `four-conj-aa` rank/1e6 muls | `random` rank/1e6 muls | 4-conj / 1-coset | A/A ratio | `single` mean rank | `four` mean rank |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 12289 | 64 | 2227.6 | 2046.7 | 2159.0 | 2004.0 | 0.919x | 1.055x | 22.9 | 18.6 |
| 12289 | 128 | 2680.3 | 2568.1 | 2554.7 | 2651.8 | 0.958x | 0.995x | 48.6 | 42.9 |
| 786433 | 64 | 89.2 | 123.8 | 93.1 | 123.7 | 1.388x | 0.753x | 3.0 | 4.1 |
| 786433 | 128 | 256.4 | 244.6 | 275.9 | 255.9 | 0.954x | 1.128x | 11.1 | 10.2 |

## 4. Controls, Limits, and Reproducibility

- **Controls:** `0/108` censored `msolve` cells, `0/108` bijection mismatches against exhaustive `V x V` ground truth, `gb_aa_exact_replay = true`, `0` invalid elliptic-curve relations across `160` MITM runs, Otto negative A/A control passed (`-0.12%`) `[pcc:unverified]`.
- **Limits:** Toy prime fields only (`p <= 5767169`); `msolve` internal field operations are not instrumented so wall times are shared-host upper bounds; `random-qrs` in Part 1 uses 2-variable vanishing polynomials rather than matched-variable auxiliary towers. No sub-rho ECDLP claim is made.
- **Reproduce:**
  ```sh
  export PATH=$HOME/.rustup/toolchains/1.98.0-x86_64-unknown-linux-gnu/bin:$PATH
  (cd research/prime_field_kummer_mobius_20261220/native && cargo test --release && cargo clippy --all-targets -- -D warnings && cargo build --release)
  (cd research/prime_field_kummer_mobius_20261220/lean && lake build && lean MobiusTower.lean)
  research/prime_field_kummer_mobius_20261220/native/target/release/kummob run \
    --out research/prime_field_kummer_mobius_20261220/results-summary.json \
    --svg research/prime_field_kummer_mobius_20261220/REPORT.svg
  /home/adamburan/work/otto/bin/otto --lab research/prime_field_kummer_mobius_20261220/otto_lab audit
  ```
