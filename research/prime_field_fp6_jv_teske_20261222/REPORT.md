# REPORT — FP6-JV-WALK-AND-TESKE-20261222

## Standing & Scope

Public synthetic toy experiment over odd primes `p in {7, 11, 13, 17}` only. Every empirical number and claim below is tagged `[pcc:unverified]`. Zero `PCC-*` IDs are minted. No operational target or cryptographic break is claimed or implied.

## Headline Verdict

**Pre-registered falsifier: TRIGGERED** (`teske_cost_triggered = true`: pooled mean `walk_fpm / sieve_fpm = 17.35% > 10%`), while the distance-based Teske criterion remained below threshold pooled (`7.78% < 10%`) and the cold JV pipeline did **not** beat `cyclefree_pollard_rho` at `p >= 11` (`27.56x` slower at `p = 11`, `33.77x` slower at `p = 13`) `[pcc:unverified]`.

- **Exact blind DLP recovery:** `27/27` instances verified (`18/18` main `d_walk >= 1`, `3/3` planted `d_walk = 0`, `6/6` A/A replicates; `all_verified = true`) `[pcc:unverified]`.
- **Random ordinary weak-class rarity:** `5/500 (1.00%)` at `p = 7`, `1/400 (0.25%)` at `p = 11`, `0/300 (0.00%)` at `p = 13`, `0/200 (0.00%)` at `p = 17` `[pcc:unverified]`.
- **Teske distance signal (`d_walk > 4`):** pooled `144 / 1,850 (7.78%)` (`< 10%`, `false`); note `p = 13` individually reached `48 / 429 (11.19%)` (`> 10%`) `[pcc:unverified]`.
- **Teske cost signal (`walk_fpm / sieve_fpm > 0.10`):** pooled mean `0.173504 (17.35%)` (`true`), driven by `p = 7` (`36.8%`), while `p = 11` (`7.5%`) and `p = 13` (`7.8%`) dropped below `10%` as the sieve grew faster than the public `2`-isogeny walk (`d = 3` at `p = 13` sat at `10.14%–10.55%`) `[pcc:unverified]`.
- **JV vs `cyclefree_pollard_rho` (`p >= 11`):** `jv_beats_rho_pge11 = false` (`11.80x` at `p = 7`, `27.56x` at `p = 11`, `33.77x` at `p = 13` slower in total cold `F_p` `FPM`) `[pcc:unverified]`.

## Part A — Weak-Class & Walk-Distance Census (`p in {7, 11, 13, 17}`)

| `p` | Random weak hits | Weak roots | Component vertices | Full-`2`-torsion vertices | `d_walk` `[min, med, p95, max]` | `d_walk > 4` | Mean `walk_fpm` (`d >= 1`) |
| ---: | ---: | ---: | ---: | ---: | :---: | ---: | ---: |
| `7` | `5/500 (1.00%)` | `23` | `640` | `297` | `[0, 2, 4, 4]` | `0 (0.00%)` | `229,076.77` |
| `11` | `1/400 (0.25%)` | `32` | `1,177` | `559` | `[0, 3, 5, 5]` | `48 (8.59%)` | `320,293.50` |
| `13` | `0/300 (0.00%)` | `32` | `922` | `429` | `[0, 2, 5, 5]` | `48 (11.19%)` | `393,845.15` |
| `17` | `0/200 (0.00%)` | `24` | `1,178` | `565` | `[0, 3, 5, 5]` | `48 (8.50%)` | `594,147.67` |

All rows above are from `data/census.json` `[pcc:unverified]`.

## Part B — Cold JV Sieve + LA vs `cyclefree_pollard_rho` (`d_walk >= 1`)

| `p` | `r` (bits) | `n` | Mean `walk_fpm` | Mean `sieve_fpm` | Mean `la_fpm` | Mean `jv_total_fpm` | Mean `rho_fpm` | `JV / Rho` |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `7` | `601 (10b)` | `6` | `209,066.67` | `568,030.67` | `1,793.50` | `778,890.83` | `65,999.83` | `11.80x` |
| `11` | `523 (10b)` | `6` | `131,680.00` | `1,759,817.00` | `1,965.67` | `1,893,462.67` | `68,691.00` | `27.56x` |
| `13` | `6,661 (13b)` | `6` | `370,546.00` | `4,744,582.67` | `4,112.17` | `5,119,240.83` | `151,572.83` | `33.77x` |

All rows above are from `data/summary.json` and `data/bench.json` `[pcc:unverified]`.

### Controls

- **Planted weak-curve positive control (`d_walk = 0`):** `walk_fpm = 221` (`p = 7`), `222` (`p = 11`), `295` (`p = 13`) with `3/3` exact blind recovery `[pcc:unverified]`.
- **A/A replicate controls (`d_walk = 1`, two independent seeds per prime):** `jv_total_fpm` agreement `686,904` vs `690,224` (`0.48%` diff, `p = 7`), `1,872,586` vs `1,860,916` (`0.62%` diff, `p = 11`), and `5,155,362` vs `4,986,859` (`3.32%` diff, `p = 13`); `6/6` exact blind recovery `[pcc:unverified]`.

## Interpretation & Limits

1. **Public `2`-isogeny walk cost (`LEAD-TRF-teske-trapdoor-fp6-weak-class`):** Charging exact `Phi_2` root-finding + Vélu `2`-isogeny chain construction + pushing `(G, Q)` is non-trivial at small field sizes (`36.8%` of sieve cost at `p = 7`, `10.14%–10.55%` at `d = 3, p = 13`), triggering the pre-registered `> 10%` pooled cost falsifier `[pcc:unverified]`. However, because `walk_fpm` scales slowly with `p` while `sieve_fpm` grows rapidly, the fraction falls from `36.8%` (`p = 7`) to `7.5%–7.8%` (`p = 11, 13`). The pooled fraction of full-`2`-torsion vertices beyond `d_walk = 4` is `7.78%` (`11.19%` at `p = 13`, capped at `d_max = 5` under BFS cap `256`).
2. **Cold JV pipeline vs `cyclefree_pollard_rho` (`LEAD-TRF-jv-sieve-fp6-weak-class`):** Our cold `2`-sum relation collector with `2`-core `col_G`-pivot linear algebra does not capture the asymptotic genus-3 cover exponent and is `27.56x–33.77x` slower than matched `cyclefree_pollard_rho` at `p >= 11` `[pcc:unverified]`.
3. **Subfield trace-zero subgroup limit:** Curves with `j(E_w) in F_{p^2}` have cardinality `N_6 = N_2 * Q_3` where `Q_3 ~ p^4`, so the largest prime trace-zero subgroup at `p in {7, 11, 13}` is `10..13` bits on the selected non-weak-neighbor components (smaller than a generic `F_{p^6}` curve's `17..22`-bit order) `[pcc:unverified]`.

## Reproducibility & Formal Verification

- **Native Rust (`native/`):** Zero dependencies, `#![forbid(unsafe_code)]`, `cargo test --release` (`3/3` passed) and `cargo clippy --all-targets -- -D warnings` (`0` warnings) `[pcc:unverified]`.
- **Core Lean 4 (`lean/Fp6JvWalk.lean`):** `leanprover/lean4:v4.34.1`, zero dependencies, `0 sorry`, standard axioms only (`propext`, `Quot.sound`) proving `bfs_dist_le_walk_len`, `bfs_exact_shortest_walk`, `gcd_pow_two_odd`, `coprime_pow2_ker_trivial`, `dlp_preserved_under_isogeny`, and `la_col_g_pivot_sound` `[pcc:unverified]`.
- **Figures & data:** [REPORT.svg](REPORT.svg), [REPORT.pdf](REPORT.pdf), `data/census.json`, `data/bench.json`, `data/results.csv`, `data/summary.json`.
