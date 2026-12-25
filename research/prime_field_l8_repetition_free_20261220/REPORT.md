# Repetition-Free Smooth Set Density and MITM Decoder Cost (`L8-REP-FREE-20261220`)

## Executive summary

We executed Experiment **L8** on ordinary non-special prime-order curves `E: y^2 = x^3 + 3x + b` over `F_p` (`p in {100003, 131071, 199999}`, `r = #E(F_p)` prime, `r != p`, `j(E) != 0, 1728`) to compare the repetition-free smooth set `S_m` (distinct factor-base indices) against the repetition-allowed smooth set `S_m^rep` (non-cancelling repeated indices allowed) at `m = 3` (`B = round(r^{1/3})`) and `m = 4` (`B = round(r^{1/4})`) `[pcc:unverified]`. Across all 6 `(p, m)` cells (`10` seeds and `100` random targets per seed = `6,000` paired target evaluations per arm), **the falsifier did not fire** (`min_cost_ratio = 1.010120`, far above the `0.50` `>= 2x` speedup threshold), **P2 is confirmed on 6/6 cells**, **P3 controls pass with `0` errors**, **Otto `audit` passes (`outcome = refuted` on the `>= 2x` speedup hypothesis)**, and **`lean/RepetitionFree.lean` verifies the exact `O(m^2 B^{m-1})` counting bounds with `0 sorry`** `[pcc:unverified]`.

- **Charged MITM decoder cost ratio (P2 confirmed 6/6):** Total charged `group_ops` ratio `T_D(S_m) / T_D(S_m^rep)` lies in **`[1.0101, 1.0113]`** at `m = 3` and **`[1.0501, 1.0882]`** at `m = 4` — cleanly inside `[0.90, 1.10]` on all 6 cells `[pcc:unverified]`. Identical patterns hold for `field_muls` (`[1.0028, 1.0876]`) and `field_invs` (`[1.0101, 1.0882]`) `[pcc:unverified]`. Enforcing distinct summands makes MITM decoding **1.0%–8.8% more expensive** (never cheaper), because slightly smaller smooth sets cause more targets to exhaust the full probe loop rather than early-exiting on a match `[pcc:unverified]`.
- **Exact smooth-set density ratio and doubling quotient (P1 confirmed at `m = 3`, finite-`B` miss at `m = 4`):** At `m = 3` (`B = 46, 51, 58`), `|S_3| / |S_3^rep|` is **`0.9670, 0.9713, 0.9737`** (all 3/3 inside `[0.95, 1.00]`; exclusive doubling quotient `2.63%–3.30%`) `[pcc:unverified]`. At `m = 4` (`B = 18, 19, 21`), `|S_4| / |S_4^rep|` is **`0.7641, 0.7749, 0.7946`** (exclusive doubling quotient `20.54%–23.59%`), below the preregistered `[0.85, 1.00]` band and rising monotonically with `B` `[pcc:unverified]`. Exact signed-tuple combinatorics explains the finite-`B` gap cleanly: the repeated-tuple share scales as `6 / B` (`6 / 18 = 0.333`, matching the `6 B^3` Lean bound), giving exact tuple ratios `0.6953, 0.7093, 0.7352` which Poisson occupancy softens to `0.7641, 0.7749, 0.7946` `[pcc:unverified]`.
- **Closure verdict:** Dropping or enforcing the distinct-summand constraint yields no algorithmic decoding advantage (`S_m` is strictly slightly slower to decode by `1.0%–8.8%` and loses `2.6%–23.6%` smooth-set density at toy `B`), closing L8 with no open breakthrough lead `[pcc:unverified]`.

![Exact density ratio and charged MITM decoder cost ratio across all 6 (p, m) cells](REPORT.svg)

## Exact smooth-set density and doubling quotient

| `p` | Curve (`b`, `r`, `j`) | `m` | `B` | Mean `|S_m|` | Mean `|S_m^rep|` | `delta_free` | `delta_rep` | Density ratio | Excl. doubling `q_excl` | Total dbl share `q_dbl` | P1 verdict |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 100003 | `b=13, r=100519, j=56111` | 3 | 46 | 70,299.0 | 72,697.1 | 0.6994 | 0.7232 | `0.9670` | `0.0330` | `0.1107` | In band `[0.95, 1.00]` `[pcc:unverified]` |
| 131071 | `b=2, r=131321, j=864` | 3 | 51 | 94,317.2 | 97,099.8 | 0.7182 | 0.7394 | `0.9713` | `0.0287` | `0.1023` | In band `[0.95, 1.00]` `[pcc:unverified]` |
| 199999 | `b=11, r=199621, j=59255` | 3 | 58 | 141,617.5 | 145,434.9 | 0.7094 | 0.7286 | `0.9737` | `0.0263` | `0.0887` | In band `[0.95, 1.00]` `[pcc:unverified]` |
| 100003 | `b=13, r=100519, j=56111` | 4 | 18 | 39,006.6 | 51,047.8 | 0.3881 | 0.5078 | `0.7641` | `0.2359` | `0.3798` | Missed `[0.85, 1.00]` (`6/B` gap) |
| 131071 | `b=2, r=131321, j=864` | 4 | 19 | 49,662.9 | 64,094.1 | 0.3782 | 0.4881 | `0.7749` | `0.2251` | `0.3601` | Missed `[0.85, 1.00]` (`6/B` gap) |
| 199999 | `b=11, r=199621, j=59255` | 4 | 21 | 75,539.4 | 95,060.6 | 0.3784 | 0.4762 | `0.7946` | `0.2054` | `0.3339` | Missed `[0.85, 1.00]` (`6/B` gap) |

All counts are exact exhaustive enumerations averaged over `10` frozen seeds per cell from `results-summary.json` (total runtime `1.286 s`) `[pcc:unverified]`. Including trivial self-cancellations `P_i - P_i = O` (`S_m^rep_with_cancel`) increases `|S_m^rep|` by `< 0.04%` at `m = 3` and `< 0.7%` at `m = 4` `[pcc:unverified]`.

## Charged MITM decoder cost on identical targets

| `p` | `m` | `B` | Decoded (`S_m / S_m^rep`) | `group_ops` (`S_m / S_m^rep`) | Total ratio | Online ratio | Build ratio | `field_muls` ratio | `field_invs` ratio | A/A ratio | P2 verdict |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 100003 | 3 | 46 | `663 / 686` | `84,641 / 83,793` | `1.0101` | `1.0426` | `0.9783` | `1.0028` | `1.0101` | `0.9658` | In band `[pcc:unverified]` |
| 131071 | 3 | 51 | `730 / 753` | `92,892 / 91,867` | `1.0112` | `1.0513` | `0.9804` | `1.0037` | `1.0112` | `1.0287` | In band `[pcc:unverified]` |
| 199999 | 3 | 58 | `697 / 724` | `116,523 / 115,220` | `1.0113` | `1.0514` | `0.9828` | `1.0046` | `1.0113` | `1.0080` | In band `[pcc:unverified]` |
| 100003 | 4 | 18 | `373 / 510` | `457,662 / 420,564` | `1.0882` | `1.0905` | `0.9444` | `1.0876` | `1.0882` | `1.0182` | In band `[pcc:unverified]` |
| 131071 | 4 | 19 | `391 / 489` | `501,108 / 477,196` | `1.0501` | `1.0517` | `0.9474` | `1.0496` | `1.0501` | `0.9887` | In band `[pcc:unverified]` |
| 199999 | 4 | 21 | `390 / 489` | `608,877 / 578,630` | `1.0523` | `1.0538` | `0.9524` | `1.0518` | `1.0523` | `1.0160` | In band `[pcc:unverified]` |

Every cell sums over `10` seeds x `100` random non-identity targets (`1,000` paired targets per cell) in the same standalone Rust binary (`#![forbid(unsafe_code)]`, zero external crates) `[pcc:unverified]`.

## Controls, Otto harness audit, and Lean 4 formalization

- **Controls (`P3` pass):** `0` invalid decoded relations, `0` MITM-vs-exhaustive smoothness mismatches across all `12,000` paired target evaluations, disjoint A/A ratios in `[0.9658, 1.0287]` (all inside `[0.95, 1.05]`), and byte-identical deterministic replay (`diff -u` empty) `[pcc:unverified]`. `cargo test --release` (`3/3` tests) and `cargo clippy --all-targets -- -D warnings` pass with `0` warnings `[pcc:unverified]`.
- **Otto harness (`otto_lab/`):** Executed `30` runs (`10` seeds x `{rep_allowed, rep_free, aa}`) under hypothesis `sha256:770f1d593355` testing the `>= 2x` speedup falsifier (`minimum_effect_ppm = 500000`, `kill_below_ppm = 100000`). Summed `decoder_group_ops`: `1,767,270` (`rep_allowed`) vs `1,861,703` (`rep_free`, `effect_ppm = -53435`, i.e., `+5.34%` cost increase) vs `1,779,477` (`aa` negative control, `effect_ppm = -6908`, `passed = true`) `[pcc:unverified]`. `otto judge` recorded **`outcome = refuted`** (`decision_id = sha256:5b26f93a7839`), and `otto audit` verified `64` ledger entries (`chain intact, every decision re-derived`) `[pcc:unverified]`.
- **Lean 4 (`lean/RepetitionFree.lean`):** Core Lean 4 (`leanprover/lean4:v4.34.1`, zero external dependencies, `lake build` and `lean RepetitionFree.lean` exit `0`, `0 sorry`, `#print axioms` reports only `propext, Classical.choice, Quot.sound`) verifies `repeated_tuples_3_eq` (`B^3 - B(B-1)(B-2) = 3B^2 - 2B`), `repeated_tuples_3_le` (`<= 3B^2`), `repeated_tuples_4_eq` (`B^4 - B(B-1)(B-2)(B-3) = 6B^3 - 11B^2 + 6B`), `repeated_tuples_4_le` (`<= 6B^3`), and the corresponding smooth-set difference bounds `smooth_diff_bound_3` and `smooth_diff_bound_4`.

## Claim limits

All measurements are on synthetic toy prime-order curves (`p <= 199,999`, `B <= 58`) with a signed factor base `{+-P_i}` and MITM decoding. No coordinate-input ECDLP solver is constructed; no `PCC-*` claim is minted; every empirical figure carries `[pcc:unverified]`.
