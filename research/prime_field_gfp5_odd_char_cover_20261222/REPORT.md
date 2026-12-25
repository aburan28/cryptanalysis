# GFP5-ODD-CHAR-COVER-20261222: Odd-Characteristic Weil-Restriction Floor & Joux-Vitse `S_4`/`S_5` Evaluation

**Standing:** `[pcc:unverified]` (zero `PCC-*` IDs minted)
**Leads investigated:** `LEAD-ICP-gfp5-odd-char-cover`, `LEAD-ICP-gfp5-oa-sdhp-jv` (G42 atlas)
**Branch:** `research/prime-gfp5-odd-char-cover-20261222`
**Pre-registered falsifier (`gfp5_cover_or_jv_beats_rho`):** **NOT TRIGGERED** `[pcc:unverified]`

## Executive Summary

We executed a frozen, Otto-audited, Lean-4-checked `[pcc:unverified]` evaluation of the two open `F_{p^5}` odd-characteristic elliptic-curve leads from the G42 atlas without duplicating prior `ODD-GHS-AND-HUMBERT-G5` (`#3271`) or `FP6-JV-WALK-AND-TESKE` (`#3280`):

1. **Part A (`LEAD-ICP-gfp5-odd-char-cover`, exact Capelli Weil-restriction check):** Across `p in {7, 11, 13, 17, 19}` (`q = p^5` up to `2,476,099`), **`0 / 100`** (`0.00%` `[pcc:unverified]`) non-subfield ordinary curves (`j(E) not in F_p`) yield a reducible Weil-restriction Frobenius polynomial `P_W(T) = T^{10} - t T^5 + p^5` over `Q`, confirming the dimension-5 genus floor (`g(C) >= 5`). By contrast, **`20 / 20`** (`100.00%` `[pcc:unverified]`) planted subfield controls (`a, b in F_p`) split over `Z`, verifying exact detector sensitivity.
2. **Part B (`LEAD-ICP-gfp5-oa-sdhp-jv`, splitting census & blind DLP solves):** Across `p in {5, 7, 11}` on independent blind Stream A and Stream A' (`63 / 63 = 100%` `[pcc:unverified]` exact `[x]G == Q` verification across both solvers plus planted controls), the cold `x in F_p` `S_4`/`S_5` index-calculus solver is monotonically slower than matched `cyclefree_pollard_rho` in `F_p` field multiplications (`FPM`): **`7.94x`** (`p=5`), **`26.38x`** (`p=7`), and **`96.25x`** (`p=11`) `[pcc:unverified]`.
3. **Part C (JV `(n-1)` closure arithmetic at `p = 2^64 - 2^32 + 1`):** Grounded in the measured `4`-sum scaling `p * Pr[4-split] in [0.0210, 0.0600]` `[pcc:unverified]` (vs `1/24 = 0.0417`), the static-DH oracle variant requires `24 p * C_pdp4 = 2^{68.5850} * C_pdp4` `[pcc:unverified]`, whereas full-ECDLP JV `(n-1)` requires `24 p^2 * C_pdp4 = 2^{132.5850} * C_pdp4` `[pcc:unverified]`. Matching Pollard rho (`2^{160}`) therefore requires **`C_pdp4 < 2^{27.4150}`** ops `[pcc:unverified]`.

Total release runtime: **`0.9519 s`** `[pcc:unverified]` (budget `< 90 s`).

## Part A: Weil-Restriction Frobenius Irreducibility (`P_W(T)`)

For `E/F_{p^5}` with trace `t = p^5 + 1 - #E(F_{p^5})`, the Weil restriction `W = Res_{F_{p^5}/F_p}(E)` has Frobenius characteristic polynomial `P_W(T) = T^{10} - t T^5 + p^5` of degree `10`. Because `5` is prime, Capelli's theorem implies `P_W(T)` reduces over `Q` if and only if a root `alpha` of `X^2 - t X + p^5` is a 5th power in `K = Q(alpha)`, equivalently `t = t_0^5 - 5 p t_0^3 + 5 p^2 t_0` for some integer `t_0` with `|t_0| <= 2 sqrt(p)`.

| `p` | `q = p^5` | Non-subfield tested | Reducible | Planted subfield tested | Reducible |
|---:|---:|---:|---:|---:|---:|
| 7 | 16,807 | 20 `[pcc:unverified]` | 0 `[pcc:unverified]` | 4 `[pcc:unverified]` | 4 `[pcc:unverified]` |
| 11 | 161,051 | 20 `[pcc:unverified]` | 0 `[pcc:unverified]` | 4 `[pcc:unverified]` | 4 `[pcc:unverified]` |
| 13 | 371,293 | 20 `[pcc:unverified]` | 0 `[pcc:unverified]` | 4 `[pcc:unverified]` | 4 `[pcc:unverified]` |
| 17 | 1,419,857 | 20 `[pcc:unverified]` | 0 `[pcc:unverified]` | 4 `[pcc:unverified]` | 4 `[pcc:unverified]` |
| 19 | 2,476,099 | 20 `[pcc:unverified]` | 0 `[pcc:unverified]` | 4 `[pcc:unverified]` | 4 `[pcc:unverified]` |
| **Total** | — | **100** `[pcc:unverified]` | **0 (0.00%)** `[pcc:unverified]` | **20** `[pcc:unverified]` | **20 (100.00%)** `[pcc:unverified]` |

## Part B: Splitting Census & Cold IC vs `cyclefree_pollard_rho`

All DLP targets are blind scalars in prime-order subgroups `r > p^3` of non-subfield ordinary curves (`j(E) not in F_p`). Every recovered scalar passed direct `[x]G == Q` verification (`30 / 30` rho, `30 / 30` IC, `3 / 3` planted controls `[pcc:unverified]`).

### B1. Splitting Probabilities (1,000 random subgroup probes per prime)

| `p` | `r` | `\|F_half\|` | `hits_4` | `p * Pr[4-split]` | `hits_5` | `Pr[5-split]` |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 3,089 | 2 `[pcc:unverified]` | 12 `[pcc:unverified]` | 0.0600 `[pcc:unverified]` | 25 `[pcc:unverified]` | 0.0250 `[pcc:unverified]` |
| 7 | 5,639 | 2 `[pcc:unverified]` | 3 `[pcc:unverified]` | 0.0210 `[pcc:unverified]` | 10 `[pcc:unverified]` | 0.0100 `[pcc:unverified]` |
| 11 | 80,221 | 5 `[pcc:unverified]` | 4 `[pcc:unverified]` | 0.0440 `[pcc:unverified]` | 17 `[pcc:unverified]` | 0.0170 `[pcc:unverified]` |

Candid note on `P3`: `p = 5` yields `Pr[5-split] = 0.0250` `[pcc:unverified]`, exceeding the pre-registered `[0.0042, 0.0167]` band because the 2-sum table includes degenerate `<= 4`-sum points (identity and singletons) which inflate small-`|F_half|` membership probability; `p = 11` (`|F_half| = 5`) gives `p * Pr[4-split] = 0.0440` `[pcc:unverified]`, closely matching `1/24 = 0.0417`.

### B2. Verified Blind DLP Cost (Stream A & Stream A' Medians) `[pcc:unverified]`

| `p` | Rho A FPM | Rho A ns | IC A FPM | IC A ns | IC/Rho FPM (A) | Rho A/A' ratio |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 106,204 `[pcc:unverified]` | 296,277 `[pcc:unverified]` | 843,682 `[pcc:unverified]` | 2,333,656 `[pcc:unverified]` | **7.94x** `[pcc:unverified]` | 1.0217 `[pcc:unverified]` |
| 7 | 110,598 `[pcc:unverified]` | 303,138 `[pcc:unverified]` | 2,917,332 `[pcc:unverified]` | 7,993,316 `[pcc:unverified]` | **26.38x** `[pcc:unverified]` | 0.9890 `[pcc:unverified]` |
| 11 | 215,820 `[pcc:unverified]` | 588,810 `[pcc:unverified]` | 20,773,570 `[pcc:unverified]` | 72,003,249 `[pcc:unverified]` | **96.25x** `[pcc:unverified]` | 1.0553 `[pcc:unverified]` |

## Part C: JV `(n-1)` Closure Arithmetic at `p = 2^64 - 2^32 + 1`

| Quantity | Value (`log2` ops) | Notes |
|---|---:|---|
| `p = 2^64 - 2^32 + 1` | `64.0000` | Goldilocks field prime |
| Pollard rho `sqrt(p^5)` | `160.0000` | Baseline full-ECDLP cost |
| OA-SDH factor `24 p` (`x C_pdp4`) | `68.5850` `[pcc:unverified]` | Static-DH oracle model (protocol weakness) |
| Full-ECDLP `S_5` factor `120 p` (`x C_pdp5`) | `70.9069` `[pcc:unverified]` | Requires solving `S_5` Weil descent |
| Full-ECDLP JV `(n-1)` factor `24 p^2` (`x C_pdp4`) | `132.5850` `[pcc:unverified]` | Grounded by `Pr[4-split] ~ 1/(24 p)` |
| Break-even `C_pdp4` vs rho `2^{160}` | **`27.4150`** `[pcc:unverified]` | Lean-proved: `24 p^2 2^{27} < 2^{160} < 24 p^2 2^{28}` |

## Pre-registered Predictions & Falsifier Verdict

| Check | Result | Status |
|---|---|---|
| Primary falsifier `gfp5_cover_or_jv_beats_rho` | `cover_floor_broken = false`, `ic_beats_rho_p11 = false` (`96.25x`) `[pcc:unverified]` | **NOT TRIGGERED** `[pcc:unverified]` |
| `P1` Weil-restriction exactness | `0/100` non-subfield reducible; `20/20` planted reducible `[pcc:unverified]` | PASS `[pcc:unverified]` |
| `P2` `4`-sum scaling `p * Pr[4-split]` | `0.0600, 0.0210, 0.0440` in `[0.0208, 0.0833]` `[pcc:unverified]` | PASS `[pcc:unverified]` |
| `P3` `5`-sum scaling `Pr[5-split]` | `p=5: 0.0250` (outside `[0.0042, 0.0167]`) `[pcc:unverified]` | FAIL (candidly reported) `[pcc:unverified]` |
| `P4` `100%` `[x]G == Q` verification | `30/30` rho, `30/30` IC, `3/3` planted `[pcc:unverified]` | PASS `[pcc:unverified]` |
| `P5` A/A replicate stability | `1.0217, 0.9890, 1.0553` in `[0.5, 2.0]` `[pcc:unverified]` | PASS `[pcc:unverified]` |
| `P6` JV `(n-1)` break-even threshold | `27.4150` in `[27.0, 28.0]` `[pcc:unverified]` | PASS `[pcc:unverified]` |

## Lean 4 Proof (`lean/Gfp5CoverFloor.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`), `0 sorry`, standard axioms only (`lake build` clean, 9 theorems: 5 axiom-free, 4 using only `[propext, Quot.sound]`):
- `weil_restriction_deg_5`: `weilRestrictionDeg 5 = 10`
- `factorial_4_eq_24`, `factorial_5_eq_120`: exact splitting denominators `24` and `120`
- `dvd_24_consecutive4`, `multiset4_mul_24`: exact combinatorial identity `24 * multiset4 m = m(m+1)(m+2)(m+3)`
- `diem_g_floor_lower_bound`, `diem_g_floor_below_rho_asymptotic`: for `g >= 5`, `8/5 <= 2 - 2/g < 5/2`
- `jv_n_minus_1_crossover_lower`, `jv_n_minus_1_crossover_upper`: `24 * p^2 * 2^{27} < 2^{160} < 24 * p^2 * 2^{28}` for `p = 2^64 - 2^32 + 1`

## Artifacts & Reproducibility

- Frozen protocol/predictions/seeds: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json` (Commit 1 `c48c281cd4`)
- Zero-dep Rust harness (`#![forbid(unsafe_code)]`): `native/` (Commit 2 `2bfc7414b9`, `cargo test --release` 4/4 pass, `cargo clippy --all-targets -- -D warnings` 0 warnings)
- Raw measurement JSON: `results/measurements.json`
- Otto audit ledger: `otto_lab/` (`otto audit --reverify` exit `0`, `otto lint-prose` exit `0`)
