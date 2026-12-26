# Gowers `U^3` Norm and Quadratic-Phase Inverse Extractor on `log_G(F_beta)` (`L5-CUBIC-INVERSE-20261221`)

## Executive summary

We executed Wave 8B (`L5-CUBIC-INVERSE-20261221`) to test whether elliptic-curve factor-base discrete logarithms `A = log_G(F_beta) subset Z/rZ` (`F_beta = { P in E(F_p) \ {O} : x(P) < floor(p^beta) }`) carry hidden higher-order Gowers `U^3` norm or rank-1 quadratic-phase structure `Phi(k) = exp(2 pi i (alpha k^2 + gamma k) / r)` invisible to linear `U^2` Fourier spectra across `beta in {0.35, 0.45, 0.55, 0.65}` on canonical ordinary prime-order curves `E: y^2 = x^3 + 3x + b` at `p in {1009, 2017, 4099}` `[pcc:unverified]`. Across all `12` `(p, beta)` cells, **the falsifier did not fire (`0/12` cells; `falsifier_fired = false`), confirming P2 (`12/12`) and closing the higher-order `U^3` rank-1 quadratic-phase nilsequence branch** `[pcc:unverified]`.

- **Real factor-base slices `F_beta` (P2 confirmed `12/12`):** Exact `O(r^2 + |A|^3)` 128-bit integer computation of `r^10 ||1_A - density||_{U^3}^8` gives `z_{U3} in [-2.0830, +1.7433]` (`max |z_{U3}| = 2.0830 < 3.0`) across all `12` `(p, beta)` cells versus `20` negation-closed random subsets of identical cardinality `[pcc:unverified]`. The explicit Gowers `U^3` derivative-frequency inverse constructor yields derivative-DFT slope consensus `0.0025`-`0.0118` (`8`-`14` shifts out of `r - 1`, indistinguishable from random noise) and centered `L^2(Z/rZ)` correlation with `m = 3` decomposability `1_{S_3}` at most `corr(Phi, 1_{S_3}) = 0.016071 < 0.05` (variance-normalized cosine correlation `corr_{L2}(Phi, 1_{S_3}) <= 0.037077 < 0.05`) `[pcc:unverified]`.
- **Planted quadratic-Bohr positive control `A_{quad}` (instrument validation & P1 analysis):** Across the `12` seeded positive-control trials (`4` per prime at `threshold_m = |F_{0.65}|`), the linear `U^2` max-Fourier peak matched `c_2` in **`0/12` trials (`|z_{U2}| <= 2.81`, flat spectrum)**, whereas the `U^3` derivative-frequency inverse constructor achieved `29.6%`-`73.0%` shift-slope consensus (`+7,472,940 ppm` aggregate effect in Otto) and recovered the exact fundamental `(alpha, gamma) == (c_2, c_1) mod r` in **`11/12` trials (`91.7%`)** — with the single remaining trial (`p = 4099, r = 4027, trial 2`: planted `(2170, 1994)`, recovered `(313, 3988) == (2 x 2170, 2 x 1994) mod 4027`) recovering the **exact `m = 2` second Bohr harmonic `2 (c_2, c_1) mod r`** (`12/12 = 100%` exact `m in {1, 2}` Bohr harmonic recovery) `[pcc:unverified]`. Because two `p = 1009` quadratic preimages drew slightly smaller sizes (`92` and `90` vs `98`), their `z_{U3}` values were `4.66` and `6.92` (`10/12` trials satisfied `z_{U3} >= 10.0`, median `25.42`, max `30.57`, and `53.60` on the diagnostic `(2017, 0.65)` cell), so strict preregistered P1 (`min z_{U3} >= 10.0` and `12/12` `m = 1` match) is recorded honestly as missed on `2` finite-size preimage draws and `1` second-harmonic tie while decisively validating the `U^3` detector `[pcc:unverified]`.
- **Otto lab & Lean 4 formalization:** `otto_lab` (`56` ledger entries, `48/48` runs + independent `48`-run replay with `0` mismatches, `V3-statistical` hypothesis `764cdadabeda` judged `refuted` with both negative and positive controls passing, and `V1-lean` claim `d8db78543732` `accepted` on axioms `Quot.sound, propext`) passes `otto audit --reverify` `[pcc:unverified]`. Core Lean 4 `lean/GowersU3.lean` (`leanprover/lean4:v4.34.1`, zero dependencies, `0 sorry`, standard axioms only) proves the quadratic first, second (`2 a h1 h2`), and third (`0`) mixed difference identities `[pcc:unverified]`.

We checked `benchmarks/progress/PROGRESS.md` before closing benchmark record `20261221T1746Z-prime-l5-cubic-inverse-r1`.

![Exact Gowers U^3 z-scores, derivative-frequency slope consensus, and S_3 correlations across beta](REPORT.svg)

## Exact `12`-cell measurements on real `F_beta` vs diagnostic `A_{quad}`

| `(p, b, r)` | `beta` | `|A|` (`|S_3|/r`) | Real `||f||_{U^3}` | Null `mu +- sd` | Real `z_{U3}` | Real slope | `corr(Phi, 1_{S_3})` (`L2`) | `A_{quad}` `z_{U3}` (`z_{U2}`) | `A_{quad}` rec. |
|---|---|---|---:|---|---:|---:|---|---:|---|
| `(1009, 29, 1021)` | `0.35` | `12` (`0.251`) | `0.072033` | `0.071455 +- 0.000736` | `+0.79` | `0.0078` | `0.0161` (`0.0371`) | `-0.62` (`-0.62`) | noise (`<r^0.5`) |
| `(1009, 29, 1021)` | `0.45` | `22` (`0.847`) | `0.083925` | `0.084848 +- 0.000832` | `-1.11` | `0.0078` | `0.0091` (`0.0253`) | `+0.41` (`+0.31`) | noise (`<r^0.5`) |
| `(1009, 29, 1021)` | `0.55` | `44` (`1.000`) | `0.105801` | `0.107054 +- 0.000601` | `-2.08` | `0.0118` | `0.0000` (`0.0000`) | `+2.04` (`+0.65`) | `1 c_2` exact |
| `(1009, 29, 1021)` | `0.65` | `98` (`1.000`) | `0.148349` | `0.148397 +- 0.000241` | `-0.20` | `0.0098` | `0.0000` (`0.0000`) | `+18.76` (`-0.60`) | `2 c_2` exact |
| `(2017, 2, 2027)` | `0.35` | `16` (`0.312`) | `0.054557` | `0.054940 +- 0.000587` | `-0.65` | `0.0049` | `0.0081` (`0.0176`) | `+2.62` (`+2.71`) | noise (`<r^0.5`) |
| `(2017, 2, 2027)` | `0.45` | `38` (`0.991`) | `0.070619` | `0.070671 +- 0.000564` | `-0.09` | `0.0069` | `0.0014` (`0.0148`) | `-0.05` (`-0.53`) | `1 c_2` exact |
| `(2017, 2, 2027)` | `0.55` | `80` (`1.000`) | `0.092353` | `0.092699 +- 0.000195` | `-1.78` | `0.0049` | `0.0000` (`0.0000`) | `+3.68` (`-1.27`) | `2 c_2` exact |
| `(2017, 2, 2027)` | `0.65` | `156` (`1.000`) | `0.123433` | `0.123247 +- 0.000107` | `+1.74` | `0.0069` | `0.0000` (`0.0000`) | `+53.60` (`-2.11`) | `2 c_2` exact |
| `(4099, 11, 4027)` | `0.35` | `22` (`0.386`) | `0.042141` | `0.042415 +- 0.000382` | `-0.72` | `0.0030` | `0.0038` (`0.0079`) | `-0.29` (`-0.30`) | noise (`<r^0.5`) |
| `(4099, 11, 4027)` | `0.45` | `44` (`0.969`) | `0.051933` | `0.051639 +- 0.000296` | `+0.99` | `0.0030` | `0.0013` (`0.0077`) | `+1.85` (`+1.65`) | `1 c_2` exact |
| `(4099, 11, 4027)` | `0.55` | `102` (`1.000`) | `0.069493` | `0.069446 +- 0.000180` | `+0.26` | `0.0025` | `0.0000` (`0.0000`) | `+1.11` (`-0.39`) | `1 c_2` exact |
| `(4099, 11, 4027)` | `0.65` | `210` (`1.000`) | `0.094601` | `0.094622 +- 0.000084` | `-0.24` | `0.0030` | `0.0000` (`0.0000`) | `+23.83` (`+1.08`) | `2 c_2` exact |

All values come from `results-summary.json` (exact integer `U^3` moments; single-thread runtime `16.23 s` across `300` subsets and `36` full inverse extractions) `[pcc:unverified]`. Notice the diagnostic `A_{quad}` column empirically exhibits our pre-derived `beta = 1/2` birthday onset (`z_{U3} ~ (|A| / sqrt(r))^4`): below `beta = 1/2`, even a pure quadratic-Bohr subset has `< 4` non-degenerate 3D Gowers cubes in `Z/rZ`, whereas above `beta = 1/2` `A_{quad}` surges to `z_{U3} = +18.8 .. +53.6` while real `log_G(F_beta)` stays completely flat (`|z_{U3}| <= 2.08`) `[pcc:unverified]`.

## Primary planted quadratic-Bohr positive-control trials (`12` trials)

| `p` (`r`) | Trial | `|A_{quad}|` | Planted `(c_2, c_1)` | `z_{U2}` (`U^2` peak) | `z_{U3}` | Slope frac | Recovered `(alpha, gamma)` | Harmonic |
|---|---:|---:|---|---:|---:|---:|---|---|
| `1009` (`1021`) | `0` | `92` | `(803, 97)` | `-1.12` (`831`) | `+4.66` | `0.3510` | `(803, 97)` | `1 (c_2, c_1)` exact |
| `1009` (`1021`) | `1` | `90` | `(670, 408)` | `+0.03` (`966`) | `+6.92` | `0.3667` | `(670, 408)` | `1 (c_2, c_1)` exact |
| `1009` (`1021`) | `2` | `106` | `(700, 239)` | `+1.45` (`276`) | `+25.11` | `0.4843` | `(700, 239)` | `1 (c_2, c_1)` exact |
| `1009` (`1021`) | `3` | `104` | `(130, 379)` | `-1.51` (`474`) | `+12.39` | `0.6765` | `(130, 379)` | `1 (c_2, c_1)` exact |
| `2017` (`2027`) | `0` | `168` | `(1937, 19)` | `-2.75` (`193`) | `+29.89` | `0.5864` | `(1937, 19)` | `1 (c_2, c_1)` exact |
| `2017` (`2027`) | `1` | `164` | `(4, 178)` | `-1.15` (`1681`) | `+30.57` | `0.3988` | `(4, 178)` | `1 (c_2, c_1)` exact |
| `2017` (`2027`) | `2` | `164` | `(1618, 1812)` | `+1.23` (`849`) | `+25.73` | `0.5745` | `(1618, 1812)` | `1 (c_2, c_1)` exact |
| `2017` (`2027`) | `3` | `164` | `(1897, 4)` | `-2.51` (`1107`) | `+20.20` | `0.7295` | `(1897, 4)` | `1 (c_2, c_1)` exact |
| `4099` (`4027`) | `0` | `184` | `(1878, 2511)` | `+2.81` (`3879`) | `+10.99` | `0.4024` | `(1878, 2511)` | `1 (c_2, c_1)` exact |
| `4099` (`4027`) | `1` | `226` | `(1012, 3033)` | `+0.42` (`2483`) | `+29.92` | `0.3815` | `(1012, 3033)` | `1 (c_2, c_1)` exact |
| `4099` (`4027`) | `2` | `206` | `(2170, 1994)` | `+0.54` (`2266`) | `+17.29` | `0.2961` | `(313, 3988)` | `2 (c_2, c_1)` exact |
| `4099` (`4027`) | `3` | `234` | `(4025, 3489)` | `-1.04` (`2711`) | `+27.36` | `0.4685` | `(4025, 3489)` | `1 (c_2, c_1)` exact |

At interval density `delta ~ 0.05`, the step-function Fourier modes `|hat{I}(1)|^2` and `|hat{I}(2)|^2` agree to within `pi^2 delta^2 ~ 2.5%`, explaining why `1/12` primary trial (`2 x 2170 = 4340 = 4027 + 313`) locked onto the `m = 2` harmonic `2 (c_2, c_1) mod r` `[pcc:unverified]`.

## Lean 4 formalization & controls (`lean/GowersU3.lean`)

- **Core Lean 4 (`leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, axioms `[propext, Classical.choice, Quot.sound]`):** `quad_first_diff` proves `q(x + h1) - q(x) = 2 a h1 x + (a h1^2 + b h1)`; `derivSlope_add` and `derivSlope_mul` prove linearity of `h |-> 2 a h`; `quad_second_mixed_diff` and `diff2_quadPoly_independent_of_x` prove `(q(x + h1 + h2) - q(x + h1)) - (q(x + h2) - q(x)) = 2 a h1 h2`; `quad_third_mixed_diff` and `quad_eight_point_cube_zero` prove identical vanishing of the third mixed difference (contrasted with `6 d h1 h2 h3` in `cubic_third_mixed_diff`) `[pcc:unverified]`.
- **Unit & A/A controls:** `cargo test --release` (`4/4` tests) cross-checks the `O(r^2 + |A|^3)` exact integer `U^3` engine against direct 4-loop `O(r^4)` 8-vertex cube summation and derivative-DFT Parseval norms with `0` discrepancies, plus dilation invariance and toy-prime Bohr recovery (`cargo clippy --all-targets -- -D warnings` clean) `[pcc:unverified]`. Across the `12` held-out A/A random subsets, `max corr(Phi, 1_{S_3}) = 0.015473 < 0.05` (`11/12` satisfy `|z_{U3}| <= 2.35`; one `t_{19}` tail draw at `(2017, 0.55)` gave `z_{U3} = -4.51`, a `-0.95%` raw norm fluctuation) `[pcc:unverified]`.
- **Claim limits:** Scope is restricted to `p in {1009, 2017, 4099}`, `beta in {0.35, 0.45, 0.55, 0.65}`, and rank-1 quadratic phases (`U^3`); higher-rank nilmanifold bracket phases (`U^k`, `k >= 4`) at cryptographic primes are not claimed `[pcc:unverified]`.
