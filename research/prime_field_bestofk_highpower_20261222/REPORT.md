# Report: BESTOFK-W32-HIGHPOWER-20261222

**Pre-registered Falsifier Verdict (`inv_weight = 10`, upper 95% CI `< 0.97x` at `W = 16` or `W = 32` on `>= 2/3` primes):** **INCONCLUSIVE** `[pcc:unverified]`

All empirical numbers and claims in this report carry `[pcc:unverified]`. Zero `PCC-*` IDs are minted. This is a constant-factor engineering experiment; the asymptotic prime-field ECDLP exponent remains `0.50`.

## 1. Headline Summary `[pcc:unverified]`

- **Recovery:** `24000/24000` (`100.0%`) blind solves recovered with `0` fruitless cycles `[pcc:unverified]`.
- **Matched-seed A/A control (`W = 32`, `n = 500`/curve):** `p=65537: 1.000000, p=262147: 1.000000, p=1048583: 1.000000` `[pcc:unverified]`.
- **Overall step speedup (gmean across `W` and primes):** `1.300389x` vs theoretical `sqrt(4/3) = 1.154701x` `[pcc:unverified]`.
- **Break-even batch size `W*` (largest `W` with pooled gmean `< 1.00x`):** `W* = 32` at `inv_weight = 10`, `W* = 32` at `inv_weight = 30` `[pcc:unverified]`.
- **Falsifier gate counts (`inv_weight = 10`):** `W = 16`: `1/3` primes with upper 95% CI `< 0.97x` (`1/3` with upper CI `>= 1.00x`); `W = 32`: `0/3` primes with upper 95% CI `< 0.97x` (`2/3` with upper CI `>= 1.00x`) `[pcc:unverified]`.

## 2. Pooled Geometric-Mean Results (`n = 500` Matched Solves/Cell, 10,000 Bootstrap Resamples) `[pcc:unverified]`

| `W` | Step Speedup `[95% CI]` `[pcc:unverified]` | Ops Ratio `inv_w=10` `[95% CI]` `[pcc:unverified]` | Ops Ratio `inv_w=30` `[95% CI]` `[pcc:unverified]` |
|---:|:---:|:---:|:---:|
| `1` | `1.0698x [1.0124, 1.1322]` | `1.0792x [1.0220, 1.1399]` | `0.9917x [0.9384, 1.0489]` | `[pcc:unverified]`
| `4` | `1.4262x [1.3770, 1.4769]` | `0.8821x [0.8517, 0.9145]` | `0.8112x [0.7834, 0.8408]` | `[pcc:unverified]`
| `8` | `1.3777x [1.3335, 1.4246]` | `0.9371x [0.9064, 0.9688]` | `0.8808x [0.8517, 0.9108]` | `[pcc:unverified]`
| `16` | `1.4044x [1.3614, 1.4484]` | `0.9333x [0.9047, 0.9628]` | `0.8973x [0.8704, 0.9256]` | `[pcc:unverified]`
| `32` | `1.3563x [1.3159, 1.3979]` | `0.9744x [0.9454, 1.0039]` | `0.9528x [0.9246, 0.9821]` | `[pcc:unverified]`
| `64` | `1.2932x [1.2566, 1.3309]` | `1.0265x [0.9973, 1.0572]` | `1.0142x [0.9854, 1.0445]` | `[pcc:unverified]`
| `256` | `1.2145x [1.1802, 1.2496]` | `1.0966x [1.0657, 1.1287]` | `1.0932x [1.0622, 1.1248]` | `[pcc:unverified]`

## 3. Per-Prime Gate Cells (`inv_weight = 10`, `W = 16` and `W = 32`) `[pcc:unverified]`

| Prime `p` | `W` | Ops Ratio `[95% CI]` `[pcc:unverified]` | Step Speedup `[95% CI]` `[pcc:unverified]` | Upper CI `< 0.97x` |
|---:|---:|:---:|:---:|:---:|
| `65537` | `16` | `0.8996x [0.8553, 0.9467]` | `1.4571x [1.3831, 1.5354]` | YES | `[pcc:unverified]`
| `262147` | `16` | `0.9340x [0.8839, 0.9861]` | `1.4033x [1.3280, 1.4823]` | NO | `[pcc:unverified]`
| `1048583` | `16` | `0.9676x [0.9166, 1.0218]` | `1.3546x [1.2820, 1.4286]` | NO | `[pcc:unverified]`
| `65537` | `32` | `1.0524x [0.9990, 1.1111]` | `1.2558x [1.1913, 1.3247]` | NO | `[pcc:unverified]`
| `262147` | `32` | `0.9499x [0.9022, 1.0014]` | `1.3914x [1.3193, 1.4663]` | NO | `[pcc:unverified]`
| `1048583` | `32` | `0.9256x [0.8783, 0.9747]` | `1.4279x [1.3561, 1.5037]` | NO | `[pcc:unverified]`

## 4. Curves `[pcc:unverified]`

| `p` | `a` | `b` | `order` | `G` | `dp_bits` |
|---:|---:|---:|---:|:---:|---:|
| `65537` | `1` | `125` | `65537` | `(2, 4558)` | `3` |
| `262147` | `1` | `6` | `262111` | `(0, 54149)` | `4` |
| `1048583` | `1` | `104` | `1048601` | `(0, 944764)` | `5` |

## 5. Artifacts & Verification `[pcc:unverified]`

- **Rust harness:** `native/` (`#![forbid(unsafe_code)]`, zero dependencies, `cargo test --release`, `cargo clippy --all-targets -- -D warnings`).
- **Lean 4 proof:** `lean/BestOfKBreakeven.lean` (zero-dependency `leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms `propext`, `Classical.choice`, `Quot.sound`).
- **Plot:** `REPORT.svg` and `REPORT.pdf`.
- **Otto audit:** `otto_lab/` verified with `otto audit --reverify` exit `0` (`182` entries, head `sha256:3a47719ab770f1363f509c3accc737ed9072c05d79b1c34b46c404edb7f55255`, outcome `supported`, `6.78%` decrease in `cost_w10` at `p = 65537, W = 16, n = 60`, A/A control `-2.82%` within `15.0%` bound) `[pcc:unverified]`.
