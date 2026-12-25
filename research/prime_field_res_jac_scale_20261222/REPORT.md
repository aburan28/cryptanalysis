# RES-JAC-SCALE-N3-N5-20261222 — Report

Independent replication and scaling follow-up to PR `#3286` examining
`Res_{F_{q^n}/F_q}(E)` `L`-polynomial matches among smooth genus-3 and genus-5
curves. All empirical measurements below carry `[pcc:unverified]`.

## Headline Results

- **Pre-registered falsifier verdict: NOT TRIGGERED** `[pcc:unverified]`.
  - Parity falsifier (`q = 11, 13` odd-`q` hyperelliptic odd `t_E` hit): **0**
    odd ordinary non-subfield `t_E` hits across `500,000` sampled curves at
    `q = 11` and `q = 13` (`0` across all `900,000` curves at `q = 5, 7, 11, 13`)
    `[pcc:unverified]`.
  - Density falsifier (`q = 13` plane-quartic `(a_1, a_2) = (0, 0)` slice density
    `> 1.0%`): measured **`0.6090%`** (`609 / 100,000`), consistent with
    `13^{-2} = 0.5917%` `[pcc:unverified]`.
- **Exact 2-adic structural explanation discovered `[pcc:unverified]`:** Across
  **all `12,020`** odd-`q` hyperelliptic `(a_1, a_2) = (0, 0)` slice curves
  (`q = 5, 7, 11, 13`), **100%** fall into exactly four Weierstrass orbit
  partitions of `8`: `{(1,1,3,3), (1,1,6), (2,3,3), (2,6)}` (degree-7 curves
  counted with infinity) `[pcc:unverified]`. Zero curves appear with `(5, 3)`,
  `(8)`, `(4, 4)`, or `(1, 7)` `[pcc:unverified]`.
  - **Algebraic proof:** On the slice `L_C(T) = 1 - t_E T^3 + q^3 T^6`, reducing
    mod `2` gives `T^6 + t_E T^3 + 1`. If `t_E` is odd, this is the 9th
    cyclotomic polynomial `Phi_9(T) = T^6 + T^3 + 1`, which is irreducible over
    `F_2` of root order `9`. On a genus-3 hyperelliptic curve, Frobenius acts on
    `J[2]` via a permutation of the `2g + 2 = 8` Weierstrass points, so no cycle
    can have length divisible by `9`. Thus odd-`t_E` `Res_{F_{q^3}/F_q}(E)`
    matches are **structurally impossible** on smooth genus-3 hyperelliptic
    curves over any odd `F_q`. For even `t_E`, `chi_{J[2]}(T) = (T^3 - 1)^2` in
    `F_2[T]`, whose exact solutions among partitions of `8` are precisely
    `{(1,1,3,3), (1,1,6), (2,3,3), (2,6)}`.

## Part A — `n = 3` Replication & Scaling (`q = 5, 7, 11, 13`)

| `q` | Family | Samples | `(a_1,a_2)=(0,0)` | Slice % | `1/q^2` % | Matches | Even | Odd | Targets Hit |
|----:|--------|--------:|------------------:|--------:|----------:|--------:|-----:|----:|------------:|
| 5 | Hyperelliptic | 200,000 | 4,910 | 2.4550% | 4.0000% | 2,318 | 2,318 | 0 | 8/28 (28.57%) |
| 5 | Plane quartic | 200,000 | 5,087 | 2.5435% | 4.0000% | 3,174 | 1,144 | 2,030 | 25/28 (89.29%) |
| 7 | Hyperelliptic | 200,000 | 3,382 | 1.6910% | 2.0408% | 2,641 | 2,641 | 0 | 26/58 (44.83%) |
| 7 | Plane quartic | 200,000 | 2,946 | 1.4730% | 2.0408% | 2,298 | 1,221 | 1,077 | 55/58 (94.83%) |
| 11 | Hyperelliptic | 250,000 | 2,201 | 0.8804% | 0.8264% | 1,632 | 1,632 | 0 | 53/120 (44.17%) |
| 11 | Plane quartic | 150,000 | 1,154 | 0.7693% | 0.8264% | 942 | 494 | 448 | 112/120 (93.33%) |
| 13 | Hyperelliptic | 250,000 | 1,527 | 0.6108% | 0.5917% | 1,166 | 1,166 | 0 | 72/162 (44.44%) |
| 13 | Plane quartic | 100,000 | 609 | 0.6090% | 0.5917% | 502 | 262 | 240 | 134/162 (82.72%) |

All table entries are empirical counts and fractions `[pcc:unverified]`.

Note on plane quartics: smoothness is checked via the projective Jacobian
criterion over `F_q`, `F_{q^2}`, and (on the `(a_1, a_2) = (0, 0)` slice)
`F_{q^3}`. Rejected singular counts: `q=5 (f2=666, f3=446)`, `q=7 (f2=213, f3=188)`,
`q=11 (f2=106, f3=34)`, `q=13 (f2=24, f3=15)` `[pcc:unverified]`.

## Part B — `n = 5` Genus-5 Sparsity Check (`q = 2, 3`)

| `q` | Family | Samples | `a_1=0` | `a_1=a_2=0` | `a_1=a_2=a_3=0` | `a_1..a_4=0` | Slice % | `q^{-4}` % | Matches | Targets |
|----:|--------|--------:|--------:|------------:|----------------:|-------------:|--------:|-----------:|--------:|--------:|
| 2 | Artin-Schreier | 100,000 | 49,981 | 24,784 | 12,138 | 12,138 | 12.1380% | 6.2500% | 0 | 0 |
| 3 | Hyperelliptic | 100,000 | 22,711 | 4,491 | 1,125 | 246 | 0.2460% | 1.2346% | 149 | 18 |

All table entries are empirical counts and fractions `[pcc:unverified]`.

- At `q = 3` (hyperelliptic genus 5), the `(a_1, a_2, a_3, a_4) = (0, 0, 0, 0)`
  slice collapses to **`0.2460%`** (`0.199x` of the `3^{-4} = 1.2346%`
  heuristic) `[pcc:unverified]`.
- At `q = 2` (Artin-Schreier `y^2 + y = f(x)`, deg 11), `a_1 = a_2 = a_3 = 0`
  yielded **`a_4 = 0` identically (`12,138 / 12,138`)** and **0 ordinary Weil
  matches** (`2 | t_E` supersingular / `p`-rank 0 family) `[pcc:unverified]`.

## Formal Verification & Engineering Artifacts

- **Lean 4 (`lean/WeilResParity.lean`, `leanprover/lean4:v4.34.1`, zero deps):**
  establishes odd-`q` hyperelliptic point-count parity (`#C(F_q) mod 2 = W_1 mod 2`), `[pcc:unverified]`
  `a_1 mod 2 = W_1 mod 2`, `L_C(1) mod 2 = a_3 mod 2`, slice parity
  `t_E mod 2 = N_3 mod 2`, Frobenius 3-orbit parity, and Newton identities for
  `n = 3` and `n = 5` Weil restrictions. Built with `0 sorry` and standard
  axioms only (`propext`, `Quot.sound`, `Classical.choice`) `[pcc:unverified]`.
- **Rust (`native/`, `#![forbid(unsafe_code)]`, zero deps):**
  `cargo test --release` (6/6 passed), `cargo clippy --all-targets -- -D warnings`
  (0 warnings).
- **Otto audit:** `otto_lab/` checked with
  `/home/adamburan/work/otto/bin/otto audit --reverify` (exit `0`) `[pcc:unverified]`.
- **Runtime:** `15.511s` total wall time `[pcc:unverified]`.
- **Plots:** [REPORT.svg](REPORT.svg), [REPORT.pdf](REPORT.pdf).
