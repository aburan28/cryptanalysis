# Preregistered Predictions: Wave 70D (`PRIME-DIOPHANTINE-WIENER-RATIONAL-SCALAR-20261225`)

All quantitative predictions below are frozen prior to running any code or experiments (`Commit 1`). Every empirical number, ratio, exponent, and claim carries `[pcc:unverified]`.

| ID | Panel | Quantitative Prediction | Confidence |
|---|---|---|---|
| **P1** | Panel 1A | Exact Euclidean continued-fraction convergents recover `120/120` (`100.0%`) of exact `(a, b)` / RSA `(d, p, q)` across `20..48b` (`60` Legendre + `60` live small-`d` RSA Wiener instances) with hitting step `< 40` even at `48b` [pcc:unverified]. | `0.99` |
| **P2** | Panel 1B | Live rational-scalar MITM (`[b]Q == [a]G`, `|a|, b <= floor(N^{1/4})`) recovers `72/72` (`100.0%`) verified planted `E(F_p)` targets across `16..32b` with OLS `gops` slope in `[0.22, 0.28]` (`~ 0.25 << 0.50`), beating matched `72/72`-verified `W = 16` Pollard rho by `> 30x` at `28..32b` [pcc:unverified]. | `0.99` |
| **P3** | Panel 2A | Across `24` prime-order curves (`16..28b`, `24,000` cold scalars), `24,000/24,000` (`100.0%`) satisfy Dirichlet's bound `M(k) <= floor(sqrt(N))`, every empirical CDF point `c in {0.05, 0.10, 0.25, 0.50, 0.75, 1.00}` strictly obeys `Pr[M(k) <= c*sqrt(N)] <= (2*floor(c*sqrt(N)) + 1)^2 / N`, median `M(k) / sqrt(N)` falls in `[0.55, 0.68]` (exact coprime theory `sqrt(pi^2/24) ~= 0.6413`), and strict Wiener-zone hits (`M(k) <= floor(N^{1/4}/3)`) across `24..28b` (`10,000` cold scalars) equal `0` (or `<= 1`, matching expectation `~ 0.13`) [pcc:unverified]. | `0.99` |
| **P4** | Panel 2B | Across `24` prime-order curves (`16..28b`, `12,000` cold targets `Q = [k]G`), testing every continued-fraction convergent of `x(Q)/p`, `y(Q)/p`, and `(y(Q)*x(Q)^{-1} mod p)/p` via `[q_j]Q == +- [p_j]G` produces zero excess hits above the exact unique-candidate random null `O(log p / N)` with `max |Z| < 2.0` across all `3` channels and pooled [pcc:unverified]. | `0.95` |
| **P5** | Panel 3 | Across `18` prime-order curves (`14..22b`, `72` cold targets, `216/216` verified solves across all `3` solvers), `rational_bsgs_cold` (`B = ceil(sqrt(N))`) achieves OLS `gops` slope in `[0.46, 0.54]` (`~ 0.50`) and RAM slope in `[0.48, 0.52]` (`~ 0.50`), matching `classic_bsgs_neg` asymptotically while losing to `O(1)`-RAM `W = 16` Pollard rho by `> 50x` in RAM at `22b` with zero sub-rho advantage; ablated Wiener-box `B = floor(N^{1/4})` fails on `> 90%` of cold targets [pcc:unverified]. | `0.99` |
| **P6** | Lean 4 | Zero-dep core Lean 4 (`v4.34.1`) module `lean/DiophantineWienerRationalScalar.lean` compiles via `lake build` in `< 15 s` with `>= 65` constructive proved theorems, `0 sorry`, `0` custom axioms, and `0 native_decide` [pcc:unverified]. | `0.99` |

## Falsification Criteria

The scoped negative conclusion (`COLD-RATIONAL-SCALAR-OBSTRUCTION-CONFIRMED`) would be **falsified** if ANY of the following occur [pcc:unverified]:
1. Any observable coordinate CF channel (`x(Q)/p`, `y(Q)/p`, or `(y/x)/p`) produces a statistically significant excess of convergent hits (`Z >= 3.0`, Bonferroni-adjusted) across the `12,000` cold targets in Panel 2B [pcc:unverified].
2. Cold Dirichlet minimal-box radii `M(k)` violate the counting ceiling `(2 B + 1)^2 / N` or exhibit non-vanishing cold density in the `O(N^{1/4})` Wiener zone at `24..28b` [pcc:unverified].
3. `rational_bsgs_cold` achieves an OLS `gops` scaling exponent `< 0.45` on cold `14..22b` targets while maintaining `100%` cold recovery [pcc:unverified].
