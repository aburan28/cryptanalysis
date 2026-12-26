# Protocol: Unsupervised `U^2`-Energy Spectral Maximisation in Learned Coordinate Feature Spans (`MOON-8-20261220`)

- **Study ID:** `MOON-8-20261220`
- **Branch:** `research/prime-moon8-u2-learning-20261220`
- **Origin:** Atlas `MOON-8` (`research/prime_field_open_leads_registry_20261217/EXPERIMENTS/MOON-8.md`).
- **Standing:** Public synthetic toy curves only (`p in {65537, 262147}`). Every empirical number and claim carries `[pcc:unverified]`. No `PCC-*` identifier is minted (no coordinate-input ECDLP solver is built).

## 1. Research Question

On ordinary non-special prime-order elliptic curves `E: y^2 = x^3 + 3x + b` over `F_p` (`p in {65537, 262147}`, smallest `b >= 1` with `4*27 + 27*b^2 != 0 (mod p)`, `j != 0, 1728`, `r = #E(F_p)` prime, `r != p`), with negation-closed `x`-interval factor base `V` of even size `m = 2 * round(r^beta / 2)` for `beta in {0.3, 0.5}`, does unsupervised spectral maximisation of the sumset moment operator `M(V)` or the `U^2` additive-energy Gram operator `E_2(V)` over four coordinate feature spans separate `V` from `40` size-matched random negation-closed subsets (`|z| >= 3`)?

## 2. Feature Spans and Operators (Label-Free)

For each curve `E(F_p)`, let `E^* = E(F_p) \ {O}` (`|E^*| = r - 1`). Four coordinate feature maps `phi: E^* -> R^d` are evaluated on affine points `(x, y) in E^*`:

1. **`bits` (bits of `x`):** `B = floor(log2(p))` low bits of `x` (`B = 16` for `p = 65537`; `B = 18` for `p = 262147`), `phi_k(x, y) = ((x >> k) & 1)`.
2. **`grid` (`4x4` grid cells):** `16` one-hot indicators of `(floor(4x/p), floor(4y/p)) in {0..3}^2`.
3. **`legendre` (Legendre symbols `chi(x + c)`):** `16` quadratic characters `chi((x + c) mod p) in {-1, 0, +1}` for `c in {0, 1, ..., 15}`.
4. **`combined`:** concatenation of `bits`, `grid`, and `legendre` (`d = B + 32`).

Each coordinate `phi_j` is centered and standardized using its exact whole-curve mean `mu_j` and standard deviation `sigma_j` over `E^*` (label-free, computed without any discrete logs):
`tilde_phi_j(S) = (phi_j(S) - mu_j) / sigma_j`.

For any negation-closed subset `U subset E^*` of even size `m`, let `c_S = |{(P, Q) in U x U : P + Q = S}|` for each affine `S in E^*`, and `N_aff = sum_{S in E^*} c_S = m(m - 1)` (excluding the `m` identity pairs `P + (-P) = O`). Define two symmetric positive semidefinite `d x d` operators:

- **Sumset feature moment operator:**
  `M(U) = (1 / N_aff) * sum_{S in E^*} c_S * tilde_phi(S) * tilde_phi(S)^T = B^T B`.
- **`U^2` additive-energy Gram operator:**
  `E_2(U) = (1 / N_aff) * sum_{S in E^*} c_S^2 * tilde_phi(S) * tilde_phi(S)^T = A^T A`,
  where row `S` of `A` is `(c_S / sqrt(N_aff)) * tilde_phi(S)^T`.

For any unit vector `w in R^d`, `w^T E_2(U) w = ||A w||_2^2 >= 0` measures the `U^2` additive-energy quadratic form along the learned coordinate direction `f_w(S) = w^T tilde_phi(S)`. Evaluating `tilde_phi` on the group-law sumset `U + U` eliminates the trivial `x <= X_max` marginal artifact while remaining strictly label-free.

Top eigenvalues `lambda_max(M(U))` and `lambda_max(E_2(U))` are extracted by deterministic power iteration (`200` iterations from a fixed deterministic unit vector, checking eigenpair residual `< 1e-10`).

## 3. Experimental Arms and Controls

Each `(p, beta, span)` cell (`2 primes x 2 betas x 4 spans = 16` cells) compares:

- **Candidate `V` (`x`-interval factor base):** first `m / 2` negation pairs `{P, -P}` of `E^*` ordered by ascending `x(P)`.
- **Null distribution (`40` random negation-closed subsets):** `R_1, ..., R_40`, each drawn uniformly without replacement from the `(r - 1) / 2` negation pairs of `E^*` using deterministic `SplitMix64` seeds from `SEEDS.json`.
  - Score: `z = (lambda(V) - mean(lambda(R_i))) / std(lambda(R_i))`, plus two-sided empirical p-value `(1 + #{i : |lambda(R_i) - mean| >= |lambda(V) - mean|}) / 41`.
- **Planted positive control (`V_planted`):** negation-closed arithmetic progression `{k * G : k in {1..m/2} union {r - m/2..r - 1}}` in `log_G`, where `G` is the smallest-`x` point with `y < p/2` on `E^*` (automatically a generator since `r` is prime). Because `V_planted + V_planted` has `O(m)` distinct sums with `c_S = Theta(m)`, `E_2(V_planted)` must produce `z_E2 >= 5` in every cell.
- **A/A negative control (`R_aa`):** one independent seeded random negation-closed subset of size `m`, scored against the same `40` nulls.

## 4. Decision Rule

- **Closure (consistent with flat `U^2`):** `|z| < 3` in every `(p, beta, span)` cell for both `E_2` and `M` on `V`, planted positive control achieves `z_E2 >= 5` in all `16/16` cells, A/A control shows no systematic bias, Otto audit passes, and `U2Energy.lean` compiles with `0 sorry` and standard axioms only.
- **OPEN BREAKTHROUGH LEAD (falsifier fired):** `|z| >= 3` on **both** primes (`65537` and `262147`) for any feature span (with positive and A/A controls passing); flag immediately as an open breakthrough lead `[pcc:unverified]`.

## 5. Lean 4 Obligation

`lean/U2Energy.lean` (core Lean 4, `leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, standard axioms only):
1. Establish the finite-dimensional quadratic-form / Rayleigh quotient identity `v^T (A^T A) v = ||A v||^2 >= 0` over an ordered commutative ring / `Int` `[pcc:unverified]`.
2. Establish monotonicity of the quadratic form under scalar scaling (`(c * v)^T (A^T A) (c * v) = c^2 * (v^T (A^T A) v)` and `|c_1| <= |c_2| -> Q(c_1 v) <= Q(c_2 v)`) `[pcc:unverified]`.
