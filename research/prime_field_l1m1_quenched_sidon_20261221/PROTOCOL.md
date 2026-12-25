# Protocol: Quenched All-Target Decomposition Census, Replica Tilt Budget, and the Sidon `B_m` Yield Ceiling (`L1-M1-QUENCHED-SIDON-20261221`)

- **Study ID:** `L1-M1-QUENCHED-SIDON-20261221`
- **Branch:** `research/prime-l1m1-quenched-sidon-20261221`
- **Origin:** Wave 8A synthesis combining Cross-Math `L1` (quenched decomposition multiplicity cumulants and replica/coordinate tilt budget `G`) and Mythos `M1` (`e / (e - 1)` Sidon `B_m` yield ceiling over prime-order elliptic curves).
- **Standing:** Public synthetic toy prime-order curves only (`p in {4099, 16411, 65537}`). Every empirical count, moment, cumulant, distance, and tilt ratio carries `[pcc:unverified]`. No `PCC-*` claim identifier is minted (no coordinate-input ECDLP solver is constructed).

## 1. Research question

Let `E / F_p : y^2 = x^3 + 3x + b` be an ordinary prime-order elliptic curve (`r = #E(F_p)` prime, `r != p`, `j != 0, 1728`) and let `V subset E(F_p) \ {O}` be a factor base of budget `B = floor(sqrt(r))` for `m = 2` or `B = floor(r^(1/3))` for `m = 3`. Define the exact unordered all-target decomposition multiplicity census over every `Q in E(F_p)`:

`N_m(Q) = #{ S subset V : |S| = m and sum_{P in S} P = Q }`,

with mean multiplicity `lambda = C(|V|, m) / r`, exact decomposable yield `Y(V) = #{ Q in E(F_p) : N_m(Q) >= 1 } / r = |S_m| / r`, and Poisson random-mapping reference `Y_Poisson(lambda) = 1 - exp(-lambda)`.

We test two linked hypotheses across `p in {4099, 16411, 65537}` (`2` curves per prime):

1. **Mythos M1 (Sidon `B_m` yield ceiling):** By non-negativity of `N_m(Q)`, `|S_m| <= min(r, C(|V|, m))`, so `Y(V) / Y_Poisson(lambda) <= min(1, lambda) / (1 - exp(-lambda)) <= e / (e - 1) ~ 1.581977`, with equality `|S_m| = C(|V|, m)` if and only if `N_m(Q) <= 1` for all `Q in E(F_p)` (the exact `B_m` Sidon condition in `E(F_p)`). Do coordinate-constructible factor bases (`x-interval`, `Kummer/Dickson`) stay trapped near `Y_Poisson(lambda)` (within `+-3%..4%`), while only a discrete-log-oracle planted Bose-Chowla/greedy Sidon `B_m` set saturates `Y(V) = lambda` (`lambda <= 1`) `[pcc:unverified]`?
2. **Cross-Math L1 (Quenched cumulants and realizable coordinate tilt gain `G`):** Do the quenched cumulants `kappa_1..kappa_4` of `N_m(Q)` over `Q in E(F_p)` and the total-variation distance `TV(N_m, Poisson(lambda))` match the Poisson random-mapping law on coordinate bases, and can any degree-`d` (`d in {1, 2, 3}`) polynomial/Legendre coordinate filter `w(x(Q))` fitted on half of `E(F_p)` achieve a held-out decomposability tilt gain `G_hat = E_w[1_{N_m(Q) >= 1}] / E_uniform[1_{N_m(Q) >= 1}]` materially above `1.00` `[pcc:unverified]`?

## 2. Curve corpus and factor-base arms

1. **Curves (`6` ordinary prime-order instances):** For each `p in {4099, 16411, 65537}`, scan `b = 1, 2, ..., p - 1` and select the first `2` nonsingular curves `y^2 = x^3 + 3x + b` (`4 * 3^3 + 27 * b^2 != 0 mod p`, `j != 0, 1728`) whose exact point count `r = #E(F_p)` is prime and `r != p`. Let `G` be the lexicographically smallest affine point `(x, y)` on `E(F_p)` with `1 <= y <= (p - 1) / 2`, inducing the discrete-log table `log_G : E(F_p) -> Z/rZ` (`log_G(O) = 0`).
2. **Arities and budgets:**
   - `m = 2`: `B = floor(sqrt(r))` (`lambda = C(|V|, 2) / r ~ 0.50` for `|V| = B`).
   - `m = 3`: `B = floor(r^(1/3))` (`lambda = C(|V|, 3) / r ~ 0.13..0.15` for `|V| = B`).
3. **Four factor-base families (`48` exact census cells = `3` primes `x 2` curves `x 2` arities `x 4` bases):**
   - **`x_interval` (coordinate base, canonical sign, `|V| = B`):** Scan `x = 0, 1, ..., p - 1`; for each `x` with `x^3 + 3x + b` a non-zero square mod `p`, include the canonical lift `(x, y)` (`1 <= y <= (p - 1) / 2`) until `|V| = B` (`V cap (-V) = empty`).
   - **`kummer_dickson` (coordinate base, canonical sign, `|V| = B`):** Scan `u = 0, 1, ..., (p - 1) / 2` along the degree-2 Dickson/Kummer torus map `x(u) = (u^2 - 2) mod p`; for each distinct valid curve abscissa `x(u)` with `y != 0`, include the canonical lift `(x(u), y)` (`1 <= y <= (p - 1) / 2`) until `|V| = B` (`V cap (-V) = empty`).
   - **`sidon_bm` (Bose-Chowla + greedy Sidon `B_m` set in log space, theoretical oracle ceiling control, `|V| <= B`):** Choose the largest prime `q <= B` with `m * (q^m - 1) < r`, construct a primitive generator `theta` of `F_{q^m}^*` over `F_q`, form the exact Bose-Chowla `B_m` set `D_m(q) = { 1 <= a <= q^m - 1 : theta^a - theta in F_q }` (whose `m`-sums in `[m, m(q^m - 1)]` have zero wraparound modulo `r`), extend deterministically over `a = 1, ..., r - 1` up to cap `B` whenever adding `a` introduces zero `m`-sum collisions in `Z/rZ`, and map `V = { [a]G : a in L_Sidon }`.
   - **`random_negclosed` (negation-closed random control, `|V| = 2 * floor(B / 2)`):** Sample `k = floor(B / 2)` distinct affine `{+P, -P}` pairs uniformly without replacement from `E(F_p) \ {O}` via deterministic SplitMix64 streams derived from `SEEDS.json`, setting `V = union_{j=1}^k {P_j, -P_j}`.

## 3. Exact cyclic NTT census, quenched cumulants, and held-out coordinate tilt `G_hat`

1. **Exact all-target `N_m(Q)` via cyclic NTT convolution and Newton diagonal subtraction:**
   - Form the log-space indicator `A_1[t] = 1_{t in log_G(V)}` and power-sum histograms `A_k[t] = #{ v in log_G(V) : k v = t mod r }` (`k in {2, 3}`) over `t in {0, ..., r - 1}`.
   - Compute exact integer cyclic convolutions modulo `X^r - 1` using radix-2 NTT modulo `M = 998244353 = 119 * 2^23 + 1` (`g = 3`) at length `N_fft >= 2 r` (maximum unreduced coefficient `<= B^2 <= 65536 << M`, zero modular overflow) followed by cyclic folding mod `r`.
   - Apply Newton's elementary-symmetric identities over `Z`:
     - `m = 2`: `N_2(Q) = ((A_1 * A_1)[q] - A_2[q]) / 2` where `q = log_G(Q)`.
     - `m = 3`: `N_3(Q) = ((A_1 * A_1 * A_1)[q] - 3 * (A_1 * A_2)[q] + 2 * A_3[q]) / 6`.
   - Verify `sum_{Q in E(F_p)} N_m(Q) == C(|V|, m)` in every cell, and cross-check `100%` of cells at `p = 4099` (`16/16` curve-arity-base cells, `4099+` targets each) elementwise against naive `O(C(|V|, m))` subset enumeration (`0` target discrepancies required).
2. **Quenched cumulants and Poisson TV distance:**
   - Over all `r` targets `Q in E(F_p)` with uniform weight `1/r`, compute exact mean `kappa_1 = mu = lambda`, variance `kappa_2 = mu_2`, third cumulant `kappa_3 = mu_3`, fourth cumulant `kappa_4 = mu_4 - 3 * mu_2^2`, Fano dispersion ratio `kappa_2 / kappa_1`, Cauchy-Schwarz second-moment support bound `C(|V|, m)^2 / sum_Q N_m(Q)^2`, and total-variation distance
     `TV(N_m, Poisson(lambda)) = (1/2) * sum_{k >= 0} |P(N_m = k) - exp(-lambda) * lambda^k / k!|` (summing explicitly through `max_Q N_m(Q)` plus exact Poisson tail mass).
3. **Held-out degree-`d` (`d in {1, 2, 3}`) coordinate polynomial/Legendre tilt predictor:**
   - Partition the `(r - 1) / 2` sorted affine abscissae `x_0 < x_1 < ... < x_{M-1}` of `E(F_p) \ {O}` deterministically by parity: even-indexed abscissae (both `(x_{2j}, +y)` and `(x_{2j}, -y)`) form `E_train` (first half) and odd-indexed abscissae form `E_test` (held-out half). This ensures `|E_train| ~ |E_test| ~ (r - 1) / 2`, identical `[0, p)` coordinate support, and strict abscissa disjointness `x(E_train) cap x(E_test) = empty`.
   - For `u(x) = 2 x / (p - 1) - 1 in [-1, 1]`, Legendre polynomials `P_1(u) = u`, `P_2(u) = (3 u^2 - 1)/2`, `P_3(u) = (5 u^3 - 3 u)/2`, and multiplicative Legendre character `chi_p(z) = (z / p) in {-1, 0, +1}`, define nested feature bases:
     - `d = 1`: `[1, P_1(u(x)), chi_p(x)]`
     - `d = 2`: `[1, P_1(u(x)), P_2(u(x)), chi_p(x), chi_p(x^2 + 3)]`
     - `d = 3`: `[1, P_1(u(x)), P_2(u(x)), P_3(u(x)), chi_p(x), chi_p(x^2 + 3), u(x) * chi_p(x)]`
   - Fit ridge-regularized ordinary least squares (`alpha = 1e-6` on non-constant coordinates) on `E_train` against `1_{N_m(Q) >= 1}` to obtain predicted hit probability `s_hat_d(x)`.
   - Evaluate non-negative plug-in tilt weights `w_d(Q) = max(0, s_hat_d(x(Q)))` (fallback `1.0` if identically zero) on `E_test` and compute the held-out coordinate tilt gain:
     `G_hat(d) = (sum_{Q in E_test} w_d(Q) * 1_{N_m(Q) >= 1} / sum_{Q in E_test} w_d(Q)) / (sum_{Q in E_test} 1_{N_m(Q) >= 1} / |E_test|)`.
   - Also record natural-parameter Gibbs exponential replica tilt `G_hat_gibbs(d)` (`w_gibbs(Q) = exp(clamp((s_hat_d(x(Q)) - Y_train) / max(1e-6, Y_train * (1 - Y_train)), -3, 3))`) as a secondary diagnostic.

## 4. Controls, Otto harness, and Lean 4 formalization

- **Controls:**
  1. *Oracle positive ceiling control (`sidon_bm`):* verifies the pipeline detects collision-free Sidon yield elevation `Y(V) = lambda > 1 - exp(-lambda)` (`0` non-trivial collisions) `[pcc:unverified]`.
  2. *Predictor positive control (`planted_x_oracle`):* unit-tested and Otto-calibrated synthetic target `1_{x(Q) < p / 4}` verifying that the degree-`d` polynomial/Legendre tilt pipeline achieves `G_hat > 2.0` when genuine low-degree coordinate signal exists `[pcc:unverified]`.
  3. *Brute-force cross-check:* exact elementwise agreement between NTT cyclic Newton census and naive unordered `m`-subset enumeration across all `16` cells at `p = 4099` `[pcc:unverified]`.
  4. *A/A negative controls:* two distinct prime-order curves per prime plus Otto disjoint-seed A/A controls `[pcc:unverified]`.
- **Otto lab (`otto_lab/`):** Initialize with `/home/adamburan/work/otto/bin/otto`, register the research question and two preregistered hypotheses (`H1` testing M1 Poisson adherence vs Sidon yield gap; `H2` testing L1 held-out coordinate tilt excess vs calibrated `x`-oracle), execute `otto run`, `otto judge`, and verify `otto audit` passes.
- **Core Lean 4 (`lean/SidonCeiling.lean`):** Zero external dependencies (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only), proving:
  1. For non-negative integer counts `N_q`, `sum_q (if N_q > 0 then 1 else 0) <= sum_q N_q`, with equality if and only if `forall q, N_q <= 1` (the exact Sidon `B_m` condition).
  2. The Cauchy-Schwarz second-moment support bound `(sum_q N_q)^2 <= (count_{N_q > 0}) * (sum_q N_q^2)`.
