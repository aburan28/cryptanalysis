# Protocol: Wave 51D — Prime-Field `E(F_p)` `F_2^b` Walsh–Hadamard / Goldreich–Levin Bit-Hardcore Audit & Resolution of `LEAD-EXO-hnp-advice-leakage` (`PRIME-WALSH-HARDCORE-HNP-20261225`)

- **Study ID:** `PRIME-WALSH-HARDCORE-HNP-20261225`
- **Experiment ID:** `EXP-PWHH-001`
- **Date Frozen:** `2026-12-25`
- **Seed Manifest:** `research/prime_field_walsh_hardcore_hnp_20261225/SEEDS.json` (immutable after Commit 1)
- **Target Lead:** `LEAD-EXO-hnp-advice-leakage` (`IDEA-20260904-f68c7f` `2*beta` conversion threshold and `IDEA-20260904-d84512` decompression-charged advice frontier)

## 1. Scientific Objective

This study closes the remaining unrun items of `LEAD-EXO-hnp-advice-leakage` on prime-order short-Weierstrass elliptic curves `E(F_p)` through three independent panels [pcc:unverified]:

1. **Panel 1 — Exact Full-Spectrum `F_2^b` Walsh–Hadamard (`FWHT`), Low-Degree Spectral Weight `W^{<= d}[f]`, and `F_2`-ANF Algebraic Degree Audit (`10..18b`):**
   Determines whether any bit-level linear correlation (Goldreich–Levin hardcore weakness), low-degree Boolean Fourier concentration (`W^{=1}, W^{<=2}, W^{<=3}`), or low-degree `F_2` Algebraic Normal Form (`ANF`) collapse exists between `b`-bit `x`-coordinates and discrete logarithm bits on prime-order `E(F_p)`.
2. **Panel 2 — Live `2*beta` Conversion Engine (`IDEA-20260904-f68c7f`) and Decompression-Charged Advice Frontier (`IDEA-20260904-d84512`):**
   - **Panel 2A:** Implements and checks end-to-end (`[k_rec]G == Q`) the shift-identity phase read-off + Kannan-embedding LLL HNP conversion (`IDEA-20260904-f68c7f`) and majority-vote random self-reduction conversion across `beta in {0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35}` on `16..26b` prime-order `E(F_p)`, measuring exact group operations, wall time, memory, and OLS scaling slope against matched `W = 16` cycle-free Pollard rho. Plugs Panel 1's actual measured cold `E(F_p)` bit-predicate exponent `beta_ols` / `beta_hat` into the conversion frontier [pcc:unverified].
   - **Panel 2B:** Measures the admissible advice compression exponent `gamma_C(V)` (`IDEA-20260904-d84512`) across `12..18b` ordinary, anomalous (`#E(F_p) = p` hard positive control via Smart p-adic formal-group logarithm), and null (`NULL-1`, `NULL-2`, `NULL-3`) tables; executes live `20..28b` E2E distinguished-point (DP) solves under checkpoint-stride decompression `m in {1, 2, 4, 8, 16}` measuring `S_comp * (T_online + T_decomp)^2 / N`; and evaluates the exact `secp256k1` (`256b`) Corrigan-Gibbs–Kogan / Fiat–Naor frontier [pcc:unverified].
3. **Panel 3 — Core Lean 4 Formalization (`lean/WalshHardcoreHnpConversion.lean`):**
   Targets `>= 35` constructive/algebraic theorems in zero-dependency Lean 4 (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only) covering `F_2^b` Walsh–Hadamard orthogonality, Parseval, involution, `F_2` Möbius involution, the exact `2*beta < 1/2 <-> beta < 1/4` conversion crossover and square-root bias obstruction, and decompression-charged advice conservation (`T_total = T_online + T_decomp`, stride conservation, and pigeonhole incompressibility) [pcc:unverified].

## 2. Panel 1 Design: Exact `F_2^b` FWHT and `F_2`-ANF Audit

### 2.1 Curve Ensemble (`36` Curves)
All curves are deterministically generated from `SEEDS.json` with `b`-bit primes `p in (2^{b-1}, 2^b)` for `b in {10, 12, 14, 16, 18}`:
- `j = 0`: `9` curves (`y^2 = x^3 + B`, prime order `N = #E(F_p)`), schedule `[10, 10, 12, 12, 14, 14, 16, 16, 18]`.
- `j = 1728`: `9` curves (`y^2 = x^3 + A x`, cofactor-2 `#E(F_p) = 2 N` with prime `N`, generator `G` of exact order `N`), schedule `[10, 10, 12, 12, 14, 14, 16, 16, 18]`.
- `generic`: `18` curves (`y^2 = x^3 + A x + B`, `A != 0, B != 0`, prime order `N = #E(F_p)`), schedule `[10x4, 12x4, 14x4, 16x4, 18x2]`.

### 2.2 Predicates and Domain Mapping
1. **Inverse bit-extraction predicates `f_j : F_2^b -> {-1, 0, +1}`:**
   Let `X_E = { x([k]G) : 1 <= k <= (N-1)/2 }` of exact cardinality `M_inv = (N-1)/2` and active density `alpha = M_inv / 2^b`. For each `x in X_E`, let `k_x = min(k, N - k) in {1, ..., (N-1)/2}` be its canonical discrete logarithm. Outside `X_E`, `f_j(x) = 0`. On `X_E`, `f_j(x) = (-1)^{bit_j(k_x)}`:
   - `inv_lsb`: `k_x & 1`
   - `inv_msb`: `1` iff `2 * k_x >= (N - 1) / 2` (balanced MSB half-cut of `[1..(N-1)/2]`)
   - `inv_mid`: `(k_x >> (b / 2 - 1)) & 1`
   - `inv_rudin_shapiro`: `popcount(k_x & (k_x >> 1)) & 1`
   - `inv_hw_mod2`: `popcount(k_x) & 1` (Thue–Morse parity)
2. **Forward coordinate-bit predicates `g_j : F_2^b -> {-1, +1}`:**
   Over `k in {0, ..., 2^b - 1}`, define `x_k = x([k mod N]G)` (with `x(O) = 0`) and `g_j(k) = (-1)^{bit_j(x_k)}`:
   - `fwd_lsb`: `x_k & 1`
   - `fwd_msb`: `(x_k >> (b - 1)) & 1`
   - `fwd_mid`: `(x_k >> (b / 2)) & 1`
   - `fwd_rudin_shapiro`: `popcount(x_k & (x_k >> 1)) & 1`
   - `fwd_hw_mod2`: `popcount(x_k) & 1`

### 2.3 Exact Observables, Nulls, and Positive Controls
- **Exact `2^b`-point FWHT:** `F(a) = sum_{x in F_2^b} f(x) (-1)^{<a, x>}` computed in exact 64-bit signed integer arithmetic, cross-checked against direct `O(2^b)` evaluation on `8` masks per curve (invalidation gate: any nonzero integer mismatch).
- **Exact Parseval Identity:** `sum_a F(a)^2 == 2^b * M` checked in exact `i128` arithmetic (`0` error) [pcc:unverified].
- **Goldreich–Levin Max Bias & Exponent:** `eps_max = max_{a != 0} |F(a)| / M`, `norm_max = max_{a != 0} |F(a)| / sqrt(M)`, empirical `beta_hat = -ln(eps_max) / ln(N)`, and OLS slope `beta_ols = -d ln(eps_max) / d ln(N)` across `10..18b`.
- **Low-Degree Spectral Weights:** `W^{=1}[f]`, `W^{<=2}[f]`, `W^{<=3}[f]` (excluding `a = 0` DC bias, normalized by total Parseval energy `2^b * M`).
- **Exact `F_2`-ANF Algebraic Degree:** `deg_{F_2}(f) = max { popcount(u) : ANF(f_bin)[u] = 1 }` via exact `F_2` Fast Möbius Transform on `f_bin : F_2^b -> {0, 1}`.
- **Matched `random_boolean_null` (`8` replicates per curve/domain):**
  - Inverse null: uniform random `{-1, +1}` values on the exact same active set `X_E`, zero outside `X_E`.
  - Forward null: uniform random `{-1, +1}` values on `Z/N` wrapped to `{0, ..., 2^b - 1}` mod `N`, matching the exact periodicity of `g_j(k mod N)`.
- **Positive Controls:**
  1. `F_p^*` multiplicative-group control: `g_mul(k) = (-1)^k = Legendre(g^k)` on `{0..2^b-1}` for all `36` primes (`eps_max = 1.0`, `W^{=1} = 1.0`, `deg_{F_2} = 1`, separation `> 50 sigma` on all `36` primes).
  2. Planted `F_2`-linear `eps`-noisy control on active elliptic support `X_E` across `eps in {0.05, 0.10, 0.15, 0.25}` (`f(x) = (-1)^{<a^*, x>}` flipped independently with probability `(1 - eps)/2`), verifying exact hidden mask `a^*` recovery and `> 50 sigma` separation at `b = 18, eps = 0.25`.
  3. Planted degree-2 quadratic ANF control `q(x) = (x_0 & x_1) ^ (x_2 & x_3)` on `{0..2^b-1}`, verifying exact `deg_{F_2}(q) = 2` and `W^{<=2}[q] = 1.0`.

## 3. Panel 2 Design: `2*beta` Conversion (`IDEA-20260904-f68c7f`) & Decompression-Charged Advice (`IDEA-20260904-d84512`)

### 3.1 Panel 2A — Live `2*beta` Conversion Engine
- **Ladder:** Prime-order `E(F_p)` at `b in {16, 18, 20, 22, 24, 26}`; `beta in {0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35}`; `4` independent targets per `(b, beta)` cell (`168` phase-readoff HNP solves + matched majority-vote HNP verification).
- **Algorithm 1 (`IDEA-20260904-f68c7f`):**
  1. Draw `L = 14` random multipliers `c_1, ..., c_L in Z/N \ {0}`.
  2. For each `c_i`, evaluate `M` real elliptic curve points `R_t = [j_t]G + [c_i]Q` (charged as real EC group operations) and query binary `{-1, +1}` oracle `v_beta(R_t)` whose exact DL-Fourier coefficient at frequency `a = 1` is `eps = N^{-beta}`.
  3. Estimate `Shat_{c_i} = (1/M) sum_t v_beta(R_t) e_N(-a j_t)` and read off `u_i = round((arg(Shat_{c_i}) / 2pi) * N) mod N` to `b_bits = 3` MSBs.
  4. Solve the `(L + 2) x (L + 2)` Kannan-embedding HNP lattice via exact integer-unimodular LLL (`delta = 0.99`), extract `k_cand`, and certify `[k_cand]G == Q`.
- **Distinct-Preimage & Frozen Fixture Controls (`IDEA-20260904-f68c7f`):**
  - Frozen parity fixture `v(k) = (-1)^k` verifies `|fhat((N-1)/2)| = 2/pi` within `1e-3`.
  - Distinct-preimage test at `b = 20, beta = 0.15`: compare pure phase-biased binary, Thue–Morse-perturbed, and Rudin–Shapiro-perturbed oracles at matched `eps`, checking equal query cost.
  - Majority-vote random self-reduction arm (`[r]G + [c]Q` noisy MSB oracle with advantage `eps = N^{-beta}`) verifies identical `2*beta` slope.
- **Incumbent Baseline:** Matched `W = 16` cycle-free Pollard rho (`16` targets per bit size across `16..26b`, 100% `[k_rec]G == Q` checked) [pcc:unverified].

### 3.2 Panel 2B — Decompression-Charged Advice Frontier (`IDEA-20260904-d84512`)
1. **Exhaustive `gamma_C(V)` Advice-Length Audit (`12..18b`):**
   - Curve types: `T1` (ordinary prime-order `E(F_p)`), `T2` (anomalous `#E(F_p) = p` hard positive control with Smart–Satoh–Araki–Semaev `Z/p^2 Z` formal-group logarithm `lambda_anom`), `NULL-1` (non-anomalous prime-order twin over the same prime `p`), `NULL-2` (matched-marginal shuffle of `T1`), `NULL-3` (random `V`).
   - Set designs `V` (`D = round(N^theta)`, `theta in {1/3, 1/2}`): `V1` (small `x`-interval), `V2` (QR subgroup/coset), `V3` (random subset).
   - Representation classes: `C1` (exact `F_p` Newton interpolating polynomial degree), `C2` (exact `F_N` Berlekamp–Massey linear complexity), `C3` (affine `k_v = a * lambda(v) + b mod N` over polylog library `{x, x^2, y, x/y, lambda_anom}`), `C4` (empirical Shannon entropy indicator).
2. **Live `20..28b` E2E DP-Table Tradeoff under Charged Decompression (`T_decomp`):**
   - Build real distinguished-point (DP) tables on prime-order `E(F_p)` (`b in {20, 22, 24, 26, 28}`), verify `8/8` E2E solves per `(b, stride)` cell across checkpoint strides `m in {1, 2, 4, 8, 16}` (`S_comp = S_raw / m`, charging decompression walk `T_decomp` to regenerate omitted checkpoints), and measure `S_comp * (T_online + T_decomp)^2 / N`.
3. **Cryptographic `secp256k1` (`256b`) Frontier Cost Table:**
   - Exact evaluation of `log2(S_comp * (T_online + T_decomp)^2)` across `log2(S) in {32, 48, 64, 80, 96}` comparing `gamma = 0` (measured cold `E(F_p)`), hypothetical `gamma in {0.10, 0.25, 0.50}`, and stride-compressed advice under charged `T_decomp`.

## 4. Panel 3 Design: Core Lean 4 Formalization

- File: `research/prime_field_walsh_hardcore_hnp_20261225/lean/WalshHardcoreHnpConversion.lean`
- Toolchain: `leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, no custom `axiom`, no `native_decide`.
- Minimum theorem count: `>= 35` theorems covering Boolean Walsh–Hadamard orthogonality, Parseval, involution, Möbius ANF involution, `2*beta < 1/2 <-> beta < 1/4` conversion crossover, `eps <= c * N^{-1/2} => Q = Omega(N)` obstruction, HNP modular residual bound, and decompression-charged advice conservation (`T_total = T_online + T_decomp`, stride conservation, and pigeonhole incompressibility).

## 5. Invalidation & Hygiene Rules

- `SEEDS.json` is frozen at Commit 1 and never modified thereafter.
- Any FWHT direct cross-check discrepancy (`!= 0`), any Parseval mismatch (`!= 0`), any failed `[k_rec]G == Q` verification in Panel 2A/2B, any failure of the `F_p^*` (`> 50 sigma`) or anomalous `#E(F_p) = p` (`gamma_C3 >= 0.90`) positive controls invalidates the study.
- Every empirical metric in `.md`, `experiment.yaml`, and PR prose carries `[pcc:unverified]`. Zero `PCC-*` IDs are minted.
