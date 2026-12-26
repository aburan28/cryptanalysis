# Preregistered Protocol: Prime-Field `E(F_p)` Monsky–Washnitzer Cohomology, Kedlaya Frobenius Matrix, & `p`-adic Coleman Integral Wall (`EXP-PMWK-001`)

- **Campaign Slug:** `PRIME-P-ADIC-COHOMOLOGY-MONSKY-WASHNITZER-KEDLAYA-EC-WALL-20261225`
- **Experiment ID:** `EXP-PMWK-001`
- **Wave:** `102A`
- **Branch:** `research/prime-monsky-washnitzer-kedlaya-cohomology-ec-20261225`
- **Directory:** `research/prime_field_monsky_washnitzer_kedlaya_cohomology_ec_20261225`
- **Frozen Seeds:** [SEEDS.json](file:///home/adamburan/work/wt-prime-monsky-washnitzer-kedlaya-cohomology-ec-20261225/research/prime_field_monsky_washnitzer_kedlaya_cohomology_ec_20261225/SEEDS.json)

## 1. Scientific Objective

This study tests and formally certifies the exact structural boundary between **`p`-adic rigid / Monsky–Washnitzer cohomology (`H^1_{MW}(E_0; Q_p)`)** for point counting and anomalous-curve ECDLP vs. **cold non-anomalous prime-order `E(F_p)` ECDLP**:

1. Kedlaya's algorithm lifts Frobenius `sigma(x) = x^p` on the dagger-completed coordinate ring of `E / Z_p : y^2 = f(x) = x^3 + a*x + b` and reduces `sigma(dx/(2y))` and `sigma(x*dx/(2y))` via Griffiths–Dwork differential reduction onto the 2-dimensional cohomology basis `{omega_0 = dx/(2y), omega_1 = x*dx/(2y)}` [pcc:unverified], yielding the exact `2 x 2` Frobenius matrix `M_F` with `Tr(M_F) = t` and `det(M_F) = p` (`#E(F_p) = p + 1 - t`), while Deuring's Hasse invariant `A_p = [x^{p-1}] (x^3 + a*x + b)^{(p-1)/2} mod p` equals `t mod p` [pcc:unverified].
2. When `A_p == 1 mod p` (`#E(F_p) = p`, anomalous curves), the `p`-adic formal group kernel `E_1(Z/p^2 Z) ~= Z/pZ` receives a non-trivial additive homomorphism from `E(F_p)` via multiplication by `p` on any non-canonical lift `E_tilde / (Z/p^2 Z)` (equivalently Smart's `p`-adic Coleman / formal elliptic logarithm), breaking ECDLP in `O(log p)` operations [pcc:unverified].
3. On cold non-anomalous prime-order `E(F_p)` curves (`#E(F_p) = N` prime, `gcd(N, p) = 1`, `A_p not in {0, 1} mod p`), this study tests and proves three independent structural obstructions:
   - **Curve-only invariance of `H^1_{MW}(E)`:** `M_F`, `t`, and `A_p` depend exclusively on `(a, b, p)` and have exact `0` dependence on any target point `Q = [k]G` [pcc:unverified].
   - **Exact coprime-torsion Coleman-integral annihilation:** Because `gcd(N, p) = 1`, the short exact sequence `0 -> E_1(Z/p^2 Z) -> E_tilde(Z/p^2 Z) -> E(F_p) -> 0` splits uniquely (`E_tilde(Z/p^2 Z) ~= Z/NZ + Z/pZ`). The unique `N`-torsion Teichmüller lift `Q_Teich = [p^{-1} mod N] * ([p] Q_lift)` satisfies `[N] Q_Teich = O` in `E_tilde(Z/p^2 Z)`, forcing `int_O^{Q_Teich} omega_0 == 0 mod p` identically on `100%` of targets [pcc:unverified], while arbitrary non-Teichmüller lifts inject an exact uniform `Z/pZ` one-time pad (and naive zero-shift lifts `x_Q + 0*p` break additivity mod `p^2`), yielding `0` bits of mutual information with `k` [pcc:unverified].
   - **Basis 1-form evaluation independence:** Evaluating the rational Monsky–Washnitzer basis 1-form coefficients `u_0(Q) = (2 y_Q)^{-1} mod p`, `u_1(Q) = x_Q / (2 y_Q) mod p`, `u_2(Q) = x_Q^2 / (2 y_Q) mod p`, and their Legendre symbols `(u_j(Q) / p)` over cold prime-order targets leaks zero statistically distinguishable information about `k` (`AUC ~ 0.50`, `MI_bc ~ 0.000` bits, `max |Z| < 3.5`) [pcc:unverified].

## 2. Five-Panel Experimental Design

All native experiments are implemented in a single zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`), driven deterministically by `SEEDS.json` (`splitmix64`), with exact integer arithmetic (`u64`/`u128`) and complete projective Renes–Costello–Batina (RCB) group law over `Z/p^2 Z` (exception-free for odd-order curves).

### Panel 1: Positive Control A — Exact Deuring Hasse Invariant `A_p` & Exact `Z/p^2 Z` Kedlaya Monsky–Washnitzer `2 x 2` Frobenius Matrix `M_F`

- **Panel 1A (`24` prime curves, `p in [101, 2003]`):** `14` ordinary non-anomalous curves, `5` supersingular curves (`t = 0`), and `5` anomalous curves (`t = 1`) [pcc:unverified].
  - Compute exact `#E(F_p)` by exhaustive Legendre summation over `x in F_p`, giving exact `t = p + 1 - #E(F_p)`.
  - Compute exact Deuring Hasse invariant `A_p = [x^{p-1}](x^3 + a*x + b)^{(p-1)/2} mod p` in `O(p)` modular arithmetic using exact multinomial coefficients `sum_{j=ceil(m/2)}^{floor(2m/3)} binom(m, j) * binom(m-j, 2m-3j) * a^{2m-3j} * b^{2j-m} mod p` where `m = (p-1)/2`.
  - Verify `24/24` (`100.0%`) exact congruence `A_p == t mod p`, `5/5` supersingular iff `A_p == 0 mod p` (`0` false positives), and `5/5` anomalous iff `A_p == 1 mod p` (`0` false positives) [pcc:unverified].
- **Panel 1B (`16` small prime curves, `p in [11, 59]`):**
  - Run exact Kedlaya Monsky–Washnitzer cohomology in `Z/p^M Z` (`M = 6`, series truncation `K_MAX = 3`, retaining full `p^2` precision after all vertical and horizontal `p`-divisions).
  - Precompute Bézout polynomials `R(x) f(x) + S(x) f'(x) = 1` over `Z/p^M Z`, form `D(x) = f(x^p) - f(x)^p`, expand `p * x^{i*p + p - 1} * sum_{k=0}^{3} binom(-1/2, k) * D(x)^k * y^{-p(2k+1)} dx` for `i in {0, 1}`, and apply exact vertical Griffiths–Dwork reduction followed by horizontal reduction `2 d(x^n y) = ((2n+3) x^{n+2} + (2n+1) a x^n + 2n b x^{n-1}) dx/y == 0` down to `{dx/y, x*dx/y}` mod `p^2`.
  - Verify `16/16` (`100.0%`) exact `Tr(M_F) == t mod p^2` AND `det(M_F) == p mod p^2` (exact Weil characteristic polynomial `X^2 - t*X + p mod p^2`) [pcc:unverified].

### Panel 2: Positive Control B — Live Hasse-Invariant `A_p == 1` Anomalous Classifier & `O(log p)` Smart `p`-adic Coleman Integral Break

- **Dataset:** `16` CM-constructed anomalous prime curves (`#E(F_p) = p`, `4` at `12b`, `3` each at `14b, 16b, 18b, 20b`) with `4` deterministic targets per curve (`64` exact ECDLPs) [pcc:unverified].
- **Checks:**
  - Verify `16/16` (`100.0%`) satisfy both exact `#E(F_p) = p` (`t = 1`, `[p]G = O`) AND exact Deuring Hasse invariant `A_p == 1 mod p` [pcc:unverified].
  - Solve all `64/64` (`100.0%`) targets via exact `Z/p^2 Z` Smart formal elliptic logarithm / Coleman integral (`psi(P) = (-X/Y mod p^2)/p` on `[p]P_lift`, recovering `k_rec = psi([p]Q_lift) * psi([p]G_lift)^{-1} mod p`) and independently verify `[k_rec]G == Q` on `E(F_p)` [pcc:unverified].
  - Benchmark head-to-head against matched `W = 16` negation Pollard rho (`64/64` verified solves on the same `64` targets), measuring log-log OLS scaling slopes and `20b` speedup ratio (`> 10x` in group ops) [pcc:unverified].

### Panel 3A: Exact Curve-Only `H^1_{MW}(E)` Invariance & Non-Anomalous `p`-adic Coleman Integral Annihilation Wall

- **Dataset:** `28` cold prime-order `E(F_p)` curves (`7` each at `12b, 14b, 16b, 18b`), `1,000` deterministic targets `Q = [k]G` per curve (`28,000` cold targets total) [pcc:unverified].
- **Checks:**
  - Verify `28/28` curves satisfy `gcd(N, p) = 1`, `t != 1 mod p` (`0/28` anomalous), `t != 0 mod p` (`0/28` supersingular), and exact curve-only invariance of `(A_p, t, N)` (`0` dependence on `Q`) [pcc:unverified].
  - For all `28,000` targets:
    1. Construct an arbitrary lift `Q_lift_rand = (x_Q + u_Q*p, y_tilde)` (`u_Q` uniform in `F_p`) and compute the exact unique `N`-torsion Teichmüller lift `Q_Teich = [p^{-1} mod N] * ([p] Q_lift_rand)` in `E_tilde(Z/p^2 Z)`.
    2. Verify `red_p(Q_Teich) == Q` AND `[N] Q_Teich = O` in `E_tilde(Z/p^2 Z)`, certifying `int_O^{Q_Teich} omega_0 = psi([N] Q_Teich) == 0 mod p` on `28,000/28,000` (`100.0%`) targets [pcc:unverified].
    3. Also compute `psi_rand = psi([N] Q_lift_rand)` (random non-Teichmüller lift) and `psi_zero = psi([N] Q_lift_zero)` (deterministic `u_Q = 0` lift `x_Q + 0*p`) and audit against `k = dlog_G(Q)` via `16`-bin Miller–Madow bias-corrected mutual information `MI_bc` (bits), bit-MSB ROC `AUC`, Pearson `|r|` / Z-score, and Smart-ratio guess recovery (`0/28` curves solved) [pcc:unverified].

### Panel 3B: Cold `E(F_p)` Monsky–Washnitzer Basis 1-Form Evaluation Independence Wall

- **Dataset:** Same `28` cold prime-order `E(F_p)` curves (`12..18b`, `28,000` targets `Q = [k]G`) [pcc:unverified].
- **Observables evaluated at `Q = (x_Q, y_Q)`:**
  - `u_0(Q) = (2 y_Q)^{-1} mod p` (coefficient of `omega_0 = dx/(2y)`),
  - `u_1(Q) = x_Q * (2 y_Q)^{-1} mod p` (coefficient of `omega_1 = x*dx/(2y)`),
  - `u_2(Q) = x_Q^2 * (2 y_Q)^{-1} mod p` (first reduced higher form `x^2 dx/(2y)`),
  - Legendre characters `chi_0(Q) = (u_0(Q)/p)`, `chi_1(Q) = (u_1(Q)/p)`, `chi_2(Q) = (u_2(Q)/p)`.
- **Statistical audit:** For each curve and observable vs `k`, compute ROC `AUC` predicting `k >= N/2`, `16`-bin Miller–Madow `MI_bc` (bits), and standardized Z-scores (`(AUC - 0.5)/se` and Legendre balance Z-score); also check `0/28` cold ECDLP solves from linear/threshold 1-form predictors [pcc:unverified].

### Panel 4: E2E Head-to-Head Benchmarks

- Across all `28` cold prime-order `E(F_p)` curves (`12..18b`, `4` targets/curve = `112` cold ECDLPs) [pcc:unverified]:
  - **`pollard_rho_w16` (negation equivalence-class `W = 16` Pollard rho, `O(1)` memory):** verify `112/112` (`100.0%`) exact `[k_rec]G == Q` recoveries, log-log OLS ops slope `~ 0.50`, and `O(1)` walk-state memory [pcc:unverified].
  - Compare against: (a) Monsky–Washnitzer `M_F` / Hasse `A_p` (`0/28` cold curves solved), (b) `A_p == 1` Smart Coleman log (`64/64` anomalous positive control, `0/28` cold curves solved), and (c) cold MW 1-form probes (`0/28` cold curves solved) [pcc:unverified].

### Panel 5: Core Lean 4 Formalization

- File: `lean/MonskyWashnitzerKedlayaCohomologyEcWall.lean` (pure Core Lean 4 `v4.34.1`, zero Mathlib, `0 sorry`, standard axioms `[propext, Quot.sound]` only, `lake build < 15 s`) [pcc:unverified].
- Prove `>= 150` public constructive theorems covering [pcc:unverified]:
  1. **Coprime-Torsion Coleman-Integral Annihilation (`coleman_integral_vanishes_on_coprime_torsion`):** For every additive map `f : Z -> Z` (mod `p^k`) factoring through `Z/NZ` with `gcd(N, p) = 1`, `f(x) == 0 mod p^k` identically for all `x` and all `k >= 1` via Bézout identity `N*u + p^k*v = 1`.
  2. **Exact `2 x 2` Cayley–Hamilton Theorem:** Over any commutative ring `R`, every `2 x 2` matrix `M` satisfies `M^2 - Tr(M)*M + det(M)*I = 0`, specializing directly to the Monsky–Washnitzer Frobenius matrix `M_F` (`Tr = t, det = p`).
  3. **Exact Curve-Level Invariance & Zero-Dependence Theorems:** Any curve-only invariant `I(a, b, p)` (including `M_F`, `t`, `A_p`) is constant with respect to `k` and induces zero variance / zero mutual information on discrete-log distributions.
  4. **Concrete `secp256k1` Certification:** Exact `gcd(secp256k1_N, secp256k1_P) = 1`, `secp256k1_N != secp256k1_P`, exact Coleman-integral annihilation for all `p^k` (`k >= 1`), and `2^{128}` Pollard rho square-root work floor (`secp256k1_N > 2^{255}`).

## 3. Invalidation & Censoring Rules

- **Invalidation:** Any failure of exact `A_p == t mod p` (`< 24/24`), exact `Tr(M_F) == t mod p^2` or `det(M_F) == p mod p^2` (`< 16/16`), exact anomalous Smart solve (`< 64/64`), exact `[k_rec]G == Q` verification on Pollard rho (`< 112/112` cold or `< 64/64` anomalous), exact Teichmüller lift annihilation (`< 28,000/28,000`), or Lean axiom/sorry contamination invalidates the run.
- **Censoring:** All native tests are wrapped in `timeout 15`, binaries in `timeout 30`, and `lake build` in `timeout 120`. Any timed-out step is recorded as `censored` and never silently dropped.
