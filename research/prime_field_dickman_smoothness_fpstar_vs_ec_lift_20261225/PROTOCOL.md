# Protocol: Wave 70C — Prime-Field `F_p^*` Dickman–de Bruijn `rho(u)` Smoothness & Subexponential `L_p[1/2]` Index Calculus vs `E(F_p)` Non-Homomorphic Lift Obstruction (`PRIME-DICKMAN-SMOOTHNESS-FPSTAR-VS-EC-LIFT-20261225`)

- **Study ID:** `PRIME-DICKMAN-SMOOTHNESS-FPSTAR-VS-EC-LIFT-20261225`
- **Experiment ID:** `EXP-PDSF-001`
- **Date Frozen:** `2026-12-25`
- **Seed Manifest:** `research/prime_field_dickman_smoothness_fpstar_vs_ec_lift_20261225/SEEDS.json` (immutable after Commit 1)

## 1. Core Scientific Question

Why does **subexponential `L_p[1/2]` index calculus** decisively shatter `O(sqrt(N))` Pollard rho in prime-order multiplicative subgroups `G_q \subset F_p^*` (already beating rho by `5x..30x` at modest `30..34b` safe primes!), while every prime-field `E(F_p)` index-calculus method stalls at `Omega(N^{2/3})` or worse [pcc:unverified]?

This study isolates and proves—both empirically across `14..34b` safe primes and prime-order curves and formally in zero-dependency Lean 4—the **exact missing structural axiom**:
1. The canonical reduction `Z -> F_p^*` is a **small-height multiplicative monoid homomorphism**, so `B = p^{1/u}`-smooth integer lifts obey **Dickman–de Bruijn constant density `rho(u)`** (independent of `log_2 p`, OLS slope `~ 0.00`) AND carry `100.0%` exact multiplicative consistency (`(g^a mod p) * (g^b mod p) == g^{a+b} mod p`), turning integer prime factorizations directly into exact `mod q` linear relations [pcc:unverified].
2. Factoring `x([k]G)` in `Z` hits the **exact same Dickman density `rho(u)`** (`~ 1.00x` ratio, `max |Z| < 2.0`), yet possesses **`0.00%` group-homomorphic consistency** (`x(P + Q) != x(P) * x(Q) mod p`, `x(P + Q) != x(P) + x(Q) mod p`, and `0` prime-divisor inheritance beyond random `1/ell`), yielding **zero** group relations on `E(F_p)` [pcc:unverified].
3. True `E(F_p)` `m = 2` group smoothness (`P = P_1 + P_2` with `x(P_1), x(P_2) <= B = p^{1/u}`) lacks unbounded-arity multiplicative splitting, forcing existential `m = 2` density `1 - exp(-|FB|^2 / (2N)) ~ p^{2/u - 1} / 2` to decay exponentially in `log_2 p` for every sub-rho factor base (`u >= 3`, OLS slopes `-1/3` and `-1/2`; and `~ |FB|^2 / (2N)` at matched `L_p[1/2]` factor-base size), and random-pair `m = 2` split density `(|FB|/N)^2 / 2 ~ p^{2/u - 2} / 2` to decay with exact slope `-(2 - 2/u)` across `u in {2, 3, 4}`—falling orders of magnitude below constant Dickman `rho(u)` already by `24..28b` [pcc:unverified].

## 2. Panel 1 — Positive Control: Live Zero-Dep `F_p^*` `L_p[1/2]` Index-Calculus vs `F_p^*` Pollard Rho (`18..34b`)

### 2.1 Safe Prime Ensemble
For each bit length `b in {18, 20, 22, 24, 26, 28, 30, 32, 34}` (`9` bit sizes), deterministically generate from `SEEDS.json` a certified safe prime `p = 2q + 1 in (2^{b-1}, 2^b)` (both `p` and `q` proved prime via deterministic 64-bit Miller–Rabin) and a non-trivial pseudorandom generator `g = r^2 mod p` of the exact prime-order quadratic-residue subgroup `G_q \subset F_p^*` (`|G_q| = q`, verified `g != 1` and `g^q == 1 mod p`) [pcc:unverified].

### 2.2 Live Verified Solvers (All `#![forbid(unsafe_code)]`, Zero External Crates)
On `4` independent targets `h = g^{k^*} mod p` per bit size (`36` targets total across `18..34b`), run three live end-to-end solvers verifying `g^{k_rec} mod p == h` on `100.0%` of instances [pcc:unverified]:
1. **`fpstar_ic_direct` (Textbook Adleman `L_p[1/2]` IC with `1LP`):**
   - Factor base `FB = {small primes <= B}` (`|FB|` tuned to `L_p[1/2]` optimum across `18..34b`).
   - Relation collection via sequential `g^{a_t} mod p` (`1` modmul per step) with exact trial division over `FB` and `1`-Large-Prime (`1LP`, cofactor `<= B_lp`) birthday merging.
   - Exact sparse Markowitz Gaussian elimination `mod q` (handling `-1` via exact `F_p^* -> G_q` squaring projection `x |-> x^2`, where `phi(-1) == 0 mod q`), verifying `(g^{2 L_i} mod p) == (p_i^2 mod p)` for every solved `p_i in FB`.
   - Individual-log descent: find `s` such that `h * g^s mod p` is `B`-smooth -> `k_rec = (sum e_i L_i - s) mod q`.
2. **`fpstar_ic_ratrec` (Half-GCD Rational-Reconstruction `L_p[1/2]` IC with `1LP`):**
   - Same factor base `FB = {small primes <= B}` (smaller optimal `|FB|` tuned for `sqrt(p)` numerators/denominators).
   - For each `v = g^{a_t} mod p`, run half-GCD rational reconstruction to obtain `|r|, s <= sqrt(p)` with `g^{a_t} == +/- r / s (mod p)`, factor `|r|` and `s` over `FB` (plus `1LP`), solve `mod q` via exact sparse Markowitz elimination (`-1` cancels identically modulo odd prime `q`), and run rational-reconstruction descent `h * g^s == +/- r / t (mod p)` -> `k_rec = (sum e_i L_i - s) mod q`.
3. **`fpstar_rho_w16` (Matched Cold `W = 16` Pollard Rho in `G_q`):**
   - Cold `W = 16`-walk distinguished-point Pollard rho with `32`-entry `r`-adding table inside the exact same subgroup `G_q \subset F_p^*`, verifying `g^{k_rec} mod p == h`.

### 2.3 Fair Operation Accounting (`ops30` & Wall Time)
- Every modular multiplication `mod p`, every nonzero sparse linear-algebra `mod q` multiply-add, every modular inversion (`charged = 30` modmuls, matching `ops30` convention), and wall time in microseconds are recorded.
- Both `group_la_ops` (modular `mod p` + `mod q` arithmetic + descent) and `wall_us` are compared head-to-head against `fpstar_rho_w16`, with OLS slopes fitted over `log_2(ops)` vs `log_2(q)` across `18..34b`.

## 3. Panel 2 — Dickman `rho(u)` Smoothness vs Coordinate-Factoring Mirage vs True `E(F_p)` Group Smoothness (`16..28b`)

For each bit size `b in {16, 18, 20, 22, 24, 26, 28}` (`7` bit sizes), pair the exact safe prime `p = 2q + 1` with a certified prime-order short Weierstrass curve `E(F_p): y^2 = x^3 + A x + B` over the **exact same prime `p`** (`#E(F_p) = N` prime, verified by BSGS point counting + `[N]G = O`) and evaluate across `u in {2, 3, 4}` (`B = floor(p^{1/u})`) [pcc:unverified]:
1. **`F_p^*` `Z`-Smoothness (`50,000` samples per `b`, exact largest prime factor `P^+(g^k mod p)`):**
   - Measure empirical `Pr(P^+(g^k mod p) <= B)` vs analytical Dickman–de Bruijn `rho(2) = 0.306853`, `rho(3) = 0.048608`, `rho(4) = 0.004911`.
   - Verify `100.0%` exact multiplicative homomorphism `(g^a mod p) * (g^b mod p) mod p == g^{(a+b) mod q} mod p` across `20,000` random pairs per `b` (`140,000` pairs total) and `100.0%` exact `Z`-factorization relation lift `prod p_i^{e_i} mod p == g^k mod p` on all smooth hits.
2. **`E(F_p)` Coordinate-Factoring Mirage (`50,000` samples per `b`, exact `P^+(x([k]G))`):**
   - Measure empirical `Pr(P^+(x([k]G)) <= B)` vs `F_p^*` and Dickman `rho(u)` (`ratio ~ 1.00x`, `max |Z| < 2.0`, `OLS slope ~ 0.00`).
   - Run the **Homomorphism & Prime-Divisor Inheritance Audit** across `20,000` random pairs `(P, Q)` per `b` (**`140,000` triples `(P, Q, P+Q)` total**): measure exact rates of `x(P + Q) == x(P) * x(Q) mod p`, `x(P + Q) == (x(P) + x(Q)) mod p`, and conditional `gcd(x(P), x(Q))` prime-divisor survival `ell | x(P + Q)` given `ell | gcd(x(P), x(Q))` for `ell in {2, 3, 5}` (expected null `1/ell`).
3. **True `E(F_p)` `m = 2` Group Smoothness (`FB_EC(B) = {P in E(F_p) : 1 <= x(P) <= B}`):**
   - Measure **existential `m = 2` group smoothness** `Pr(exists P_1, P_2 in FB_EC(B) : P_1 + P_2 = P)` for `u in {2, 3, 4}` (exact `P - P_1 in FB_EC(B)` lookup across `4,000` random targets at `u = 3, 4` and `400..2,000` targets at `u = 2`, plus matched-`|FB|` `L_p[1/2]` factor-base density `|FB|^2 / (2N)`).
   - Measure **random-pair `m = 2` split smoothness** `Pr(P_1 in FB_EC(B) and P - P_1 in FB_EC(B)) = (|FB|/N)^2` (and unordered `(|FB|/N)^2 / 2 ~ p^{2/u - 2} / 2`) across `u in {2, 3, 4}`, confirming exact exponential OLS decay slopes `-(2 - 2/u)` (`-1.00, -1.333, -1.500`) alongside existential sub-rho decay slopes `-1/3` (`u = 3`) and `-1/2` (`u = 4`).

## 4. Panel 3 — Unified 4-Way Crossover Benchmark (`14..34b`)

Across `b in {14, 16, 18, 20, 22, 24, 26, 28, 30, 32, 34}` (`11` bit sizes, matched safe prime `p = 2q + 1` and prime-order curve `E(F_p)` over the same `p`), run all four live verified solvers on one unified `ops30` & wall-time complexity ladder (`100.0%` verified `g^{k_rec} == h` / `[k_rec]G == Q`) [pcc:unverified]:
1. `fpstar_ic_direct` & `fpstar_ic_ratrec` (`F_p^*` `L_p[1/2]` IC): `14..34b` (local OLS slope `~ 0.25..0.34`, bending downward and shattering `F_p^*` rho above `~ 22..24b`).
2. `fpstar_rho_w16` (`F_p^*` `W = 16` Pollard rho): `14..34b` (OLS slope `~ 0.50`).
3. `ec_rho_w16` (`E(F_p)` `W = 16` Pollard rho, Montgomery batch inversion `W = 16`): `14..34b` (OLS slope `~ 0.50`).
4. `ec_ic_m2` (`E(F_p)` `m = 2` table Index Calculus with `K = round(0.8 * N^{1/3})`, signed weighted Union-Find exact `O(K)` `mod N` linear algebra, and individual-log descent `[s]G + Q = +/- P_u +/- P_v`): live verified across `14..30b` (and `32b` single-target live verification if within `< 20 s` budget; exact `Theta(N^{2/3})` scaling, OLS slope `>= 0.65`, diverging strictly above `E(F_p)` rho on every bit size `>= 16b`).

## 5. Panel 4 — Zero-Dep Core Lean 4 Formalization (`lean/DickmanSmoothnessFpstarVsEcLift.lean`)

- Toolchain: `leanprover/lean4:v4.34.1`, zero external dependencies (`lake build < 15 s`), `>= 65` constructive proved theorems, `0 sorry`, `0` custom axioms, no `native_decide` [pcc:unverified].
- Formalizes:
  1. Exact `Z -> F_p^*` multiplicative-homomorphism relation lifting (`prod p_i^{e_i} == g^a mod p => sum e_i * dlog(p_i) == a mod q`), plus safe-prime sign cancellation (`(-1)^2 = 1 => phi(-1) = 0 mod q`) and rational-reconstruction lifting (`g^a * s == +/- r mod p => sum e_i L_i == a mod q`).
  2. Exact individual-log descent (`h * g^s == prod p_i^{e_i} mod p => dlog(h) == sum e_i L_i - s mod q`).
  3. Explicit non-multiplicativity and non-additivity obstruction of `x(P + Q)` on short Weierstrass elliptic curves (concrete verified rational & finite-field counterexamples proving `x(P + Q) != x(P) * x(Q)` and `x(P + Q) != x(P) + x(Q)`).
  4. Dickman constant-density (`u = 2, 3, 4`) vs polynomial `p^{-(1 - m/u)}` and `p^{-(m - m/u)}` asymptotic separation theorems: proving `E(F_p)` group smoothness falls strictly below ANY positive constant `c > 0` for all sufficiently large `p`.
  5. Exact `L_p[1/2] < O(p^{1/2}) < Omega(p^{2/3})` complexity hierarchy (`m = 2` table-IC `K^2 + N/K >= 2^{2/3} N^{2/3}` AM-GM lower bound vs `sqrt(N)` Pollard rho vs subexponential `L_p[1/2]`).

## 6. Invalidation & Hygiene Rules

- `SEEDS.json` is frozen at Commit 1 and never modified thereafter.
- Any unverified DLP solution (`g^{k_rec} != h mod p` or `[k_rec]G != Q`) in Panel 1 or Panel 3 invalidates the study.
- Any `F_p^*` multiplicative homomorphism mismatch (`!= 100.0%`) or `F_p^*` `L_p[1/2]` IC failing to beat `F_p^*` Pollard rho at `30..34b` invalidates the positive control.
- Every empirical number, ratio, exponent, and finding in `.md`, `experiment.yaml`, and PR prose carries `[pcc:unverified]`. Zero `PCC-*` IDs are minted.
