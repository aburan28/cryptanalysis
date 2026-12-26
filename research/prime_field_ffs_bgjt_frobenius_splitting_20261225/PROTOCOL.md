# Protocol: Prime-Field `E(F_p)` vs Small-Characteristic Function Field Sieve (`FFS`) & `BGJT` Frobenius-Splitting Wall

- **Study ID:** `PRIME-FUNCTION-FIELD-SIEVE-BGJT-FROBENIUS-SPLITTING-EC-20261225`
- **Spec ID:** `EXP-PFFS-001`
- **Wave:** 95B
- **Branch:** `research/prime-ffs-bgjt-frobenius-splitting-20261225`
- **Status:** Preregistered (Commit 1)

## 1. Research Question

Small-characteristic finite fields `F_{q^n}^*` fall to the Function Field Sieve (`FFS`, Adleman `L_{q^n}[1/3]`) and the Barbulescu-Gaudry-Joux-Thome (`BGJT`) quasi-polynomial algorithm (`n^{O(log n)}`) because elements are polynomials in `F_q[t]` with carry-free unique low-degree irreducible factorization AND Joux's Frobenius splitting identity `A(t)^q - A(t) = prod_{c in F_q} (A(t) - c)` generates `100%`-smooth degree-`1` relations without trial division `[pcc:unverified]`. This study tests empirically and formally why the entire `FFS`/`BGJT` quasi-polynomial engine collapses completely at extension degree `n = 1` on prime-field elliptic curves `E(F_p)` `[pcc:unverified]`.

## 2. Five-Panel Experimental Design

### Panel 1: Live Small-Characteristic `F_{2^n}^*` Function Field Sieve Positive Control A
- **Scope:** `12` binary extension fields `F_{2^n}^*` with `n in {11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22}`.
- **Method:** Zero-dependency exact `F_2[t]` polynomial arithmetic over primitive low-weight moduli `f(t) = t^n + h(t)`, exact enumeration of irreducible polynomials of degree `<= d(n)`, exact Coppersmith/FFS two-sided degree-halving relation collection using characteristic-2 Frobenius squaring `(a(t) t^m + b(t))^2 = a(t)^2 t^{2m} + b(t)^2 mod f(t)`, exact trial-division smoothness testing over `F_2[t]`, exact Gaussian elimination modulo the largest prime divisor `r | (2^n - 1)`, and exact individual-log descent for prime-subgroup targets `H = G_r^k`.
- **Matched Baseline:** Live `W = 16` cycle-free Pollard rho in `F_{2^n}^*` (full multiplicative group of order `2^n - 1`, `4` targets per field = `48` runs, plus exact subgroup verification).
- **Acceptance Criteria:** `12/12` (`100.0%`) live `F_{2^n}^*` prime-subgroup DLPs verified (`G_r^{k_rec} == H mod f(t)`), strictly sub-rho `FFS` OLS slope `< 0.35 << 0.50` vs matched `F_{2^n}^*` `W = 16` Pollard rho (`OLS ~ 0.50`) `[pcc:unverified]`.

### Panel 2: Live Joux / `BGJT` Frobenius Linear-Splitting Positive Control B
- **Scope:** `16` small-characteristic extension fields `F_{q^n}` across `q in {3, 5, 7, 11}` and `n in {3, 4, 5, 6}`.
- **Method:**
  - **2A (Joux-BGJT Frobenius Splitting Identity):** Across all `16` fields and `80` non-constant polynomials `A(t) in F_q[t]` per field (`1,280` total polynomials, degrees `1..3`), verify exact polynomial equality `A(t)^q - A(t) == prod_{c in F_q} (A(t) - c)` in `F_q[t]`, measuring `100.0%` splitting smoothness yield with zero trial division `[pcc:unverified]`.
  - **2B (Pinpointing / Frobenius-Representation Relations):** Construct exact Frobenius-representation polynomials `(h_0, h_1)` modulo irreducible `I(t)` of degree `n` over `F_q` satisfying `h_1(t) t^q == h_0(t) mod I(t)` (so `h_1(t) (t^q - t) == h_0(t) - t h_1(t) mod I(t)` and `(t + lambda)^{q^j} == (h_{0,j}(t) + lambda h_{1,j}(t)) / h_{1,j}(t) mod I(t)`), verify `100.0%` relation identities in `F_{q^n}^*`, and verify full-rank linear-factor relation matrices over `F_r` (`r | (q^n - 1)/(q - 1)`, `gcd(r, q - 1) = 1`) recovering exact linear-factor discrete logs on `16/16` fields `[pcc:unverified]`.

### Panel 3: Core Prime-Field Cold `E(F_p)` `n = 1` Collapse & Base-`B` Digit-Carry Wall
- **Scope:** `28` cold prime-order elliptic curves `E(F_p)` spanning `12b..18b` (`4` curves per bit-length `b in {12..18}`, prime order `N != p`, verified point counts), with `1,000` random cold targets `Q = [k]G` per curve (`28,000` targets total).
- **3A (`n = 1` Frobenius Annihilation Wall):** Verify live via square-and-multiply in `F_p` that `x(Q)^p - x(Q) == 0 mod p` and `pi_p(Q) == Q` on `28,000/28,000` (`100.0%`) cold targets, demonstrating that Fermat's Little Theorem annihilates Joux's splitting identity to `0 == 0 mod p` with zero non-trivial relations `[pcc:unverified]`.
- **3B (Base-`B` Digit-Polynomial Carry & Group-Law Failure):** Lift all `28,000` cold coordinates `x(Q) = sum c_j B^j` (`B in {2, 3, 5, 7}`) to `P_{Q,B}(t) in F_B[t]`. Measure:
  1. Valid `E(F_p)` group relations yielded by `F_B[t]`-smooth factorizations (`0/28,000` per base, `0/112,000` total) `[pcc:unverified]`.
  2. Scalar leakage from `P_{Q,B}(t)` degree, irreducibility, smoothness, and maximum irreducible factor degree via exact ROC `AUC` (vs `MSB(k)` and `LSB(k)`) and Miller-Madow bias-corrected `MI_bc` (`AUC ~ 0.50`, `MI_bc ~ 0.000` bits) `[pcc:unverified]`.
- **3C (Exact Carry-Propagation Failure Rate):** Across `28,000` random `(a, b) in F_p^2` (`1,000` per curve) and all `B in {2, 3, 5, 7}`, measure exact base-`B` polynomial multiplication mismatch `P_a(t) * P_b(t) != P_{a*b mod p}(t)` (`> 99.9%` mismatch) and addition mismatch `P_a(t) + P_b(t) != P_{a+b mod p}(t)` vs `0.0%` mismatch in carry-free `F_2[t]` `[pcc:unverified]`.

### Panel 4: End-to-End Live Benchmarks
- Compare five live arms on the same deterministic seeds:
  1. `f2n_ffs_poly_ic_subrho_control` (`12/12` verified, `OLS < 0.35 << 0.50`) `[pcc:unverified]`
  2. `joux_bgjt_frobenius_split_control` (`16/16` verified, `100.0%` splitting yield in `O(1)` per relation) `[pcc:unverified]`
  3. `cold_ec_pollard_rho_w16_neg` (`112/112` verified across `28` curves, `O(sqrt(N))`, `O(1)` RAM) `[pcc:unverified]`
  4. `cold_ec_digit_poly_ffs_probe` (`0/28` cold solves) `[pcc:unverified]`
  5. `cold_ec_frobenius_split_probe` (`0/28` cold solves) `[pcc:unverified]`

### Panel 5: Zero-Dependency Core Lean 4 Formalization
- `lean/FfsBgjtFrobeniusSplittingEcWall.lean` under `leanprover/lean4:v4.34.1`, zero external dependencies, `>= 120` public constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only, build `< 15 s`:
  - Carry-free `F_q[t]` degree additivity & characteristic-`p` Frobenius endomorphism `(f + g)^p = f^p + g^p`,
  - Exact Joux-BGJT Frobenius splitting polynomial identity `X^q - X = prod_{c in F_q} (X - c)` (proved concretely for `q = 2, 3, 5` and pointwise for every prime `q`),
  - Constructive Fermat's Little Theorem & `n = 1` Prime-Field Frobenius Annihilation Theorem (`x^p - x == 0 mod p` for all prime `p`, all `x`),
  - Base-`B` carry non-homomorphism theorem (`B in {2, 3, 5, 7}`) & carry propagation lower bound,
  - Generic square-root `Omega(sqrt(N))` wall & `secp256k1` `2^{256}` arithmetic certification `[pcc:unverified]`.

## 3. Hard Execution & Integrity Gates

- Zero external Rust crates (`#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` = `0` warnings).
- Mandatory timeouts: `timeout 15 cargo test --release` (`< 2 s`), `timeout 30 <binary>` (`< 5 s`, strictly `< 20 s`).
- Clean-tree `tools/benchrec.py` (`commit_dirty: false`), Otto certificate `verify` + `audit --reverify` exit `0`, `otto lint-prose REPORT.md` exit `0`, `REPORT.{md,svg,pdf}` all `< 64 KiB`.
- Every empirical metric tagged `[pcc:unverified]`; zero `PCC-*` IDs minted.
