# Protocol: Complete Joux–Vitse `E(F_{p^6})` Weak-Class Genus-3 Cover Sieve with Fully Charged `2`-Isogeny Walk, Cover F4/LA/Hash Additions, `GAE` Band `w in {0, 0.1, 1}`, & Matched `W = 16` Pollard Rho (`FP6-JV-WALK-CHARGED-AUDIT-20261225`)

**Study ID:** `FP6-JV-WALK-CHARGED-AUDIT-20261225`  
**Lead Resolved:** `LEAD-TRF-jv-sieve-fp6-weak-class`  
**Status:** Preregistered before implementation and measurement (Commit 1).  
**Scope:** Public synthetic elliptic curves `E(F_{p^6})` over composite degree-6 extension fields (`q = p^2`, `F_{p^6} = F_{q^3}`) with full rational `2`-torsion (`#E = 4l`, `l` odd prime). Explicitly separates:
1. **Weak-class target regime** (`E` already in the Joux–Vitse weak class `y^2 = x(x - alpha)(x - sigma(alpha))`),
2. **Generic full-`2`-torsion curve regime** (charging the `2`-isogeny and `2,3`-isogeny walk `E -> E_weak` into the weak class), and
3. **Prime-field non-transfer** (`E(F_p)`, `n = 1`: `transfers_to_prime_field_fp: false`).

No real-world or prime-field curve security claim is made. Every empirical count, ratio, exponent, or finding is tagged `[pcc:unverified]`. Zero `PCC-*` IDs are minted.

---

## 1. Research Questions

- **Q1 (Weak-Class Fully Charged Sub-Rho Crossover):** On weak-class `E(F_{p^6})` curves (`p in {17, 37, 53, 101}` full E2E DLP solves + `p in {251, 509, 1009, 1511, 1823}` live calibrated sieve/F4/LA/rho ladder), when ALL cover-side field additions, F4/Macaulay Nagao descent additions, sparse `2`-core / Wiedemann linear-algebra additions, and sieve hash/table lookups are explicitly emitted and charged across the Section 5a `GAE` band `w in {0, 0.1, 1}` (both `U1` textbook affine `c_add_e = 331` and `U2` tuned `W = 16` batched Karatsuba rho), does `cover_full_charged / rho` remain strictly below `1.0` at `p in {1009, 1511, 1823}` `[pcc:unverified]`?
- **Q2 (Generic-Curve `2`-Isogeny / `2,3`-Isogeny Walk Density, Volcano Obstruction, and Walk-Charged Ratio):** Among generic full-`2`-torsion curves `E: y^2 = (x - e_1)(x - e_2)(x - e_3)` over `F_{p^6}`, what is the exact algebraic and empirical density of the JV weak locus (`N_{F_{q^3}/F_q}(c) = 1`), what is the `2`-isogeny volcano crater obstruction for `#E = 4l` curves, and does `(walk_to_weak + cover_full_charged) / rho` stay below `1.0` or move above `1.0` across `w in {0, 0.1, 1}` at `p in {1009, 1511, 1823}` `[pcc:unverified]`?
- **Q3 (Prime-Field Non-Transfer & Formal Algebraic Certification):** Why does the JV genus-3 cover over `F_{p^2}` structurally fail to transfer to prime-field `E(F_p)` (`n = 1`), what is the exact factor-base / sparse-LA exponent trade-off (`|F| ~ p/2` giving `O(p^2) < O(p^3)` vs naive `|V| ~ p^2` giving `O(p^4) > O(p^3)`), and can these structural, cost, and walk-crossover bounds be proved in zero-dependency core Lean 4 (`v4.34.1`, `>= 32` theorems, `0 sorry`) `[pcc:unverified]`?

---

## 2. Exact Field Tower, Arithmetic Counters, and Units

### 2.1 Field Tower `F_p -> F_{p^2} -> F_{p^6}`
- Base field `F_p` for odd prime `p > 3`.
- Quadratic extension `F_{p^2} = F_p[t] / (t^2 - omega)` where `omega` is the least quadratic non-residue in `2..p`.
- Cubic extension `F_{p^6} = F_{p^2}[u] / (u^3 - s)` where `s in F_{p^2}^*` is the first cubic non-residue (`s^{(p^2 - 1)/3} != 1`, always existing for `p > 3` since `3 | p^2 - 1`), with `q`-Frobenius `sigma(x) = x^{p^2}` acting by `sigma(u) = zeta * u` (`zeta = s^{(p^2-1)/3}`).

### 2.2 Explicit Zero-Gap Operation Counters
Every operation in the Rust crate increments exact `Cell<u64>` counters across three orthogonal classes:
1. **`fp_muls`**: `F_p` mul = `1`, `F_p` inv = `16` (matching `jv_cover.rs` / `jv_sieve.rs`), `F_{p^2}` mul = `5`, `F_{p^2}` inv = `21`, `F_{p^6}` mul = `55` (schoolbook `9 F_{p^2} muls + 2 reductions`), `F_{p^6}` inv = `166` (`sigma`, `sigma^2`, `2 F_{p^6} muls`, `1 F_{p^2} inv`, `3 F_{p^2} scales`). One affine `E(F_{p^6})` addition costs exactly `c_add_e = 166 + 2*55 + 55 = 331` `F_p` mults (`1 GAE`).
2. **`fp_adds`**: Every `F_p` addition, subtraction, and negation across tower arithmetic, curve arithmetic, polynomial arithmetic, JV sieve enumeration/line-search, Nagao Weil-restriction / F4 Macaulay elimination, sparse LA mod `l` (priced at `6` `F_p` adds per 64-bit word add for `l ~ p^6/4`), and isogeny walk Vélu/sqrt/root-finding.
3. **`native_ops`**: Every table lookup, counter increment, hash lookup, DP check, canonical comparison, sparse index lookup, and cycle check across both cover/walk and Pollard rho.

### 2.3 Comparison Units & Section 5a `GAE` Band (`w in {0, 0.1, 1}`)
Following `research/jv_sieve_line_vs_rho_20261103/PROTOCOL.md`:
- **`U1` (textbook affine rho):** `c_add_e = 331` `F_p` mults per rho step; `S = total_muls / (331 * sqrt(l))`.
- **`U2` (tuned `W = 16` batched Karatsuba rho):** Karatsuba `F_{p^2}` (`3` muls + `1` omega scale = `4`) and `F_{p^6}` (`6` `F_{p^2}` muls + `2` reductions = `8 F_{p^2}` muls = `32` `F_p` muls) + Montgomery batch inversion (`W = 16`: `3(W-1)/W` muls + `1/W` inv) giving tuned per-step cost `c_tuned` (calibrated live in Rust, `~ 138..195` `F_p` mults, and also reported against the historical `U2 = U1 / 2.40` reference!).
- **`S+ / (rho S+)` (like-for-like 1:1 mult+add+native):** every `fp_add` and `native_op` priced at `1` `F_p` mul on both arms.
- **Section 5a `GAE` Band (`w in {0, 0.1, 1}`):**
  - `ratio_w = (M_cover / 331 + w * N_cover) / (M_rho / 331 + w * N_rho)`, reported for BOTH:
    - **Layer B (native table/hash/control ops only):** `N = native_ops` on both arms;
    - **Layer A+ (fully charged additions + native ops):** `N = fp_adds + native_ops` on both arms (with ALL cover F4, LA, sieve, enumeration, and walk additions explicitly emitted — no unemitted counters!).
  - Notice `w = 0` is pure `F_p` multiplications (`S / rho`), while `w = 0.1` and `w = 1.0` price each counted non-multiplication op at `0.1` and `1.0` full `E(F_{p^6})` group additions (`33.1` and `331` `F_p` mults respectively).

---

## 3. Experimental Panels

### Panel 1 — Exact `E(F_{p^6})` Weak-Class Genus-3 Cover & Verified E2E Solves (`p in {17, 37, 53, 101}`) `[pcc:unverified]`
- Deterministic weak-class curves `E / F_{p^6}` (`y^2 = x(x - alpha)(x - sigma(alpha))`) with checked `#E(F_{p^6}) = 4 * l` (`l` prime): `2` curves at `p = 17`, `2` at `p = 37`, `1` at `p = 53`, `1` at `p = 101` (`6` curves total; exact seeds frozen in `SEEDS.json`) `[pcc:unverified]`.
- Verify `100%` of:
  - Exact `E(F_{p^6})` group law and prime subgroup order `[l]P == O`.
  - Exact GHS genus-3 hyperelliptic cover `H: y^2 = F(x) N(x)` over `F_{p^2}` and conorm-norm transfer homomorphism `Phi(P + Q) == Phi(P) + Phi(Q)` and `Phi([k]P) == [k]Phi(P)`.
  - Exact factor base `F = { [(x, y)] : x in F_p, h(x) square in F_{p^2} }` (`|F| ~ p/2`).
  - Exact relation collection over `F` (with `1`-quadratic-prime `2`-core pruning and exact Cantor verification of `100%` of relations in `Jac_H(F_{p^2})`) + exact Nagao 6-variable Weil-restriction F4/Macaulay calibration.
  - Exact sparse `2`-core + exact linear algebra mod `l` + target descent + **100% checked E2E DLP recovery `[k_rec]P == Q`** (`6/6` curves) `[pcc:unverified]`.
  - Matched `W = 16` cycle-free negation Pollard rho on the **exact same `(E, l, P, Q)` instances** (`100%` checked `[k_rec]P == Q`, `6/6` curves) `[pcc:unverified]`.

### Panel 2 — Fully-Charged Weak-Class vs Rho Ladder (`p in {251, 509, 1009, 1511, 1823}`)
- Deterministic weak-class `#E = 4 * l` (`l` prime) curves at `p in {251, 509, 1009, 1511, 1823}` (`2` curves at `251, 509, 1009`, `1` curve each at `1511, 1823`, or `2` per prime within the `< 45 s` wall budget; exact schedule frozen in `SEEDS.json`).
- Live measurement of all four cover phases on each curve:
  1. **JV Sieve (`m = 10` at `p = 251`, `m = 9` at `p in {509, 1009, 1511, 1823}`) across arms `P` (plain), `H` (Horner line-search), and `U` (table line-search):** live `B` enumeration + factoring `Im(B^2 h)` + live line sieving + `100%` Cantor verification of every found relation in `Jac_H(F_{p^2})`; scaled by measured `rels_per_line` to `N_rel = ceil(1.15 * |F|)`.
  2. **Nagao 6-Point F4/Macaulay Descent:** live execution of our zero-dep counted F4/Macaulay solver (with `d_0` unit linear elimination) on real degree-3 divisors of `H / F_{p^2}`, emitting exact `fp_muls`, `fp_adds`, `native_ops`, `solving_degree`, and `delta`, scaled by `2 * 720` expected trials for descending `Phi(P)` and `Phi(Q)`.
  3. **Sparse `2`-Core + Wiedemann Linear Algebra mod `l`:** live sparse `2`-core pruning and Wiedemann matrix-vector products on an `N_rel x |F|` sparse matrix with the measured relation weight `m`, emitting exact mod-`l` muls (`16` `F_p` mults per op), adds, and index lookups.
  4. **Matched `W = 16` Negation Pollard Rho:** live measurement of exact per-step `fp_muls`, `fp_adds`, and `native_ops` (`U1` and `U2`) over `4,096` live steps per curve, combined with `E[steps] = 0.88796 * sqrt(l)`.
- Report BOTH **Weak-class-only** (`cover_full_charged / rho`) AND **Generic-curve walk-charged** (`(walk_to_weak + cover_full_charged) / rho`) across `w in {0, 0.1, 1}` (Layer B and Layer A+).

### Panel 3 — Exact `2`-Isogeny & `2,3`-Isogeny Walk Density, Volcano Obstruction, and Reach Cost (`p in {17..1823}`)
- **Weak-locus density:** direct Monte Carlo sampling over random full-`2`-torsion curves `y^2 = (x - e_1)(x - e_2)(x - e_3)` over `F_{p^6}` across `p in {17, 37, 53, 101, 251}`, verifying `weak_fraction * p^2 -> 3.0` and verifying `100%` of detected weak curves map via an explicit affine isomorphism to `y^2 = x(x - alpha)(x - sigma(alpha))` with a valid genus-3 cover `H / F_{p^2}`.
- **Volcano obstruction & live walks:** on `p in {17, 37, 53}`, run live `2`-isogeny-only walks vs `2,3`-isogeny walks from random full-`2`-torsion curves (including `#E = 4*l` curves!), measuring:
  - `2`-volcano crater exhaustion/stuck rate (pure `2`-isogeny walks on `v_2(#E) = 2` curves),
  - Live `2,3`-isogeny hit rate and `mean_steps / (p^2 / 3)`,
  - Exact live per-step `fp_muls`, `fp_adds`, `native_ops` across ALL `p in {17, 37, 53, 101, 251, 509, 1009, 1511, 1823}` for both `2`-isogeny steps and `2,3`-isogeny steps (Vélu + Frobenius `sqrt` + `psi_3` root-finding + target cubic `2`-torsion factoring + norm-1 weak-class test).
- **Prime-field non-transfer verification:** programmatic check on `E(F_p)` (`n = 1`) confirming trivial Frobenius singularity (`alpha - sigma(alpha) = 0`), absence of degree-3 subfield tower, and absence of `4 | #E` on prime-order curves (`transfers_to_prime_field_fp: false`).

### Panel 4 — Core Lean 4 Formalization (`lean/Fp6JvWalkCharged.lean`)
- Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`), `>= 32` theorems, `0 sorry`, standard axioms only, `lake build < 5 s`.

---

## 4. Controls, Invalidation Rules, and Runtime Bounds

- **C1 (Arithmetic & Homomorphism Exactness):** `100%` of cover homomorphisms `Phi(P+Q) == Phi(P)+Phi(Q)`, `100%` of sieve/cover relations checked in `Jac_H(F_{p^2})`, and `100%` of affine-isomorphism weak-curve lifts checked `[pcc:unverified]`. Any failure invalidates the study.
- **C2 (E2E DLP Verification):** `100%` of Panel 1 cover solves and matched `W = 16` Pollard rho solves verify `[k_rec]P == Q` in `E(F_{p^6})`. Any failure invalidates the study.
- **C3 (Positive Control on Weak-Locus Density):** Measured `weak_fraction * p^2` at `p in {17, 37, 53, 101}` lies within `4` standard errors of `3.0` (exact algebraic `3 / (q - 1)` asymptote).
- **C4 (Positive Control on Pollard Rho):** Panel 1 measured `steps / sqrt(l)` across `W = 16` negation rho solves is consistent with `sqrt(pi/4) ~ 0.886` (within `[0.25, 2.5]` per finite sample).
- **C5 (Runtime & Hygiene):** Zero-dependency `#![forbid(unsafe_code)]` Rust crate, `cargo test --release < 3 s`, `cargo clippy --all-targets -- -D warnings` 0 warnings, `benchrec < 45 s` (target `< 25 s`), `commit_dirty: false`, `otto audit --reverify` exit `0`, `REPORT.svg` and `REPORT.pdf` `< 64 KiB` each.
