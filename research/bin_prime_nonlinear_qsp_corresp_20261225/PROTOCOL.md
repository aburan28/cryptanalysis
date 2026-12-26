# Protocol: `BIN-PRIME-NONLINEAR-QSP-CORRESP-20261225`

**Study ID:** `BIN-PRIME-NONLINEAR-QSP-CORRESP-20261225`
**Date frozen:** 2026-12-25 (Commit 1, prior to any native implementation or benchmark execution)
**Leads resolved:**
- `LEAD-ICB-quasi-subfield-polynomials` (Euler–Petit prime-degree linearized QSP audit beyond `n = 47` up to `n = 131` `ECC2K-130`, plus non-linearized and correspondence-defined QSP obstruction audit)
- `IDEA-20260916-a17f43` (whether any non-linearized polynomial family or rational/genus-1 algebraic correspondence escapes the Frobenius-injection / univariate root-degree ceiling on prime-degree `E(F_{2^n})` or prime-field `E(F_p)`)

## 1. Scientific Questions

1. **Q1 (Panel 1 — Composite-Degree Positive Control):** On composite binary fields `F_{2^{2k}}` (`n in {12, 14, 16}`, `k in {6, 7, 8}`), does the true subfield polynomial `P_k(X) = X^{2^k} + X` exhibit `deg_2(lambda) = 0` (`beta = 0`), exact root cardinality `2^k`, multiplicative closure, and an orders-of-magnitude `msolve 0.11.0` F4 Weil-descent collapse of `S_3` (`100%` exact parity vs exhaustive search over `V^2`) compared to a random `k`-dimensional `F_2`-subspace [pcc:unverified]?
2. **Q2 (Panel 2A — Exact Prime-Degree Euler–Petit Linearized Audit `n = 53..131`):** Across ALL 17 primes `n in {53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131}` beyond `n = 47`:
   - What is the exact `F_2[x]` factorization of `x^n + 1` (exact cyclotomic order `d = ord_n(2)` and irreducible factor count `s = (n - 1)/d`)?
   - Are there `0` nontrivial `F_2`-coeff linearized subspaces (`1 < n_0 < n - 1`) for all 8 Artin-primitive primes (`53, 59, 61, 67, 83, 101, 107, 131`, including `ECC2K-130`), and `0` nontrivial `F_2`-coeff QSPs with `beta = deg_2(lambda)/n_0 < 3/4` inside the HKPYY attack window `n_0 in [ceil(n/3), floor(2n/3)]` across ALL 17 primes?
   - Does the Euler–Petit skew-polynomial / Frobenius-injection bound and HKPYY cost model force cost exponent `>= 0.93` across all 17 primes (`>= 2^{122}` at `n = 131` vs `ECC2K-130` tau-rho `~2^{60.8}`) — including even small-dimension cyclotomic factors at `n in {73, 89, 127}` [pcc:unverified]?
3. **Q3 (Panel 2B — Non-Linearized & Correspondence-Defined QSP Search on Prime-Degree `E(F_{2^n})`):** Across `n in {11, 13, 17, 19, 23}` (Koblitz + random ordinary binary curves = `10` curves, plus root-count/degree audit at `n in {29, 31}`), do ANY of 5 concrete non-linearized / correspondence factor-base families — (1) `Tr(x^d) = 0` (`d in {3, 5, 7, 9, 15}`), (2) sparse non-linearized `X^{2^{n_0}} + lambda(X)`, (3) Dickson/Chebyshev splitting `D_r(X, a) = c`, (4) rational correspondence images `phi(t) = P(t)/Q(t)` (`deg P, Q <= 4`), (5) genus-1 binary 2-isogeny pullbacks `psi_x^{-1}(V')` — beat matched random factor bases in `m = 2, 3` relation yield (`|Z|` consistent with null), violate `|V| <= deg_alg`, or reduce `msolve 0.11.0` F4 Macaulay cells / `d_F4` on `n in {11, 13}` relative to linearized subspaces [pcc:unverified]?
4. **Q4 (Panel 3 — Prime-Field `E(F_p)` Algebraic-Membership & Correspondence Audit):** Across `28` (`>= 24`) prime-order curves `E(F_p)` spanning `12..18` bits (`4` per bit-size), do ANY of 4 algebraic/correspondence factor bases — (i) power-residue / cyclotomic cosets `x^d in S`, (ii) Dickson/Chebyshev image sets, (iii) rational-function images `phi(I)`, (iv) rational 2-isogeny pullback bases — beat matched random/interval bases in `m = 2, 3` relation yield, achieve minimal vanishing polynomial degree `< |B|` (Frobenius compression over `F_p`), or avoid super-quadratic `msolve 0.11.0` F4 Macaulay blowup when encoded directly into `S_3` vs matched `W = 16` negation Pollard rho (`transfers_to_prime_field_fp: false`) [pcc:unverified]?
5. **Q5 (Panel 4 — Constructive Lean 4 Formalization):** Can the univariate root-degree ceiling (`|Roots(f)| <= deg(f)`), rational correspondence pushforward & pullback fiber bounds (`|phi(S)| <= |S|`, `|phi^{-1}(S)| <= d * |S|`), prime-degree subfield non-existence (`gcd(n_0, n) = 1 => F_{2^{n_0}} \cap F_{2^n} = F_2`), Euler–Petit skew-gap + `beta >= 3/4 =>` HKPYY `>= 0.93 > 1/2`, and prime-field `F_p` Frobenius triviality (`x^p = x =>` zero nontrivial additive `p`-polynomial subspaces) all be proved constructively in zero-dependency core Lean 4 (`v4.34.1`, `>= 55` theorems, `0 sorry`, standard axioms only, `lake build < 15 s`) [pcc:unverified]?

## 2. Experimental Design

### Panel 1 — Composite-Degree Positive Control (`n in {12, 14, 16}`, `k in {6, 7, 8}`)
- Construct exact `GF(2^n)` via frozen irreducible polynomials (`SEEDS.json`), extract exact `F_{2^k} = Roots(X^{2^k} + X)`, verify `|Roots| = 2^k`, `deg_2(lambda) = 0`, `beta = 0.0`, additive + multiplicative closure.
- For each `n in {12, 14, 16}`, run live `msolve 0.11.0` (`-g 2 -v 2 -t 1`, per-call timeout `1500 ms`) on:
  - True-subfield symmetric Weil-descended `S_3` (`(e_1, e_2) in F_{2^k}^2` exploiting multiplicative closure `x_1 x_2 in F_{2^k}` — and direct `2^8` subfield solve at `n = 16`), verified `100%` against exhaustive search over all `2^{2k}` pairs in `V^2`.
  - Matched random `k`-subspace raw Boolean Weil-descended `S_3` (`(x_1, x_2) in V_rand^2`, `2k` Boolean variables, degree-4 equations), recording `peak_rows`, `peak_cols`, `peak_cells`, `d_F4`, `wall_ms`, and `censored` status on timeout.

### Panel 2 — Prime-Degree Euler–Petit Census (`n = 53..131`) & Non-Linearized / Correspondence Search (`n = 11..31`)
- **Panel 2A (`17` primes `53..131`):** Exact `F_2[x]` Cantor–Zassenhaus factorization of `(x^n + 1)/(x + 1)` verified by exact polynomial multiplication back to `x^n + 1`; exact `ord_n(2)` and factor count `s = (n - 1)/ord_n(2)`; exact audit of all divisors (`s <= 8` exhaustive; `n = 127, s = 18` exact `k <= 3` + structured `n_0 ~ n/2` audit) confirming `beta >= 3/4` in the HKPYY attack window `n_0 >= n/3` and HKPYY cost exponent `>= 0.93` (`>= 2^{122}` at `n = 131` vs `ECC2K-130` tau-rho `~2^{60.8}`).
- **Panel 2B (`n in {11, 13, 17, 19, 23}` full + `{29, 31}` root/degree audit):**
  - `10` verified binary curves (`1` Koblitz + `1` random ordinary curve per prime `n in {11, 13, 17, 19, 23}`).
  - All `5` families (`trace_power`, `sparse_nonlinear_qsp`, `dickson_chebyshev`, `rational_correspondence`, `elliptic_correspondence`) tested against matched random factor bases of exact identical valid-point count `|F|` on identical deterministic pools of subgroup targets for both `m = 2` and `m = 3`.
  - Exact algebraic vanishing degree `deg_alg` verification (`|V| <= deg_alg` for every univariate family, `|V_phi| <= |V_lin|` for rational pushforward, `|V_iso| <= 2 * |V'|` for 2-isogeny pullback).
  - Live `msolve 0.11.0` F4 comparison at `n in {11, 13}` (`1500 ms` per-call timeout) contrasting linearized subspace `V_lin` vs `Tr(x^3) = 0`, rational correspondence `P(t)/Q(t)`, and 2-isogeny pullback `x^2 + u x + sqrt(b) = 0`.

### Panel 3 — Prime-Field `E(F_p)` Algebraic-Membership & Correspondence Audit (`12..18b`, `28` Prime-Order Curves)
- `28` deterministically generated, primality- and exact-order-verified prime-order curves `E(F_p)` (`4` each at `12, 13, 14, 15, 16, 17, 18` bits, `h = 1`).
- `6` matched factor bases per curve (`power_residue`, `dickson_chebyshev`, `rational_image`, `isogeny_pullback`, `x_interval`, `random_null`) of identical valid-point cardinality `|B| ~ p^{1/3}..p^{1/2}`:
  - Exact `m = 2, 3` relation yield and `Z`-score vs `random_null`.
  - Exact minimal vanishing polynomial `P_B(X) = prod_{x in B}(X - x) mod p` degree verification (`deg(P_B) == |B|`).
  - Live `msolve 0.11.0` F4 over `F_p` (`1500 ms` per-call timeout) encoding `S_3(x_1, x_2, x_R) = 0` with `P_B(x_1) = P_B(x_2) = 0` for `|B| in {4, 6, 8, 10, 12}` plus Dickson/power-residue correspondence systems, contrasted against matched `W = 16` negation-quotiented Pollard rho (`112/112` verified `[k_rec]G == Q` solves).

### Panel 4 — Constructive Lean 4 Formalization
- `research/bin_prime_nonlinear_qsp_corresp_20261225/lean/BinPrimeNonlinearQspCorresp.lean`: zero dependencies, `leanprover/lean4:v4.34.1`, `>= 55` proved theorems, `0 sorry`, `0 axiom`, `0 native_decide`, standard axioms only, `lake build < 15 s`.

## 3. Verification & Invalidation Gates

The run is **invalidated** if ANY of the following occur:
1. Any Panel 1 composite control fails `|Roots| = 2^k`, `beta = 0`, or `100%` exact `msolve` vs exhaustive parity.
2. Any Panel 2A `F_2[x]` factorization fails exact product reconstruction `prod(factors) * (x + 1) == x^n + 1`.
3. Any Panel 2B univariate polynomial violates `|V| <= deg_alg`, or any Panel 3 vanishing polynomial fails `deg(P_B) == |B|` or `P_B(x) == 0` on `B`.
4. Any Panel 3 Pollard rho solve fails `[k_rec]G == Q` verification.
5. Total clean-tree `benchrec` wall time exceeds `25 s`, or `cargo clippy --all-targets -- -D warnings`, `cargo test --release`, `lake build`, `otto audit --reverify`, `otto lint-prose`, or `prepush_research_gate.py --base origin/main` returns non-zero.
