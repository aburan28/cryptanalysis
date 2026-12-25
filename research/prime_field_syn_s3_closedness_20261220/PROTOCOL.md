# Protocol: No-Wrap Closedness Screen Across Six Factor-Base Presentations (`SYN-S3-20261220`)

- **Study ID:** `SYN-S3-20261220`
- **Branch:** `research/prime-syn-s3-closedness-20261220`
- **Origin:** `LEAD-SYN-S3` (`research/prime_field_open_leads_registry_20261217/EXPERIMENTS/SYN-S3.md`).
- **Standing:** Public synthetic toy curves only (`p in {2689, 6529}`). Every empirical count, rank, kernel dimension, and closedness depth carries `[pcc:unverified]`. No `PCC-*` identifier is minted (no coordinate-input ECDLP solver is built).

## 1. Research question

Across six presentations (`kummer`, `coset`, `dense_t0`, `map_image`, `dickson`, `random`) of a factor base `V subset F_p` of size `|V| = 2^t` (`t in {3, 4, 5}`) for the `m = 2` Semaev summation polynomial `S_3(x_1, x_2, x_R) = 0` over `F_p` (`p in {2689, 6529}`, both satisfying `128 | (p - 1)` so `mu_{32}` and `mu_{128}` exist cleanly in `F_p^*`), at which total degree `D in {2, 3, 4, 5}` does the no-wrap ideal space `W_D` (monomial multiples of the presentation's reduced Semaev equation of total degree `<= D` in the no-wrap quotient ring, without reducing by the closing equation) become closed under multiplication by every coordinate variable, as measured by exact Gaussian-elimination rank of the evaluation matrix on the closure points `Z_cl`?

## 2. Presentations and no-wrap spaces (frozen before any measurement)

Fix a prime `p in {2689, 6529}`, the ordinary non-special prime-order short Weierstrass curve `E: y^2 = x^3 + 3x + B` over `F_p` (smallest `B >= 1` with `4*3^3 + 27*B^2 != 0`, `j != 0, 1728`, and prime order `n = #E(F_p) != p`), and a target abscissa `x_R in F_p` of an affine point on `E(F_p)`.

The `m = 2` Semaev summation polynomial is:

```text
S_3(x_1, x_2, x_R) = (x_1 - x_2)^2 x_R^2
                     - 2 ((x_1 + x_2)(x_1 x_2 + A) + 2 B) x_R
                     + (x_1 x_2 - A)^2 - 4 B (x_1 + x_2)
```

For each `t in {3, 4, 5}` (`|V| = 2^t in {8, 16, 32}`), the closure point set `Z_cl` has size `|Z_cl| = |V|^2 = 2^{2t}` (`64, 256, 1024`), lifting `V x V` into the presentation's ambient coordinate space `F_p^n`:

1. **`kummer` (Kummer multiplicative tower, `n = 2t` variables):**
   - `V = mu_{2^t} subset F_p^*`. Variables `y_{i,0}, ..., y_{i,t-1}` (`i in {1, 2}`) with `x_i = y_{i,0}`.
   - Step equations (no-wrap): `y_{i,j}^2 - y_{i,j+1} = 0` (`j = 0, ..., t - 2`). Closing equations `y_{i,t-1}^2 - 1 = 0` are omitted in the no-wrap ring.
   - Reduced Semaev generator `S_3_red` (substituting `y_{i,0}^2 -> y_{i,1}`): total degree `2`.

2. **`coset` (shifted multiplicative coset tower, `n = 2t` variables):**
   - `V = c * mu_{2^t} subset F_p^*` for deterministic shift `c in F_p^*` with `gamma = c^{2^t} != 1`.
   - Step equations (no-wrap): `y_{i,j}^2 - y_{i,j+1} = 0` (`j = 0, ..., t - 2`). Closing equations `y_{i,t-1}^2 - gamma = 0` are omitted in the no-wrap ring.
   - Reduced Semaev generator `S_3_red`: total degree `2`.

3. **`dickson` (Dickson / torus trace tower, `n = 2t` variables):**
   - `V = { u + u^{-1} : u in F_p^*, u^{2^{t+1}} = -1 }` (exact size `2^t` since `128 | (p - 1)`).
   - Step equations (no-wrap): `y_{i,j}^2 - y_{i,j+1} - 2 = 0` (`j = 0, ..., t - 2`). Closing equations `y_{i,t-1}^2 - 2 = 0` are omitted in the no-wrap ring.
   - Reduced Semaev generator `S_3_red` (substituting `y_{i,0}^2 -> y_{i,1} + 2`): total degree `2`.

4. **`map_image` (Möbius rational map-image tower, `n = 2t` variables):**
   - `V = { (alpha u + beta) / (u + delta) : u in mu_{2^t} }` for deterministic `(alpha, beta, delta)` with `alpha * delta != beta` and `-delta not in mu_{2^t}` (bijection of size `2^t`).
   - Step equations (no-wrap): `u_{i,j}^2 - u_{i,j+1} = 0` (`j = 0, ..., t - 2`). Closing equations `u_{i,t-1}^2 - 1 = 0` are omitted.
   - Cleared-denominator reduced Semaev generator `(u_{1,0} + delta)^2 (u_{2,0} + delta)^2 S_3(x_1(u_{1,0}), x_2(u_{2,0}), x_R)` reduced modulo `u_{i,0}^2 -> u_{i,1}`: total degree `2`.

5. **`dense_t0` (unfactored dense presentation, `n = 2` variables):**
   - `V = mu_{2^t}` in `(x_1, x_2)` with no auxiliary tower variables; closing equations `x_i^{2^t} - 1 = 0` are omitted.
   - Semaev generator `S_3(x_1, x_2, x_R)`: total degree `4`.

6. **`random` (unstructured random factor base, `n = 2` variables):**
   - `V subset F_p` of size `2^t` drawn deterministically from `SEEDS.json` in `(x_1, x_2)` with no tower equations.
   - Semaev generator `S_3(x_1, x_2, x_R)`: total degree `4`.

## 3. Exact closedness test and metrics

For each presentation, `(p, t, seed_idx)`, and degree `D in {2, 3, 4, 5}`:
- Enumerate all normal-form monomials `m` in the no-wrap quotient ring (square-free in non-top tower variables `y_{i,j}` for `j < t - 1`, unrestricted exponent in top variables `y_{i,t-1}` and in `(x_1, x_2)` for dense/random) with `deg(m) <= D - deg(S_3_eff)`.
- Form the evaluation matrix `M_D` over `F_p` of size `(#rows x |Z_cl|)` whose `(m, q)` entry is `m(q) * S_3_eff(q) mod p` for `q in Z_cl`.
- Compute via exact Gaussian elimination (RREF) over `F_p`:
  - `rank = rank(M_D)`
  - `kernel_dim = num_rows - rank`
  - `expanded_rank = rank([M_D; v_0 * M_D; ...; v_{n-1} * M_D])` across all `n` coordinate variables `v_k`
  - `rank_gain = expanded_rank - rank`
  - `is_closed = (rank > 0) && (rank_gain == 0)`
- Record the first closure depth `D_close in {2, 3, 4, 5}` or `> 5` if non-closed through `D = 5`.

## 4. Controls

- **Positive control A (`dense_t0` at `t = 0`, `|V| = 1`, `|Z_cl| = 1`):** must close at `D = 4` (`rank = 1`, `rank_gain = 0`).
- **Positive control B (`kummer` at `t = 1`, `|V| = 2`, `|Z_cl| = 4`):** degree-2 generator on 2 variables must close at `D = 4` (`rank = 4 - s`, `rank_gain = 0`).
- **Identity & evaluation check:** `0` step-equation violations on all `Z_cl` points across all presentations; `|V| = 2^t` distinct x-coordinates; exact agreement between `S_3_eff(q)` and raw `S_3(x_1(q), x_2(q), x_R)` (up to the non-zero denominator square for `map_image`) on every `q in Z_cl`.
- **Null-polynomial control:** replace `S_3_red` on `kummer` with a deterministic random degree-2 polynomial of the same support at `t in {3, 4, 5}` to verify whether Semaev structure creates any extra rank collapse.
- **A/A control:** two independent seeded targets (`seed_idx in {0, 1}`) per `(p, t)`.

## 5. Decision rule

- **Instrument confirmation (no sub-degree-4 closure lead):** P1 and P2 hold, no tower presentation closes at `D <= 3` at `t = 5`, all controls pass, `otto audit` passes, and `NowrapClosed.lean` compiles with `0 sorry` and standard axioms only.
- **OPEN BREAKTHROUGH LEAD (falsifier fired):** ANY tower presentation (`kummer`, `coset`, `dickson`, `map_image`) closes at `D <= 3` at `t = 5` with all controls passing; stop and flag immediately `[pcc:unverified]`.

## 6. Lean 4 obligation

`lean/NowrapClosed.lean` (core Lean 4 `v4.34.1`, zero external dependencies, `0 sorry`, standard axioms only): prove that if a subspace `W` of polynomials (modeled over a commutative ring / field via evaluation functions on `Fin n -> R`) is closed under multiplication by every coordinate variable `x_i` (`i : Fin n`), then `W` is closed under multiplication by every monomial (by induction on monomial degree) and hence is an ideal closed under multiplication by all polynomials `[pcc:unverified]`.
