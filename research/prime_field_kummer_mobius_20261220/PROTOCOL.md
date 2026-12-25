# Protocol: Kummer-Mobius Bases (`KUMMOB-20261220`)

- **Study ID:** `KUMMOB-20261220`
- **Branch:** `research/prime-kummer-mobius-20261220`
- **Origin:** Experiment `KUMMOB` (`research/prime_field_open_leads_registry_20261217/EXPERIMENTS/KUMMOB.md`), addressing draft `#2994` and open lead `#2827` (`prime_field_presentation_wall_20261214`).
- **Standing:** Public synthetic toy curves only (`p in {12289, 786433, 5767169}`). Every empirical count, matrix width, timing, and rank metric carries `[pcc:unverified]`. No `PCC-*` identifier is minted (no coordinate-input ECDLP solver is claimed).

## 1. Research question

On one ordinary elliptic curve `E: y^2 = x^3 + 3x + B` over `F_p` with `2^t | (p - 1)` (`p in {12289, 786433, 5767169}`):

1. **Part 1 (first-Gröbner-basis width and degree):** Do Mobius-conjugated Kummer cosets
   `V_M = { (a u + b) / (c u + d) : u in mu_N }` (`a d - b c != 0`, `c != 0`, `-d/c not in mu_N`)
   presented via conjugated squaring chains `(c u_i + d) x_i = a u_i + b` and `u_i^(2^t) = 1` (depth-`t` squaring chain) preserve `#2827`'s first-Gröbner-basis column and solving-degree advantage over `random-qrs` at `m = 2`, `|V| in {8, 16, 32}`?
2. **Part 2 (independent relation rank per charged op):** On `p = 12289` and `p = 786433`, does a union of 4 disjoint Mobius conjugates of `mu_N` (total x-coordinate size `4N`) yield higher independent relation rank per `10^6` charged field multiplications (and per `10^6` group operations) in a MITM pair-table harvest than a single Kummer coset `mu_{4N}` of matched total size `4N`?

## 2. Instances and curve selection (frozen before any measurement)

- **Primes:**
  - `p = 12289` (`p - 1 = 3 * 2^12`, `2^12 | p - 1`)
  - `p = 786433` (`p - 1 = 3 * 2^18`, `2^18 | p - 1`)
  - `p = 5767169` (`p - 1 = 11 * 2^19`, `2^19 | p - 1`)
- **Curve rule:** `E: y^2 = x^3 + 3x + B` over `F_p` with smallest `B >= 1` such that `4 * 3^3 + 27 * B^2 != 0 (mod p)`, `j(E) != 0, 1728`, `#E(F_p) != p`, and `#E(F_p)` is prime for `p in {12289, 786433}` (and nonsingular ordinary for `p = 5767169`).
- **Part 1 sizes and targets:** `m = 2`, `|V| = N = 2^t in {8, 16, 32}` (`t in {3, 4, 5}`), `3` primes x `3` sizes x `6` arms (`kummer-qrs`, `mobius-0`, `mobius-1`, `mobius-2`, `mobius-3`, `random-qrs`) x `2` planted targets per cell (`108` `msolve` runs, plus A/A replay check). Each `msolve` call uses `-v 2 -t 1` with a 30 s wall-clock cap; every timeout/censored cell is retained.
- **Part 2 sizes and trials:** `p in {12289, 786433}`, matched total x-set size `4N = 64` (`N = 16` per conjugate vs single coset `mu_64`, and `4N = 128` with `N = 32` per conjugate vs `mu_128`), `10` deterministic seeds per cell, `S_trials = 2000` at `p = 12289` and `S_trials = 10000` at `p = 786433`. Arms: `single-coset`, `four-conjugates`, `random-matched`, plus an A/A control (`four-conjugates-aa`, independent set of 4 conjugates).

## 3. Polynomial systems and exactness checks (Part 1)

For `m = 2` and target `X_T = x(P_1 + P_2)` with `x(P_1), x(P_2) in V`, the Semaev summation polynomial is:
`S_3(x_1, x_2, X_T) = (x_1 - x_2)^2 X_T^2 - 2 ((x_1 + x_2)(x_1 x_2 + A) + 2 B) X_T + (x_1 x_2 - A)^2 - 4 B (x_1 + x_2) = 0`.

- **`kummer-qrs`:** `V_K = c_0 * mu_N` (`c_0 = 1` if `mu_N` has `>= 2` curve x-coordinates, else smallest `c_0 >= 1`), squaring chain `s_{i,1} - x_i^2 = 0`, ..., `s_{i,t-1}^2 - c_0^N = 0` for `i in {1, 2}`, plus `S_3(x_1, x_2, X_T) = 0`.
- **`mobius-0..3`:** Four deterministic non-affine Mobius maps `M_j(u) = (a_j u + b_j)/(c_j u + d_j)` with `a_j d_j - b_j c_j != 0`, `c_j != 0`, `-d_j/c_j not in mu_N`, and `|V_{M_j} cap x(E(F_p))| >= 2`. Equations: `(c_j u_i + d_j) x_i - (a_j u_i + b_j) = 0`, squaring chain `w_{i,1} - u_i^2 = 0`, ..., `w_{i,t-1}^2 - 1 = 0` for `i in {1, 2}`, plus `S_3(x_1, x_2, X_T) = 0`.
- **`random-qrs`:** Seeded random `V_R subset F_p` of size `N` (`|V_R cap x(E(F_p))| >= 2`), vanishing polynomial `P_V(x_i) = prod_{v in V_R} (x_i - v) = 0` for `i in {1, 2}`, plus `S_3(x_1, x_2, X_T) = 0`.

From `msolve -v 2 -t 1` stderr, parse the **first Gröbner basis computation** (all F4 rounds up to the first `reduce final basis`):
- `first_gb_max_cols`: maximum column count (`cols` in `rows x cols`) across rounds of the first GB computation.
- `first_gb_solving_deg`: maximum degree `deg` across rounds of the first GB computation.
- `wall_ms`: wall-clock duration in milliseconds (upper bound on shared host).
- **Exact bijection check:** compare `msolve`'s dimension-0 solution count (degree of the rational parametrization) against exhaustive enumeration of ordered pairs `(x_1, x_2) in V x V` with `S_3(x_1, x_2, X_T) = 0 (mod p)`.

## 4. Controls

- **Exactness control (Part 1):** `0` mismatches between `msolve` solution count and exhaustive `V x V` ground truth on all uncensored cells.
- **Exactness control (Part 2):** Every harvested relation `sum e_i P_i - b_s Q = a_s G` is checked by exact elliptic-curve scalar multiplication on `E(F_p)`; `0` invalid relations required.
- **A/A control (Part 1):** Re-running `kummer-qrs` on `p = 12289` produces identical `first_gb_max_cols` and `first_gb_solving_deg`.
- **A/A control (Part 2):** `four-conjugates-aa` vs `four-conjugates` on matched `(p, 4N)` seeds stays within `+-10%` in independent rank per `10^6` charged ops.
- **Negative control (Part 2):** `random-matched` provides the unstructured baseline for independent rank per `10^6` charged ops.

## 5. Decision rule

- **Closure (no new advantage over Kummer coset):** P1 and P2 hold, neither falsifier fires, all controls pass, and `MobiusTower.lean` compiles with `0 sorry` and standard axioms only.
- **Open breakthrough lead (falsifier fired):** Any Mobius conjugate achieves `>= 25%` fewer `first_gb_max_cols` than `kummer-qrs` at all 3 sizes `|V| in {8, 16, 32}`, OR `four-conjugates` achieves `>= 2x` independent relation rank per `10^6` charged ops over `single-coset` with all controls passing. Flag as `OPEN BREAKTHROUGH LEAD` `[pcc:unverified]`.

## 6. Lean obligation

`lean/MobiusTower.lean` (core Lean 4, `leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, standard axioms only):
1. Mobius conjugation bijectivity when `ad - bc` is invertible (`M(M^{-1}(x)) = x` and `M^{-1}(M(u)) = u` away from poles).
2. Equivalence between the conjugated squaring chain (`(c u + d) x = a u + b` and depth-`t` squaring chain `u^(2^t) = 1`) and membership `x in V_M = { (a u + b)/(c u + d) : u in mu_{2^t} }` when `-d/c not in mu_{2^t}`.
