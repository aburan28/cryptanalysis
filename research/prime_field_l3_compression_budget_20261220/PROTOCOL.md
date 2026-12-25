# Protocol: Measured Compression Budget of the Smooth Set `S_3` and `S_4` (`L3-COMPRESSION-20261220`)

- **Study ID:** `L3-COMPRESSION-20261220`
- **Branch:** `research/prime-l3-compression-budget-20261220`
- **Origin:** Experiment `L3` of `research/smoothness_representation_leads_20261210` (registry `research/prime_field_open_leads_registry_20261217/EXPERIMENTS/L3.md`): *"a sound label may compress by at most `m!`; is the true budget `m!`, smaller, or larger?"*
- **Standing:** Public synthetic toy curves only (`p in {100003, 131071}`). Every empirical number and claim carries `[pcc:unverified]`. No `PCC-*` identifier is minted (no coordinate-input ECDLP solver is built).

## 1. Research question

On ordinary prime-order elliptic curves `E: y^2 = x^3 + 3x + b` over `F_p` (`p in {100003, 131071}`, `j(E) != 0, 1728`, `r = #E(F_p)` prime, `r != p`), enumerate the exact `m`-smooth sets `S_3` and `S_4` for small-`x` factor bases (`B ~ r^{1/3}` for `m = 3`, `B ~ r^{1/4}` for `m = 4`) and measure:

1. **Exact representation multiplicity and injective compression budget:** `mu_eff = |V^m| / |S_m|` (and distinct-tuple `mu_dist = |V^{\underline{m}}| / |S_m^{dist}|`) against `m!`, plus the exact injective compression budget `C_inj = r / |S_m|` and normalized ratio `R_inj = |S_m| / (r / m!)` against Corollary 1.2's `[1, m!]` bound.
2. **Random hash label collisions across `L`:** For deterministic keyed hash labels `h: E(F_p) -> [L]` across `L in {r, r/2, r/4, r/8, r/16, r/32, r/64, r/128, r/256}` (10 seeds per cell), measure the exact pairwise collision rate `rho_pair`, excess collision fraction `rho_excess = (|A| - |h(A)|) / |A|`, colliding-element fraction `rho_elem`, and maximum fiber size `k_max` on `A = S_m`, on its complement `A = E(F_p) \ S_m`, and on a size-matched random subset `A = R` (`|R| = |S_m|`). Report the empirical compression budget `L_max / (r / m!)` (and `r / L_min`) relative to Corollary 1.2's `[1, m!]` bound.
3. **Negation-closed vs asymmetric factor bases:** Compare an asymmetric small-`x` factor base `V_asym` (one canonical point `(x, y)` with `y < p/2` per x-coordinate, `|V_asym| = B`) against a negation-closed small-`x` factor base `V_sym` (both `(x, y)` and `(x, p - y)` per x-coordinate, `|V_sym| = 2 * round(B / 2)`), verifying whether `V_sym` exhibits exact `2x` sign symmetry on x-coordinates and no further hidden compression.

## 2. Frozen instances and factor bases (before any run)

- **Primes:** `p in {100003, 131071}`.
- **Curve selection rule:** For each prime `p`, scan `b = 1, 2, 3, ...` and select the first two values `b_0 < b_1` (primary curve `curve_idx = 0`, A/A curve control `curve_idx = 1`) such that `E: y^2 = x^3 + 3x + b` over `F_p` is nonsingular (`4*27 + 27*b^2 != 0 mod p`), has `j(E) != 0, 1728`, and has prime order `r = #E(F_p)` with `r != p`.
- **Smoothness degrees and factor base sizes:**
  - `m = 3`: `B = ceil(r^{1/3})` for `V_asym`; `B_sym = 2 * floor((B + 1) / 2)` for `V_sym`.
  - `m = 4`: `B = ceil(r^{1/4})` for `V_asym`; `B_sym = 2 * floor((B + 1) / 2)` for `V_sym`.
- **Smooth set definition:** `S_m = { P_1 + ... + P_m : P_i in V } subset E(F_p)` (all ordered `m`-tuples in `V^m`, enumerated exactly via unordered `m`-multisets with exact multinomial weights `m! / (c_1! ... c_t!)` so `sum_{Q in S_m} mult(Q) = |V|^m`). We also track `S_m^{dist} = { P_1 + ... + P_m : P_i in V pairwise distinct }` to separate finite-`B` diagonal-multiset effects from group-law collisions.
- **Label-space grid:** `L_k = floor(r / 2^k)` for `k in {0, 1, 2, 3, 4, 5, 6, 7, 8}` (`L in {r, r/2, r/4, ..., r/256}`), with 10 frozen seeds per cell (`SEEDS.json`).
- **Hash family:** Keyed SplitMix64 bijection on point index `idx in [0, r)` reduced modulo `L`, independent per `(prime, curve_idx, m, fb_kind, L_k, seed)`.

## 3. Controls

- **Exactness / sum-conservation control:** For every cell, `sum_{Q in S_m} mult(Q) == |V|^m` and `sum_{Q in S_m^{dist}} mult_dist(Q) == |V|*(|V|-1)*...*(|V|-m+1)`, with `0` discrepancies required.
- **Naive brute-force cross-check:** On a small curve (`p = 1009`), a naive nested-loop enumerator over `V^3` and `V^4` must match the multiset enumerator on `|S_m|`, every element multiplicity, and `|S_m^{dist}|` with `0` mismatches.
- **Size-matched random-subset negative control (`R`):** For each cell and seed, sample a uniform random subset `R subset E(F_p)` of exact size `|R| = |S_m|`; collision rates on `S_m` must match those on `R` within sampling noise (no hidden hash-structure bias).
- **A/A curve control:** Two independent prime-order curves (`curve_idx = 0, 1`) per prime `p`.
- **Pigeonhole invariant check:** For every cell, `L` and seed, verify `|S_m| <= k_max(S_m, L) * L` and `|E \ S_m| <= k_max(E \ S_m, L) * L` with `0` violations.
- **Cost accounting:** Report group additions and field multiplications/inversions separately, recorded in the same single-threaded Rust binary (`#![forbid(unsafe_code)]`, `taskset` off CPUs 0-3/32-35).

## 4. Decision rule

- **Closure of L3:** P1 and P2 hold across all `(p, curve_idx, m)` cells, all controls pass with `0` violations, Otto lab audit passes, and `lean/CompressionBudget.lean` compiles with `0 sorry` and standard axioms only.
- **Open breakthrough lead (falsifier fired):** Empirical compression budget exceeds `m!` by `>= 2x` on any cell with all controls passing; stop, name the compressing symmetry, and flag as an OPEN BREAKTHROUGH LEAD.

## 5. Lean obligation

`lean/CompressionBudget.lean` (core Lean 4 `v4.34.1`, zero external dependencies, `0 sorry`, standard axioms only):
1. **Injective pigeonhole lower bound:** Any injective map `h: Fin n -> Fin L` requires `n <= L` (hence any injective label on `S_m` requires `L >= |S_m|`, bounding compression `r / L <= r / |S_m|`).
2. **Bounded-multiplicity (`<= k`-to-1) pigeonhole lower bound:** Any map `h: Fin n -> Fin L` whose fibers each have size `<= k` requires `n <= k * L`.
3. **Quotient / symmetry composition bound:** Composing an exact `s`-to-1 symmetry quotient with an injective label requires `n <= s * L` (formalizing the exact `2x` sign-symmetry budget for negation-closed `V_sym`).
