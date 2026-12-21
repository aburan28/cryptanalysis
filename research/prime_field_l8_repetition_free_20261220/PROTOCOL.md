# Protocol: Repetition-Free Smooth Set Density and MITM Decoder Cost (`L8-REP-FREE-20261220`)

- **Study ID:** `L8-REP-FREE-20261220`
- **Branch:** `research/prime-l8-repetition-free-20261220`
- **Origin:** `L8` (`research/prime_field_open_leads_registry_20261217/EXPERIMENTS/L8.md`): compare `S_m` (repetition-free smooth set) and `S_m^rep` (repetition-allowed smooth set) at `m = 3, 4` for exact density ratio, doubling quotient, and charged MITM decoder cost ratio.
- **Standing:** Public synthetic toy prime-order curves only (`p in {100003, 131071, 199999}`). Every empirical measurement, ratio, and summary carries `[pcc:unverified]`. No `PCC-*` identifier is minted (no coordinate-input ECDLP solver is constructed).

## 1. Research question

On ordinary non-special prime-order elliptic curves `E: y^2 = x^3 + 3x + b` over `F_p` (`p in {100003, 131071, 199999}`, `r = #E(F_p)` prime, `r != p`, `j(E) != 0, 1728`), does enforcing or dropping the distinct-summand constraint between `S_m` (distinct factor-base indices) and `S_m^rep` (repeated indices allowed, non-cancelling signs) materially change the smooth-set density `delta_m = |S_m| / r` or the fully charged MITM decoder cost `T_D` at `m = 3` (`B = round(r^{1/3})`) and `m = 4` (`B = round(r^{1/4})`)?

## 2. Curve and factor-base construction

1. **Curve selection (deterministic, zero ambiguity):**
   - For each prime `p in {100003, 131071, 199999}`, scan `b = 1, 2, 3, ...` and pick the smallest `b` such that:
     - `4 * 3^3 + 27 * b^2 != 0 (mod p)` (nonsingular),
     - `j(E) = 1728 * 4 * 27 / (4 * 27 + 27 * b^2) mod p` satisfies `j(E) != 0` and `j(E) != 1728`,
     - `r = #E(F_p)` (computed exactly over all `x in F_p`) is prime and `r != p` (ordinary).
2. **Factor base `F` of size `B`:**
   - `B = round(r^{1/m})` for `m in {3, 4}`.
   - For each seed `s` in `SEEDS.json` (`10` seeds per `(p, m)` cell), deterministically draw `B` distinct affine points `P_0, ..., P_{B-1} in E(F_p) \ {O}` with pairwise distinct `x`-coordinates (`P_i != +-P_j` for `i != j`), representing the signed factor base `{+-P_0, ..., +-P_{B-1}}` of `B` `x`-classes (`2B` signed points).
3. **Smooth sets (exact exhaustive enumeration):**
   - **Repetition-free arm (`S_m`):**
     `S_m = { e_1 P_{i_1} + ... + e_m P_{i_m} : 0 <= i_1 < ... < i_m < B, e_k in {+1, -1} }`.
   - **Repetition-allowed arm (`S_m^rep`):**
     `S_m^rep = { e_1 P_{i_1} + ... + e_m P_{i_m} : 0 <= i_1 <= ... <= i_m < B, e_k in {+1, -1}, with e_a = e_b whenever i_a = i_b }` (allowing doublings `2 P_i`, `3 P_i`, `4 P_i` while excluding trivial `P_i + (-P_i) = O` self-cancellation; we also record `S_m^rep_with_cancel` including `P_i - P_i = O` as a diagnostic check).
   - Because `S_m subseteq S_m^rep`, we compute exact cardinalities `|S_m|` and `|S_m^rep|` via exact point sets over `E(F_p)`.
   - **Metrics:**
     - Density ratio: `rho_delta = |S_m| / |S_m^rep|`.
     - Exclusive doubling quotient: `q_excl = |S_m^rep \ S_m| / |S_m^rep| = 1 - rho_delta` (fraction of `S_m^rep` reachable only via a repeated summand).
     - Total doubling-reachable share: `q_dbl = |D_m| / |S_m^rep|` where `D_m` is the set of points reachable by at least one repeated-index tuple.

## 3. Charged MITM decoder comparison (identical targets and factor bases)

For every `(p, m, seed)` cell, draw `N_targets = 100` random non-identity targets `R in E(F_p) \ {O}` deterministically from the cell seed. Both arms run the exact same Meet-in-the-Middle (MITM) decoder in the same standalone Rust binary, with identical operation counters (`group_ops`, `field_muls`, `field_invs`, `table_lookups`):

- **Left table `L` (charged once per seed):**
  - `S_m`: all `2 B (B - 1)` signed pairs `e_1 P_{i_1} + e_2 P_{i_2}` (`0 <= i_1 < i_2 < B`).
  - `S_m^rep`: all `2 B (B - 1)` distinct pairs plus `2 B` doublings `+-2 P_i` (`2 B^2` entries).
- **Right probe per target `R` (stops at first valid decomposition, or exhausts all right probes if non-smooth):**
  - `m = 3`: for each `(i_3, e_3)` (`2 B` probes), compute `Q = R - e_3 P_{i_3}` and look up `Q` in `L`. `S_3` accepts a bucket entry `(i_1, i_2)` iff `i_3 != i_1 && i_3 != i_2`; `S_3^rep` accepts any entry (with non-cancelling sign if `i_3 in {i_1, i_2}`).
  - `m = 4`: precompute right pairs once per seed (shared with `L`); for each right pair `S_pair = e_3 P_{i_3} + e_4 P_{i_4}` (`2 B (B - 1)` pairs for `S_4`, `2 B^2` pairs for `S_4^rep`), compute `Q = R - S_pair` and look up `Q` in `L`. `S_4` accepts iff `{i_1, i_2} intersect {i_3, i_4} = empty`; `S_4^rep` accepts any non-cancelling match.
- **Primary cost metric:** Total charged `group_ops` (table build + all `N_targets` online decodes) per cell, plus online-only `group_ops`, `field_muls`, and `field_invs` reported separately.
- **Decoder cost ratio:** `rho_cost = group_ops(S_m) / group_ops(S_m^rep)`.

## 4. Controls

1. **Exactness / soundness control:** Every decoded relation `R = sum_{k=1}^m e_k P_{i_k}` is re-evaluated on `E(F_p)` (`0` invalid relations required), and every target's MITM smoothness verdict must match the exact exhaustive `S_m` / `S_m^rep` membership set (`0` mismatches required across all `6 * 10 * 100 = 6,000` target-arm pairs).
2. **A/A control:** Independent disjoint seed split (`seeds 0..4` vs `seeds 5..9`, plus a dedicated Otto A/A arm on disjoint seeds `100..109`) verifying baseline-vs-baseline cost ratio lies within `[0.95, 1.05]` `[pcc:unverified]`.
3. **Deterministic replay:** Running the binary twice with identical inputs must produce byte-identical JSON output (excluding wall-clock timing).

## 5. Decision rule

- **Closure for L8:** Density ratio `|S_m| / |S_m^rep|` and doubling quotient match the exact `O(m^2 / B)` finite-size counting theory, charged MITM decoder cost ratio lies in `[0.90, 1.10]` across all 6 `(p, m)` cells, falsifier does not fire, all controls pass, Otto `audit` passes, and `lean/RepetitionFree.lean` compiles with `0 sorry` and standard axioms only.
- **Open breakthrough lead (falsifier fired):** If repetition-free `S_m` is `>= 2x` cheaper to decode (`rho_cost <= 0.50`) on any `(p, m)` cell with all controls passing, stop and flag as an OPEN BREAKTHROUGH LEAD.

## 6. Lean 4 obligation

`lean/RepetitionFree.lean` (core Lean 4 `leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, standard axioms only): formalize the exact counting bounds on repeated-index `m`-tuples over a factor base of size `B` `[pcc:unverified]`:
- `m = 3`: `B^3 - B * (B - 1) * (B - 2) = 3 * B^2 - 2 * B` and `B^3 - B * (B - 1) * (B - 2) <= 3 * B^2` (for `B >= 2`).
- `m = 4`: `B^4 - B * (B - 1) * (B - 2) * (B - 3) = 6 * B^3 - 11 * B^2 + 6 * B` and `B^4 - B * (B - 1) * (B - 2) * (B - 3) <= 6 * B^3` (for `B >= 3`).
