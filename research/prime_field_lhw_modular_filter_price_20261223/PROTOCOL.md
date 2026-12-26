# Protocol: LHW-MODULAR-FILTER-PRICE-20261223

Date: 2026-12-23
Branch: `research/prime-lhw-modular-filter-price-20261223`
Directory: `research/prime_field_lhw_modular_filter_price_20261223/`
Atlas Lead: `LEAD-RHO-lhw-modular-filter-price` ("Residue-guess price of modular (mod-M) representation filters in prime-order groups")
Ledger References: `EXP-LHW-9adf78`, `H-LHW-371a91`, `H-LHW-90bf21`, `IDEA-20260930-750de2`, `KN-LIT-2177` (`RQ-LHW-1877bb`)
Status: **FROZEN** before implementation, Lean formalization, and measurement.

## 1. Scientific Question

Subset-sum representation algorithms (Schroeppel–Shamir dissection, Becker–Coron–Joux (BCJ), and Esser–May modular representation filters) filter partial-sum candidate lists by a congruence modulo an odd integer `M`. When transferred to the low-Hamming-weight elliptic-curve discrete logarithm problem (LHW-ECDLP) on a prime-order elliptic curve group `E(F_p)` of prime order `n > 2^m` (target `Q = [x]P` with `x in W(m, w) = { sum_{i in S} 2^i : S subset {0..m-1}, |S| = w }`, `|W(m, w)| = C(m, w)`), no nontrivial group homomorphism `E(F_p) -> Z/MZ` exists for `1 < M < n`. Consequently, `r = x mod M` is hidden from `Q`, and any algorithm of class `F_M` must guess the target residue across the reachable residue image `rho_M(W(m, w)) = { x mod M : x in W(m, w) }`, paying the **residue-guess price `G_M = |rho_M(W(m, w))|`** (worst case) or optimal descending-mass average guess rank `A_M`.

This study resolves `LEAD-RHO-lhw-modular-filter-price` (`H-LHW-371a91` / `EXP-LHW-9adf78`) via three coupled panels:
1. **Panel 1 (Exact Residue-Image Census `G_M` & Conservation Audit):** Exact integer dynamic programming cross-checked by independent exhaustive enumeration over `W(m, w)` across Mersenne (`2^k - 1`), Fermat (`2^k + 1`), and generic odd prime moduli `M`, plus the `EXP-LHW-9adf78` blocking positive control, decay ladder, and random/interval nulls.
2. **Panel 2 (E2E Prime-Order `E(F_p)` LHW-ECDLP Benchmark):** Four matched algorithms on identical planted targets `Q = [x]P` (`100%` verified `[x]P == Q`, `x < 2^m`, `popcount(x) == w`) comparing visible-residue filtering (`planted_visible_mod_M_rep`), hidden-residue prime-order guessing (`group_mod_M_rep_guess`), unfiltered Coppersmith split-set MITM (`coppersmith_split_mitm`), and a generic `W = 16` cycle-free Pollard interval walk (`cyclefree_pollard_rho`).
3. **Panel 3 (Zero-Dependency Core Lean 4 Formalization):** Machine-checked proof of `H-LHW-371a91` (`>= 24` theorems, `0 sorry`, standard axioms only) covering the exact coverage lower bound, exact representation-sum conservation identity, prime-order group visibility obstruction `Hom(Z/NZ, Z/MZ) = {0}`, Mersenne/Fermat residue-folding bounds, and `H-LHW-90bf21` worked-cell arithmetic.

## 2. Verified Ordinary Prime-Order Test Curve

All Panel 2 group operations run on the verified ordinary prime-order Short Weierstrass curve over the `61`-bit Mersenne prime `p = 2^61 - 1`:

| Parameter | Value | Verification |
| --- | --- | --- |
| Field prime `p` | `2305843009213693951` (`2^61 - 1`) | Prime (`61` bits, `p > 2^40`) |
| Curve `E(F_p)` | `y^2 = x^3 - 3x + 111` (`a = p - 3`, `b = 111`) | `4a^3 + 27b^2 != 0 (mod p)` |
| `j`-invariant | `1616729741622916372` | Ordinary (`j != 0, 1728`, `t = p + 1 - n = -1604388101`) |
| Group order `n` | `2305843010818082053` | Prime (`n > 2^61 > 2^40`, zero scalar wraparound) |
| Generator `P` | `(1, 509478702933351334)` | On curve (`y^2 == 109 mod p`), `P != O`, `[n]P == O` |

Shared operation accounting across all Panel 2 solvers: affine Short Weierstrass group arithmetic with Montgomery batch inversion (`W = 64` for MITM/representation arms, `W = 16` for `cyclefree_pollard_rho`; no negation-map folding) and one unified counter recording `group_ops`, `fp_mul`, `fp_sqr`, `fp_inv`, `ops30 = fp_mul + fp_sqr + 30 * fp_inv`, `candidate_pairs`, `peak_table_entries`, and wall-clock `ms`.

## 3. Panel 1 — Exact Residue-Image Census (`EXP-LHW-9adf78`)

- **Low-weight parameter grid `(m, w)` (`7` primary cells):**
  - `(16, 4)` (`|W| = 1,820`), `(20, 4)` (`|W| = 4,845`), `(24, 4)` (`|W| = 10,626`), `(24, 5)` (`|W| = 42,504`), `(32, 4)` (`|W| = 35,960`), `(32, 5)` (`|W| = 201,376`), `(40, 4)` (`|W| = 91,390`).
  - Independent identity fixtures also verify the two `H-LHW-90bf21` worked cells `(24, 3)` (`|W| = 2,024`) and `(32, 6)` (`|W| = 906,192`) in exact integer arithmetic.
- **Moduli families (`20` `(family, M)` rows; `17` distinct odd moduli, noting `17 = 2^4 + 1`, `31 = 2^5 - 1`, `127 = 2^7 - 1` appear in both structural and prime families):**
  - **Mersenne (`8`):** `M = 2^k - 1` for `k in {4, 5, 6, 7, 8, 9, 10, 12}` -> `{15, 31, 63, 127, 255, 511, 1023, 4095}`.
  - **Fermat (`5`):** `M = 2^k + 1` for `k in {4, 5, 6, 7, 8}` -> `{17, 33, 65, 129, 257}`.
  - **Generic odd primes (`7`):** `M in {17, 31, 61, 127, 251, 509, 1021}`.
- **Exact quantities computed per `(m, w, M)` (`140` primary rows):**
  1. Exact histogram `n_sigma = |{x in W(m, w) : x ≡ sigma (mod M)}|` via exact bit-position DP (`dp[weight][residue]`) cross-checked against independent direct exhaustive enumeration of all `C(m, w)` elements on every primary cell (exact equality of every bucket count, sum `== C(m, w)`, and first-moment checksum `sum_{x in W} x == (2^m - 1) * C(m - 1, w - 1)`).
  2. `G_M = |rho_M(W(m, w))|` (exact worst-case residue-guess multiplier) and `A_M = (1 / |W|) * sum_{j=1}^{G_M} j * n_(j)` (exact optimal descending-mass expected guess rank).
  3. `avg_bucket_size = |W| / G_M`, `n_max = max_sigma n_sigma`, concentration ratio `D_M = M * n_max / |W|`, diagnostic `D_M / sqrt(M)` (`M4` of `H-LHW-371a91`), and net residue-image ratios `G_M / M` and `A_M / M`.
  4. **Fold lower/upper bounds (`M2` of `H-LHW-371a91`):** Verify `G_M >= C(k, w)` for every Mersenne/Fermat modulus with `w <= k <= m`, and verify the exact Mersenne popcount upper bound `G_{2^k - 1} <= sum_{j=1}^w C(k, j)` for `w < k`.
  5. **Guess-and-kangaroo ratio (`M3` of `H-LHW-371a91`):** `C_M^worst = G_M * 2 * sqrt(2^m / M)`, `C_M^avg = A_M * 2 * sqrt(2^m / M)`, baseline `B(m, w) = min(2 * 2^{m/2}, |W|)`, and `R_worst = C_M^worst / B`, `R_avg = C_M^avg / B`.
  6. **Disjoint-split representation-sum conservation:** On canonical half-split `L_1 = W({0..m/2-1}, floor(w/2))`, `L_2 = W({m/2..m-1}, ceil(w/2))`, compute `S_join(rho_M(W)) = sum_{r in rho_M(W)} sum_{a in Z_M} |L_1(a)| * |L_2((r - a) mod M)|` and verify `S_join(rho_M(W)) == |L_1| * |L_2|` (`conservation_ratio == 1.000000`).
- **Controls (`EXP-LHW-9adf78`):**
  - **Blocking positive control (`M5`):** Residue-planted set `P_c` of size `max(|W|, 2^{m/2 + 1})` with `x mod 255 in {17, 18, 19}` (`G_255 = 3`, verifying `C_255^worst / B(m, |P_c|) = 3 / sqrt(255) = 0.1879 <= 0.25` at all 7 cells).
  - **Blocking decay ladder:** `q in {0.0, 0.25, 0.50, 0.75, 1.0}` mixing `P_c` with uniform `W(m, w)` (`D_255` must decrease monotonically with `q`).
  - **Non-blocking descriptive control:** Positional `W_clu` (`k_0 = 8, S_0 = {0, 1, 2}`).
  - **Null controls:** `NULL-1` (uniform random subset of `[0, 2^m)` of size `|W|`, `5` seeds) and `NULL-2` (interval `[0, |W|)`).

## 4. Panel 2 — E2E Prime-Order `E(F_p)` LHW-ECDLP Benchmark

- **Regimes (`5` cells):** `(m, w) in {(20, 4), (24, 4), (24, 5), (32, 4), (32, 5)}`.
- **Targets:** `n_targets = 64` uniformly sampled `x in W(m, w)` per cell (`320` planted targets total) from frozen PRNG seeds; identical `Q = [x]P` instances are fed to all 4 arms. Every solve is independently verified for `[x_rec]P == Q`, `x_rec < 2^m`, and `popcount(x_rec) == w`.
- **Moduli tested for Arms 1 and 2 (`4` moduli spanning all three families, including strictly folded Mersenne `G_255 < 255`):**
  - `M = 63` (Mersenne `2^6 - 1`), `M = 65` (Fermat `2^6 + 1`), `M = 61` (generic odd prime, `ord_61(2) = 60 > m`), `M = 255` (Mersenne `2^8 - 1`, where `G_255 <= 162 < 255` at `w = 4` and `G_255 <= 218 < 255` at `w = 5`).
- **Four matched algorithms:**
  1. **`planted_visible_mod_M_rep` (Positive Control — Visible `x mod M`):** Receives `r = x mod M` as side information (modeling classical subset-sum Schroeppel–Shamir / BCJ / Esser–May). Partitions `L_1 = W(m, floor(w/2))` and `L_2 = W(m, ceil(w/2))` into residue buckets `L_1(a)` and `L_2((r - a) mod M)` and runs the modular representation filter `rep_filter(M, r)`, sweeping bucket residues `a` (`0..M-1`, halved to unordered pairs `{a, r - a}` when `L_1 = L_2` at even `w`) in `W = 64` Montgomery batches until hitting one of the `C(w, floor(w/2))` disjoint representations `u + v = x` (`[u]P == Q - [v]P`). Achieves `~M`-fold peak-table reduction, `~M`-fold (to `~M * C(w, w_L)`-fold) candidate-pair reduction, and `~2.5x–6x` EC `ops30` speedup over unfiltered Coppersmith split MITM. (`5 * 4 * 64 = 1,280` verified solves.)
  2. **`group_mod_M_rep_guess` (Class `F_M` Filter in Prime-Order `E(F_p)` — Unknown `x mod M`):** Calls the exact same `rep_filter(M, r)` subroutine without knowing `x mod M`, iterating over the exact reachable residue image `r in rho_M(W(m, w))` in **two modes** on every target: (i) **optimal descending-mass residue ordering** `r_(1), ..., r_(G_M)` (minimizing expected guess rank to `A_M`), and (ii) **canonical ascending residue ordering** (measured on all `1,280` instances alongside the exact worst-case `G_M`-pass bound). (`2 * 1,280 = 2,560` verified solves.)
  3. **`coppersmith_split_mitm` (Unfiltered Split-System BSGS Baseline):** Deterministic randomized balanced bit-partitions `(L_t, R_t)` with `|L_t| = floor(m/2)`, `|R_t| = ceil(m/2)`, building baby-step table `[u]P` for `u in W(L_t, floor(w/2))` and probing `Q - [v]P` for `v in W(R_t, ceil(w/2))` in `W = 64` batches until `[u]P == Q - [v]P`. Zero modular guessing. (`5 * 64 = 320` verified solves.)
  4. **`cyclefree_pollard_rho` (Generic Baseline):** Reference `W = 16` batched cycle-free tame-wild Pollard interval jump walk on `[0, 2^m)` (`8` tame + `8` wild lanes, `32` positive deterministic jumps of mean `~2^{m/2}/8`, distinguished-point collision detection, strictly bounded iteration cap with deterministic re-seed fallback on cap) recovering `[x]P == Q` verbatim on every target, reported alongside the generic square-root floor `sqrt(|W(m, w)|)`. (`5 * 64 = 320` verified solves.)

Total E2E verified curve solves in Panel 2: **`4,480 / 4,480` (`100%`)**.

## 5. Pre-registered Numeric Falsifier (`FALSIFIER-LHW-MODULAR-FILTER-WIN`)

The obstruction claim `H-LHW-371a91` (`LEAD-RHO-lhw-modular-filter-price`) is **falsified** (`falsifier_triggered = true`) if **any** of the following holds:
1. **Fold-bound violation (`F1`):** Any Mersenne (`2^k - 1`) or Fermat (`2^k + 1`) modulus with `w <= k <= m` has `G_M < C(k, w)`.
2. **Hidden concentration (`E2` / `F2`):** On Panel 1, `R_worst = min_M (C_M^worst / B) <= 0.25` at `>= 2` cells with `R_worst` decreasing in `m` across `m in {20, 24, 32, 40}` (with all controls passing).
3. **E2E prime-order modular-filter win:** On Panel 2, `group_mod_M_rep_guess` (in either optimal descending-mass or canonical residue order, unknown `x mod M`) achieves mean `ops30 < 0.90 * coppersmith_split_mitm_ops30` on any `(m, w, M)` cell with `100%` verified `[x]P == Q` solves.
4. **Conservation violation:** Any Panel 1 `(m, w, M)` cell exhibits disjoint-split `S_join(rho_M(W)) != |L_1| * |L_2|`.

## 6. Lean 4 Formalization Scope (`lean/LhwModularFilterPrice.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `>= 24` theorems, `0 sorry`, standard axioms only) formally proving:
1. **Exact Coverage Lower Bound:** `G_M = |rho_M(W)| <= |R_tried|` for any residue-pass set `R_tried` covering `W`, plus `|W| <= G_M * n_max` (`G_M >= M / D_M`) and the cross-multiplied Lemma 2 threshold `D_M^2 > M`.
2. **Representation-Sum Conservation Identity:** `sum_{r < M} sum_{a < M} |L_1(a)| * |L_2((r - a) mod M)| = |L_1| * |L_2|`, exact equality `S_join(rho_M(W)) = |L_1| * |L_2|` when `L_1 + L_2 subset W`, Cauchy–Schwarz lower bound on average bucket work, and pigeonhole lower bound on average guess rank `A_M`.
3. **Prime-Order Group Visibility Obstruction:** Every additive homomorphism `phi : Z/NZ -> Z/MZ` with `Nat.Coprime N M` is identically zero (`Hom(Z/NZ, Z/MZ) = {0}`), closing any exact modular projection for prime `N` and `1 < M < N`.
4. **Mersenne & Fermat Residue-Folding Bounds & `H-LHW-90bf21` Verification:** `2^k ≡ 1 (mod 2^k - 1)`, universal popcount non-increase `popcount(x % (2^k - 1)) <= popcount(x)`, zero-residue obstruction `popcount(x) >= k` for positive multiples of `2^k - 1`, `2^(2k) ≡ 1 (mod 2^k + 1)`, exact distinct-residue lower bounds `G_M >= C(k, w)` for Mersenne/Fermat folds, and exact worked-cell identities of `H-LHW-90bf21`.
