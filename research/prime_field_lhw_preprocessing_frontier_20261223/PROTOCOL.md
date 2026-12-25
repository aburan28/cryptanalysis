# Protocol: LHW-PREPROCESSING-FRONTIER-20261223

Date: 2026-12-23
Branch: `research/prime-lhw-preproc-frontier-20261223`
Directory: `research/prime_field_lhw_preprocessing_frontier_20261223/`
Atlas Lead: `LEAD-RHO-lhw-preprocessing-frontier` ("Low-weight DLP with preprocessing: the `(P, S, T, epsilon, U)` frontier")
Proposal Reference: `IDEA-20260930-79abd9` (`RQ-LHW-1877bb`)
Status: **FROZEN** before implementation and measurement.

## 1. Scientific Question

On an ordinary prime-order elliptic curve `E(F_p)` with prime group order `n > 2^m` (so low-Hamming-weight scalars `x in U = B(m, w)` of bit-length `m in {32, 40}` and Hamming weight `w in {4, 5, 6}` embed injectively without wraparound, `|U| = C(m, w)`), what is the exact operational `(P, S, T, epsilon, |U|)` frontier in group operations and charged `F_p` operations (`ops30 = fp_mul + fp_sqr + 30 * fp_inv`), and can a multi-mask compacted advice table (`randomized_perm_split_advice`) or weight-restricted Bernstein–Lange distinguished-point walk (`weight_restricted_bl_dp`) break the linear list-advice barrier `S * T >= 0.50 * |U|`?

Specifically, `IDEA-20260930-79abd9` identifies two structural obstacles on `B(m, w)`:
1. **Hypergeometric split loss on fixed bit-halves:** Partitioning `{0..m-1}` into `{0..m/2-1}` and `{m/2..m-1}` captures only `p_split = C(m/2, floor(w/2)) * C(m - m/2, ceil(w/2)) / C(m, w) < 0.41` of `B(m, w)` on the balanced weight layer, capping single-split Coppersmith advice tables once `S > C(m/2, floor(w/2))`.
2. **Non-closure walk-region blowup for translation walks:** Because `B(m, w)` is not closed under integer addition, any stateless hash-driven translation walk `Y -> Y + [s(h(Y))]G` (required for trajectory merging in Bernstein–Lange DP tables) expands into `R_T = B(m, w) + J_T` with `|R_T| >> |B(m, w)|`, inflating `S * T^2 / |U| >> 1`.

## 2. Verified Ordinary Prime-Order Test Curve

All cells run on the verified ordinary prime-order Short Weierstrass curve over the `61`-bit Mersenne prime `p = 2^61 - 1`:

| Parameter | Value | Verification |
| --- | --- | --- |
| Field prime `p` | `2305843009213693951` (`2^61 - 1`) | Prime (`61` bits, `p > 2^40`) |
| Curve `E(F_p)` | `y^2 = x^3 - 3x + 111` (`a = p - 3`, `b = 111`) | `4a^3 + 27b^2 != 0 (mod p)` |
| `j`-invariant | `1616729741622916372` | Ordinary (`j != 0, 1728`, `t = p + 1 - n = -1604388101`) |
| Group order `n` | `2305843010818082053` | Prime (`n > 2^61 > 2^40`, zero scalar wraparound) |
| Generator `G` | `(1, 509478702933351334)` | On curve (`y^2 == 109 mod p`), `G != O`, `[n]G == O` |

## 3. Target Grid `(m, w, S)` and Replicate Streams

- **Low-weight parameter grid `(m, w)` (`6` regimes):**
  - `(32, 4)`: `|U| = C(32, 4) = 35,960`, `C(16, 2) = 120`, `C(32, 2) = 496`, `p_split = 14,400 / 35,960 = 0.400445`
  - `(32, 5)`: `|U| = C(32, 5) = 201,376`, `C(16, 2) = 120`, `C(16, 3) = 560`, `C(32, 2) = 496`, `p_split = 67,200 / 201,376 = 0.333704`
  - `(32, 6)`: `|U| = C(32, 6) = 906,192`, `C(16, 3) = 560`, `C(32, 3) = 4,960`, `p_split = 313,600 / 906,192 = 0.346064`
  - `(40, 4)`: `|U| = C(40, 4) = 91,390`, `C(20, 2) = 190`, `C(40, 2) = 780`, `p_split = 36,100 / 91,390 = 0.395010`
  - `(40, 5)`: `|U| = C(40, 5) = 658,008`, `C(20, 2) = 190`, `C(20, 3) = 1,140`, `C(40, 2) = 780`, `p_split = 216,600 / 658,008 = 0.329175`
  - `(40, 6)`: `|U| = C(40, 6) = 3,838,380`, `C(20, 3) = 1,140`, `C(40, 3) = 9,880`, `p_split = 1,299,600 / 3,838,380 = 0.338580`
- **Matched storage budgets `S` (`4` levels):** `S in {64, 256, 1024, 4096}` stored table entries (`24` `(m, w, S)` frontier cells per arm per stream).
- **Blind target streams:** `Stream A` and independent replicate `Stream A'`, each drawing `n_targets = 32` uniformly random weight-`w`, `m`-bit scalars `x in B(m, w)` per `(m, w)` cell and passing only `Q = [x]G` and public `(E, G, m, w)` to the solver (`6 * 4 * 4 * 2 = 192` cells, `6,144` total blind ECDLP solves). Every returned `x_rec` must satisfy `x_rec < 2^m`, `popcount(x_rec) == w`, and `[x_rec]G == Q`.

## 4. Benchmark Arms (`4` Solvers Under Matched `S`)

All solvers use affine Short Weierstrass arithmetic with Montgomery batch inversion across `W = 64` lanes (`1` inversion + `3*(b - 1)` multiplications per batch of `b <= 64` additions; no negation-map folding) and one shared operation counter (`group_ops`, `fp_mul`, `fp_sqr`, `fp_inv`, `ops30 = fp_mul + fp_sqr + 30 * fp_inv`):

1. **`coppersmith_split_advice` (Incumbent 1 — Fixed-Half Coppersmith Advice):**
   - **Offline (`P`, `S`):** Compute basis `[2^i]G` (`i in 0..m-1`, `m - 1` doublings). On the canonical half-partition `L_0 = {0..m/2-1}`, `R_0 = {m/2..m-1}`, populate an open-addressed hash table of exact size `S` entries (`P = (m - 1) + S` offline group ops) starting with balanced left weight `j = w_L = floor(w / 2)` (`x_L in B(L_0, w_L)`), then adjacent uneven weights `j = w_L + 1, ..., min(w, m/2)` on `L_0` (plus `R_0` overflow if `L_0` exhausts before `S`, as at `(32, 4, S = 4096)`).
   - **Online (`T`, `epsilon`):** Probe `Q - [x_R]G` for `x_R in B(R_0, w - j)` across each populated fixed-half layer in `W = 64` Montgomery batches. Record empirical advice-hit rate `epsilon` (fraction of targets solved directly by the precomputed table), advice-pass ops `T_adv`, and `T_adv / max(epsilon, 1/|U|)`. On advice miss (`1 - epsilon`), run deterministic randomized balanced bit-split trials `(L_t, R_t)` with online baby-step scratch capped at `min(S, C(m/2, w_L))` entries until `100%` `[x]G == Q` recovery (`T` counts total online group ops including fallback).

2. **`weight_restricted_bl_dp` (Incumbent 2 — Weight-Vicinity Bernstein–Lange DP Table):**
   - **Offline (`P`, `S`):** Compute `[2^i]G` (`m - 1` doublings) and a deterministic `64`-entry weight-exchange step table `Sigma = {[2^{u_j} - 2^{v_j}]G : j in 0..63}` (`u_j != v_j in {0..m-1}`). Walk from deterministic weight-`w` seeds `[x_0]G` (`x_0 in B(m, w)`) via `Y_{k+1} = Y_k + Sigma[h(x(Y_k)) & 63]` using distinguished-point predicate `(h(x(Y_k)) & 1) == 0` (`dp_bits = 1`, step `>= 1`, max chain `16`) until `S` distinct DPs are stored (`P >= (m - 1) + S`, typically `P ~ (m - 1) + 2S` offline group ops, batched `W = 64`).
   - **Online (`T`, `epsilon`):** Run `W = 64` batched parallel chains of length `<= 16` from `Q` and deterministic single-exchange re-randomizers `Q + [2^u - 2^v]G` up to pre-registered walk cap `T_bl_cap = 4,096` online group ops per target, checking every visited DP against the `S`-entry advice table and verifying candidate `x_rec = a_dp - offset_k in B(m, w)`. Record empirical DP-table hit probability `epsilon` within `T_bl_cap`. Targets reaching `T_bl_cap` without DP collision complete `100%` `[x]G == Q` recovery via the `S`-bounded online Coppersmith fallback (all walk + fallback ops charged to `T` and `online_ops30`).

3. **`randomized_perm_split_advice` (Candidate — Multi-Mask Compacted Advice Table):**
   - **Offline (`P`, `S`):** Compute `[2^i]G` (`m - 1` doublings) and pack exact `S` distinct subset-sum entries (`P = (m - 1) + S` offline group ops — **exact `1.000x` `(P, S)` match with `coppersmith_split_advice` across all 24 cells**) into one compacted open-addressed hash table across deterministic balanced coordinate-split masks `(L_0, R_0), (L_1, R_1), ...` (`(L_0, R_0)` canonical, `(L_1, R_1) = (R_0, L_0)` complement, `(L_k, R_k)` Fisher–Yates bit-permutations): first packing distinct weight-`w_L` (`w_L = floor(w/2)`) sums `x_L in B(L_k, w_L)` up to `min(S, C(m, w_L))`, and when `S > C(m, w_L)` filling the remaining `S - C(m, w_L)` slots with distinct weight-`(w_L + 1)` sums across masks.
   - **Online (`T`, `epsilon`):** When the `(w_L + 1)` tier has expected hit multiplicity `|T_{w_L+1}| * C(w, w_L + 1) >= C(m, w_L + 1)`, probe `Q - [x_R]G` for `x_R in B(m, w - w_L - 1)` first; otherwise (or on high-tier miss) probe `Q - [x_R]G` for `x_R in B(R_k, w_R)` across the `K_perm` active masks in `W = 64` batches against the unified `S`-entry hash table (exploiting both intra-mask and cross-mask hits). On advice miss (`1 - epsilon`), complete `100%` `[x]G == Q` recovery via the `S`-bounded online Coppersmith fallback.

4. **`online_coppersmith_babystep_no_precomp` (`P = 0` Advice-Free Baseline):**
   - **Offline:** `P = 0`, `S_advice = 0`.
   - **Online (`T`):** Per cold target `Q`, compute `[2^i]G` (`m - 1` doublings) and iterate deterministic randomized balanced bit-splits `(L_t, R_t)` building an online baby-step table of size `min(S, C(m/2, floor(w/2)))` and probing `Q - [x_R]G` (`x_R in B(R_t, ceil(w/2))`) in `W = 64` batches until `100%` `[x]G == Q` recovery.

## 5. Pre-registered Numeric Falsifier (`FALSIFIER-LHW-SUBLINEAR-PREPROC`)

The pre-registered sub-linear preprocessing falsifier triggers (`falsifier_triggered = true`) **if and only if** any preprocessing arm (`coppersmith_split_advice`, `weight_restricted_bl_dp`, or `randomized_perm_split_advice`) achieves at any shared budget `S in {64, 256, 1024, 4096}` across **both** `(m = 40, w = 5)` and `(m = 40, w = 6)` (or in any `(m = 40, w in {5, 6})` cell replicated on both `Stream A` and `Stream A'`) with `100%` verified `[x]G == Q`:
1. `S * T < 0.50 * |U|` (where `T` is mean total online group operations to `100%` recovery), **AND**
2. `S * T^2 < 0.25 * |U|^2`, **AND**
3. beats **both** incumbents (`coppersmith_split_advice` and `weight_restricted_bl_dp`) by `>= 1.50x` in mean online `ops30` at matched `(P, S)` (`P_arm <= P_incumbent` and `S_arm == S`).

## 6. Lean 4 Formalization Scope (`lean/LhwPreprocFrontier.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only) proving:
1. **Vandermonde's hypergeometric split identity:** `sum_{j=0}^w C(m_1, j) * C(m_2, w - j) = C(m_1 + m_2, w)` for all `m_1, m_2, w : Nat`, plus the strict split-loss penalty `C(20, 3)^2 < C(40, 6)` (and all 6 benchmark `(m, w)` cells).
2. **Coppersmith single-split hit probability & permutation floor:** Exact cross-multiplied hit-probability bound showing any `t` half-splits covering `C(m, w)` must satisfy `C(m, w) <= t * C(m/2, floor(w/2)) * C(m - m/2, ceil(w/2))` (`t >= ceil(1 / p_split)`, proving `t >= 3` at `(40, 6)` and `t >= 4` at `(40, 5)`).
3. **Generic TMD & list-advice lower bounds:** Trail-walk collision bound `|U| <= S * T^2` (and balanced AM-GM bound `4 * |U| <= S * T_on^2`) alongside the static list-advice bilinear capacity bound `U_hit <= S * T` and uniform average-probe bound `2 * S * sum_T >= |U| * (|U| + S) > |U|^2` (`S * E[T] > 0.50 * |U|`).
