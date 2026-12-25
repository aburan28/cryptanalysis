# Protocol: Guarded Cyclic-Index + Narrow-Base 1LP IC vs Equal-Memory Precomputed Rho

- **Study ID:** `cyclic_1lp_vs_precomputed_rho_20261221`
- **Rank:** Rank 3 from the IC Bottleneck Review (PR `#3040`)
- **Date Frozen:** `2026-12-25T14:16:00Z`
- **Branch:** `research/cyclic-1lp-vs-precomputed-rho-20261221`
- **Status:** Frozen before any measured ladder outcomes. All unverified numbers are tagged `[pcc:unverified]`. No `PCC-*` claims are registered by this protocol.

## 1. Research Question

Does combining PR `#3094`'s guarded cyclic-index orbit stepping (division-free inner loop) with Rank-2's narrow-base (`alpha = 0.50`) 1-large-prime (1LP) exact merging (`C1_cyc`) outperform `[pcc:unverified]`:

1. **`B0`**: Optimal-base pair-table index calculus (standard modulo indexing, no 1LP),
2. **`R_cold`**: Cold same-target automorphism-aware Pollard rho (`r = 32` adding walk with negation / CM automorphism folding), and
3. **`R_precomp`**: Equal-memory Bernstein–Lange precomputed-table rho (PR `#3092` distinguished-point tradeoff, given the exact same peak table/LP entry capacity `W` as `C1_cyc`),

across a growing-rung prime-order elliptic-curve ladder (`b = 12, 14, 16, 18, 20`) under both cold (`K = 1`) and amortized multi-target (`K ∈ {10, 100, 1000}`) workloads?

## 2. Relation Semantics

- **Group:** Prime-order elliptic curve $E(\mathbb{F}_p)$ with `#E(F_p) = N` prime, cofactor `h = 1`, and generator `G` of order `N`.
- **Curve families:** At each rung `b ∈ {12, 14, 16, 18, 20}`, we instantiate three fresh prime-order curves over primes `p` of bit-length `b` with `p ≡ 1 (mod 12)`:
  - `generic`: `j ∉ {0, 1728}`, automorphism group `Aut(E) = {±1}` of size `w = 2`.
  - `j1728`: `y^2 = x^3 + a x` (`b_coeff = 0`), `Aut(E) = ⟨i⟩` of size `w = 4` with `i^2 ≡ -1 (mod p)` and eigenvalue `λ_i^2 ≡ -1 (mod N)`.
  - `j0`: `y^2 = x^3 + b_coeff` (`a = 0`), `Aut(E) = ⟨-ω⟩` of size `w = 6` with `ω^3 ≡ 1 (mod p)` and eigenvalue `λ_ω^3 ≡ 1 (mod N)`.
- **Orbit factor base:** Full-point relations modulo `Aut(E)` orbits. Each column `o ∈ {0, ..., m-1}` represents one canonical orbit representative `P_o ∈ E(F_p)`. Any point `α(P_o)` contributes its exact eigenvalue `e(α) ∈ F_N^*` to column `o`.
- **Relation row:** A sparse canonical vector over `F_N^m` with right-hand side `a ∈ F_N` satisfying `∑ c_o P_o = [a]G`.
- **1LP exact merging (`C1_cyc`):** A partial relation `[a]G = α(P_o) + γ(D)` where `D ∉ FB` is indexed by the canonical orbit abscissa `x_canon(D) = min_{τ ∈ Aut} x(τ(D))`. When a second partial `[a']G = α'(P_{o'}) + γ'(D)` hits the same `x_canon(D)`, the large prime `D` is eliminated modulo `N` to produce an exact weight-`≤ 2` full relation over the narrow factor base.
- **Degenerate rows:** Duplicate, unit-scaled, and zero/cancellation rows (including 1LP self-cancellation where `o == o'` and coefficients cancel mod `N`) are detected, counted, and discarded before linear algebra.
- **Certification:** Exact Gaussian elimination over `F_N` produces orbit logs and pivot rows. Independent pivot-certificate replay checks `∑ c_o log(P_o) ≡ a (mod N)` on every pivot row and checks `[log(P_o)]G == P_o` for every column `[pcc:unverified]`. Matrix rank is tracked separately from target logs `[pcc:unverified]`.

## 3. Complete Cost Boundary & Equal-Memory Parity

Every arm executes all field arithmetic (`F_p` and `F_N`) through one shared `CountedField` counter:

- **Raw counters:** `M` (multiplications), `S` (squarings), `A` (additions/subtractions), `I` (inversions).
- **Weighted FOP metric:** `FOP = 1.0 * M + 0.8 * S + 0.1 * A + 10.0 * I`.
- **Wall-clock time:** Monotonic nanoseconds (`offline_ns`, `online_ns`).
- **Charged components:**
  - **Offline (`B0`, `C1_cyc`):** Factor-base point lifting (including Legendre tests, Tonelli–Shanks square roots, rejected non-residue candidates), batched-inversion orbit sweeps, relation collection, 1LP merging, exact `F_N` Gaussian elimination, and pivot-certificate replay.
  - **Online (`B0`, `C1_cyc`):** Coordinate-only target descent from `Q` (sweeping `Q + [r]G - P_o` against `fb.index` for `B0`, and against `fb.index ∪ lp_table` for `C1_cyc` using recovered 1LP logs `[pcc:unverified]`) plus final `[l_Q]G == Q` check.
  - **Cold (`R_cold`):** `Offline = 0`. Per target `Q`, charges `r = 32` step-point setup, automorphism-folded Pollard rho walk steps until collision, modular inversion for `l_Q`, and `[l_Q]G == Q` verification.
  - **Offline (`R_precomp`):** Matches PR `#3092` (`preprocessing_rho_ec.rs`) semantics: `r = 32` step-point setup, random-start walks until distinguished point (`dp_bits` low hash bits zero), storing `DP -> scalar` up to exact memory parity `max_entries = W`.
  - **Online (`R_precomp`):** Per target `Q`, walks from `Q + [c_0]G` (`c_0 = 0` on attempt 0, fresh random `c_0` on restart after DP miss or cycle cap), checks DP table, and charges `[l_Q]G == Q` verification. If the DP online budget is exhausted without a hit, a counted collision fallback or censoring flag is recorded explicitly (censoring is never disguised as mathematical failure).
- **Equal-memory parity (`W`):** For each curve instance, `C1_cyc` runs first and records its peak stored hash-table entries `W = |fb.index| + |lp_table|` (each entry is one `(u64, record)` map slot) and estimated table bytes. `R_precomp` is configured with `max_entries = W` distinguished-point table entries and `dp_bits = floor(log2(N / (4 * W))).max(0)` (so expected table fill is `≤ 25%` of the DP space, avoiding coupon-collector blowup while matching Bernstein–Lange's `W * A ≈ N` regime).
- **Cold and amortized endpoints:** For `K ∈ {1, 10, 100, 1000}`:
  $$\text{FOP}_{\text{amort}}(K) = \frac{\text{FOP}_{\text{offline}}}{K} + \text{FOP}_{\text{online}}(Q_i).$$
  Cold cost is `K = 1`.

## 4. Arms and Frozen Hyperparameters

- **`B0` (Optimal-Base Pair-Table IC):**
  - Orbit count: `m_opt = clamp(round(1.5 * (N / w)^{1/3}), 12, 512)`.
  - Indexing: standard `(rep_off + start + i) % m` inside `SWEEP_BLOCK = 64` batched inversion.
  - No 1LP table; target relation count `m_opt + 6`.
- **`C1_cyc` (Narrow-Base `alpha = 0.50` 1LP + Guarded Cyclic-Index):**
  - Orbit count: `m_narrow = max(8, floor(0.50 * m_opt))`.
  - Indexing: PR `#3094` guarded `cyclic_index(j, m) = if j >= m { j - m } else { j }` with `debug_assert!(m > 0 && j < 2 * m)` inside `SWEEP_BLOCK = 64` batched inversion.
  - 1LP exact merging with table cap `LP_CAP = clamp(ceil(3.0 * sqrt(2.0 * m_narrow * (N / w))), 64, 65536)`; target relation count `m_narrow + 6`.
- **`R_cold` (Automorphism-Aware Pollard Rho):**
  - `r = 32` adding walk with Floyd/distinguished-point collision detection on canonical `Aut(E)` orbits, cold per target.
- **`R_precomp` (Equal-Memory Bernstein–Lange Precomputed-Table Rho):**
  - `r = 32` adding walk, `max_entries = W` (exact parity with `C1_cyc`), `dp_bits = floor(log2(N / (4 * W))).max(0)`, `max_offline_steps = 8 * W * 2^{dp_bits}`, `max_online_steps = 16 * max(N / max(W, 1), 64)`.

## 5. Natural Targets, Statistics, and Exceptional Branches

- **Natural arbitrary targets:** 10 distinct, out-of-base arbitrary targets `Q_i = [d_i]G` per curve (`30` targets per rung, `150` targets across the 5-rung ladder). The solver receives only `(E, G, Q_i)` coordinates.
- **Primary endpoints:**
  1. Per-rung geometric mean FOP ratio `FOP(C1_cyc, K) / FOP(baseline, K)` for each baseline `∈ {B0, R_cold, R_precomp}` and `K ∈ {1, 10, 100, 1000}`.
  2. Per-rung wall-time ratio `ns(C1_cyc, K) / ns(baseline, K)`.
- **Uncertainty quantification:** Hierarchical cluster bootstrap (`2000` resamples, seeded deterministically from `SEEDS.json`) resampling curve instances and targets within each rung to compute 95% percentile confidence intervals. A 95% CI containing `1.0` is reported as **inconclusive**, never equivalence.
- **Censoring:** Any censored solve (budget cap reached before `[l_Q]G == Q` check passes) is recorded with `solved = false` and `censored = true`, excluded from uncensored medians and reported explicitly as a censoring rate `[pcc:unverified]`.
- **Unit tests for exceptional branches:** Guarded `cyclic_index` exact parity vs `%` across block boundaries, 1LP merging and self-cancellation detection, `R_precomp` offline/online hit accounting, wrong-log rejection, empty-table refusal, 2-torsion / repeated abscissae / point-at-infinity handling, censoring behavior, and bit-exact replay determinism.

## 6. Evidence Taxonomy & Non-Extrapolation

All results are classified strictly under the empirical cryptanalysis taxonomy:
- **Toy-only (`b = 12..20`):** No extrapolation to cryptographic bit sizes (`b ≥ 128`) is claimed or implied.
- Separate reporting of **component gain** (e.g., `C1_cyc` vs `B0` offline relation collection and division-free sweep), **end-to-end gain** (`K = 1` vs `K = 10..1000`), **dominated mechanisms** (if `R_precomp` or `R_cold` dominates at equal memory), and **inconclusive** cells (95% CI spanning `1.0`).
