# Protocol: Paley Difference-Set Expander vs AP, Random, and Hybrid Strides for the `m = 3` IC Relation Matrix (`L3-STRIDE-CALCULUS-20261221`)

- **Study ID:** `L3-STRIDE-CALCULUS-20261221`
- **Branch:** `research/prime-l3-stride-calculus-20261221`
- **Origin:** Cross-math L3 (`L3-STRIDE-CALCULUS`) study testing whether cyclic block-design / Paley quadratic-residue difference-set expander strides induce either faster rank saturation (eliminating the stuck tail of `m = 3` relation collection) or low cyclic displacement rank `rank(Z M - M Z)` and cheaper sparse Wiedemann / Markowitz linear algebra on ordinary prime-field curves.
- **Prior-art check:** Shared `research-kb` CLI/MCP is unavailable in this environment (`research-kb: no executable found`); in-repo atlas and `research/` corpus checked (`research/prime_field_open_leads_registry_20261217/EXPERIMENTS/L3.md`, `research/relation_leads_20261202/l3_fb_walk`, `suite/src/cryptanalysis/ic_framework/linalg.rs`).
- **Standing:** Public synthetic toy prime-order curves only (`p in {16411, 65537, 131071}`). Every empirical number and assertion carries `[pcc:unverified]`. No `PCC-*` identifier is minted.

## 1. Research question

Does designing the target stride sequence `R_j = [a_j] G + [b_j] Q` via:
- **(A) `ap`:** Arithmetic-progression (AP) constant strides `R_j = R_0 + [j] T`,
- **(B) `paley`:** Paley `(q, (q - 1)/2, (q - 3)/4)` quadratic-residue difference-set expander strides,
- **(C) `random`:** IID random strides drawn from an `L`-entry precomputed random jump table (`L = (q - 1)/2`), or
- **(D) `hybrid`:** 50/50 interleaved AP + Paley hybrid strides

lower any of:
1. the **queries-to-full-rank** count `Q_full` (and `Q_full / B` ratio, eliminating the rank-saturation stuck phase of `m = 3` relation collection),
2. the **cyclic displacement rank** `rank_{F_r}(Z M - M Z)` of the collected `B x B` relation matrix `M` over `F_r`, or
3. the **scalar sparse Wiedemann (`O(B * nnz)` Krylov + Berlekamp-Massey)** and **Markowitz sparse Gaussian elimination** `F_r` field-operation count and combined `collection_ops + wiedemann_la_ops` end-to-end DLP solve cost,

across ordinary prime-order elliptic curves over `F_p` at `p in {16411, 65537, 131071}` with factor-base sizes `B_1 = round(r^{1/3})` and `B_2 = 2 * round(r^{1/3})`, `10` paired target seeds per `(p, B)` cell (`240` full curve instances across the four stride arms), calibrated against **(E) `planted_circulant`** positive control (`60` instances) and a disjoint-seed **A/A negative control** on `random` `[pcc:unverified]`?

## 2. Frozen curves, factor bases, and seed pairing

For each prime `p in {16411, 65537, 131071}`, we fix the canonical ordinary non-special prime-order Weierstrass curve `E: y^2 = x^3 + 3 x + b_E` over `F_p` (`b_E >= 1` minimal such that `4 * 3^3 + 27 * b_E^2 != 0 mod p`, `r = #E(F_p)` is prime, and `r != p`, hence `j(E) not in {0, 1728}` and `E` is non-anomalous):

| `p` | Curve `y^2 = x^3 + 3x + b_E` | Prime order `r = #E(F_p)` | Canonical `G` | `B_1 = round(r^{1/3})` (Paley `q_1`, `L_1`) | `B_2 = 2 B_1` (Paley `q_2`, `L_2`) |
|---:|---|---:|---|---|---|
| `16411` | `y^2 = x^3 + 3x + 46` | `16603` | `(0, 5113)` | `26` (`q_1 = 59`, `L_1 = 29`) | `52` (`q_2 = 107`, `L_2 = 53`) |
| `65537` | `y^2 = x^3 + 3x + 73` | `65983` | `(1, 8894)` | `40` (`q_1 = 83`, `L_1 = 41`) | `80` (`q_2 = 163`, `L_2 = 81`) |
| `131071` | `y^2 = x^3 + 3x + 2` | `131321` | `(0, 512)` | `51` (`q_1 = 103`, `L_1 = 51`) | `102` (`q_2 = 211`, `L_2 = 105`) |

- **Factor base (`FB`, size `B`):** `P_0 = G` (anchoring `log_G(P_0) = 1`), followed by `P_1, ..., P_{B-1}` chosen deterministically as the `B - 1` affine points on `E(F_p)` with smallest `x > x(G)` and canonical `y = min(y, p - y) > 0`. Distinct `x`-coordinates ensure `P_{i_1} != +- P_{i_2}` for `i_1 != i_2`.
- **Target pairing (`10` seeds `s in 0..9` per `(p, B)` cell):** Seed stream `("instance", root_seed, p, B, s)` draws `k in {2, ..., r - 2}` and passes only the affine coordinates of `Q = [k] G` to the collector and solvers (`k` is withheld until post-solve verification). All four stride arms `(A)-(D)` share identical `(E, G, FB, Q)` on every `(p, B, s)` cell.

## 3. Exact `m = 3` MITM collector, stride schedules, and LA solvers

### 3.1 Exact `m = 3` Meet-in-the-Middle (MITM) relation collector

An `m = 3` factor-base relation for `R_j = [a_j] G + [b_j] Q != O` is an unordered triple `0 <= i_1 <= i_2 <= i_3 < B` such that:
`R_j = P_{i_1} + P_{i_2} + P_{i_3}` on `E(F_p)`, yielding `(e_{i_1} + e_{i_2} + e_{i_3})^T x = a_j + b_j k (mod r)`.

- **MITM table setup (charged to `collection_ops`):** Enumerate all `B (B + 1) / 2` unordered 2-sums `P_{i_1} + P_{i_2}` (`0 <= i_1 <= i_2 < B`) in affine coordinates and index them in a direct-address bucket table `buckets[x]` (`0 <= x < p`).
- **Per-query batch-affine MITM probe (charged to `collection_ops`):** Given `R_j = (x_R, y_R)`, test `R_j - P_{i_3}` across `i_3 in 0..B-1`:
  - First check `x_R == x(P_{i_3})`: if `R_j == P_{i_3}` (`R_j - P_{i_3} = O`), skip (requires `P_{i_1} + P_{i_2} = O`, impossible since `x(P_{i_1}) != x(P_{i_2})` for `i_1 != i_2` and `2 P_i != O` for odd prime `r`); if `R_j == -P_{i_3}`, compute `-2 P_{i_3}` directly.
  - Across all remaining `i_3` with `d_{i_3} = x_R - x(P_{i_3}) != 0`, invert all `d_{i_3}` simultaneously via **Montgomery batch inversion** (`1` modular inversion + `3 (n - 1)` multiplications over `F_p`), compute `x(R_j - P_{i_3}) = lambda_{i_3}^2 - x_R - x(P_{i_3})`, and evaluate `y(R_j - P_{i_3})` only when `buckets[x_diff]` is non-empty. When a valid `i_1 <= i_2 <= i_3` witness satisfies `P_{i_1} + P_{i_2} + P_{i_3} == R_j` (checked by exact affine addition), emit the relation.

### 3.2 The four stride arms `(A)-(D)` and positive control `(E)`

Each stride arm uses a 4-bit fixed-base window table for `G` and `Q` (charged to `stride_setup_ops`) and advances each query `j >= 1` via **one curve addition** per step:

1. **Arm `(A)` (`ap`):** Draw `(a_0, b_0), (u, v) in (F_r^*)^2` from `("arm-ap", root_seed, p, B, s)`; set `R_0 = [a_0] G + [b_0] Q`, `T = [u] G + [v] Q`, and step `R_j = R_{j-1} + T`.
2. **Arm `(B)` (`paley`):** Let `q` be the smallest prime `q = 3 (mod 4)` with `q >= 2 B + 1`, and let `D_q = {d_0 < d_1 < ... < d_{L-1}}` (`L = (q - 1)/2 >= B`) be the sorted nonzero quadratic residues modulo `q` (a `(q, (q - 1)/2, (q - 3)/4)` Paley cyclic difference set). Draw `(a_0, b_0)` and linearly independent `(u_1, v_1), (u_2, v_2) in (F_r^*)^2` from `("arm-paley", root_seed, p, B, s)`, set `T_1 = [u_1] G + [v_1] Q`, `T_2 = [u_2] G + [v_2] Q`, and precompute the `L` cyclic gap strides `Delta_m = [d_m - d_{m-1}] T_1` (`1 <= m < L`) and wraparound stride `Delta_0 = T_2 + [d_0 - d_{L-1}] T_1` so query `j = c L + m` visits the exact Paley difference-set translate `R_{c L + m} = (R_0 - [d_0] T_1) + [c] T_2 + [d_m] T_1` at `1` curve addition per query.
3. **Arm `(C)` (`random`):** Precompute `L = (q - 1)/2` random jump points `U_m = [u_m] G + [v_m] Q` (`0 <= m < L`, `(u_m, v_m) in (F_r^*)^2`) and origin `R_0` from `("arm-random", root_seed, p, B, s)`; on each query `j >= 1`, draw `idx_j ~ Uniform(0..L-1)` iid and step `R_j = R_{j-1} + U_{idx_j}` (`1` curve addition per query). An additional disjoint-seed A/A stream `("arm-random-aa", root_seed, p, B, s)` calibrates sampling noise.
4. **Arm `(D)` (`hybrid`):** Interleaves `50/50` query-by-query between an independent AP walk (`j` even) and an independent Paley difference-set walk (`j` odd) drawn from `("arm-hybrid", root_seed, p, B, s)`, using `1` curve addition per query.
5. **Control `(E)` (`planted_circulant`):** Constructs a deterministic full-rank `B x B` cyclic-circulant weight-3 matrix `C` over `F_r` (`C_{i, (i + c_t) mod B} = 1` for offsets `(0, c_1, c_2)` with `gcd(1 + t^{c_1} + t^{c_2}, t^B - 1) = 1` in `F_r[t]`), plants consistent right-hand sides `a_i + b_i k = (C x)_i (mod r)` with `x_0 = 1` and true target `Q = [k] G`, and passes `(C, a, b, Q)` through the exact same displacement-rank, Wiedemann, and Markowitz solvers.

### 3.3 Online rank-growth instrument, cyclic displacement rank, and exact LA solvers

- **Online `F_r` rank-growth tracker (instrument):** Maintains an incremental echelon basis in `F_r^B`. Whenever a smooth relation increases subspace rank `rk -> rk + 1`, its **raw unreduced weight-3 row** is appended to `M` and `query_at_rank[rk]` is recorded (tracking milestones `50%`, `75%`, `90%`, `100%` of `B` plus dependent-relation rejections). Collection terminates when `rk == B` (cap: `50000` queries per run, zero timeouts expected).
- **Exact cyclic displacement rank:** Let `Z` be the `B x B` cyclic shift matrix (`(Z v)_i = v_{(i + B - 1) mod B}`). Compute `D = Z M - M Z (mod r)` and exact `disp_rank = rank_{F_r}(D)` via Gaussian elimination over `F_r`.
- **Exact Scalar Sparse Wiedemann solver (`M^T w = e_0` over `F_r`):**
  1. Draw random projection `u in (F_r^*)^B` and run `2 B` sparse Krylov steps `v_0 = e_0`, `v_{t+1} = M^T v_t` (`O(B * nnz(M))`), recording `s_t = <u, v_t>` for `0 <= t < 2 B`.
  2. Run **Berlekamp-Massey** over `F_r` on `(s_0, ..., s_{2B - 1})` to obtain minimal polynomial `f(lambda) = sum_{i=0}^d c_i lambda^i` (`d <= B`, `c_d = 1`), verify `f(M^T) e_0 == 0` and `c_0 != 0` (retrying with next seeded `u` and charging all ops if `u` had non-maximal annihilator), and reconstruct `w = -c_0^{-1} sum_{i=1}^d c_i v_{i-1}`.
  3. Recover `k_wied = (1 - w^T a) * (w^T b)^{-1} mod r` (if `w^T b == 0 mod r`, collect one auxiliary off-line smooth relation `(m_*, a_*, b_*)`, solve `M^T w_* = m_*`, and use `(w_*^T b - b_*) k = a_* - w_*^T a`, charging all extra ops), then verify `[k_wied] G == Q` by curve scalar multiplication.
- **Exact Markowitz Sparse Gaussian Elimination solver (`M^T w = e_0` over `F_r`):** Pivot at each step `0..B-1` on active `(row, col)` minimizing `(row_nnz - 1) * (col_nnz - 1)`, back-substitute for `w_gauss`, recover `k_gauss`, and assert `w_gauss == w_wied` and `[k_gauss] G == Q`.
- **Matched Pollard rho reference:** Deterministic negation-map `32`-adding Pollard rho solver on the same `30` `(p, s)` target instances, reported strictly as distance remaining (`combined_wiedemann_ops / rho_fp_ops`), never as a pass/fail gate.

### 3.4 Exact operation accounting

Modular inversions over `F_p` and `F_r` execute via binary `powmod(x, q - 2, q)` calling the counted field `mul` primitive, so every inversion charges its exact modular multiplications (`~1.5 log_2 q` muls) with no arbitrary weight constant; raw `muls_excl_inv`, `invs`, `muls_incl_inv`, and `adds` are all emitted. Primary cost metrics:
- `collection_ops`: `fp_muls_incl_inv` across `stride_setup + mitm_setup + query_strides + query_mitm` (online rank-tracker instrument `F_r` ops are logged separately and excluded so LA is not double-counted).
- `wiedemann_la_ops` / `gauss_la_ops`: `fr_muls_incl_inv` for the complete Wiedemann / Markowitz linear solve and scalar recovery.
- `combined_wiedemann_ops = collection_ops + wiedemann_la_ops` (primary end-to-end IC cost).

## 4. Decision rule & Lean 4 obligation

- **Decision rule:** Evaluate frozen predictions `P1`, `P2`, `P3` and the `>= 2.0x` falsifier.
- **Core Lean 4 (`lean/PaleyStride.lean`, `leanprover/lean4:v4.34.1`, zero external deps, `0 sorry`, standard axioms only, no `native_decide`):**
  1. Establish over any `Lean.Grind.CommRing R` (and concretely for `n x n` matrix operators) that any operator `C` commuting with the cyclic shift `Z` (`Z * C = C * Z`) has zero cyclic displacement (`Z * C - C * Z = 0`), and show that cyclic circulant `n x n` matrices commute with `Z` `[pcc:unverified]`.
  2. Establish that the `(7, 3, 1)` Paley quadratic-residue difference set `{1, 2, 4} mod 7` covers every nonzero residue `d in {1, 2, 3, 4, 5, 6}` as `a - b (mod 7)` with exact multiplicity `1` `[pcc:unverified]`.
