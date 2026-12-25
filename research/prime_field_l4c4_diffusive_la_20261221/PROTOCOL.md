# Protocol: Driven-Diffusion Rank-Growth Optimal Stopping and Correlated-Target Relation-Matrix Linear Algebra (`L4-C4-DIFFUSIVE-SCHEDULE-AND-CORRELATED-LA-20261221`)

- **Study ID:** `L4-C4-DIFFUSIVE-SCHEDULE-AND-CORRELATED-LA-20261221`
- **Branch:** `research/prime-l4c4-diffusive-la-20261221`
- **Directory:** `research/prime_field_l4c4_diffusive_la_20261221/`
- **Origins unified:** Cross-Math `crossmath-leadmix-20261220/L4-diffusive-schedule` (Arm 1) and Mythos `mythos-rho-leads-20261220/C4-subexp3-correlated-la` (Arm 2, unblocking `ic_m2_linear_ladder_20261024`) `[pcc:unverified]`.
- **Standing:** Public synthetic ordinary prime-order elliptic curves over `F_p` (`n in {17, 19, 20, 21, 22, 23}` bits) `[pcc:unverified]`. Every quantitative claim, ratio, slope, count, and finding carries `[pcc:unverified]`, and `0` `PCC-*` ledger IDs are minted `[pcc:unverified]`.

## 1. Scientific Questions

1. **Arm 1 (`L4` Driven-Diffusion Rank-Growth & Optimal-Stopping Scheduler):**
   - Sequential index-calculus (IC) relation collection over a factor base `FB = {P_0, ..., P_{B-1}}` of size `B` on an ordinary prime-order curve `E(F_p)` (`#E(F_p) = r` prime) generates `m`-sparse relation rows over `F_r` whose rank `R(t)` increments by `+1` iff the arriving row lies outside the current mod-`r` row span (`R(t) <= B - 1` homogeneous co-rank-1 target, `R(t) <= B` inhomogeneous full-rank target) `[pcc:unverified]`.
   - **(1a) Fokker-Planck / Mean-Field ODE-SDE Calibration:** Does a closed-form 1D rank-closure driven-diffusion Fokker-Planck ODE/SDE (`dr/dc = 1 - r^m`, linear-noise variance `dv/dc = -2 m r^{m-1} v + r^m (1 - r^m)` at normalized hit density `c = t / B`) match empirical `E[R(t)]` and `Var[R(t)]` on true mod-`r` Semaev `S_m` IC relation rows within `<= 10%` at `t = B`, or does multi-component sparse hypergraph topology break 1D rank-Markov closure (`> 10%` deviation at `m = 3`) while matching the occupancy-driven hypergraph mean-field model within `<= 3%` `[pcc:unverified]`?
   - **(1b) Bellman Optimal-Stopping Scheduler vs Fixed Over-Collection & Online Pivot Tracking:** Comparing (i) fixed over-collection budget `t_fixed = ceil(1.10 * E[tau_{B-1}])` (`+10%` safety margin plus batch rank check, with `+10%` fallback top-up on tail stragglers where `R(t_fixed) < B - 1`), (ii) incremental/batched Bellman dynamic-programming optimal-stopping scheduler `t*` stopping at the optimal verification cadence when `R(t*) = B - 1` with `0` excess rows, and (iii) per-step online Gaussian pivot tracking, does `t*` yield a super-constant scaling improvement (`slope < 1.0` in `E[tau_{B-1}]` vs `B / p_hit`) or remain a constant-factor scheduler (`0` exponent change, `~9.09%` nominal savings vs `t_fixed` budget and `1.0000x` parity in queries vs `online_pivot`) `[pcc:unverified]`?

2. **Arm 2 (`C4 / SUBEXP-3` Correlated-Target Relation-Matrix Linear Algebra):**
   - Previously blocked because `ic_m2_linear_ladder_20261024` did not preserve its `17..23`-bit relation matrices, does collecting relations along an arithmetic-progression target walk `R_j = R_0 + [j] T` (`T = [d_a]G + [d_b]Q`) induce exploitable algebraic or spectral structure in the resulting `m = 2` and `m = 3` mod-`r` relation matrices compared to independent random targets `R_j = [a_j]G + [b_j]Q` and matched row-weight Erdős–Rényi `m`-sparse matrices over `F_r` `[pcc:unverified]`?

## 2. Frozen Curve, Factor-Base, and Decomposition Construction

- **Canonical `n`-bit prime-order Weierstrass curve (`n in {17, 19, 20, 21, 22, 23}`):**
  - Let `p_n` be the largest prime `<= 2^n - 2 * ceil(2^{n/2}) - 16`, guaranteeing by Hasse's bound that both `p_n` and every curve order `#E(F_{p_n})` satisfy `2^{n-1} < p_n, #E(F_{p_n}) < 2^n` (`n`-bit prime field and `n`-bit group order) `[pcc:unverified]`.
  - Scan `b = 1, 2, ...` on `E_b : y^2 = x^3 - 3 x + b` over `F_{p_n}`, rejecting singular curves (`4(-3)^3 + 27 b^2 == 0 mod p_n`) and special `j in {0, 1728}`, until `#E_b(F_{p_n}) = r_n` (computed deterministically via Hasse-interval BSGS and verified prime via deterministic 64-bit primality testing) is prime `[pcc:unverified]`.
  - Generator `G` is the affine point on `E_b(F_{p_n})` with smallest `x in {0, ..., p_n - 1}` and smallest `y in {1, ..., (p_n - 1)/2}` `[pcc:unverified]`.
  - Factor base `FB = {P_0, ..., P_{B-1}}` consists of the first `B` affine points on `E_b(F_{p_n})` with `x > x(G)` in strictly increasing `x`-order normalized to `1 <= y <= (p_n - 1)/2` (`0` target dependence, pairwise disjoint `+-P_i` orbits) `[pcc:unverified]`.
- **Blind coordinate-only target input:**
  - For each seed, evaluator custody derives `x_secret in {2, ..., r_n - 2}` and passes only the public curve coordinates `Q = [x_secret] G` to the collector and linear-algebra solvers; `x_secret` is withheld at the Rust type boundary until post-solve curve verification `[x_recovered] G == Q` `[pcc:unverified]`.
- **Exact Semaev `S_2` and `S_3` point decomposition:**
  - `m = 2`: `R` decomposes as `s_1 P_i + s_2 P_j` (`0 <= i < j < B`, `s_1, s_2 in {+1, -1}`) via exact `x`-coordinate lookup validated by explicit evaluation of Semaev's quadratic summation polynomial `S_2(x(R), x(P_i), x(P_j)) == 0 (mod p_n)` and exact affine EC point equality `s_1 P_i + s_2 P_j == R` `[pcc:unverified]`.
  - `m = 3`: `R` decomposes as `s_1 P_i + s_2 P_j + s_3 P_k` (`0 <= i < j < k < B`, `s_1, s_2, s_3 in {+1, -1}`) via coordinate-hashed cyclic shift `k_0 = splitmix64(x(R)) mod B` into the exact `S_2` pair index (`S_B`-equivariant column symmetry), validated on every hit by explicit evaluation of Semaev's cubic summation polynomial `S_3(x(R), x(P_i), x(P_j), x(P_k)) == 0 (mod p_n)` and exact affine EC point equality `s_1 P_i + s_2 P_j + s_3 P_k == R` `[pcc:unverified]`.

## 3. Experimental Arms and Cell Grids

### 3.1 Arm 1 (`L4` Grid: `8` Scaling Cells x `200` Primary Seeds + `200` Disjoint A/A Seeds)

- **Cells (`200` seeds/cell from `SEEDS.json`):**
  - `m = 2` scaling cells (`4` cells): `(n=20, B=256)`, `(n=20, B=512)`, `(n=22, B=512)`, `(n=22, B=1024)` `[pcc:unverified]`.
  - `m = 3` scaling cells (`4` cells): `(n=20, B=256)`, `(n=22, B=256)`, `(n=22, B=512)`, `(n=22, B=1024)` `[pcc:unverified]`.
- **Observables per cell:**
  1. Empirical `E[R(t)]` and `Var[R(t)]` at hit checkpoints `t in {B/4, B/2, 3B/4, B, 3B/2, 2B}` (`t = B` primary falsifier checkpoint) vs:
     - Closed-form 1D rank-closure Fokker-Planck ODE/SDE (`dr/dc = 1 - r^m`, `dv/dc = -2 m r^{m-1} v + r^m (1 - r^m)`, integrated via RK4 at step `dc = 10^-4` and cross-checked against `r_2(c) = tanh(c)`, `v_2(c) = ((1/4) sinh(2c) - c/2) / cosh^4(c)` at `m = 2`) `[pcc:unverified]`.
     - Occupancy-coupled Erdős–Rényi hypergraph mean-field reference `[pcc:unverified]`.
  2. Stopping-time and total cost comparison to reach rank `B - 1` (`tau_{B-1}`):
     - `(i) fixed_overcollect`: nominal budget `h_fixed = ceil(1.10 * E[tau_{B-1}^{(hits)}])` plus batch sparse Gaussian rank check (reporting both single-batch nominal cost and straggler-completed cost with `+10%` top-up batches until `R >= B - 1`) `[pcc:unverified]`.
     - `(ii) bellman_optimal`: exact backward-induction Bellman SDP over verified rank `R in {0, ..., B - 1}` choosing batch cadence `delta*(R)` minimizing expected `queries * c_query + checks * c_check + reduce_fr_muls`, achieving `R(t*) = B - 1` with `0` excess rows under causal-slack verification (`delta <= (B - 1) - R` when `c_check << c_hit`) and demonstrating threshold monotonicity across a `c_check` sweep `[pcc:unverified]`.
     - `(iii) online_pivot`: per-hit incremental sparse Gaussian pivot reduction stopping at `tau_{B-1}` `[pcc:unverified]`.
  3. Log-log scaling regression of `E[tau_{B-1}^{(queries)}]` against `B / p_hit` across `B in {256, 512, 1024}` at fixed `n = 22` for `m = 2` and `m = 3` `[pcc:unverified]`.

### 3.2 Arm 2 (`C4 / SUBEXP-3` Ladder: `8` Cells x `16` Paired Seeds x `5` Matrix Schedules)

- **Ladder cells:** `(n, B) in {(17, 64), (19, 128), (21, 256), (23, 512)}` for both `m = 2` and `m = 3` (`8` cells total, preserving constant `2 B^2 / 2^n = 1/16` across the `ic_m2_linear_ladder_20261024` scaling law) `[pcc:unverified]`.
- **Schedules (`640` full-rank `B x B` matrices total):**
  1. `correlated_ap`: arithmetic-progression walk `R_j = R_0 + [j] T` (`R_0 = [a_0]G + [b_0]Q`, `T = [d_a]G + [d_b]Q`), collecting the first `B` linearly independent `m`-sparse relation rows `M` plus `1` extra relation `(w, a_extra, b_extra)` `[pcc:unverified]`.
  2. `iid_uniform`: independent uniform random scalars `(a_j, b_j) in (Z/r_n Z)^2`, `R_j = [a_j]G + [b_j]Q` on the identical curve, factor base, and blind target `Q` `[pcc:unverified]`.
  3. `iid_uniform_aa`: `iid_uniform` driven by the disjoint A/A seed stream from `SEEDS.json` `[pcc:unverified]`.
  4. `erdos_renyi_null`: uniform random `m`-sparse `B x B` full-rank matrix over `F_{r_n}` with matched distinct `m`-column supports and random `+-1` signs, paired with consistent blind synthetic RHS so `M^T y = w` recovers `x_secret` `[pcc:unverified]`.
  5. `planted_banded` (positive control): full-rank `B x B` `m`-sparse periodic block-banded matrix (`8 x 8` blocks along the diagonal, exact bandwidth `<= 7 <= 8`, exact row weight `m`) over `F_{r_n}`, proving solver sensitivity on both Markowitz GE fill-in/ops and Wiedemann minimal-polynomial degree `[pcc:unverified]`.
- **Linear-algebra & spectral instruments run on every `B x B` matrix `M`:**
  1. **Markowitz structured Gaussian elimination** solving `M^T y = w (mod r_n)` -> blind DLP recovery `x_ge = (a_extra - y^T a) * (y^T b - b_extra)^-1 mod r_n`, counting exact `F_{r_n}` multiplications/inversions and total fill-in nonzeros created `[pcc:unverified]`.
  2. **Scalar Sparse Wiedemann + Berlekamp-Massey** solving `M^T y = w (mod r_n)` -> blind DLP recovery `x_wied`, counting exact Krylov minimal-polynomial degree `deg(minpoly)` and total sparse matrix-vector products, asserting `[x_wied] G == Q` and `x_wied == x_ge` on `100%` of instances `[pcc:unverified]`.
  3. **Exact `M^T M` spectral moments & top singular value:** `mu_2 = Tr(M^T M) / B`, `mu_4 = Tr((M^T M)^2) / B`, `mu_6 = Tr((M^T M)^3) / B` (computed exactly over `Z` and mod `r_n`), and `sigma_max^2(M)` via `64`-step sparse power iteration `[pcc:unverified]`.

## 4. Formal Verification (Core Lean 4) & Otto Audit Obligations

- **Core Lean 4 (`lean/DiffusiveStopping.lean`, `leanprover/lean4:v4.34.1`, zero dependencies, `0 sorry`):**
  1. Finite-field linear subspace rank-increment drift identity (`q^B - q^k` non-redundant vectors out of `q^B`, strict positive drift for `q >= 2, k < B`, absorption at `k = B`, and monotone drift decay with `k`) `[pcc:unverified]`.
  2. Universal rank-dimension stopping floor `tau >= B - 1` (and causal checkpoint slack `(B - 1) - R(t_0) <= tau - t_0`) for every valid sequential rank trajectory and stopping schedule `[pcc:unverified]`.
  3. Bellman optimal-stopping / verification-batch threshold monotonicity in batch check cost `c_check` `[pcc:unverified]`.
- **Otto Lab (`otto_lab/`):** Preregistered hypotheses with A/A negative controls, pinned deterministic runner, formal `lake build` and Lean proof verification claims, `otto judge`, `otto distill` (`add fact`), and `otto audit --reverify` exiting `0` `[pcc:unverified]`.
