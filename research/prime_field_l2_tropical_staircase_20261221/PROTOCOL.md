# Protocol: Tropical Initial-Ideal & Weighted-Order Search for the Kummer/QRS Semaev F4 Fall-Degree Slope (`L2-STAIRCASE-SLOPE-20261221`)

- **Study ID:** `L2-STAIRCASE-SLOPE-20261221`
- **Branch:** `research/prime-l2-tropical-staircase-20261221`
- **Origin:** Cross-Math L2 (`L2-STAIRCASE-SLOPE`, house-lane Lead 2): tropical initial-ideal deformation and integer weight-cone search over the Petit-Kosters-Messeng (PKM) Kummer squaring-chain tower + Semaev `S_3` (`m = 2`) and chained `S_4` (`m = 3`) decomposition ideals over `F_p`.
- **Prior-art check:** Shared `research-kb` CLI/MCP is not mounted in this worktree environment; in-repo prior art checked directly (`research/prime_field_presentation_wall_20261214/`, `research/aux_curve_isogeny_dickson_conjugacy_20261219/`, `suite/src/cryptanalysis/f4_fp_tower.rs`, `suite/examples/pkm_tower_pilot.rs`).
- **Standing:** Public synthetic toy prime-field instances only (`p in {12289, 40961}`). Every empirical number and claim carries `[pcc:unverified]`. No `PCC-*` identifier is minted (stage diagnostic of the algebraic decomposition solver; no coordinate-input ECDLP solver is claimed).

## 1. Research question

For the Kummer squaring-chain tower (`y_{i,1} = x_i^2, y_{i,2} = y_{i,1}^2, ..., y_{i,t-1}^2 = 1`, cutting out `V = mu_{2^t} subset F_p^*` of cardinality `|V| = 2^t`) coupled with Semaev `S_3(x_1, x_2, x_R) = 0` (`m = 2`, depths `t in {2, 3, 4, 5, 6}`) and chained `S_4` (`S_3(x_1, x_2, u) = 0` and `S_3(u, x_3, x_R) = 0` with free internal abscissa `u`, `m = 3`, depths `t in {2, 3, 4}`) over `F_p` (`p in {12289, 40961}`):

1. Standard unweighted `degrevlex` (`w = (1, ..., 1)`) gives Macaulay / F4 solving degree `D(t)` growing slowly with `t`, while active matrix width grows exponentially with `t` `[pcc:unverified]`.
2. Under a **tropical weight vector `w in Z_{>0}^n`** — comparing `uniform` (`w = (1, ..., 1)`), `pole` (`w(x_i) = 1, w(y_{i,k}) = 2^k`), `reverse_tower` (`w(x_i) = 2^{t-1}, w(y_{i,k}) = 2^{t-1-k}`), and `32` seeded integer weight schedules `w in {1..8}^n` in pure Rust, alongside `7` variable-ordering, 2-block elimination, and homogenizing schedules in `msolve` 0.11.0 — what are:
   - the exact **tropical initial ideal `in_w(G_w)`** and exact monomial staircase outside `in_{<_w}(I)`,
   - the exact weighted Macaulay matrix rank, column count at minimal solving degree, and first non-trivial weighted fall degree `d_fall(w, t)` in pure Rust, and
   - the exact `msolve` 0.11.0 first-Groebner-basis matrix column count and F4 round count?
3. Does **any** tropical weight cone or variable order lower the effective Macaulay matrix dimension (`macaulay_cols` at minimal solving degree) below `degrevlex` by `>= 2.0x` with a strictly smaller per-level growth exponent across `t = 3, 4, 5, 6`, or is the tower quotient-algebra dimension `|V|^m = 2^{m t}` an invariant staircase floor forcing exponential `Theta(2^{c t})` column growth across every tropical cone `[pcc:unverified]`?

## 2. Frozen fields, curves, polynomial systems, and targets

- **Prime fields:** `p in {12289, 40961}`. Since `12289 = 3 * 2^{12} + 1` and `40961 = 5 * 2^{13} + 1`, `2^{12} | (p - 1)` for both primes, so the full `2^t`-th roots-of-unity subgroup `V = mu_{2^t} = {z in F_p^* : z^{2^t} = 1}` splits completely in `F_p` with `|V| = 2^t` for every `t in {2, 3, 4, 5, 6}`.
- **Deterministic curve selection:** For each `p in {12289, 40961}`, scan `b_E = 1, 2, ...` and pick the smallest `b_E >= 1` such that `E: y^2 = x^3 + 3 x + b_E` over `F_p` is nonsingular (`4 * 3^3 + 27 * b_E^2 != 0 mod p`), ordinary non-special (`j(E) not in {0, 1728}`, `#E(F_p) != p`), has **prime** group order `r = #E(F_p)`, and has at least `3` distinct abscissae in `mu_4` lifting to `E(F_p)` (guaranteeing pairwise-distinct planted summands in `mu_{2^t}` at every `t >= 2`).
- **Variables and canonical ordering (`n` variables):**
  - `m = 2` (`n = 2 t` variables, `2 t + 1` equations): `(x_1, x_2, y_{1,1}, ..., y_{1,t-1}, y_{2,1}, ..., y_{2,t-1})`.
  - `m = 3` (`n = 3 t + 1` variables, `3 t + 2` equations): `(x_1, x_2, x_3, u, y_{1,1}, ..., y_{1,t-1}, y_{2,1}, ..., y_{2,t-1}, y_{3,1}, ..., y_{3,t-1})`.
- **Generators (`I_full = I_tower + I_semaev` in `R = F_p[z_1, ..., z_n]`):**
  - **Tower ideal `I_tower`** (in `R_tower = F_p[x_1..x_m, y_{1,1}..y_{m,t-1}]`, `m t` variables and `m t` binomial generators): for each `i in 1..=m`,
    `y_{i,1} - x_i^2 = 0`, `y_{i,k+1} - y_{i,k}^2 = 0` (`1 <= k <= t - 2`), and `y_{i,t-1}^2 - 1 = 0`.
  - **Semaev ideal `I_semaev`:** Using `S_3(X_1, X_2, X_3) = (X_1 - X_2)^2 X_3^2 - 2 ((X_1 + X_2)(X_1 X_2 + 3) + 2 b_E) X_3 + ((X_1 X_2 - 3)^2 - 4 b_E (X_1 + X_2))`:
    - `m = 2`: `S_3(x_1, x_2, x_R) = 0`.
    - `m = 3`: `S_3(x_1, x_2, u) = 0` and `S_3(u, x_3, x_R) = 0`.
- **Target pairing (`2` target kinds per `(p, m, t)` cell, `32` system instances total):**
  - `planted`: deterministic stream `("planted", root_seed, p, m, t)` draws `m` distinct on-curve points `P_1, ..., P_m` with `x(P_i) in mu_{2^t}` and `P_1 + ... + P_m != O` (and `P_1 + P_2 != O` for `m = 3`), setting `x_R = x(-(P_1 + ... + P_m))` so `d_sol = dim_{F_p}(R / I_full) >= 2`.
  - `random`: deterministic stream `("random", root_seed, p, m, t)` draws uniform `x_R in F_p` with `0` algebraic-closure decompositions over `V^m` (checked by the exact closure oracle, so `1 in I_full` and `d_sol = 0`), measuring exact Nullstellensatz refutation degree and matrix rank `[pcc:unverified]`.

## 3. Tropical weight schedules, initial ideals, and weighted Macaulay / `msolve` instruments

### 3.1 The `35` tropical weight vectors `w in Z_{>0}^n`

For `alpha in N^n`, define weighted degree `wdeg_w(alpha) = sum_{j=1}^n w_j alpha_j` and the `w`-refined monomial order `<_w` comparing `wdeg_w` first and breaking ties by `degrevlex` (total unweighted degree, then reverse-lexicographic comparison). For `0 != f = sum c_alpha z^alpha`, its **tropical initial form** (maximum-weight convention aligned with `<_w`, Sturmfels *Groebner Bases and Convex Polytopes* Prop. 1.8) is `in_w(f) = sum_{wdeg_w(alpha) = W_max(f)} c_alpha z^alpha`. If `G_w` is the reduced `<_w`-Groebner basis of an ideal `I`, then `in_w(I) = <in_w(g) : g in G_w>` and `in_{<_w}(I) = <LT_{<_w}(g) : g in G_w>`, whose standard-monomial complement `Std_{<_w}(I)` has cardinality `dim_{F_p}(R / I)`.

We test `35` prefix-consistent positive integer weight schedules across all depths `t`:
1. **`uniform` (`degrevlex` baseline):** `w_j = 1` for all `1 <= j <= n`.
2. **`pole` (pole-order doubling weights):** `w(x_i) = 1`, `w(y_{i,k}) = 2^k` (`1 <= k <= t - 1`), and `w(u) = 1` when `m = 3`. Every tower generator `y_{i,k} - y_{i,k-1}^2` is an exact `w`-homogeneous binomial on a tropical Groebner-fan wall.
3. **`reverse_tower` (top-down halving weights):** `w(x_i) = 2^{t-1}`, `w(y_{i,k}) = 2^{t-1-k}` (`1 <= k <= t - 1`), and `w(u) = 2^{t-1}` when `m = 3`. Every tower generator has strictly monomial initial form `in_w = -y_{i,k-1}^2` (`-x_i^2` at `k = 1`).
4. **`search_00 .. search_31` (`32` searched schedules in `{1..8}^n`):**
   - `search_00 .. search_15` (`16` `S_m`-symmetric tower profiles): deterministic level profiles `(omega_0, ..., omega_5; omega_u) in {1..8}^7` from `SEEDS.json` spanning sub-doubling (`omega_k < 2 omega_{k-1}`), wall-hitting (`omega_k = 2 omega_{k-1}`), super-doubling partial-elimination (`omega_k > 2 omega_{k-1}`, collapsing lower levels into mixed-radix univariate powers), alternating, V-shaped, and pseudo-random profiles; at depth `t`, `w(x_i) = omega_0`, `w(y_{i,k}) = omega_k`, and `w(u) = omega_u`.
   - `search_16 .. search_31` (`16` summand-asymmetric profiles): deterministic per-summand profiles `(omega_{i,0..5})_{i=1..3}` and `omega_u` in `{1..8}` breaking `S_m` symmetry across summands while taking the exact `0..t-1` prefix at each depth `t`.

### 3.2 Pure-Rust exact tropical initial-ideal & weighted quotient-Macaulay engine

Implemented in `native/` (`#![forbid(unsafe_code)]`, zero external crates):
1. **Tower Groebner basis & staircase (`G_w(I_tower)`):** Compute the exact reduced `<_w`-Groebner basis `G_w(I_tower)` by Buchberger S-pair completion (cross-checked between full multivariate completion and per-summand chain completion), extract `in_w(G_w(I_tower))` (counting monomial vs wall-binomial initial forms and distinct Groebner cones traversed across the `35` weight vectors), and enumerate `Std_{<_w}(I_tower)` explicitly to verify `|Std_{<_w}(I_tower)| = 2^{m t}`.
2. **Weighted tower-quotient Macaulay filtration (`\overline{M}_{<= W}(w)`):** Just as `suite/src/cryptanalysis/f4_fp_tower.rs` operates in the quotient by `I_tower`, reduce each Semaev generator `f_j` to its `<_w`-normal form `\overline{f}_{j,w} = NF_{G_w(I_tower)}(f_j)`. Because `<_w`-reduction never increases `wdeg_w`, for every weighted degree `W >= 0` and every standard multiplier `mu in Std_{<_w}(I_tower) x {u^r}` with `wdeg_w(mu) + wdeg_w(\overline{f}_{j,w}) <= W`, the row `NF_{G_w(I_tower)}(mu * \overline{f}_{j,w})` is supported entirely inside the standard column set:
   `C_{<= W}(w) = {m in Std_{<_w}(I_tower) x {u^r} : wdeg_w(m) <= W}`.
   Incrementally echelonizing `\overline{M}_{<= W}(w)` over `F_p` in `<_w`-descending column order as `W` increases records:
   - **`d_fall(w, t)`:** the first weighted degree `W` at which a newly reduced row yields a non-zero pivot whose `<_w`-leading monomial has `wdeg_w < W` (first non-trivial weighted degree fall).
   - **`W_solve(w, t)`:** the minimal weighted degree `W` at which `J_W = <LT_{<_w}(G_w(I_tower)) union LT_{<_w}(pivots_{<= W})>` satisfies `dim_{F_p}(R / J_W) = d_sol` (by Macaulay's theorem, `J_W = in_{<_w}(I_full)` iff `dim_{F_p}(R / J_W) = dim_{F_p}(R / I_full) = d_sol`; for `random` targets `d_sol = 0`, this is `1 in rowspan(\overline{M}_{<= W}(w))`).
   - **`macaulay_cols(w, t) = |C_{<= W_solve}(w)|`**, `macaulay_rows(w, t)`, `macaulay_rank(w, t)`, and after full back-reduction of the minimal pivots, the exact reduced Groebner basis `G_w(I_full)` (checked by `0` non-zero S-pair remainders on small cells), `in_w(G_w(I_full))`, and `|Std_{<_w}(I_full)| = d_sol` `[pcc:unverified]`.

### 3.3 `msolve` 0.11.0 first-GB sweep across `7` schedules

For every `(p, m, t, target_kind)` instance (`32` instances), invoke `/home/adamburan/.local/bin/msolve` (`v0.11.0`, single thread `-t 1`, verbose `-v 2`) across `7` schedules (`224` `msolve` runs):
1. `drl_x_first`: `-g 1` on `(x_1..x_m, [u], y_{1,1}..y_{m,t-1})`.
2. `drl_y_top_first`: `-g 1` on reverse order `(y_{m,t-1}..y_{1,1}, [u], x_m..x_1)`.
3. `drl_level_interleaved`: `-g 1` on level-interleaved order `(x_1..x_m, [u], y_{1,1}..y_{m,1}, ..., y_{1,t-1}..y_{m,t-1})`.
4. `drl_random_perm`: `-g 1` on a deterministic seeded permutation of all `n` variables.
5. `elim_x_block`: `-e <m_or_m+1> --elim-drl 0` placing `(x_1..x_m, [u])` in elimination block 1 (`w(x, u) >> w(y)` tropical limit).
6. `elim_top_y_block`: `-e <m> --elim-drl 0` placing `(y_{1,t-1}..y_{m,t-1})` in elimination block 1 (`w(y_{.,t-1}) >> 1` top-level collapse).
7. `homog_drl`: `-g 1` on `h`-homogenized generators `f_j^{hom}(z, h)` with homogenizing variable `h` last (pure homogeneous Macaulay/F4 schedule without early affine degree drops).

From each `-v 2` log we extract `first_gb_rounds`, `first_gb_solving_deg`, `first_gb_max_cols`, `first_gb_max_rows`, and verify solution count parity (`msolve` default run on `drl_x_first` vs exact Rust closure oracle).

## 4. Controls, Otto harness, and Lean 4 obligation

- **Exact algebraic-closure oracle:** Exhaustive enumeration over `V^m` in Rust (`m = 2`: direct `S_3(x_1, x_2, x_R) == 0` count; `m = 3`: exact polynomial `gcd(S_3(x_1, x_2, U), S_3(U, x_3, x_R))` degree over `F_p[U]`, counting `F_p`-closure solutions with multiplicity without leaving `F_p`). Every `G_w(I_full)` staircase count across all `35` weights (`32 * 35 = 1,120` weighted evaluations) and `msolve` must match `d_sol` with `0` disagreements `[pcc:unverified]`.
- **Weight-ray scaling positive/invariance control:** On every `(p, m, t <= 4)` instance, running `scale(3, pole)` (`3 * w`) must produce bit-identical `<_w` Groebner bases, `macaulay_cols`, and `macaulay_rank`, with `W_solve(3 w, t) == 3 * W_solve(w, t)` and `d_fall(3 w, t) == 3 * d_fall(w, t)`.
- **Otto lab (`otto_lab/`):** Register the question, baseline vs tropical weight hypotheses (with `uniform_aa` negative control and `ray_scale_control` / staircase invariance checks), run and judge via `/home/adamburan/work/otto/bin/otto`, distill the settled fact, and pass `otto audit`.
- **Core Lean 4 (`lean/TropicalInitial.lean`, `leanprover/lean4:v4.34.1`, zero external deps, `0 sorry`, standard axioms only):**
  1. Prove exact additivity of weighted monomial degree `wdeg w (m1 + m2) = wdeg w m1 + wdeg w m2` for exponent vectors `m1, m2 : List Nat` and weights `w : List Nat`.
  2. Prove that scaling `w` by `c : Nat` scales weighted degree (`wdeg (scale c w) m = c * wdeg w m`) and for `c > 0` preserves strict weight ordering: `wdeg w m1 < wdeg w m2 <-> wdeg (scale c w) m1 < wdeg (scale c w) m2` (as well as weight-tie equality).
