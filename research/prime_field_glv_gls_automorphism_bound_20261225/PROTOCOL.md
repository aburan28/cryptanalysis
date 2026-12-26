# Protocol: `PRIME-AUTOMORPHISM-GLV-GLS-ENDOMORPHISM-SPEEDUP-BOUND-20261225` (`EXP-PGLV-001`)

**Wave:** 93A
**Status:** Preregistered (Commit 1, pre-implementation)
**Branch:** `research/prime-glv-gls-automorphism-bound-20261225`
**Experiment Spec:** `EXP-PGLV-001.yaml` / `experiment.yaml`
**Seed Manifest:** `SEEDS.json` (immutable once committed)

---

## 1. Research Question

`secp256k1` (`y^2 = x^3 + 7`, `j = 0`) carries the Gallant–Lambert–Vanstone (`GLV`) efficiently computable endomorphism `phi(x, y) = (beta * x, y) = [lambda]P` (`beta^2 + beta + 1 = 0 mod p`, `lambda^2 + lambda + 1 = 0 mod N`, `|Aut(E)| = 6`), and `j = 1728` curves (`y^2 = x^3 + a x`, `p = 1 mod 4`) carry `psi(x, y) = (-x, i * y) = [mu]P` (`i^2 + 1 = 0 mod p`, `mu^2 + 1 = 0 mod N`, `|Aut(E)| = 4`). Can `GLV` / `GLS` endomorphisms or 2D Lagrange–Gauss lattice scalar decomposition `k = k_1 + k_2 * lambda mod N` break the `Theta(sqrt(N))` asymptotic ECDLP barrier on `j = 0` (`secp256k1`-family) or `j = 1728` prime-order `E(F_p)` — or is `|Aut(E)| <= 6` strictly a constant-factor ceiling (`<= sqrt(6) = 2.4495x`, `<= 1.2925` bits) where 2D decomposition preserves `Theta(N)` search-box area `[pcc:unverified]`?

## 2. Exact Mathematical & Algebraic Preliminaries

1. **Short Weierstrass Automorphism Classification (`char(F_p) >= 5`):**
   - An automorphism fixing `O` of `E: y^2 = x^3 + a x + b` has the form `(x, y) -> (u^2 x, u^3 y)` with `u in F_p^*`, `u^4 a = a`, and `u^6 b = b`.
   - **Generic (`a != 0` and `b != 0`, `j not in {0, 1728}`):** `u^4 = 1` and `u^6 = 1` implies `u^2 = 1`, so `Aut(E) = {+1, -1}` (`|Aut(E)| = 2`).
   - **`j = 1728` (`b = 0`, `a != 0`):** `u^4 = 1`. When `p == 1 mod 4`, `i in F_p^*` (`i^2 = -1`) gives `psi(x, y) = (-x, i*y)` of order `4` (`|Aut(E)| = 4`). Note the intrinsic rational `2`-torsion point `(0, 0) in E(F_p)[2]`, which forces `2 | #E(F_p)`. Thus the minimal cofactor for `j = 1728` over `F_p` is `h = 2` (`#E(F_p) = 2 * N` with prime subgroup order `N == 1 mod 4`, obtained whenever `a` is a quadratic non-residue mod `p` and `(p + 1 +- 2v)/2` is prime); on the prime-order subgroup `<G> = [2]E(F_p)` of order `N`, `psi` acts faithfully as `[mu]` (`mu^2 + 1 == 0 mod N`) with exact orbit size `4` on `<G> \ {O}` `[pcc:unverified]`.
   - **`j = 0` (`a = 0`, `b != 0`, `secp256k1`-family):** `u^6 = 1`. When `p == 1 mod 3`, `beta in F_p^*` (`beta^2 + beta + 1 = 0`) gives `phi(x, y) = (beta * x, y)` of order `3`, generating `Aut(E) = <-1, phi>` of order `6`. Prime-order curves (`h = 1`, `#E(F_p) = N` prime, `N == 1 mod 3`, `N != p`) exist abundantly (including `secp256k1`) and have exact orbit size `6` on `E(F_p) \ {O}` `[pcc:unverified]`.

2. **2D Lagrange–Gauss Lattice Decomposition & Area Conservation:**
   - For `j = 0` (`lambda^2 + lambda + 1 = 0 mod N`) or `j = 1728` (`mu^2 + 1 = 0 mod N`), define the 2D GLV lattice `L_GLV = {(v_1, v_2) in Z^2 : v_1 + v_2 * lambda == 0 mod N}` of covolume `det(L_GLV) = N`.
   - Exact 2D Lagrange–Gauss reduction on basis `{(N, 0), (-lambda, 1)}` produces a shortest basis `{v_1, v_2}` with `|det(v_1, v_2)| = N` and `||v_1||, ||v_2|| = O(sqrt(N))`.
   - Babai nearest-plane rounding computes `c_1 = round((k * v_{2,2}) / N)`, `c_2 = round((-k * v_{1,2}) / N)` (using exact integer rounding), yielding `(k_1, k_2) = (k, 0) - c_1 v_1 - c_2 v_2` with `k_1 + k_2 * lambda == k mod N` and `max(|k_1|, |k_2|) = O(sqrt(N))`.
   - Forward Shamir multi-scalar multiplication (`[k_1]G + [k_2]phi(G)`) halves the scalar bit-length (`~50%`), speeding up signing/verification. However, any 2D search box `[-B_1, B_1] x [-B_2, B_2]` covering all `N` cold scalars must satisfy `(2 B_1 + 1)(2 B_2 + 1) >= N`, locking full-range 2D BSGS to `(2 B_1 + 1) + (2 B_2 + 1) >= 2 * sqrt(N)` (`Omega(sqrt(N))`) `[pcc:unverified]`.

3. **Cycle-Free `O(1)`-RAM Quotient Pollard Rho (`<-1>`, `GLV-4`, `GLV-6`):**
   - For each automorphism group `Aut in {{1}, <-1>, <-1, psi>, <-1, phi>}` (`|Aut| in {1, 2, 4, 6}`), map every point `P` to its canonical orbit representative `canon(P) = min_{g in Aut} (g(P).x, g(P).y)` with tracked multiplier `u in Aut`.
   - Use a deterministic memoryless `W = 16` adding walk `S_j = [a_j]G + [b_j]Q` (`j in 0..16`) indexed by `i = h(canon(P))`. To eliminate fruitless short cycles (`2`-cycles from `u = -1`, `3`-cycles from `u in {lambda, lambda^2}`, `4`-cycles from `u in {mu, -mu}`) while keeping `F` strictly memoryless and `O(1)`-RAM, whenever `u != 1` and `h(canon(P + S_i)) == i`, deterministically bump `i <- (i + 1) mod W` (counted fully in `ec_ops`). Run Brent's `O(1)`-RAM cycle-finding algorithm; if a rare degenerate relation (`b_diff == 0 mod N`) occurs, reseed deterministically and charge ALL cumulative steps and EC operations to the solve `[pcc:unverified]`.

## 3. Five-Panel Experimental Plan

### Panel 1 — Exact `j = 0` & `j = 1728` GLV Automorphism & 2D Gauss Decomposition Positive Control A
- **Corpus:** `24` curves across `12b..22b` (`2` per bit size `{12, 14, 16, 18, 20, 22}` for each family): `12` `j = 0` (`p = 1 mod 3`, `h = 1`, prime `N`) and `12` `j = 1728` (`p = 1 mod 4`, minimal `h = 2`, prime subgroup `N = 1 mod 4`).
- **Samples:** `1,000` random non-identity points per curve (`24,000` points total).
- **Checks:**
  1. `100.0%` (`12,000/12,000`) exact `phi(P) == [lambda]P` and orbit size `|Aut(E)*P| == 6` on `j = 0`.
  2. `100.0%` (`12,000/12,000`) exact `psi(P) == [mu]P` and orbit size `|Aut(E)*P| == 4` on `j = 1728`.
  3. `100.0%` (`24,000/24,000`) exact 2D Gauss lattice determinant `|det| == N` and Babai reconstruction `[k_1]G + [k_2]phi(G) == [k]G` (resp. `psi(G)`), confirming `max(|k_1|, |k_2|) = O(sqrt(N))` and `~50%` bit-length halving `[pcc:unverified]`.

### Panel 2 — Active Faulty Short-2D-GLV-Scalar Positive Control B
- **Corpus:** The `12` `j = 0` curves (`12b..22b`), `4` faulty targets per curve (`48` targets total).
- **Fault model:** `k_1, k_2` drawn uniformly from `[-B, B]` with `B = floor(N^{1/4})` (excluding `(0, 0)`), `k = (k_1 + k_2 * lambda) mod N`, `Q = [k]G`.
- **Solvers:**
  1. Live signed 2D BSGS exploiting `x`-coordinate symmetry: baby table `{ x([k_1]G) -> k_1 : k_1 in [0, B] }`, giant scan `k_2 = 0, +1, -1, +2, -2, ...` checking `Q - [k_2]phi(G)` (`O(N^{1/4})` ops and RAM).
  2. Matched `W = 16` `GLV-6` quotient Pollard rho (`O(sqrt(N/6))` ops, `O(1)` RAM).
- **Checks:** `48/48` (`100.0%`) verified recovery `[k_rec]G == Q` for both solvers; 2D BSGS OLS exponent `~0.25 << 0.50` (`> 10x` speedup over `GLV-6` rho at `22b`) `[pcc:unverified]`.

### Panel 3 — Core Prime-Field `|Aut(E)| in {2, 4, 6}` Constant-Factor Ceiling & 2D Area-Conservation Wall
- **Corpus:** `28` cold curves across `12b..18b`: `10` `j = 0` (`h = 1`), `10` `j = 1728` (minimal `h = 2`, prime subgroup `N`), `8` generic `j not in {0, 1728}` (`a != 0, b != 0`, `h = 1`).
- **Panel 3A (Quotient-Rho Constant-Factor Lock):**
  - Primary preregistered run: `4` seeds per curve (`40` `j = 0`, `40` `j = 1728`, `32` generic = `112` targets) across bare (`|Aut| = 1`), negation (`<-1>`, `|Aut| = 2`), `GLV-4` (`<-1, psi>`, `|Aut| = 4` on `j = 1728`), and `GLV-6` (`<-1, phi>`, `|Aut| = 6` on `j = 0`), plus a matched `16`-seed calibration sweep on the same `28` curves for tight constant-factor CIs.
  - Measure OLS `log2(steps)` vs `log2(N)` (and `ec_ops`), constant speedup ratios `bare/neg2 ~ sqrt(2)`, `bare/glv4 ~ 2.0`, `bare/glv6 ~ sqrt(6)`, and bit savings `<= 1.2925` bits `[pcc:unverified]`.
- **Panel 3B (2D GLV Area-Conservation Wall):**
  - `20,000` cold uniform scalars (`1,000` per curve across the `20` `j = 0`/`j = 1728` curves) decomposed via exact 2D Gauss reduction + Babai rounding.
  - Measure `max(|k_1|, |k_2|) / sqrt(N)`, normalized area `|k_1|*|k_2| / N`, exact short-box hit rate `max(|k_1|, |k_2|) <= floor(N^{1/4})` vs random-geometry `((2B+1)^2 - 1)/(N-1) ~ 4/sqrt(N)`, ROC AUC (`~0.50`), and Miller–Madow bias-corrected `MI_bc` (`~0.000` bits) between `(x(Q), x(phi(Q)))` and `(sign(k_1), LSB(k_1))` `[pcc:unverified]`.
- **Panel 3C (Generic `j not in {0, 1728}` Zero-Extra-Automorphism Wall):**
  - On all `8` generic curves, directly enumerate all `u in F_p^*` solving `u^4 a = a` and `u^6 b = b`: verify `|Aut(E)| == 2` (`0` order-`3`/`4`/`6` automorphisms) and compute Frobenius discriminant `|Delta_pi| / p = (4p - t^2) / p ~ 3.0` `[pcc:unverified]`.

### Panel 4 — End-to-End Live Benchmarks & `secp256k1` Concrete Security Table
- Compare all `5` live arms:
  1. `biased_glv_2d_box_bsgs_control` (`48/48` verified, `OLS ~ 0.25`, `O(N^{1/4})` RAM)
  2. `j0_glv6_equivalence_rho` (`40/40` verified, `OLS ~ 0.50`, `~sqrt(6)` speedup, `O(1)` RAM)
  3. `j1728_glv4_equivalence_rho` (`40/40` verified, `OLS ~ 0.50`, `~2.0x` speedup, `O(1)` RAM)
  4. `generic_neg2_rho` (`32/32` verified, `OLS ~ 0.50`, `~sqrt(2)` speedup, `O(1)` RAM)
  5. `cold_glv_short_box_probe` (`0/20` cold `j = 0`/`1728` curves solved within `[-floor(N^{1/4}), floor(N^{1/4})]^2`)
- Certify exact `secp256k1` 256-bit parameters (`p, N, beta, lambda`) and concrete bit-security table (`bare 2^{128.33}`, `<-1> 2^{127.83}`, `GLV-6 2^{127.03}`, saving strictly `<= 1.2925` bits) `[pcc:unverified]`.

### Panel 5 — Core Lean 4 Formalization (`>= 120` Public Theorems, `0 sorry`)
- File: `lean/GlvGlsAutomorphismSpeedupWall.lean` (`leanprover/lean4:v4.34.1`, zero external deps, `< 15 s` build, `[propext, Quot.sound]` axioms only).
- Machine-check: (1) `j = 0` & `j = 1728` endomorphism algebra & minimal `h = 2` cofactor on `j = 1728`; (2) Weierstrass automorphism classification ceiling `|Aut(E)| in {2, 4, 6}` for `char(F_p) >= 5`; (3) 2D GLV lattice determinant invariance & box-counting / AM-GM area-conservation `Omega(sqrt(N))` wall; (4) quotient-rho `<= sqrt(6)` (`< 1.30` bits) constant-factor ceiling and exact `secp256k1` `2^{256}` arithmetic certification (`6 * (2^{126})^2 < secp256k1_N < 2^{256}`) `[pcc:unverified]`.

## 4. Invalidation & Execution Hygiene
- Zero external Rust crates (`#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` = 0 warnings).
- Strict timeouts: `timeout 15 cargo test --release` (`< 2 s`), `timeout 30 <binary>`, clean-tree `tools/benchrec.py` (`commit_dirty: false`, `wall_s < 20 s`, target `< 5 s`).
- Every recovered scalar is verified by exact curve scalar multiplication `[k_rec]G == Q`; any mismatch invalidates the run.
- Zero `PCC-*` IDs minted; every empirical quantity tagged `[pcc:unverified]`.
