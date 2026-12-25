# Protocol: Cycle-Free Canonical-Representative Automorphism-Orbit Pollard Rho (`CYCLEFREE-AUT-ORBIT-RHO-20261221`)

- **Study ID:** `CYCLEFREE-AUT-ORBIT-RHO-20261221`
- **Branch:** `research/prime-cyclefree-orbit-rho-20261221`
- **Origin:** Stage-10 negation-rho fruitless-cycle collapse (`PR #2925`, `solve_rho_negation_coordinate_only`, which degraded to `105.6 * sqrt(r)` steps at `k = 32` and failed at `k = 34` `[pcc:unverified]`).
- **Standing:** Public synthetic toy/mid-scale prime-field curves (`k in {14, 18, 22, 26, 28}`). Every empirical number and claim carries `[pcc:unverified]`. No `PCC-*` identifier is minted.

## 1. Research question and mechanism

In an additive `K`-branch walk on `+-1`-canonicalized representatives `X -> canon_2(X + R_{h(X) mod K})`, any step whose sum `X + R_i` requires negation (`probability 1/2`) lands at `X' = -X - R_i`. Whenever `h(X') mod K == i` (`probability 1/K`), the next step computes `canon_2(X' + R_i) = canon_2(-X) = X` with identical `(a, b) mod r` coefficients, trapping the walk in a fruitless 2-cycle at rate `p_2 = 1 / (2 K)` per step (`1 / 16` for `K = 8`, expected survival `16` steps) `[pcc:unverified]`. On `j = 0` (`2m = 6`, `1 + beta + beta^2 = 0`) and `j = 1728` (`2m = 4`, `1 + iota + iota^2 + iota^3 = 0`), analogous same-partition stabilizer identities also admit fruitless 3-cycles (`e in {2, 4}`) and 4-cycles (`e in {1, 3}`) whenever consecutive canonical states select the same partition index `i`. When the distinguished-point (DP) interval `W = 2^{d_dp}` grows with `sqrt(r)` beyond `16`, almost all naive `K = 8` trajectories trap in DP-free 2-cycles before reaching a DP, causing `O(r^{3/4})` super-`sqrt(r)` blowup `[pcc:unverified]`.

We test whether a **stateless canonical-representative `K = 32` mixed walk with 1-step orbit-stabilizer doubling escape and fruitless-collision re-randomization** completely suppresses fruitless cycles across `k in {14, 18, 22, 26, 28}` and realizes the theoretical `1 / sqrt(2m)` birthday speedup across order-2 (`2m = 2`), order-4 (`2m = 4`, `j = 1728`), and order-6 (`2m = 6`, `j = 0` GLV) automorphism orbits `[pcc:unverified]`.

## 2. Curve families and exact subgroup setup (`k in {14, 18, 22, 26, 28}`)

For each bit size `k in {14, 18, 22, 26, 28}`, a deterministic Miller-Rabin + Hasse-interval BSGS curve finder selects one public curve per family with certified prime subgroup order `r` near `2^k`:

1. **`ordinary` (`2m = 2`):** `E: y^2 = x^3 + a x + b` over `F_p` (`p` prime near `2^k`, `4 a^3 + 27 b^2 != 0 mod p`, `j(E) not in {0, 1728}`), prime curve order `#E(F_p) = r`, generator `G` of order `r`, `phi_2(x, y) = (x, p - y) = [r - 1](x, y)`.
2. **`j1728` (`2m = 4`):** `E: y^2 = x^3 + a x` over `F_p` (`p = 1 mod 4` prime near `2^{k+1}`, `a` quadratic non-residue mod `p`), exact even curve order `#E(F_p) = 2 r` with `r` prime (`(0, 0)` is the unique rational 2-torsion point), generator `G = [2]P_0` of prime order `r`. Uses `iota in F_p` with `iota^2 = -1 mod p` and exact `lam_4 in {1..r-1}` (`lam_4^2 + 1 = 0 mod r`) checked coordinate-wise via `[lam_4]G == (p - x_G, iota * y_G mod p)` `[pcc:unverified]`.
3. **`j0` (`2m = 6`, GLV class):** `E: y^2 = x^3 + b` over `F_p` (`p = 1 mod 3` prime near `2^k`, `b != 0`), exact prime curve order `#E(F_p) = r`, generator `G` of order `r`. Uses `beta in F_p \ {1}` with `beta^3 = 1 mod p` (`1 + beta + beta^2 = 0 mod p`) and exact `lam_6 in {1..r-1}` (`lam_6^2 - lam_6 + 1 = 0 mod r`) checked coordinate-wise via `[lam_6]G == (beta * x_G mod p, p - y_G)` `[pcc:unverified]`.

Each `(curve_family, k)` cell evaluates `16` independent seeded DLP targets `Q_s = [d_s]G` (`s in 0..15`, `d_s in {2..r-2}`). Solvers receive `(E, G, r, Q_s)` and automorphism parameters only (zero access to `d_s`) and verify `[d_hat]G == Q_s`.

## 3. Experimental arms (paired on identical `(E, G, r, Q_s)` instances)

All DP arms share the identical DP predicate: `SplitMix64(x_c, y_c)` has `d_dp = max(0, k/2 - 6)` trailing zero bits (`W = 2^{d_dp} = sqrt(2^k) / 64`).

1. **Arm 1 (`plain_brent_k20`):** Plain `K = 20` i.i.d. uniform `[c_i]G + [d_i]Q` additive walk `P -> P + R_{h(P) mod 20}` (no automorphism). Records **both** Brent teleporting cycle-detection steps (`S_brent = brent_group_adds / sqrt(r)`) **and** DP collision steps (`S_dp_k20`) on the same 20-partition walk.
2. **Matched DP Baseline (`plain_dp_k32`):** Plain `K = 32` additive DP walk (no automorphism; theoretical `S_dp -> sqrt(pi/2) * sqrt(32/31) + 1/64 = 1.289` `[pcc:unverified]`).
3. **Arm 2 (`naive_neg_k8`):** Naive `K = 8` additive negation DP walk `P -> canon_2(P + R_{h(P) mod 8})` without lookahead doubling escape, using in-trajectory Brent cycle detection to detect fruitless short cycles and restart from a fresh seeded Shamir combination `[a_0]G + [b_0]Q` while retaining previously collected DPs.
4. **Arm 3 (`canon_dp_orbit2`, `canon_dp_orbit4`, `canon_dp_orbit6`):** Canonical-representative `K = 32` mixed DP walk on `2m in {2, 4, 6}` orbits:
   - Canonicalization `canon_{2m}(P)` selects the lexicographically least coordinate pair `(x_c, y_c)` among `{phi^e(P) : 0 <= e < 2m}` (`0` extra `F_p` muls for `2m = 2`, `0.5` expected `F_p` muls for `2m = 4`, `1` `F_p` mul via `beta^2 x = -x - beta x` for `2m = 6`), updating `(a, b) -> (lam^e a mod r, lam^e b mod r)`.
   - **Stateless 1-step orbit-stabilizer escape:** At canonical `Z` with `i = h(Z) mod 32`, compute `(Z_1, e_1) = canon_{2m}(Z + R_i)`. If `e_1 != 0` and `h(Z_1) mod 32 == i`, discard `Z_1` and step to `canon_{2m}(2 Z)` (eliminating all single-partition `2`-, `3`-, `4`-, and `6`-cycles while keeping `F(Z)` purely functional).
   - **Cycle-escape re-randomization:** Any in-trajectory Brent collision or DP collision with `b_1 - lam^e b_2 == 0 mod r` increments `fruitless_restarts` and restarts from a fresh seeded `[a_0]G + [b_0]Q`.

## 4. Metrics, controls, and Lean 4 obligations

- **Primary metrics:** Exact recovery fraction (`[d_hat]G == Q`), `S_dp = walk_group_adds / sqrt(r)` (counting all walk steps, lookahead doublings, and restart Shamir ops; fixed 32-entry table setup reported separately and in `S_total`), `S_fops = (walk_field_muls + 8 * walk_field_invs) / (11 * sqrt(r))` (`1` plain affine addition `3M + 1I = 11` `M`-eq), `fruitless_restarts`, and OLS log-log slope `beta_hat` of `log(mean_walk_group_adds)` vs `log(r)` across `k in {14, 18, 22, 26, 28}`.
- **Controls:** (i) A/A disjoint walk-seed control `plain_dp_k32_aa` (`|ratio - 1| <= 0.15`), (ii) negative/pathology control `naive_neg_k8` (rising fruitless restarts), (iii) exact deterministic replay check at `k = 22` (`0` mismatches), (iv) Otto harness lab (`otto_lab/`) preregistered hypothesis, A/A control, run, judge, fact distillation, and `otto audit`.
- **Core Lean 4 (`lean/OrbitCanonical.lean`, `leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, standard axioms only):**
  1. `(beta * x, y)` and `(beta * x, -y)` lie on `y^2 = x^3 + b` whenever `(x, y)` lies on it and `beta^3 = 1`.
  2. `(-x, iota * y)` lies on `y^2 = x^3 + a * x` whenever `(x, y)` lies on it and `iota^2 = -1`.
  3. Orbit collision soundness: in any commutative ring (representing `Z/rZ`), if `Q = d * G` and `phi_scalar(P) = lam * P`, then `a_1 * G + b_1 * Q = lam^e * (a_2 * G + b_2 * Q)` (`G = 1` generator representation) implies `(a_1 - lam^e * a_2) + d * (b_1 - lam^e * b_2) = 0`, and when `b_2 * lam^e - b_1` has inverse `inv_den`, `d = (a_1 - lam^e * a_2) * inv_den`.
