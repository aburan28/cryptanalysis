# Protocol: Wave 103C — Prime-Field `E(F_p)` Invalid-Curve (`BMM`) & Quadratic-Twist Transfer Wall

- **Campaign Slug:** `PRIME-INVALID-CURVE-BIEHL-MEYER-MULLER-TWIST-TRANSFER-EC-WALL-20261225`
- **Experiment ID:** `EXP-PBMM-001`
- **Branch:** `research/prime-invalid-curve-bmm-twist-transfer-ec-20261225`
- **Directory:** `research/prime_field_invalid_curve_bmm_twist_transfer_ec_20261225/`
- **Frozen Seeds:** `SEEDS.json` (`splitmix64-v1`, master seed `2026122510303`)
- **Epistemic Tagging:** All empirical claims, counts, ratios, slopes, and timing measurements are tagged `[pcc:unverified]`. Zero `PCC-*` IDs are minted.

## 1. Scientific Question & Threat-Model Separation

Short-Weierstrass elliptic-curve addition and doubling over a prime field `F_p` (`p > 3`),
$$E_{a,b} / \mathbb{F}_p : y^2 = x^3 + a x + b \pmod p, \qquad 4a^3 + 27b^2 \not\equiv 0 \pmod p,$$
use chord and tangent slopes
$$\lambda_{\mathrm{add}} = \frac{y_2 - y_1}{x_2 - x_1}, \qquad \lambda_{\mathrm{dbl}} = \frac{3x_1^2 + a}{2y_1},$$
which **never reference the constant coefficient `b`**. Similarly, `x`-only Montgomery/Brier–Joye scalar multiplication on `E_{a,b}` uses rational functions of `(x, a, b)` that **never check** whether `x^3 + a x + b` is a quadratic residue in `F_p`, so the same formula acts identically on the quadratic twist `E^d(F_p)` (`#E^d = 2p + 2 - #E`).

In an **active oracle threat model** where an unvalidated implementation computes `[k]P'` on attacker-supplied inputs `P'`:
1. **Biehl–Meyer–Müller (`BMM`, Crypto 2000) Invalid-Curve CRT Attack:** The attacker supplies points `P_i` of small prime order `q_i` on invalid curves `E_{a, b_i}` (`b_i != b`) with `prod q_i > N`, queries `[k]P_i` on the `b`-free oracle, solves each small discrete log `k mod q_i`, and recovers `k` via CRT in `O(log N)` work.
2. **Fouque–Lercier–Réal–Valette (`FLRV`, 2008) Active `x`-Only Twist-Transfer Attack:** When `#E^d = 2p + 2 - N` is smooth, the attacker supplies an `x`-coordinate on `E^d` (where `(x^3 + ax + b / p) = -1`) to the unvalidated `x`-only oracle, lifts the resulting `x`-coordinate to `E^d(F_p)`, and recovers `+- k mod #E^d` via Pohlig–Hellman in `O(log N)` work.

In the **cold `(G, Q)` prime-field `E(F_p)` ECDLP model**, the adversary receives ONLY the curve `(p, a, b)`, generator `G in E_{a,b}(F_p)` of prime order `N`, and target `Q = [k]G in E_{a,b}(F_p)`, with **no active `[k]P'` oracle**. This study rigorously tests and formally certifies why BOTH attacks completely shatter prime-order `E(F_p)` under an active oracle yet yield **ZERO** sub-rho advantage, **ZERO** curve-to-twist homomorphism, **ZERO** cold leakage under `b'` perturbation, and **ZERO** hardness degradation (even when `#E^d` is `19`-smooth!) in the cold `(G, Q)` model.

## 2. Five-Panel Experimental Design

### Panel 1: Positive Control A — Live `BMM` `b`-Free Invalid-Curve CRT Attack (`24` Curves, `12..22b`)
- **Curve Set:** `24` deterministic prime-order non-supersingular `E(F_p)` curves across `12..22b` (`[12,12,13,13,14,14,15,15,16,16,17,17,18,18,19,19,20,20,21,21,21,22,22,22]`), seeded from `SEEDS.json`.
- **`b`-Free Oracle:** Zero-dependency `#![forbid(unsafe_code)]` Rust functions `b_free_add(a, p, P1, P2)`, `b_free_double(a, p, P1)`, and `b_free_scalar_mul(a, p, P, k)` whose signatures literally omit `b`.
- **Attack Execution:** For each curve and secret `k in [1, N-1]`, discover distinct small primes `q_i in {3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47}` and invalid curves `E_{a, b_i}` (`b_i != b`) carrying points `P_i` of exact verified prime order `q_i` until `prod q_i > N`. Query `R_i = b_free_scalar_mul(a, p, P_i, k)`, solve `k_i = dlog_{P_i}(R_i) mod q_i` by subgroup BSGS, reconstruct `k_rec` via exact CRT, and verify `k_rec == k` and `[k_rec]G == Q`.
- **Baseline:** Matched `W = 16` negation Pollard rho on the exact same `24` curves and targets.
- **Metrics:** Exact recovery rate (`24/24`), log-log OLS slope of `ops30` (both attacker-side DLP ops and total including oracle ops) vs `log2(N)`, and speedup over matched `W = 16` Pollard rho at `22b`.

### Panel 2: Positive Control B — Live Active `x`-Only Twist-Transfer Oracle Break (`16` Curves, `14..22b`)
- **Curve Set:** `16` deterministic prime-order curves across `14..22b` (`[14,14,15,15,16,16,17,17,18,18,19,19,20,20,21,22]`) constructed so that `#E(F_p) = N` is prime AND `#E^d(F_p) = 2p + 2 - N` is `19`-smooth.
- **`x`-Only Oracle:** Projective Brier–Joye short-Weierstrass `x`-only Montgomery ladder `x_only_scalar_mul(a, b, p, x, k)` operating purely on `(X : Z)` without checking `(x^3 + ax + b / p) == +1`.
- **Attack Execution:** Sample a twist point `P_T in E^d(F_p)` of maximal smooth order `m_T | #E^d`, pass its unvalidated `x`-coordinate `x_T = u_T / d mod p` to `x_only_scalar_mul`, lift the output `x_R` back to `E^d(F_p)`, solve `+- k mod m_T` by Pohlig–Hellman on `E^d(F_p)`, and disambiguate the `<= 4` (or `<= 2 * ceil(N/m_T)`) candidates against `[k_cand]G == Q` on `E(F_p)`.
- **Baseline:** Matched `W = 16` negation Pollard rho on the exact same `16` curves and targets.
- **Metrics:** Exact recovery rate (`16/16`), log-log OLS slope of `ops30` vs `log2(N)`, and speedup over matched `W = 16` Pollard rho.

### Panel 3A: Cold `E(F_p)` `b`-Fiber Disjointness, Perturbed-`b'` Non-Transfer, & Twist-Coprimality Wall (`28` Matched Curves, `12..18b`)
- **Matched Cohorts:** `28` fresh prime-order curves across `12..18b` (`2` per bit size per cohort):
  - **Cohort A (`14` smooth-twist curves):** `#E = N` prime, `#E^d = 2p + 2 - N` is `19`-smooth.
  - **Cohort B (`14` hard-twist curves):** `#E = N` prime, `#E^d = 2p + 2 - N` has a prime factor `> sqrt(p)`.
- **Algebraic & Fiber Checks:**
  1. Verify exact `gcd(N, #E^d) == 1` on `28/28` curves (`Hom(E(F_p), E^d(F_p)) = {0}`).
  2. Across `1,000` cold targets `Q = [k]G` per curve (`28,000` total), verify `100.0%` (`28,000/28,000`) satisfy `b(Q) = y(Q)^2 - x(Q)^3 - a*x(Q) == b mod p` and `0/28,000` lie on any `E_{b'}` with `b' != b`.
  3. Perturb every cold target `Q = (x_Q, y_Q)` to `Q' = (x_Q, (y_Q + 1) mod p)` on `E_{b'}` with `b' = (y_Q + 1)^2 - x_Q^3 - a*x_Q mod p`. Test three invalid-curve features against the secret LSB `k & 1` across `1,000` targets per curve:
     - `f_bprime`: normalized perturbed constant `b' / p`,
     - `f_order`: exact perturbed group order `#E_{b'}` (computed via Shanks–Mestre BSGS with exact Legendre fallback),
     - `f_smooth_proj`: `x`-coordinate projection of `Q'` into the largest `19`-smooth subgroup of `E_{b'}` (normalized by `p`).
     Measure ROC-AUC, Miller–Madow bias-corrected mutual information `MI_bc` (`8` bins), and two-sample `Z`-score for every `(curve, feature)` pair (`84` tests). Also record cold perturbed-`b'` solve count (`0/28`).

### Panel 3B: Twist-Smoothness Invariance of Cold Prime-Order `E(F_p)` Hardness (`112` Solves)
- Run `W = 16` negation Pollard rho across BOTH matched cohorts from Panel 3A (`14` smooth-twist + `14` hard-twist curves × `4` independent cold targets/curve = `56 + 56 = 112` verified cold solves).
- Verify `112/112` exact `[k_rec]G == Q` recoveries, pooled OLS `ops30` slope near `0.50`, `O(1)` walk memory (`< 2 KiB`), and Welch two-sample `Z` statistic on normalized `curve_ops / sqrt(N)` between smooth-twist and hard-twist cohorts (`|Welch Z| < 2.0`).

### Panel 4: End-to-End Head-to-Head Summary
- Unified apples-to-apples comparison table of `pollard_rho_w16` (cold), `bmm_invalid_curve_crt` (active vs cold), `xonly_twist_transfer_ph` (active vs cold), and `cold_perturbed_bprime_probe` (cold) across solve rate, OLS scaling slope, `ops30`, wall time, and RAM.

### Panel 5: Core Lean 4 Formalization (`lean/InvalidCurveBmmTwistTransferEcWall.lean`)
- Pure Core Lean 4 (`leanprover/lean4:v4.34.1`, zero Mathlib, `0 sorry`, `0 axiom`, `0 native_decide`, standard axioms `[propext, Quot.sound]` only) with `>= 150` constructive public `theorem`s certifying:
  1. Unique `b`-fiber partition & disjointness (`unique_b_fiber_disjoint`) and perturbation shift identity;
  2. Exact twist-coprimality (`twist_coprime_of_prime_non_supersingular`: `N + M = 2p + 2`, prime `N > 3`, `N != p + 1`, Hasse lower bound `2*N > p + 1` implies `gcd(N, M) = 1`) and unconditional homomorphism vanishing (`Hom(E, E^d) = {0}`);
  3. Exact `b`-free Weierstrass slope invariance, active `BMM` CRT unique recovery (`bmm_crt_unique_recovery`), and `x`-only twist invariance;
  4. Concrete `secp256k1` certification: exact Bézout-witnessed `gcd(secp256k1_N, secp256k1_M) = 1`, `Hom(secp256k1, twist) = {0}`, unique `b = 7` fiber partition, and `2^{128}` cold Pollard rho barrier.

## 3. Cost Model & Integrity Controls
- `ops30`: standardized arithmetic cost where `1 F_p add/sub = 1`, `1 F_p mul/sqr = 2`, `1 F_p inv = 30`.
- Unit tests cross-check: `b_free_scalar_mul` vs standard validated `E_{a,b}` scalar mul; `x_only_scalar_mul` vs both `E(F_p)` and `E^d(F_p)` affine scalar mul; Shanks–Mestre point counting vs exact Legendre sum (`0` mismatches); CRT round-trip; and `W = 16` negation Pollard rho `[k_rec]G == Q`.
- Strict runtime budget: release binary `< 3 s`, `benchrec` wall time `< 10 s` (strictly `< 20 s`), `lake build < 15 s`.
- Clean-tree `benchrec.py` run (`commit_dirty: false`) + pinned Otto certificate checker (`otto audit --reverify` exit `0`, `otto lint-prose REPORT.md` exit `0`) + `prepush_research_gate.py --base origin/main` (`STATUS: OK`).
