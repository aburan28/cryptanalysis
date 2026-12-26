# Protocol: Prime-Field `E(F_p)` `S_4` Elementary-Symmetric Vieta Compression, Cauchy Box Wrap-Around Collapse, Chebotarev `1/6` Cubic-Splitting Audit, and Exact `m = 3` Free-Oracle AM-GM Ceiling (`PRIME-SYMMETRIC-VIETA-S4-CHEBOTAREV-BOX-WRAP-20261225`)

- **Study ID:** `PRIME-SYMMETRIC-VIETA-S4-CHEBOTAREV-BOX-WRAP-20261225`
- **Wave:** `79A`
- **Branch:** `research/prime-symmetric-vieta-s4-chebotarev-20261225`
- **Directory:** `research/prime_field_symmetric_vieta_s4_chebotarev_20261225`
- **Spec:** `EXP-PSVS4-001.yaml` / `experiment.yaml`
- **Seed Manifest:** `SEEDS.json` (frozen at Commit 1; never modified after Commit 1)
- **Status:** Preregistered before implementation and measurement (`[pcc:unverified]`)

---

## 1. Research Question

For an ordinary short-Weierstrass prime-field elliptic curve $E/\mathbb{F}_p: y^2 = x^3 + A x + B$ ($p > 3$) of prime order $N = \#E(\mathbb{F}_p)$, Semaev's fourth summation polynomial
$$S_4(x_1, x_2, x_3, x_4) = \operatorname{Res}_u\big(S_3(x_1, x_2, u),\, S_3(x_3, x_4, u)\big)$$
has total degree `12` (`540` monomials) in $(x_1, x_2, x_3, x_4)$, yet compresses cleanly into an $S_4$-symmetric polynomial $S_4(E_1, E_2, E_3, E_4)$ of total degree `4` (`51` monomials) in the four elementary symmetric coordinates, and hence into $S_4^{\mathrm{sym}}(e_1, e_2, e_3, x_Q)$ of total degree `4` in the $S_3$-Vieta coordinates $(e_1, e_2, e_3)$ of $(x_1, x_2, x_3)$ with fixed $x_4 = x_Q$ (`deg_{e_3} = 4`, irreducible monic quartic corresponding to the 4 sign-branches $\pm P_1 \pm P_2 \pm P_3 = Q$) `[pcc:unverified]`.

This study tests whether working directly in Vieta coordinates $(e_1, e_2, e_3)$ — restricting $(e_1, e_2)$ to the Archimedean Cauchy box $[0, 3B) \times [0, 3B^2)$, solving $S_4^{\mathrm{sym}}(e_1, e_2, e_3, x_Q) = 0$ for $e_3 \in \mathbb{F}_p$, and factoring $t^3 - e_1 t^2 + e_2 t - e_3 = 0$ over $\mathbb{F}_p$ — yields any mod-$p$ localization, cubic-splitting enrichment above Chebotarev `1/6`, factor-base smoothness shortcut, or sub-`sqrt(p)` ECDLP advantage over `W = 16` negation-map Pollard rho (`rho_neg_w16`), or whether mod-$p$ wrap-around, Chebotarev `1/6` splitting, and the exact $m = 3$ free-oracle AM-GM floor `3|B|^2 + 6p/|B|^2 >= 6 sqrt(2p)` unconditionally obstruct it `[pcc:unverified]`.

---

## 2. Experimental Design (Four Panels)

### Panel 1: Live Positive Controls (Exact `S_4^{sym}` Reduction, `S_4` Symmetry, Archimedean Box Over $\mathbb{Z}$, and Random Cubic Chebotarev Calibration)
1. **Exact `S_4^{sym}` vs Sylvester `Res_u` Identity:** On `32` deterministic prime-order curves (`12b..20b`, `750` triples/curve = `24,000` triples), evaluate BOTH the direct `4x4` Sylvester resultant `Res_u(S_3(x_1, x_2, u), S_3(x_3, x_4, u))` and the exact `51`-term compressed polynomial `S_4^{sym}(e_1, e_2, e_3, x_4)` modulo $p$, verifying `100.0%` (`24,000/24,000`) exact equality `[pcc:unverified]`.
2. **Exact `S_4` Permutation Invariance & EC Group-Law Vanishing:** Verify `100.0%` equality across all `24` permutations of `(x_1, x_2, x_3, x_4)` on `1,000` random 4-tuples (`24,000` evaluations) AND `100.0%` vanishing `S_4^{sym}(e_1, e_2, e_3, x(P_1+P_2+P_3)) == 0 mod p` across `24,000` genuine EC 4-tuples `[pcc:unverified]`.
3. **Live Archimedean Cauchy Box Over $\mathbb{Z}$ (`B < p^{1/3}`):** Across `24,000` ordered triples `0 <= x_1 < x_2 < x_3 < B` with `B^3 < p`, verify `100.0%` satisfy `e_1 < 3B`, `e_2 < 3B^2`, `e_3 < B^3`, `max x_i <= e_1`, and `0` mod-$p$ wrap-arounds (`e_3 mod p == e_3`) `[pcc:unverified]`.
4. **Random Cubic Chebotarev Calibration:** Across `120,000` uniformly random monic cubics $t^3 + c_2 t^2 + c_1 t + c_0 \in \mathbb{F}_p[t]$, classify exact factorization types `(1,1,1)`, `(2,1)`, `(3)` via Cantor–Zassenhaus `gcd(t^p - t, f(t))`, verifying exact match to `(1/6, 1/2, 1/3)` with `max |Z| < 2.0` `[pcc:unverified]`.

### Panel 2: Core Cold Prime-Field `E(F_p)` Audit (`32` Prime-Order Curves, `12b..20b`)
Curve ensemble: `32` cold ordinary prime-order curves (`8` at `12b`, `8` at `14b`, `6` at `16b`, `6` at `18b`, `4` at `20b`), excluding anomalous ($N = p$) and CM ($j \in \{0, 1728\}$) curves, generated deterministically from `SEEDS.json`.

- **Panel 2A — Vieta Box Wrap-Around Phase Transition:** Sweep `alpha in {0.20, 0.25, 0.30, 0.33, 0.36, 0.40, 0.45}` with `B = floor(p^alpha)` across all `32` curves (`1,000` ordered triples per `(curve, alpha)` = `224,000` triples). Record integer wrap-around fraction `Pr[e_3 >= p]`, mod-$p$ Cauchy-box retention `Pr[(e_1 mod p < 3B) /\ (e_2 mod p < 3B^2) /\ (e_3 mod p < B^3)]`, and 16-bin uniformity chi-square of `e_3 mod p` `[pcc:unverified]`.
- **Panel 2B — Direct `S_4^{sym}(e_1, e_2, e_3, x_Q) = 0` Vieta-Space Solver Test:** Across all `32` curves, draw `2,000` uniform `(e_1, e_2) in F_p^2` AND `2,000` Archimedean small-box `(e_1, e_2) in [0, 3B) x [0, 3B^2)` (at `B = floor(p^{0.25})` where `B^3 < p`) per curve (`128,000` total `(e_1, e_2)` queries). For each query, solve the exact monic quartic `S_4^{sym}(e_1, e_2, e_3, x_Q) = 0` for ALL `e_3 in F_p`, factor $t^3 - e_1 t^2 + e_2 t - e_3$ over $\mathbb{F}_p$, and measure:
  1. 16-bin uniformity of solved `e_3 mod p` (normal-approx chi-square `Z`-score and normalized mean `E[e_3/p]`), separately for uniform and small-box `(e_1, e_2)` `[pcc:unverified]`;
  2. Exact splitting-type frequencies `(1,1,1)`, `(2,1)`, `(3)` vs Chebotarev `1/6` (and exact Hasse-corrected `(N/p)^2 / 6`), plus automatic curve-lift rate of `(1,1,1)` roots onto `E(F_p)` `[pcc:unverified]`;
  3. All-3-roots-in-interval hit rate at calibration width `B_hit = floor(0.25 * p)` (and `floor(0.15 * p)`) vs exact random expectation `(B_hit / p)^3 / 6` (and exact curve-corrected `4 |B_X|^3 / (3 N p^2)`), plus small-box `B_small = floor(p^{0.33})` hits `[pcc:unverified]`.

### Panel 3: Live End-to-End ECDLP Benchmarks & Exact `m = 3` Free-Oracle AM-GM Ceiling (`24` Cold Prime-Order Curves, `12b..18b`)
Curve ensemble: `24` cold prime-order curves (`6` each at `12b, 14b, 16b, 18b`), each with a fresh deterministic cold target `Q = [k_secret]G` verified `100%` by exact `[k_rec]G == Q`.
Solvers compared on every curve:
1. **`rho_neg_w16`:** Live `W = 16` negation-map Pollard rho with deterministic partition walks and `O(1)` Floyd cycle memory (`alpha ~ 0.50`, `~0.92 sqrt(N)` EC steps) `[pcc:unverified]`.
2. **`vieta_s4_sym_ic`:** Live `m = 3` index calculus at unsigned factor-base size `M = ceil(p^{1/4})` (`B = 2M` signed factor-base points). Harvests `M + 8` relations `P_1 + P_2 + P_3 = a_j G + b_j Q`, verifies EVERY relation via exact `S_4^{sym}(e_1, e_2, e_3, x_R) == 0 mod p` AND live Vieta cubic factorization `t^3 - e_1 t^2 + e_2 t - e_3 = 0` over $\mathbb{F}_p$, applies `2`-core pruning, solves the resulting sparse system mod `N`, and verifies `[k_rec]G == Q`. Records exact trials/relation vs `6 N / B^3`, total trials vs `6 N / B^2`, and total charged `fmul` vs `rho_neg_w16` `[pcc:unverified]`.
3. **`idealized_free_s4_oracle_lb`:** Exact analytic `m = 3` free-oracle lower bound `min_{B >= 1} (3 B^2 + 6 N / B^2) >= 6 sqrt(2 N) = 8.485 sqrt(N)` evaluated on every curve against live `rho_neg_w16` steps and standard `1.253 sqrt(N)` rho `[pcc:unverified]`.
4. **`s3_m2_ic`:** Live `m = 2` (`S_3` 2-summand) index calculus baseline at `M = ceil(p^{1/3} / 2)` (`B = 2M ~ p^{1/3}`), verifying every relation via exact `S_3(e_1, e_2, e_3) == 0 mod p`, solving mod `N`, and verifying `[k_rec]G == Q` (`Omega(p^{2/3})` scaling) `[pcc:unverified]`.

### Panel 4: Zero-Dependency Core Lean 4 (`v4.34.1`) Formalization
Constructive machine-checked proof (`lean/SymmetricVietaS4.lean`, `>= 80` theorems, `0 sorry`, zero external packages, standard axioms only) formalizing:
1. Exact Vieta cubic & quartic expansions and full `S_3`/`S_4` permutation invariance of `(e_1, e_2, e_3)`, `S_3(e_1, e_2, e_3) = (e_2 - A)^2 - 4 e_1 (e_3 + B)`, `(E_1, E_2, E_3, E_4)`, and `S_4(E_1, E_2, E_3, E_4)`;
2. Archimedean Cauchy box bounds (`e_1 <= 3B`, `e_2 <= 3B^2`, `e_3 <= B^3`, `max x_i <= e_1`), zero wrap-around when `B^3 < p`, and wrap-around breakdown when `p <= (B - 1)^3`;
3. Unordered-triple falling-factorial bound `6 * binom3(B) <= B^3` and `S_3` Chebotarev conjugacy partition `1 + 3 + 2 = 6`;
4. Exact constructive integer AM-GM `m = 3` free-oracle ceiling `(3 B^4 + 6 p)^2 = (3 B^4 - 6 p)^2 + 72 p B^4 >= 72 p B^4 > 64 p B^4` (`cost >= 6 sqrt(2 p) > 8 sqrt(p)` unconditionally for ALL `B >= 1, p >= 1`), plus the `m = 2` cubic AM-GM `Omega(p^{2/3})` bound `[pcc:unverified]`.

---

## 3. Falsifier & Invalidation Criteria

- **Falsifier (Positive Discovery Trigger):** Any Panel 2B small-box `(e_1, e_2)` regime showing replicated `|Z| >= 3.0` non-uniformity of solved `e_3 mod p`, replicated `|Z| >= 3.0` `(1,1,1)` cubic-splitting excess above Chebotarev `(N/p)^2 / 6`, or replicated `|Z| >= 3.0` all-3-roots-in-`B` hit excess above random `(B/p)^3 / 6`, OR `vieta_s4_sym_ic` beating `rho_neg_w16` in total `fmul` on `>= 3/24` cold curves `[pcc:unverified]`.
- **Invalidation Conditions:** Any mismatch in `S_4^{sym} == Res_u` (`< 100%`), any `S_4` permutation discrepancy, any Archimedean box failure when `B^3 < p`, any failed `[k_rec]G == Q` verification in Panel 3, any `sorry` or non-standard Lean axiom, or `benchrec` wall time `>= 20 s` `[pcc:unverified]`.
