# Protocol: `Dual_EC_DRBG` Trapdoor Backdoor & `EC-LCG` `S_3` Predictability vs Cold Backdoor-Free `Dual_EC` Indistinguishability & `EC-LCG` Seed-`dlog_G(P_0)` Unrecoverability on Prime-Field `E(F_p)` (`PRIME-DUAL-EC-DRBG-TRAPDOOR-ECLCG-VS-COLD-ECDLP-20261225`)

- **Study ID:** `PRIME-DUAL-EC-DRBG-TRAPDOOR-ECLCG-VS-COLD-ECDLP-20261225`
- **Expspec ID:** `EXP-PDEC-001`
- **Branch:** `research/prime-dual-ec-trapdoor-eclcg-wall-20261225`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical quantity, count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

## 1. Core Scientific Question

Elliptic-curve pseudorandom generators exhibit a sharp algebraic boundary between **state predictability** and **cold discrete-logarithm recovery** on strictly prime-order curves $E(\mathbb{F}_p)$:

1. **Q1 (Positive Control A — `Dual_EC_DRBG` Trapdoor Backdoor `P = [d]Q`):** Across `24` strictly prime-order curves $E(\mathbb{F}_p)$ spanning `12b..22b` (`4` curves at each `b in {12, 14, 16, 18, 20, 22}`), does knowing the trapdoor $d = \operatorname{dlog}_Q(P)$ (`P = [d]Q`, $d \equiv e^{-1} \pmod N$ where $Q = [e]P$) recover `24/24` (`100.0%`) exact internal states $s_2$ from a single `t = 4`-bit top-truncated output $r_1$ and check output $r_2$ in $O(2^t)$ (`<= 16` candidate lifts, OLS slope `< 0.12 << 0.50`) and predict `240/240` (`100.0%`) exact future outputs $r_3, \dots, r_{12}$, beating matched cold `W = 16` `<-1>`-Pollard $\rho$ (`dlog_Q(P)`) by `10x..500x+` at `18b..22b` `[pcc:unverified]`?
2. **Q2 (Positive Control B — `EC-LCG` `S_3` Next-State & Truncated-LSB Recovery):** Across `28` strictly prime-order curves $E(\mathbb{F}_p)$ spanning `12b..18b` (`4` curves per bit-size), does Semaev's 3rd summation polynomial $S_3(x_i, x_G, x_{i+1}) \equiv 0 \pmod p$ recover `28/28` (`100.0%`) exact internal affine states $(P_0, P_1, P_2)$ from `t = 3`-bit LSB-truncated outputs $(\tilde{x}_0, \tilde{x}_1, \tilde{x}_2)$ (`8` candidates each) and predict `280/280` (`100.0%`) exact future `EC-LCG` states $P_3, \dots, P_{12}$ in $O(1)$ (OLS slope `< 0.12 << 0.50`) `[pcc:unverified]`?
3. **Q3 (Cold Backdoor-Free `Dual_EC` Indistinguishability & `EC-LCG` `16`-State Prefix Zero Seed-`k_0` Leakage):** Across the `28` cold prime-order curves (`12b..18b`):
   - **3A (`28,000` cold `Dual_EC` pairs `(r_1, r_2)`):** Without $d = \operatorname{dlog}_Q(P)$, do coordinate observables (`r_1`, Legendre symbols, `S_3(r_1, x_P, r_2)`, and held-out linear/quadratic regression) fail completely (`0/28` state recoveries, `AUC in [0.493, 0.507]`, `MI_bc <= 0.0002` bits) in contrast to `100.0%` recovery and `AUC = 1.0000` with the trapdoor `d` `[pcc:unverified]`?
   - **3B (`28,000` cold `EC-LCG` `16`-state prefixes `P_0..P_{15}`):** Even given `L = 16` exact consecutive `EC-LCG` points $P_j = P_0 + [j]G$ ($j = 0 \dots 15$), do prefix summary observables (`sum x(P_j) mod p`, Legendre pattern, `x`-transition signs, and held-out polynomial features) leak zero bits about the initial seed $k_0 = \operatorname{dlog}_G(P_0)$ (`AUC in [0.493, 0.507]`, `MI_bc <= 0.0002` bits against `MSB(k_0)`, `LSB(k_0)`, and `k_0 mod 3`, `0/28` seed recoveries) `[pcc:unverified]`?
4. **Q4 (End-to-End Live Benchmarks — `100%` Verified):** Comparing head-to-head across `28` cold curves (`12b..18b`, `4` seeds each = `112` targets) and `24` `Dual_EC` curves (`12b..22b`), does seeding `W = 16` `<-1>`-Pollard $\rho$ directly with all `16` consecutive `EC-LCG` states (`eclcg_16prefix_seeded_rho`, `112/112` verified) yield statistically indistinguishable `~1.00x` group-operation work (`|Welch Z| < 2.0`) relative to `cold_pollard_rho_w16_neg` (`112/112` verified, `OLS ~ 0.50`, `O(1)` RAM), while `cold_dual_ec_no_trapdoor_probe` achieves `0/28` recoveries `[pcc:unverified]`?
5. **Q5 (Core Lean 4 Formalization):** Can we machine-check the exact `Dual_EC_DRBG` trapdoor identity, backdoor-free `Dual_EC` predictor-to-`CDH` equivalence, `EC-LCG` linear-shift and `L`-prefix redundancy theorem preserving $\Omega(\sqrt{N})$, `S_3` symmetry/collinearity identities, and exact $O(2^t)$ truncation candidate counts in zero-dependency Lean 4 (`v4.34.1`, `>= 105` public theorems, `0 sorry`, `< 15 s` build) `[pcc:unverified]`?

## 2. Curve Corpus & Arithmetic Specification

- **Curves:** Short Weierstrass $E(\mathbb{F}_p): y^2 = x^3 + Ax + B \pmod p$ with $p \in (2^{b-1}, 2^b)$ prime, $\Delta = -16(4A^3 + 27B^2) \not\equiv 0 \pmod p$, and strictly prime group order $N = \#E(\mathbb{F}_p)$ (certified by exact BSGS inside the Hasse interval $[p + 1 - 2\sqrt{p}, p + 1 + 2\sqrt{p}]$, cross-checked against brute-force Legendre summation in release tests, with $N$ Miller-Rabin certified prime and $[N]G = \mathcal{O}$ for non-identity $G$).
- **Panel 1 Corpus (`24` curves):** `4` deterministic prime-order curves at each `b in {12, 14, 16, 18, 20, 22}`.
- **Panel 2 / 3 / 4 Cold Corpus (`28` curves):** `4` deterministic prime-order curves at each `b in {12, 13, 14, 15, 16, 17, 18}`.
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`), deterministic `splitmix64-v1` streams from `SEEDS.json`.

## 3. Panel 1: Positive Control A — `Dual_EC_DRBG` Backdoor State Recovery (`24` Curves, `12b..22b`)

- Choose generator $P \in E(\mathbb{F}_p) \setminus \{\mathcal{O}\}$, secret $e \in [2, N-2]$, set $Q = [e]P$ and trapdoor $d = e^{-1} \bmod N$ so $P = [d]Q$ (explicitly checked on every curve `[pcc:unverified]`).
- State transition and output (`t = 4` truncated top bits, mask `M_t = (1 << (b - 4)) - 1`):
  $$r_i = x([s_i]Q) \ \& \ M_t, \qquad s_{i+1} = \phi(x([s_i]P)) \in [1, N-1],$$
  where $\phi(x) = x \bmod N$ (mapping $0 \mapsto 1$ if $x \equiv 0 \pmod N$).
- **Trapdoor Recovery:** Given only `(r_1, r_2)` and trapdoor `d`, iterate `hi in 0..16`, form $x_{\text{cand}} = (\text{hi} \ll (b - 4)) \mid r_1$, reject $x_{\text{cand}} \ge p$ or quadratic non-residues of $x_{\text{cand}}^3 + A x_{\text{cand}} + B$, lift canonical $R_1 = (x_{\text{cand}}, y_{\text{cand}})$, compute $T = [d]R_1$ (note $x([d](-R_1)) = x([d]R_1)$ eliminates sign ambiguity), extract $s_{2,\text{cand}} = \phi(x(T))$, check $x([s_{2,\text{cand}}]Q) \ \& \ M_t == r_2$ (with `r_3` disambiguation only if multiple prefixes collide on `r_2`), and predict `r_3, ..., r_{12}` (`10` future outputs per curve = `240` total `[pcc:unverified]`).
- **Matched Cold Comparison:** Run `W = 16` `<-1>`-Pollard $\rho$ (with stateless 1-step negation 2-cycle escape and `O(1)`-RAM Brent cycle detection) cold on `(Q, P)` to recover `d = dlog_Q(P)` on the exact same `24` curves (`24/24` checked `[d_rec]Q == P` `[pcc:unverified]`). Record both exact `candidate_lifts` (`<= 16`, OLS `~0.00`) and full `ec_group_ops` (counting every EC double/add, OLS `< 0.12`), plus the speedup ratio vs cold `W = 16` `<-1>`-Pollard $\rho$ at `18b..22b` (`[pcc:unverified]`).

## 4. Panel 2: Positive Control B — `EC-LCG` `S_3` Next-State & Truncated-LSB Recovery (`28` Curves, `12b..18b`)

- On all `28` curves (`12b..18b`), run $P_{i+1} = P_i + G$ from deterministic $P_0 = [k_0]G$ (`k_0 in [2, N - 20]`).
- Truncate the bottom `t = 3` LSBs: $\tilde{x}_i = x(P_i) \gg 3$ for $i = 0, 1, 2$.
- **Algebraic Recovery:** Enumerate $(\ell_0, \ell_1) \in \{0..7\}^2$ (`64` pairs) with $x_0 = (\tilde{x}_0 \ll 3) \mid \ell_0$, $x_1 = (\tilde{x}_1 \ll 3) \mid \ell_1$, filter by Semaev's exact 3rd summation polynomial:
  $$S_3(x_0, x_G, x_1) = (x_0 - x_G)^2 x_1^2 - 2\big((x_0 + x_G)(x_0 x_G + A) + 2B\big) x_1 + \big((x_0 x_G - A)^2 - 4B(x_0 + x_G)\big) \equiv 0 \pmod p,$$
  then filter $\ell_2 \in \{0..7\}$ by $S_3(x_1, x_G, x_2) \equiv 0 \pmod p$ with $x_2 \ne x_0$. Lift $x_0$ to $\pm P_0$, disambiguate the unique sign satisfying $x(P_0 + G) = x_1$, and iterate $P_{i+1} = P_i + G$ to predict $P_3, \dots, P_{12}$ (`280` future outputs total). Verify `28/28` exact state recoveries, `280/280` exact future predictions, and `O(1)` cost (`OLS < 0.12`).

## 5. Panel 3: Cold Prime-Field `E(F_p)` Zero-Leakage Audit (`28` Cold Curves, `12b..18b`)

- **3A (`28,000` cold `Dual_EC` pairs `(r_1, r_2)`):** `1,000` independent random initial states $s_1$ per curve (`28,000` total) with backdoor-free `(P, Q)`. Evaluate four cold observables (`r_1_norm`, `legendre_r1`, `s3_r1_xp_r2`, and held-out quadratic regression on `[1, r_1/p, (r_1/p)^2, leg(r_1), parity(r_1)]`) against binary targets `MSB(s_2)` (`s_2 >= N/2`) and `LSB(s_2)` (`s_2 & 1`), computing exact pooled ROC-AUC and Miller–Madow bias-corrected `MI_bc` (`8` quantile bins). Contrast with the trapdoor `d` predictor (`28/28` recoveries, `AUC = 1.0000`) and run the cold no-trapdoor recovery probe (`0/28` recoveries).
- **3B (`28,000` cold `EC-LCG` `16`-state prefixes `P_0..P_{15}`):** `1,000` independent random seeds $k_0 \in [2, N-20]$ per curve (`28,000` total), materializing exact $P_j = P_0 + [j]G$ ($j = 0 \dots 15$). Evaluate four prefix observables (`sum_x_mod_p`, `legendre_pattern`, `x_transition_signs`, and held-out polynomial regression on prefix features) against `MSB(k_0)`, `LSB(k_0)`, and `k_0 mod 3 == 0`. Measure exact ROC-AUC, Miller–Madow `MI_bc`, and cold seed recovery count (`0/28`).

## 6. Panel 4: End-to-End Live Benchmarks (`100%` Checked `[pcc:unverified]`)

Benchmark five solver/probe arms with identical exact EC group-operation accounting:
1. `dual_ec_trapdoor_backdoor_control` (`24` curves `12b..22b`),
2. `eclcg_s3_next_state_control` (`28` curves `12b..18b`),
3. `cold_pollard_rho_w16_neg` (`28` curves `12b..18b` x `4` seeds = `112` targets, `O(1)` RAM, stateless 2-cycle-free `<-1>` negation walk),
4. `eclcg_16prefix_seeded_rho` (`28` curves `12b..18b` x `4` seeds = `112` targets, `W = 16` step table and start state seeded directly from exact `16`-state `EC-LCG` prefix `P_0..P_{15}`),
5. `cold_dual_ec_no_trapdoor_probe` (`28` cold curves `12b..18b`, cold `O(2^t)` recovery attempt without `d`).

Compute exact OLS log-log exponents against $\log_2 N$, mean ratio `eclcg_16prefix_seeded_rho / cold_pollard_rho_w16_neg`, and two-sample Welch `Z`-statistic comparing `log(ops)` and normalized `ops / sqrt(N)`.

## 7. Panel 5: Zero-Dependency Lean 4 Formalization

File: `lean/DualEcTrapdoorEclcgWall.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `>= 105` public theorems, `0 sorry`, `0 axiom`, `0 native_decide`, standard core axioms only, `< 15 s` build `[pcc:unverified]`). Formalizes:
1. Abelian group `Int`-module scalar arithmetic and order reduction (`zsmul_mod_order`),
2. Exact `Dual_EC_DRBG` trapdoor identity (`P = [d]Q /\ R = [s]Q -> [d]R = [s]P`), modular-inverse trapdoor soundness, `-R` sign-invariance under even projections, and multi-step deterministic prediction,
3. Backdoor-free `Dual_EC` predictor-to-inverse-`CDH` and direct `CDH` equivalence (`dual_ec_oracle_solves_cdh_by_swap`),
4. `EC-LCG` linear-shift identity (`P_j = P_0 + [j]G = [k_0 + j]G`), `L`-prefix determinism, exact `+ (L - 1)` reduction from `L`-prefix ECDLP to single-target ECDLP preserving $\Omega(\sqrt{N})$, `EC-LCG`-seeded rho walk isomorphism, and `S_3` algebraic symmetry/root identities,
5. Exact `t`-bit top-truncation (`2^t`) and LSB-truncation (`2^t`, pair `4^t`) candidate counts and asymptotic separation against $2^{b/2}$.

## 8. Invalidating Conditions
- Any curve where `[N]G != O`, $N$ is composite, or `[d]Q != P` invalidates Panel 1.
- Any curve where $S_3(x(P_i), x(G), x(P_{i+1})) \bmod p \ne 0$ invalidates Panel 2.
- Any unverified `Dual_EC` future prediction, `EC-LCG` future prediction, or Pollard $\rho$ discrete-log recovery (`[k_rec]G != P_0`) invalidates Panels 1, 2, or 4.
- Any `sorry`, custom `axiom`, `native_decide`, theorem count `< 105`, or build failure invalidates Panel 5.
