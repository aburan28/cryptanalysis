# Protocol: Prime-Field `E(F_p)` Preprocessing / Auxiliary-Input Time–Space Tradeoffs (`S * T^2 = Theta(N)` Corrigan-Gibbs–Kogan Barrier, Bernstein–Lange DP Tables vs Oechslin Rainbow Tables & Structured-`x` Tables)

- **Study ID:** `PRIME-PREPROCESSING-CGK-RAINBOW-TRADEOFF-20261225`
- **Expspec ID:** `EXP-PPCR-001`
- **Wave:** Wave 63B
- **Branch:** `research/prime-preprocessing-cgk-rainbow-tradeoff-20261225`
- **Base Commit:** `e02d4cd259`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical number, ratio, exponent, or finding is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 55` constructive theorems, `0 sorry`, standard axioms only), synthetic safe primes and synthetic prime-order curves only.

## 1. Scientific Mission & Research Questions

Corrigan-Gibbs and Kogan (EUROCRYPT 2018) proved that in the auxiliary-input generic group model (`AI-GGM`), any target-independent precomputation of size $S$ for a prime-order cyclic group of order $N$ must satisfy $S \cdot T^2 = \Omega(N)$ for online discrete-logarithm queries, whereas Bernstein–Lange (2012) distinguished-point (`DP`) tables attain $S \cdot T^2 = \Theta(N)$ with cold build work $P = \Theta(\sqrt{S N})$. We test rigorously whether target-independent preprocessing of size $S$ on a fixed prime-order elliptic curve $E(\mathbb{F}_p)$ can beat the Corrigan-Gibbs–Kogan (`CGK`) frontier, and quantify the exact architecture hierarchy and cold total-work conservation law $P + L \cdot T \ge 2\sqrt{c_1 c_2 L N}$:

- **Q1 (Positive Controls — Non-Generic $\mathbb{F}_p^*$ Barrier Break vs Live $E(\mathbb{F}_p)$ Bernstein–Lange Online Speedup):**
  - **Control 1A:** Across `12` safe primes $p = 2r + 1$ (`24..32b`, `192` cold online targets verified $g^{k_{\text{rec}}} \equiv h \pmod p$), does a target-independent factor-base discrete-log table of size $S = |\mathcal{B}|$ cleanly break the `CGK` barrier with $S \cdot T_{\text{online}}^2 / r \ll 1$ (`< 0.01` at `32b`) and strictly decaying in $\log_2 r$ `[pcc:unverified]`?
  - **Control 1B:** Across `16` prime-order $E(\mathbb{F}_p)$ curves (`14..20b`) and `S in {4, 16, 64, 256}` (`2,048` cold online targets verified $[k_{\text{rec}}]G = Q$), does a real target-independent Bernstein–Lange DP table (`<-1>`-quotiented $W = 32$ `r`-adding walk with $\theta \approx \sqrt{S / N_{\text{eff}}}$) achieve genuine sub-$\sqrt{N}$ online speedup $T_{\text{online}}(S) \sim c \sqrt{N / S}$ (OLS slope $\approx -0.50$ in $\log_2 T_{\text{online}}$ vs $\log_2 S$) while pinning $S \cdot T_{\text{online}}^2 / N \approx \text{const} > 0$ and obeying single-target cold-work conservation $P_{\text{build}} + T_{\text{online}} \ge \Omega(\sqrt{N})$ `[pcc:unverified]`?
- **Q2 (Preprocessing Architecture Shootout on Prime-Order `E(F_p)`):**
  Across the same `16` prime-order curves (`14..20b`), `S in {4, 16, 64, 256}`, and identical cold targets (`100%` verified $[k_{\text{rec}}]G = Q$), how do:
  1. **Bernstein–Lange DP-Table** (`bl_dp`, `<-1>`-quotiented `r`-adding walk storing `S` DP endpoints `(x_DP, a_DP)`),
  2. **Oechslin Rainbow Table on `E(F_p)`** — both $K = 4$ stage-colored rainbow (`oechslin_rainbow_k4`, distinct column-stage step perturbations $r_{\text{col}}(x)$, storing `(start_scalar, end_x)` with backward-column search + exact chain replay) AND full per-step rainbow (`oechslin_rainbow_full`, distinct per-step $r_{\text{col}}(x)$ at every column $0 \le c < t$), and
  3. **Small-`x` / Structured-Coordinate Lookup Table** (`small_x_lookup`, storing `(x([a]G), a)` for the `S` smallest $x$-coordinates in $E(\mathbb{F}_p)$, searched via $Q + [b]G$ probes)
  compare in exact $S \cdot T_{\text{online}}^2 / N$ (EC steps, `ops30`, and wall time)? Do ALL architectures strictly obey $S \cdot T_{\text{online}}^2 / N \ge c > 0$, with `bl_dp` achieving the tightest constant (`~1..3`), strictly beating `oechslin_rainbow_k4`, which strictly beats `small_x_lookup` ($S \cdot T \approx N/2 \implies S \cdot T^2 / N \approx N / (4 S) \gg 1$) and `oechslin_rainbow_full` (where per-step column non-homogeneity collapses time-homogeneous merging to $T \sim N_{\text{eff}}/S$) `[pcc:unverified]`?
- **Q3 (Multi-Target Amortization & Kuhn–Struik Conservation):**
  Across `10` prime-order curves (`14..18b`), `S in {4, 16, 64, 256}`, and disjoint batches of `L in {1, 4, 16, 64}` cold targets (`6,800` verified preprocessing solves + `1,700` live Kuhn–Struik multi-target DP Pollard $\rho$ solves), does cold total work strictly obey $(P_{\text{build}}(S) + L \cdot T_{\text{online}}(S)) / \sqrt{L N} \ge c > 0$ with optimal memory $S^*(L) = \Theta(L)$ attaining $\Theta(\sqrt{L N})$ matching Kuhn–Struik batch $\rho$ (`0` sub-Kuhn–Struik shortcuts) `[pcc:unverified]`?
- **Q4 (Constructive Lean 4 `v4.34.1` Formal Verification):**
  Can we prove `>= 55` constructive theorems (`0 sorry`, zero external dependencies, standard axioms only) certifying exact AM-GM cold-work conservation ($P \ge c_1 S T \land S T^2 \ge c_2 N \implies P + L T \ge 2 \sqrt{c_1 c_2 L N}$ with strict imbalance penalty away from $c_1 S = L$), Direct-Lookup vs DP-Walk separation ($S T \ge N \implies S T^2 \ge N^2 / S > N$ for $S < N$), $K$-color Oechslin Rainbow column-slicing overhead and full-rainbow collapse, and the finite-chain generic-collision preprocessing bound ($S$ chains of length $T$ cover $\le S T$ elements $\implies$ collision numerator $\le S T^2$) `[pcc:unverified]`?

## 2. Panel 1 — Positive Controls

### 2.1 Control 1A: Non-Generic `F_p^*` Factor-Base Preprocessing (`12` Safe Primes, `24..32b`)
- **Corpus:** `12` deterministic safe primes $p = 2r + 1$ ($p, r$ strictly prime) across bit-lengths `[24, 24, 25, 25, 26, 26, 28, 28, 30, 30, 32, 32]` from `SEEDS.json` (`panel1a_safe_prime_gen`), with primitive root $g$ of $\mathbb{F}_p^*$ ($\text{ord}_p(g) = 2r$).
- **Target-Independent Offline Table (Size $S = |\mathcal{B}|$):** First $S$ primes $\mathcal{B} = \{q_0, \dots, q_{S-1}\}$ with $S \in [36, 120]$ (`SEEDS.json:panel1a_params.fb_sizes`). Collect $\ge S + 24$ $\mathcal{B}$-smooth relations (ensuring every $q_i \in \mathcal{B}$ appears), solve exact linear algebra over $\mathbb{F}_r$ via Gaussian elimination, combine exact quadratic-residue parity mod $2$ via CRT mod $2r$, and verify $g^{\log_g(q_i)} \equiv q_i \pmod p$ for `100%` of factor-base entries.
- **Cold Online Targets:** `16` fresh deterministic targets $h = g^k \pmod p$ per safe prime (`192` total). Search $v = h \cdot g^e \pmod p$ ($e = 0, 1, 2, \dots$) for $\mathcal{B}$-smoothness, reconstruct $k_{\text{rec}} = (\sum c_i \log_g(q_i) - e) \bmod (p-1)$, and verify $g^{k_{\text{rec}}} \equiv h \pmod p$.
- **Metrics:** Exact `T_online_grp` (group multiplications $h \cdot g^e$), `T_online_ops` (group multiplications + trial-division checks), $S \cdot T_{\text{online,grp}}^2 / r$, $S \cdot T_{\text{online,grp}}^2 / p$, $S \cdot T_{\text{online,ops}}^2 / r$, and OLS slope of $\log_2(S \cdot T_{\text{online,grp}}^2 / r)$ vs $\log_2 r$.

### 2.2 Control 1B: Live Prime-Order `E(F_p)` Bernstein–Lange DP-Table Preprocessing (`16` Curves, `14..20b`)
- **Corpus:** `16` deterministic prime-order curves $E(\mathbb{F}_p): y^2 = x^3 + A x + B$ across bit-lengths `[14, 14, 15, 15, 16, 16, 17, 17, 18, 18, 18, 19, 19, 19, 20, 20]`, verified non-singular ($4A^3 + 27B^2 \not\equiv 0$), $j \notin \{0, 1728\}$, prime order $N = \#E(\mathbb{F}_p)$ with $N \ne p$, and generator $G$.
- **Walk & Quotient:** Stateless, 100% Markovian `<-1>`-quotiented $W = 32$ `r`-adding walk on canonical representatives $P = (x, \min(y, p-y))$ ($N_{\text{eff}} = (N-1)/2$) with deterministic symmetry-breaking of 1-cycles and fruitless 2-cycles (verified in unit tests).
- **DP Table (`S in {4, 16, 64, 256}`):** Exact DP modulus `dp_mod = max(2, round(sqrt(N_eff / S)))` ($\theta = 1/\text{dp\_mod} \approx \sqrt{S / N_{\text{eff}}}$). Offline build generates `S` distinct DP entries `(x_DP, a_DP)` (`P_DP = canon([a_DP]G)`), recording exact `P_build` EC steps and `ops30`.
- **Cold Online Targets:** `32` cold targets per `(curve, S)` (`2,048` total), each verified `[k_rec]G == Q`. Record `T_online` (EC steps), `ops30`, wall time, $S \cdot T_{\text{online}}^2 / N$, $(P_{\text{build}} + T_{\text{online}}) / \sqrt{N}$, and OLS slope of $\log_2 T_{\text{online}}$ vs $\log_2 S$ (expected $\approx -0.50$).

## 3. Panel 2 — Preprocessing Architecture Shootout (`16` Curves, `14..20b`, `S in {4, 16, 64, 256}`)

On the EXACT same `16` prime-order curves, matched memory `S in {4, 16, 64, 256}`, and identical `32` cold targets per `(curve, S)` (`2,048` solves per architecture, `8,192` total verified `[k_rec]G == Q` solves across all 4 architectures):
1. **`bl_dp` (Bernstein–Lange DP-Table):** From Control 1B.
2. **`oechslin_rainbow_k4` (Oechslin 4-Stage Rainbow Table on `E(F_p)`):** `S` chains of length $t = 4 \cdot \max(2, \text{round}(\sqrt{N_{\text{eff}}/S}/4))$ using $K = 4$ distinct column-stage step perturbations $r_{\text{col}}(x)$, storing `(end_x, start_scalar)` (`S` entries). Online backward-column search from stage $K-1$ down to $0$ + exact chain replay from `start_scalar` on any endpoint match.
3. **`oechslin_rainbow_full` (Oechslin Per-Step Rainbow Table on `E(F_p)`):** `S` chains of length $t = \min(48, \max(4, \text{round}(\sqrt{N_{\text{eff}}/S}/2)))$ using $t$ distinct per-step perturbations $r_0(x), \dots, r_{t-1}(x)$, storing `(end_x, start_scalar)` (`S` entries), online backward-column search `col = t-1..0` + exact chain replay. Tests the exact destruction of time-homogeneous merging when every column uses an independent function.
4. **`small_x_lookup` (Small-`x` Structured-Coordinate Lookup Table):** Exact table $B_{\text{small}}$ of size `S` storing `(x([a]G), a)` for the `S` smallest $x$-coordinates of $E(\mathbb{F}_p)$ (found by exact full-group scan), searched online via deterministic-offset sequential probes $Q + [b]G$ until hitting $B_{\text{small}}$.

Shared field cost model: `fmul`, `finv`, `ops30 = fmul + 30 * finv`, EC steps `T_online`, wall time, and exact CGK product $S \cdot T_{\text{online}}^2 / N$.

## 4. Panel 3 — Multi-Target Amortization & Kuhn–Struik Conservation (`10` Curves `14..18b`)

- **Corpus:** First `10` curves of Panel 1B (`[14, 14, 15, 15, 16, 16, 17, 17, 18, 18]`).
- **Grid:** `S in {4, 16, 64, 256}` $\times$ `L in {1, 4, 16, 64}` (`2` independent trials per `(curve, S)`, each building a fresh DP table and solving `1 + 4 + 16 + 64 = 85` disjoint cold targets = `6,800` verified solves).
- **Live Kuhn–Struik Baseline:** On the same `10` curves and `L in {1, 4, 16, 64}` (`2` trials each = `1,700` verified solves), run a live multi-target DP Pollard $\rho$ solver (simultaneous DP collision table across $L$ active target walks, `100%` verified `[k_rec]G == Q`).
- **Metrics:** Exact cold total work $(P_{\text{build}}(S) + L \cdot T_{\text{online}}(S)) / \sqrt{L N}$, empirical optimal memory $S^*(L) = \arg\min_S (P_{\text{build}}(S) + L \cdot T_{\text{online}}(S))$, and ratio vs live Kuhn–Struik multi-target $\rho$.

## 5. Panel 4 — Constructive Lean 4 (`v4.34.1`) Formalization (`>= 55` Theorems, `0 sorry`)

- File: `lean/PreprocessingCgkRainbowTradeoff.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `lake build < 15 s`, `0 sorry`, standard axioms only).
- Proves `>= 55` constructive theorems covering:
  1. Exact AM-GM cold-work conservation (`P >= c_1 S T`, `S T^2 >= c_2 N` $\implies$ `4 c_1 c_2 L N <= (P + L T)^2`, `2 W <= P + L T` for `W^2 <= c_1 c_2 L N`, single-target `L = 1`, multi-target Kuhn–Struik `L >= 1`, exact optimality `c_1 S = L` and strict penalty for `c_1 S != L`),
  2. Exact Direct-Lookup vs DP-Walk separation (`S T >= N` $\implies$ `S * (S * T^2) >= N^2 > S * N` for `S < N`, factor `N / S` gap, and strict separation vs `S * T^2 = N`),
  3. Exact $K$-color Oechslin Rainbow triangular backward-search penalty and per-step `K = t` collapse to `S * T >= N`,
  4. Exact finite-chain generic-collision preprocessing bound (`S` chains of length `<= T` cover `<= S T` distinct elements; `T` online steps yield `<= S T^2` candidate collision pairs) and non-generic smoothness-span escape ($S^k \ge N$).

## 6. Invalidating & Censoring Conditions
- Any failed verification `g^{k_rec} != h mod p` (Panel 1A) or `[k_rec]G != Q` (Panels 1B, 2, 3) invalidates the study.
- Any `<-1>`-quotiented walk 1-cycle or 2-cycle failure in unit tests invalidates the DP engine.
- Any `sorry`, custom `axiom`, or `native_decide` invalidates Panel 4.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
