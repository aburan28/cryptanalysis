# Protocol: Information-Set Decoding (`ISD` — Prange & Stern) Binary-Syndrome Decoding vs Prime-Order `E(F_p)` (`PRIME-ISD-PRANGE-STERN-SYNDROME-EC-WALL-20261225`)

- **Study ID:** `PRIME-ISD-PRANGE-STERN-SYNDROME-EC-WALL-20261225`
- **Expspec ID:** `EXP-PISD-001`
- **Branch:** `research/prime-isd-prange-stern-syndrome-ec-20261225`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

## 1. Research Questions

Information-Set Decoding (`ISD` — Prange 1962, Lee–Brickell 1988, Stern 1989 / Dumer 1991) decodes binary linear-code syndromes $H e = s$ over $\mathbb{F}_2$ dramatically faster than exhaustive $\binom{n}{w}$ search by inverting random $(n - k) \times (n - k)$ information-set submatrices $H_{I^c}$ via $\mathbb{F}_2$ Gaussian elimination and colliding low-weight half-syndromes $H_L e_L = s + H_R e_R$ on an $\ell$-bit zero window (`[pcc:unverified]`). Writing a prime-order $E(\mathbb{F}_p)$ ECDLP target $Q = [k]G = \sum_{i=0}^{m-1} e_i [2^i]G$ ($e \in \{0, 1\}^m$, $m = \lceil \log_2 N \rceil$) as an elliptic-curve binary-syndrome equation $H_E e = Q$, we investigate:

- **Q1 (Panel 1 — Live Binary $\mathbb{F}_2$ Prange & Stern `ISD` Positive Control A):** On `24` random full-rank `[n, k]` binary linear codes (`n in {24, 30, 36, 42}`, `k = n/2`, `w in {4, 6}`, `48` total syndrome-decoding instances), do our exact zero-dependency $\mathbb{F}_2$ **Prange `ISD`** and **Stern `(k + l)` `ISD`** decoders achieve `48/48` (`100.0%`) exact error recovery ($H e_{\text{rec}} = s$ and $\text{wt}(e_{\text{rec}}) = w$) with strict ordering `Stern ISD < Prange ISD << exhaustive C(n, w)` in iterations and operations (hundreds-to-thousands-fold speedup at `n = 42, w = 6`) (`[pcc:unverified]`)?
- **Q2 (Panel 2 — Live Low-Hamming-Weight `E(F_p)` Stern-Style Split-MITM Positive Control B):** On `24` prime-order curves $E(\mathbb{F}_p)$ spanning `14b..26b` (`m = bitlen(N)`) with `4` planted weight-$4$ scalars per curve (`96` targets), does live **Stern-style randomized-partition split-MITM** ($e = e_L + e_R$, $\text{wt}(e_L) = \text{wt}(e_R) = 2$ across random $\lfloor m/2 \rfloor \mid \lceil m/2 \rceil$ bit partitions) achieve `96/96` (`100.0%`) exact $[k_{\text{rec}}]G = Q$ recovery in $O(m^2)$ operations (`OLS slope < 0.20 << 0.50`, strictly poly-logarithmic in $N$, decisively beating matched `W = 16` Pollard $\rho$ at `26b` and `ops30`) (`[pcc:unverified]`)?
- **Q3 (Panel 3 — Core Prime-Field Cold `E(F_p)` Double `ISD` Obstruction):** Across `28` cold prime-order curves $E(\mathbb{F}_p)$ (`12b..18b`, `4` curves per bit-length, `28,000` cold keys):
  - **3A (Non-Existence of Information-Set Inversion $H_{I^c}^{-1}$ Over `E(F_p)`):** Do $\mathbb{F}_p$-linear coordinate-projection Gaussian-elimination probes on $X_E = ([2^i]G)_{i=0}^{m-1}$ fail on `0/28` curves (`0/2,800` random information sets) with pairwise $x$-coordinate additivity failure `> 99.9%` (`[pcc:unverified]`)?
  - **3B (Central-Binomial Weight Concentration, Leakage Audit & Exact Weight-Oracle Lower Bound):** Do `28,000` uniform cold keys concentrate around $\text{wt}(k)/m \approx 0.500$ with zero excess low-weight keys (`w <= 4`) beyond exact $\sum_{j=1}^4 \binom{m}{j}/(N-1)$, zero coordinate leakage (`AUC ~ 0.500`, `MI_bc ~ 0.000` bits between $x(Q)$ and $\text{wt}(k) \ge \lceil m/2 \rceil$), and balanced Stern weight-oracle table size $\binom{\lfloor m/2 \rfloor}{\lfloor w/2 \rfloor}$ scaling at $\Theta(\sqrt{N}/\sqrt{\log N})$ (`OLS ~ 0.45..0.50`) while paying exponential RAM (`[pcc:unverified]`)?
  - **3C (Exact `secp256k1` Concrete Bound):** Does exact arbitrary-precision evaluation confirm $\binom{128}{64} = 23,951,146,041,928,082,866,135,587,776,380,551,750 > 2^{124.17}$ RAM and total randomized-partition Stern work $2\binom{256}{128}/\binom{128}{64} > 2^{128.50}$ EC ops at `w = 128`, strictly worse than $O(1)$-RAM Pollard $\rho$ (`[pcc:unverified]`)?
- **Q4 (Panel 4 — End-to-End Live Benchmarks):** Across `28` cold prime-order curves (`12b..18b`), do live E2E solves confirm `112/112` verified `W = 16` cycle-free Pollard $\rho$ ($O(\sqrt{N})$, $O(1)$ RAM), `28/28` verified cold weight-oracle Stern split-MITM (scaling $\Omega(\sqrt{N}/\sqrt{\log N})$ in table RAM and $\Theta(\sqrt{N})$ in total randomized-partition ops — NOT sub-$\rho$), and `0/28` coordinate-Prange Gaussian solves, contrasted with the `48/48` $\mathbb{F}_2$ `ISD` and `96/96` `w = 4` `E(F_p)` positive controls (`[pcc:unverified]`)?
- **Q5 (Panel 5 — Constructive Core Lean 4 Formalization):** Can we formalize exact $\mathbb{F}_2$ Prange/Stern syndrome decoding soundness, EC binary-syndrome & Stern split-MITM soundness, prime-order non-existence of $\mathbb{F}_p$-linear coordinate homomorphisms, constructive central-binomial bounds `4^r <= (2r + 1) * C(2r, r)`, exact two-sided Wallis Stirling-cancellation (`8 * C(4r, 2r)^2 >= 3 * 4^(2r) * C(2r, r)^2`), concrete `secp256k1` `C(128, 64)` & `C(256, 128)` bounds, and the generic AM-GM $\Omega(\sqrt{N})$ wall in zero-dependency core Lean 4 (`v4.34.1`, `>= 120` public constructive theorems, `0 sorry`, axioms `[propext, Quot.sound]` only, build `< 15 s`) (`[pcc:unverified]`)?

## 2. Panel 1: Binary `F_2` Prange & Stern `ISD` Positive Control A (`24` Codes, `48` Instances)

- Bit-lengths `n in {24, 30, 36, 42}`, `k = n / 2`, `r = n - k = n / 2`, `6` deterministic full-rank random binary parity-check matrices $H \in \mathbb{F}_2^{r \times n}$ per `n` (`24` codes total), each tested at exact planted error weights `w in {4, 6}` (`48` instances total) (`[pcc:unverified]`).
- **Prange `ISD`:** Random column permutation, exact `u64`-packed $\mathbb{F}_2$ RREF Gaussian elimination on $r$ pivot columns $I^c$ producing $[I_r \mid \tilde{H}_I]$ and $\tilde{s} = H_{I^c}^{-1} s$; accept when $\text{wt}(\tilde{s}) = w$. Count every iteration, row-XOR op, and weight check.
- **Stern `(k + l)` `ISD`:** Select $r - \ell$ pivot columns $J$ ($\ell = \lfloor r / 2 \rfloor$ for `w = 4`, $\ell = \lfloor r / 2 \rfloor - 1$ for `w = 6`, with `p = 2` on each half of the remaining $k + \ell$ columns $L \sqcup R$). Perform $\mathbb{F}_2$ partial RREF on $J$ across all $r$ rows, yielding top $[I_{r-\ell} \mid H_1]$, $\tilde{s}_1$ and bottom $[0 \mid H_2]$, $\tilde{s}_2$ ($\ell$-bit zero window). Build flat $2^\ell$-bucket collision table on weight-$2$ left vectors $H_{2, L} e_L$, probe weight-$2$ right vectors $\tilde{s}_2 \oplus H_{2, R} e_R$, and check $\text{wt}(\tilde{s}_1 \oplus H_{1, L} e_L \oplus H_{1, R} e_R) = w - 2p$. Count every iteration, row-XOR op, left insertion, right probe, and collision weight check.
- Compare both decoders against exact exhaustive search space $\binom{n}{w}$ (and exact full-verification check `H e_rec == s` & `wt(e_rec) == w`).

## 3. Panel 2: Low-Weight `w = 4` `E(F_p)` Stern Split-MITM Positive Control B (`24` Curves, `96` Targets)

- Deterministic selection from `SEEDS.json` of `24` strictly prime-order curves $E(\mathbb{F}_p)$ spanning `14b..26b` (`2` curves each at `14, 15, 16, 17, 18, 19, 20, 21, 22, 24, 26b`, `1` curve each at `23, 25b`), generated via Shanks–Mestre BSGS Hasse-interval prime-order certification (`#E(F_p) = N` prime, $N \in (2^{m-1}, 2^m)$).
- For each curve, sample `4` deterministic scalars $k \in [1, N-1]$ with exact Hamming weight $\text{wt}(k) = 4$ (`96` targets total) (`[pcc:unverified]`).
- Run both:
  1. **`low_weight_w4_ec_stern_mitm_control`:** Precompute $G_i = [2^i]G$ (`m - 1` doublings) and $Q_i = Q - G_i$ (`m` additions). Across random balanced $\lfloor m/2 \rfloor \mid \lceil m/2 \rceil$ bit partitions $L \sqcup R$, store $G_i + G_j$ ($i < j \in L$) in a hash map and probe $Q_u - G_v$ ($u < v \in R$), stopping on first verified match $[k_{\text{rec}}]G = Q$ with $\text{wt}(k_{\text{rec}}) = 4$. Count EVERY EC doubling and addition.
  2. **Matched `W = 16` cycle-free Pollard $\rho$:** Brent cycle detection + Teske $W = 16$-adding walk on the exact same `96` targets (counting every EC addition; deterministic restart up to `max_restarts = 16`).
- Fit OLS $\log_2(\text{ops}) = \hat{\beta} + \hat{\alpha} \cdot \log_2(N)$ with `95%` CIs for both solvers across `14b..26b`, plus speedup ratio at `26b` and extrapolated `ops30`.

## 4. Panel 3: Core Cold `E(F_p)` Double `ISD` Obstruction (`28` Curves `12b..18b`, `28,000` Keys)

- Deterministic selection from `SEEDS.json` of `28` strictly prime-order curves (`4` per bit-length `12b..18b`: `3` generic + `1` CM `j = 0`, prime order $N \in [0.85 \cdot 2^m, 2^m)$ so uniform cold keys have realistic bit-length $m$ without artificial MSB depletion).
- **3A (Non-Existence of $H_{I^c}^{-1}$ Over `E(F_p)`):**
  - Sample `1,000` random point pairs $(P, R)$ per curve (`28,000` pairs total) and measure exact pairwise $x$-additivity failure fraction $\Pr[x(P + R) \neq x(P) + x(R) \pmod p]$ and $y$-additivity failure fraction.
  - On `1` cold target per curve (`28` targets), run `100` random information-set $\mathbb{F}_p$ Gaussian-elimination probes (`2,800` trials total) on the `(x, y)` coordinate matrix of $[2^i]G$ (`2x2` invertible $\mathbb{F}_p$ submatrices + augmented `4x4` monomial coordinate submatrices `[x, y, x^2, x*y]`): solve $\hat{e} = X_{I^c}^{-1} v(Q) \pmod p$, test both exact binary-vector recovery ($\hat{e} \in \{0, 1\}^d$ and $\sum \hat{e}_j G_{i_j} = Q$) and parity-projected recovery ($\sum (\hat{e}_j \bmod 2) G_{i_j} = Q$).
- **3B (Central-Binomial Weight Concentration, Leakage Audit & Weight-Oracle Lower Bound):**
  - Sample `1,000` uniform cold keys $k \in [1, N-1]$ per curve (`28,000` total).
  - Measure exact mean/std of $\text{wt}(k)/m$, exact observed count of `wt(k) <= 4` vs exact binomial null $\sum_{j=1}^4 \binom{m}{j}/(N-1)$ (Binomial $Z$-score per bit-length), exact weight-oracle balanced Stern table size $\binom{\lfloor m/2 \rfloor}{\lfloor w/2 \rfloor}$ and expected full randomized-partition work $\frac{\binom{m}{w}}{\binom{\lfloor m/2 \rfloor}{\lfloor w/2 \rfloor}\binom{\lceil m/2 \rceil}{\lceil w/2 \rceil}} \cdot \left(\binom{\lfloor m/2 \rfloor}{\lfloor w/2 \rfloor} + \binom{\lceil m/2 \rceil}{\lceil w/2 \rceil}\right)$ with OLS slopes vs $\log_2(N)$.
  - Compute ROC `AUC` of $x(Q)$ predicting $\mathbb{1}[\text{wt}(k) \ge \lceil m/2 \rceil]$ and Miller–Madow bias-corrected `MI_bc` (16 quantile bins of $x(Q)$ vs $\mathbb{1}[\text{wt}(k) \ge \lceil m/2 \rceil]$) across all `28,000` cold keys.
- **3C (Exact `secp256k1` Concrete Bound):**
  - Exact big-integer computation of $\binom{128}{64}$ and $\binom{256}{128}$, certifying exact decimal values, $\log_2 \binom{128}{64} > 124.17$, expected partitions $\binom{256}{128}/\binom{128}{64}^2 > 10.05$, and total randomized-partition Stern ops $2\binom{256}{128}/\binom{128}{64} > 2^{128.50}$ vs $O(1)$-RAM Pollard $\rho$ ($\approx 2^{128.33}$).

## 5. Panel 4: End-to-End Live Benchmarks (`28` Cold Curves `12b..18b` + Positive Controls)

Compare live verified E2E execution across all five regimes:
1. `f2_stern_isd_control` & `f2_prange_isd_control` (`48/48` verified).
2. `low_weight_w4_ec_stern_mitm_control` (`96/96` verified).
3. `cold_ec_pollard_rho_w16_neg` (`28` cold curves $\times$ `4` uniform cold targets = `112/112` verified, $O(\sqrt{N})$, $O(1)$ RAM).
4. `cold_ec_weight_oracle_stern_mitm` (`28` cold curves $\times$ `1` uniform cold target = `28/28` verified using oracle-revealed exact weight $w = \text{wt}(k)$ with balanced random partitions $L \sqcup R$ and exact `(floor(w/2), ceil(w/2))` split-MITM; record BOTH table RAM entries and total EC ops).
5. `cold_ec_coord_prange_gauss_probe` (`28` cold targets $\times$ `100` random info sets = `2,800` trials, `0/28` solves).

## 6. Panel 5: Zero-Dependency Constructive Core Lean 4 Formalization

File: `lean/IsdPrangeSternSyndromeEcWall.lean`, toolchain `leanprover/lean4:v4.34.1`, zero external dependencies, **`>= 120` public constructive theorems**, `0 sorry`, `0` custom `axiom`, `0` `native_decide`, standard axioms `[propext, Quot.sound]` ONLY (no `Classical.choice`), build `< 15 s` (`[pcc:unverified]`).

## 7. Invalidating & Censoring Conditions
- Any Panel 1 `F_2` Prange or Stern decode failing `H e_rec == s` or `wt(e_rec) == w` invalidates Panel 1.
- Any Panel 2 `w = 4` Stern split-MITM or matched Pollard $\rho$ solve failing `[k_rec]G == Q` invalidates Panel 2.
- Any Panel 4 cold Pollard $\rho$ (`112/112`) or cold weight-oracle Stern (`28/28`) solve failing `[k_rec]G == Q` invalidates Panel 4.
- Any `sorry`, custom `axiom`, `native_decide`, `Classical.choice`, or theorem count `< 120` invalidates Panel 5.
- Any command exceeding its timeout (`15 s` tests, `30 s` binary) is recorded censored and not silently dropped.
