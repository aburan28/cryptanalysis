# Protocol: Wave 64C (`PRIME-KANGAROO-GPR-CHEON-INTERVAL-20261225`)

- **Study ID:** `PRIME-KANGAROO-GPR-CHEON-INTERVAL-20261225` (`EXP-PKGC-001`)
- **Branch:** `research/prime-kangaroo-gpr-cheon-interval-20261225`
- **Directory:** `research/prime_field_kangaroo_gpr_cheon_interval_20261225`
- **PCC Hygiene:** Every empirical quantity, ratio, exponent, Z-score, and verdict in this study is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

## 1. Scientific Question

Evaluate the exact complexity frontier of bounded-interval prime-order $E(\mathbb{F}_p)$ ECDLP ($k \in [0, W]$) against auxiliary-input Cheon attacks ($(G, [k]G, [k^d \bmod N]G)$ when $d \mid (N - 1)$), testing empirically and proving formally why:

1. Auxiliary-input algebraic structure (`[k^d]G` with $d \mid (N-1)$, $d \approx N^{1/3}$) genuinely breaks the $O(\sqrt{N})$ barrier down to $O(N^{1/3})$ on prime-order $E(\mathbb{F}_p)$;
2. Cold bounded-interval ECDLP ($k \in [0, W]$) remains strictly locked at $\Omega(\sqrt{W})$ (scaling exponent $\alpha_W = 0.500$), where negation equivalence classes and multi-kangaroo walks improve ONLY the leading constant ($2.00 \to 1.714 \to 1.36 \to 1.00$);
3. Cold short-exponent curve points $Q = [k]G$ ($k \in [1, W]$ for $W \in \{N^{0.25}, N^{0.50}\}$) are statistically indistinguishable from full-range random curve points across coordinate moments, parities, quadratic residuosity, histograms, KS distance, and $m = 2$ small-$x$ smoothness.

## 2. Deterministic Curve & Instance Generation

All curves, targets, jump tables, and statistical samples are generated deterministically from the immutable `SEEDS.json` manifest using `splitmix64-v1` (zero external crates, `#![forbid(unsafe_code)]`).

- Every curve $E/\mathbb{F}_p : y^2 = x^3 + a x + b$ ($4 a^3 + 27 b^2 \not\equiv 0 \pmod p$) is verified to have exact **prime** order $N = \#E(\mathbb{F}_p)$ (computed exactly via BSGS/Hasse-interval order finding + deterministic Miller–Rabin primality proof on both $p$ and $N$), with verified generator $G \in E(\mathbb{F}_p)$ satisfying $[N]G = \mathcal{O}$ and $G \ne \mathcal{O}$.
- Every single ECDLP solve across Panel 1 and Panel 2 is cryptographically verified by recomputing `[k_rec]G == Q` (and `k_rec == k_true`). Any failed solve invalidates the run.

## 3. Experimental Design (Four Panels)

### Panel 1 — Positive Control: Live Cheon `d | (N - 1)` Auxiliary-Input Attack vs Cold Pollard Rho (`16..28b`)

- **Curves:** `21` prime-order curves across `7` bit-lengths (`16, 18, 20, 22, 24, 26, 28` bits; `3` curves per bit-length), each selected so that $N - 1$ admits a divisor $d \mid (N - 1)$ close to $N^{1/3}$ ($d \in [0.45 N^{1/3}, 2.2 N^{1/3}]$ with even $M = (N - 1)/d$).
- **Instances:** `4` uniform non-zero secret scalars $k \in [1, N-1]$ per curve (`84` total solves `>= 80`).
- **Algorithms (matched on identical `(E, G, Q)`):**
  1. **Exact 2-Stage Cheon BSGS (`cheon_d_rm1`):** Given $(G, Q = [k]G, Q_d = [k^d \bmod N]G)$ and a verified primitive root $\zeta \in \mathbb{F}_N^*$:
     - **Stage 1:** Recovers $u \in [0, M)$ where $M = (N - 1)/d$ and $k^d \equiv \zeta^{d u} \pmod N$ in the subgroup $H = \langle \zeta^d \rangle \subset \mathbb{F}_N^*$ via `<-1>`-negation-halved BSGS ($-1 = \zeta^{d(M/2)} \in H$ for even $M$), using 4-bit fixed-base comb tables on $G$ and $Q_d$ (precomputation fully charged to `ec_ops`).
     - **Stage 2:** Recovers $v \in [0, d)$ from $Q = [\zeta^{u + v M}]G$ via BSGS in the $d$-element subgroup $\langle \zeta^M \rangle$, outputting $k_{\text{rec}} = \zeta^{u + v M} \bmod N$.
     - We record **both** `cheon_steps` (total group-exponentiation baby+giant steps, directly tracking $\sqrt{(N-1)/d} + \sqrt{d}$) **and** `cheon_ec_ops` (every raw EC point addition and doubling including comb precomputation).
  2. **Cold `W = 16` Pollard Rho (`pollard_rho_w16`):** Standard 16-partition additive walk with Brent cycle detection on $(G, Q)$ only (no auxiliary input), counting every EC group operation.
- **Metrics:** Exact `[k_rec]G == Q` verification rate (`84/84`), OLS log-log scaling exponent $\alpha_N$ of `cheon_steps`, `cheon_ec_ops`, and `rho_ec_ops` vs $\log_2 N$, and per-bit-length speedup ratio `rho / cheon`.

### Panel 2 — Live Bounded-Interval Kangaroo Shootout (`24b..32b`, `W in {2^12, 2^16, 2^20, 2^24}`)

- **Curves:** `8` prime-order curves with `floor(log2(N))` in `{24, 24, 26, 26, 28, 28, 30, 32}` (guaranteeing $N > 2^{24}$ on every curve so all 4 intervals fit strictly inside $[0, N-1]$).
- **Instances:** `4` interval widths $W \in \{2^{12}, 2^{16}, 2^{20}, 2^{24}\} \times 6$ uniform secrets $k \in [0, W]$ per `(curve, W)` = `192` targets $\times$ `4` solvers = **`768` verified `[k_rec]G == Q` solves** (`>= 512`).
- **Four Matched Cold Solvers (exact step/EC-op counting & peak memory accounting):**
  1. **`bsgs_centered_negation`:** Shifts to $Q' = Q - [W/2]G = [k']G$ ($k' \in [-W/2, W/2]$), builds baby table $x([i]G) \mapsto i$ for $i \in [0, B]$ ($B = \lfloor \sqrt{W}/2 \rfloor$), and steps $Q' \pm [2 j B]G$ ($O(\sqrt{W})$ RAM, expected `~1.00 * sqrt(W)` EC ops).
  2. **`pollard_2kangaroo`:** Classic interleaved Tame ($P_T = [W/2]G$) + Wild ($P_W = Q$) with 64-jump table ($\gcd = 1$, mean $\beta = 0.50\sqrt{W}$) and DP table (`dp_bits` $\in \{1, 3, 5, 7\}$, $O(1)$ RAM, expected `~2.00 * sqrt(W)` steps).
  3. **`four_kangaroo`:** Galbraith–Pollard–Ruprai (2010/2013) centered 4-kangaroo on $k' \in [-W/2, W/2]$ using 64 **even** jumps ($\gcd = 2$, mean $\beta = 0.54\sqrt{W}$), $T_1$ at $\lfloor 0.30 W \rfloor$ (even), $T_2 = T_1 + 1$ (odd), $W_1 = +Q'$, $W_2 = -Q'$ (same parity as $k'$, preventing $T_1 \leftrightarrow T_2$ collisions while enabling all 3 useful pairs on $k'$'s parity class), DP table (`dp_bits` $\in \{1, 3, 5, 7\}$, $O(1)$ RAM, expected `~1.714 * sqrt(W)` steps).
  4. **`gpr_equivalence_kangaroo`:** Galbraith–Ruprai (PKC 2010) `<-1>`-equivalence-class centered walk on $k' \in [-W/2, W/2]$ with canonical representative $y(P) \le (p-1)/2$, 256-jump table, deterministic memoryless 2-cycle escape from canonical smaller $x$-endpoint, 1-EC-add wrap-around launchers for Tame $[0, W/2]$ and Wild $k' + [-W/4, W/4]$ (honestly charging every launcher add and cycle-escape add to `steps`), and DP table (`dp_bits` $\in \{2, 3, 4, 5\}$, $O(1)$ RAM, expected `~1.36..1.45 * sqrt(W)` steps).
- **Metrics:** Exact normalized step constant $S / \sqrt{W}$ per `(solver, W)` and pooled across `W`, peak RAM / DP counts, and OLS scaling exponent $\alpha_W$ of $\log_2(\text{steps})$ vs $\log_2 W$.

### Panel 3 — Short-Exponent Indistinguishability Audit (`24` Curves `16..24b`, `W in {N^{0.25}, N^{0.50}}`)

- **Curves:** `24` prime-order curves (`4` each at `16, 18, 20, 22, 23, 24` bits).
- **Sampling (zero duplicate-point variance inflation):**
  - **`W = N^{0.50}` regime:** Exactly **`16,384` strictly distinct** short-exponent points $Q_{\text{short}} = [k]G$ ($k \in [1, \lfloor N^{0.50} \rfloor]$, sampled without replacement per curve) paired 1-to-1 per curve with **`16,384` strictly distinct** full-range points $Q_{\text{full}} = [k]G$ ($k \in [1, N-1]$).
  - **`W = N^{0.25}` regime:** Exhaustive enumeration of **every** distinct short-exponent point $k \in [1, \lfloor N^{0.25} \rfloor]$ across all 24 curves (`~900+` strictly distinct points), paired 1-to-1 per curve with full-range points.
  - **Positive Control:** Additive linear map $x_{\text{lin}}(k) = k \bmod p$ on the exact same `16,384` short vs full scalars to verify the 6-statistic detector triggers at `|Z| > 100 sigma` when short exponents leak into coordinates.
- **Six Coordinate Statistics (evaluated on both `W = N^{0.25}` and `W = N^{0.50}`):**
  1. Mean and variance of normalized $x(Q)/p$ (Welch two-sample Z-score on mean; variance-ratio Z-score);
  2. LSB (`x(Q) & 1`) and MSB (`2 * x(Q) >= p`) parity (two-proportion Z-scores);
  3. Legendre symbol `(x(Q) | p) == +1` fraction (two-proportion Z-score);
  4. 16-bin histogram two-sample Pearson $\chi^2$ (`df = 15`, Wilson–Hilferty normal Z-score);
  5. Two-sample Kolmogorov–Smirnov distance $D_{\text{KS}}$ on $x(Q)/p$ (standardized KS statistic & equivalent normal Z);
  6. $m = 2$ small-$x$ smoothness hit rate against the exact negation-closed factor base $\mathcal{F}$ of the $B_{\text{pairs}} = \lceil 0.25\sqrt{N} \rceil$ smallest-$x$ points on each curve (`~11.75%` base hit rate across all bit-lengths, two-proportion Z-score).

### Panel 4 — Constructive Lean 4 (`v4.34.1`) Formal Verification

- Zero-dependency core Lean 4 package (`lean/KangarooGprCheonInterval.lean`, `leanprover/lean4:v4.34.1`, `>= 55` constructive proved theorems, `0 sorry`, standard axioms only, `lake build < 15 s`), formally proving:
  1. Cheon two-stage multiplicative decomposition, subgroup cancellation, strict speedup over $\sqrt{N}$, and $O(N^{1/3})$ cubic AM-GM balance;
  2. Centered interval negation-halving identity (`[-W/2, W/2] -> [0, W/2]`), equivalence-class Tame-Wild & Wild-Wild recovery, $\sqrt{2}$ step gain, and 4-kangaroo parity separation;
  3. Exact bounded-interval generic lower bound ($\Omega(\sqrt{W})$): $q$ group queries induce $\le q(q-1)/2$ pairwise scalar differences hitting uniform $k \in [0, W]$ with probability $\le q^2 / W$, both without and with negation equivalence classes;
  4. Kangaroo constant ladder & AM-GM optimality bounds.

## 4. Invalidation & Censoring Criteria

- Any `[k_rec]G == Q` verification failure in Panel 1 (`84` solves) or Panel 2 (`768` solves) invalidates the study.
- Panel 1 positive control failure (Cheon failing to beat cold Pollard rho or OLS slope $\ge 0.45$) invalidates the harness.
- Panel 3 positive control failure (linear-map control $|Z| < 50$) invalidates the distinguisher.
- Any `sorry`, custom `axiom`, or `native_decide` in Lean 4 invalidates Panel 4.
- Clean-tree `benchrec` wall time must be `< 20 s` with `commit_dirty: false`; `otto audit --reverify` and `otto lint-prose REPORT.md` must exit `0`; `REPORT.svg` and `REPORT.pdf` must each be `< 64 KiB`.
