# Protocol: Additive Combinatorics on Prime-Field `E(F_p)` — Plünnecke–Ruzsa Doubling Constant, Exact Additive Energy, Balog–Szemerédi–Gowers (BSG) Popular-Sum Density, & Bidirectional Elliptic Sum-Product Expansion (`PRIME-ADDITIVE-COMB-BSG-SUMPRODUCT-FACTORBASE-20261225`)

- **Study ID:** `PRIME-ADDITIVE-COMB-BSG-SUMPRODUCT-FACTORBASE-20261225`
- **Expspec ID:** `EXP-PACBS-001`
- **Branch:** `research/prime-additive-comb-bsg-sumproduct-20261225`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical quantity, count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

---

## 1. Research Questions

We audit whether additive-combinatorial structure in the prime base field $(\mathbb{F}_p, +, \times)$ leaks through the Weierstrass $x$-coordinate map into the prime-order elliptic-curve group $(E(\mathbb{F}_p), +)$ — or vice versa — in a way that creates low Plünnecke–Ruzsa doubling $|B + B| / |B|$, super-random $4$-tuple additive energy $E(B)$, elevated Balog–Szemerédi–Gowers (`BSG`) popular-sum density, or sub-`Omega(p^{2/3})` index-calculus relation yields:

- **Q1 (Live Positive Control A — Exact Structured-Set Doubling, Additive Energy, & BSG Collapse):** Across `12b..18b` prime-order curves $E(\mathbb{F}_p)$, do exact $E(\mathbb{F}_p)$ arithmetic progressions $B_{\mathrm{AP}} = \{[1]G, \dots, [K]G\}$, $\mathbb{F}_p$ intervals $I = \{1, \dots, K\}$, and $\mathbb{F}_p^*$ multiplicative subgroups $H < \mathbb{F}_p^*$ (`|H| = K | (p - 1)`) satisfy their exact closed-form doubling and energy laws (`|B_AP + B_AP| / |B_AP| = (2K - 1)/K < 2.0`, `E(B_AP) = (2K^3 + K)/3 >> E_rand`, `|H * H| / |H| = 1.0`, `E_*(H) = |H|^3`), and does a noisy BSG progression (`80%` $B_{\mathrm{AP}}$ + `20%` random points) yield exact popular-sum core recovery and `O(1)` / `O(sqrt(N))` verified ECDLP collapse `[pcc:unverified]`?
- **Q2 (Direction 1 Cold Prime-Field Audit — `F_p`-Structured Coordinate Factor Bases $\to E(\mathbb{F}_p)$ Group Explosion):** Across `42` prime-order curves $E(\mathbb{F}_p)$ (`6` curves at each `b in {12, 13, 14, 15, 16, 17, 18}`) and two matched size regimes (`K_lo ~ ceil(N^{1/3})` and `K_hi ~ ceil(N^{0.38})`), do ANY of four coordinate-only factor-base families — (i) `fb_interval` ($x(P) < M$), (ii) `fb_ap` ($x(P) = x_0 + j d \bmod p$), (iii) `fb_mult_subgroup` ($x(P) \in H < \mathbb{F}_p^*$), and (iv) `fb_quad` ($x(P) = t^2 + c \bmod p$) — exhibit super-random additive energy $E(B) / E_{\mathrm{rand}} > 1$, reduced doubling $|B + B| / |B_{\mathrm{rand}} + B_{\mathrm{rand}}| < 1$, elevated non-zero BSG peak multiplicity $\max_{s \ne \mathcal{O}} r_{B+B}(s)$, or altered $3$-fold coverage $|B + B + B| / N$ relative to the exact hypergeometric null $E_{\mathrm{rand}}$ and matched random subsets `fb_rand` (tested on both canonical half-lifts $B^+$ and full symmetric sets $B_{\mathrm{sym}} = B^+ \cup (-B^+)$) `[pcc:unverified]`?
- **Q3 (Direction 2 Cold Prime-Field Audit — `E(F_p)`-Structured $B_{\mathrm{AP}}$ $\to \mathbb{F}_p$ Field Sum-Product Explosion):** Projecting the exact low-doubling group progression $B_{\mathrm{AP}} = \{[1]G, \dots, [K]G\}$ to $X = x(B_{\mathrm{AP}}) \subset \mathbb{F}_p$ across all `42` curves and both size regimes, do BOTH field operations $(X +_{\mathbb{F}_p} X)$ and $(X \times_{\mathbb{F}_p} X)$ simultaneously exhibit full Bourgain–Katz–Tao-style random expansion (`|X + X| / |X_rand + X_rand| ~ 1.00`, `|X * X| / |X_rand * X_rand| ~ 1.00`, `E_+(X) / E_{+,rand} ~ 1.00`, `E_*(X) / E_{*,rand} ~ 1.00`) `[pcc:unverified]`?
- **Q4 (End-to-End Live ECDLP Benchmarks — `<-1>`-Rho `W = 16` vs Live `m = 2` Semaev `S_3` Index Calculus):** Across `21` prime-order curves (`3` per `b in {12, 13, 14, 15, 16, 17, 18}`), do live cold `m = 2` Semaev $S_3$ / relation-harvest index calculus (`2`-core pruning + sparse Wiedemann $\bmod N$) using all `4` coordinate-only factor bases (`fb_interval`, `fb_ap`, `fb_mult_subgroup`, `fb_quad`) match `fb_rand` in relation yield, `group_ops`, `fmul`, and OLS scaling slope `alpha` in `Omega(p^{2/3..1})`, while losing strictly to matched cold `<-1>`-rho (`W = 16`, `alpha ~ 0.50`) on `100%` of curves with `100%` `[k_rec]G == Q` verification `[pcc:unverified]`?
- **Q5 (Zero-Dependency Core Lean 4 Formalization):** Can we formalize and machine-check (`leanprover/lean4:v4.34.1`, zero external dependencies, `>= 80` constructive `0-sorry` theorems, standard core axioms only) the constructive Cauchy–Schwarz additive-energy bound $|A|^4 \le |A + A| \cdot E(A)$, exact trivial upper bound $E(A) \le |A|^3$, exact Sidon lower bound $E(A) \ge 2|A|^2 - |A|$, abelian sumset upper bound $|A + A| \le |A|(|A|+1)/2$, exact inductive interval doubling $|\{1..K\} + \{1..K\}| = 2K - 1$ and interval energy $E(\{1..K\}) = (2K^3 + K)/3$, multiplicative subgroup saturation $E_*(H) = |H|^3$, BSG popular-sum bounds, and the exact index-calculus coverage & $\Omega(N^{2/3}) \gg \sqrt{N}$ birthday/AM-GM barrier `[pcc:unverified]`?

---

## 2. Corpus Construction & Exact Null Models

### 2.1 Prime-Order Curve Corpus (`42` Curves, `12b..18b`)
- **Schedule:** `6` deterministic prime-order elliptic curves $E/\mathbb{F}_p: y^2 = x^3 + A x + B$ at each bit-length `b in {12, 13, 14, 15, 16, 17, 18}` (`42` curves total), generated from `SEEDS.json` (`splitmix64-v1`).
- **Subgroup-Friendly Primes:** Each `b`-bit prime `p` (`2^{b-1} < p < 2^b`) is chosen so `p - 1` is divisible by a target order `d_hi = 2 * d_lo` where `d_lo ~ 2 * ceil(2^{b/3})`. Thus $\mathbb{F}_p^*$ contains exact multiplicative subgroups $H_{\mathrm{lo}} < H_{\mathrm{hi}} < \mathbb{F}_p^*$ of orders `d_lo` and `d_hi`, whose intersections with curve $x$-coordinates yield natural factor-base sizes `K_lo ~ ceil(N^{1/3})` and `K_hi ~ ceil(N^{0.38})`.
- **Exact Prime Order:** Every curve has strictly prime `#E(F_p) = N` checked by exact point counting and Miller–Rabin / deterministic primality testing, plus a checked generator $G \in E(\mathbb{F}_p)$ with `[N]G = O` `[pcc:unverified]`.

### 2.2 Exact Analytic Random-Subset Additive Energy Nulls
- **Odd-order cyclic group $G$ of order $N$ (canonical half-lift $B^+$ of size $K$ in $E(\mathbb{F}_p)$, and $(\mathbb{F}_p, +)$ of size $p$):**
  $$\mathbb{E}_{\mathrm{rand}}[E(B)] = (2K^2 - K) + \frac{K(K-1)^2(K-2)}{N - 2}.$$
- **Even-order cyclic group $\mathbb{F}_p^*$ of order $M = p - 1$ (multiplicative energy $E_*(X)$ for $X \subset \mathbb{F}_p^*$ of size $K$):**
  $$\mathbb{E}_{\mathrm{rand},\mathrm{even}}[E_*(X)] = (2K^2 - K) + \frac{K(K-1)}{M - 1} + \frac{2K(K-1)(K-2)}{M - 1} + \frac{K(K-1)(K-2)(K-3)(M - 2)}{(M - 1)(M - 3)}.$$
- **Full symmetric $x$-only factor base $B_{\mathrm{sym}} = B^+ \cup (-B^+)$ (`|B_sym| = 2K`):** Because $x(-P) = x(P)$ on $E(\mathbb{F}_p)$, every $x$-only base automatically has $r_{B_{\mathrm{sym}} + B_{\mathrm{sym}}}(\mathcal{O}) = 2K$, adding a trivial involution spike $(2K)^2$ to $E(B_{\mathrm{sym}})$ (trivial baseline $3(2K)^2 - 3(2K)$). We report **both** canonical half-lifts $B^+$ (compared to exact analytic $E_{\mathrm{rand}}$ and `8`-draw empirical `fb_rand`) AND full symmetric $B_{\mathrm{sym}}$ (compared to matched `8`-draw symmetric random `fb_rand_sym` and non-zero energy $E^*(B_{\mathrm{sym}}) = E(B_{\mathrm{sym}}) - (2K)^2$), ensuring zero involution-spike confounding.

---

## 3. Experimental Panels

### 3.1 Panel 1: Live Positive Control A (`14` Curves, `2` per `b in {12..18}`)
1. **`E(F_p)` Arithmetic Progression `B_AP = {[1]G, ..., [K]G}`:** Verify exact `|B_AP + B_AP| = 2K - 1`, doubling `(2K - 1)/K < 2.0`, exact energy `E(B_AP) = (2K^3 + K)/3`, peak multiplicity `max_{s != O} r(s) = K`, and `E(B_AP) / E_rand` in `10x..500x`.
2. **`F_p` Interval `I = {1, ..., K}`:** Verify exact `|I + I| = 2K - 1`, `E_+(I) = (2K^3 + K)/3`, `max r = K`.
3. **`F_p^*` Multiplicative Subgroup `H < F_p^*` (`|H| = d_lo | (p - 1)`):** Verify exact `|H * H| / |H| = 1.0000`, `E_*(H) = |H|^3`, and `E_*(H) / E_{*,rand} >> 10x`.
4. **BSG Noisy-AP Core Recovery & `O(1)`/`O(sqrt(N))` ECDLP Collapse:** Construct `B_noisy_ap` (`80%` $B_{\mathrm{AP}}$ + `20%` random curve points), extract the BSG popular-sum core via multiplicity threshold `r_{B+B}(s) >= K / 3`, verify `> 95%` core purity and `E(B_noisy_ap) / E_rand >> 5x`, and verify `100%` `[k_rec]G == Q` recovery in `O(1)` lookup (when $Q \in B_{\mathrm{AP}} + B_{\mathrm{AP}}$) and `O(sqrt(N))` BSGS steps (using $B_{\mathrm{AP}}$ of size $\lceil\sqrt{N}\rceil$).

### 3.2 Panel 2: Bidirectional Elliptic Sum-Product Decoupling (`42` Curves, `12b..18b`)
- **Direction 1 (`F_p`-Structured Coordinate Factor Bases $\to E(\mathbb{F}_p)$):** On all `42` curves and both regimes (`regime_lo ~ N^{1/3}`, `regime_hi ~ N^{0.38}`), construct exact size-matched `fb_interval`, `fb_ap`, `fb_mult_subgroup`, `fb_quad`, and `8`-draw `fb_rand` (canonical $B^+$ and full symmetric $B_{\mathrm{sym}}$). Compute exact `|B + B|`, `K_doub`, `|B + B| / |B_rand + B_rand|`, exact `E(B)`, `E(B) / E_rand`, `E(B) / E(B_rand)`, `max_{s != O} r_{B+B}(s)`, BSG popular-sum density (`r >= 4`), and exact `3`-fold sumset coverage `|B + B + B| / N` (cross-checking `100%` of `|B + B|` sums between direct affine EC group law and discrete-log verification table). Compute per-family standardized `Z`-scores across the `42` curves.
- **Direction 2 (`E(F_p)`-Structured `B_AP` $\to \mathbb{F}_p$ Field Sum-Product Explosion):** On all `42` curves and both regimes, project $B_{\mathrm{AP}} = \{[1]G, \dots, [K]G\}$ to $X = x(B_{\mathrm{AP}}) \subset \mathbb{F}_p$. Compute exact `|X + X| / |X|`, `|X + X| / |X_rand + X_rand|`, `E_+(X) / E_{+,rand}`, `|X * X| / |X|`, `|X * X| / |X_rand * X_rand|`, and `E_*(X) / E_{*,rand}` (vs `8`-draw random $\mathbb{F}_p$ subsets `X_rand`), plus aggregated `Z`-scores across all `42` curves.

### 3.3 Panel 3: End-to-End Live ECDLP Benchmarks (`21` Curves, `3` per `b in {12..18}`)
- **Blind Targets:** One deterministic scalar-blind target $Q = [k^*]G$ per curve (`21` curves x `6` solvers = `126` live E2E ECDLP solves).
- **Solvers Benchmarked:**
  1. **Matched Cold `<-1>`-Rho (`W = 16`):** Canonical negation-map walk (`y <= (p-1)/2`) with `W = 16` precomputed adding steps, deterministic `2`-cycle escape, Brent cycle detection, and deterministic re-seed on degenerate collision.
  2. **Live `m = 2` Semaev `S_3` / Relation-Harvest Index Calculus** on all `5` factor-base families (`fb_interval`, `fb_ap`, `fb_mult_subgroup`, `fb_quad`, `fb_rand`) at `K ~ ceil(N^{1/3})`:
     - Build exact pairwise-sum table `P_i \pm P_j` (`i <= j`, counted in `group_ops` and `fmul`),
     - Harvest random linear combinations $R = [a]G + [b]Q$ until the `2`-core has excess `>= 4` (`r_core >= c_core + 4`), verifying **100%** of harvested relations via exact Semaev $S_3(x(P_i), x(P_j), x(R)) \equiv 0 \pmod p$ and exact EC sum,
     - Run exact **`2`-core pruning** followed by exact **sparse Wiedemann `mod N`** (implicit sparse matvecs `M_sub D M_sub^T` + Berlekamp–Massey $\bmod N$) to recover `k_rec`,
     - Verify `[k_rec]G == Q` on `100%` of solves.
- **Metrics:** Exact relation yield (`relations / trials`), `group_ops`, `fmul` (EC field muls + `S_3` checks + Wiedemann `mod N` muls), wall-clock `ns`, and OLS log-log scaling slope `alpha` vs `log2(N)` across `12b..18b`.

### 3.4 Panel 4: Zero-Dependency Core Lean 4 Formalization
- File: `lean/AdditiveCombBsgSumProduct.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `>= 80` constructive `0-sorry` theorems, `0 axiom`, `0 native_decide`, standard core axioms only, `lake build < 15 s`).

---

## 4. Invalidating & Censoring Conditions
- Any positive-control deviation from exact closed-form `|B_AP + B_AP| = 2K - 1`, `E(B_AP) = (2K^3 + K)/3`, `|H * H| = |H|`, or `E_*(H) = |H|^3` invalidates Panel 1.
- Any discrepancy between direct EC group-law sumset `|B + B|` and discrete-log cross-check invalidates Panel 2.
- Any unverified `S_3(x_1, x_2, x_R) mod p != 0` harvested relation or any E2E solve failing `[k_rec]G == Q` invalidates Panel 3.
- Any `sorry`, custom `axiom`, `native_decide`, or theorem count `< 80` invalidates Panel 4.
