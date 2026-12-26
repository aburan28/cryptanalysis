# Protocol: Prime-Field `E(F_p)` Additive Combinatorics — Exact Gowers `U^2` & `U^3` Uniformity Norms, Elliptic Doubling `|B +_E B|`, Additive Energy `E_E(B)` & Sum-Product Expansion Barrier (`PRIME-ADDITIVE-COMBINATORICS-GOWERS-SUMPROD-20261225`)

- **Study ID:** `PRIME-ADDITIVE-COMBINATORICS-GOWERS-SUMPROD-20261225`
- **Expspec ID:** `EXP-PAGS-001`
- **Branch:** `research/prime-additive-combinatorics-gowers-sumprod-20261225`
- **Base Commit:** `548d30322e`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, Z-score, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only), synthetic prime-order curves and synthetic finite-field / cyclic-group controls only.

## 1. Scientific Mission & Research Questions

Prior Fourier and linear-bias probes on prime-order elliptic curves $E(\mathbb{F}_p)$ measure degree-1 characters (the Gowers $U^2$ norm, equivalently $\ell^4$ spectral concentration of the DFT $\hat{f}$). However, a set or coordinate indicator can be **completely invisible to $U^2$ / linear DFT** while still harboring strong **quadratic-phase / step-2 nilsequence structure** detected by the **Gowers $U^3$ uniformity norm**. Independently, Balog–Szemerédi–Gowers (BSG) and Freiman theory link low doubling $|B +_E B| / |B|$ and elevated additive energy $E_E(B) = \sum_R r_{B+B}(R)^2$ directly to relation-collection compression in index calculus.

We test whether prime-order elliptic-curve factor bases $B \subset E(\mathbb{F}_p)$ defined by maximally structured low-doubling $\mathbb{F}_p$ coordinate sets—(1) $x$-intervals $S_{\text{int}}$, (2) arithmetic progressions $S_{\text{ap}}$, and (3) multiplicative subgroups/cosets $S_{\text{mul}} \subset \mathbb{F}_p^*$—exhibit ANY linear ($U^2$) bias, ANY higher-order quadratic-phase / step-2 nilsequence ($U^3$) bias, ANY Freiman elliptic doubling compression $|B +_E B| / E_{\text{birthday}} < 1$, or ANY excess elliptic additive energy $E_E(B)$ above matched negation-symmetric random subsets:

- **Q1 (Positive Controls — Instrument Calibration & `U^2`-Blind / `U^3`-Detected Quadratic Phase):**
  - *Control 1A (Freiman Interval in $\mathbb{Z}/N\mathbb{Z}$):* Does $A = [0, L-1] \subset \mathbb{Z}/N\mathbb{Z}$ ($L = \lfloor N/4 \rfloor$, `8` primes `8..11b`) reproduce exact doubling $|A + A| / |A| = (2L - 1)/L \approx 2.00$, exact additive energy $E_+(A)/|A|^3 = (2L^3 + L)/(3L^3) \approx 2/3$, and massive $U^2$ AND $U^3$ excess (`>> 10 sigma`) above matched random nulls `[pcc:unverified]`?
  - *Control 1B (`U^2`-Blind, `U^3`-Detected Quadratic-Phase Nilsequence):* Across `16` prime moduli $N$ (`8..11b`), does $S_{\text{quad}} = \{ k \in \mathbb{Z}/N\mathbb{Z} : (a k^2 + b k) \bmod N < \lfloor N/2 \rfloor \}$ remain **invisible to linear $U^2$** ($\|f_{\text{quad}}\|_{U^2}/\text{null} \approx 1.00$, pooled $|Z_{U^2}| < 2.0$) while **exploding in exact Gowers $U^3$** ($\|f_{\text{quad}}\|_{U^3}^8 / \text{null} \gg 4\times..35\times$, individual and pooled $Z_{U^3} \gg 50$) `[pcc:unverified]`?
  - *Control 1C ($\mathbb{F}_p^*$ Multiplicative Smooth-Factor-Base Control):* Across `15` primes $p$ (`12..16b`), does $B = \{1, \dots, L\} \subset \mathbb{F}_p^*$ ($L = \lfloor 0.5\sqrt{p} \rfloor$) exhibit tiny $\mathbb{F}_p$-additive doubling ($K_+ = (2L-1)/L \approx 2.00$ vs $\gg 20$ for random subsets), Erdős multiplication-table compression $|B \cdot B| < |R \cdot R|$, and massive $\mathcal{P}_L$-smoothness yield (`> 20%`, $\gg 20\times$ above random $m = 2$ pair density) `[pcc:unverified]`?
- **Q2 (Exact Gowers $U^2$ & $U^3$ Uniformity Audit on Prime-Order `E(F_p)`, `24` Curves `8..11b`):**
  - Computing exact $O(N \log N)$ Bluestein chirp-Z DFT for $\|f\|_{U^2}$ and exact full-sum $\|f\|_{U^3}^8 = \frac{1}{N}\sum_{h=0}^{N-1} \|\Delta_h f\|_{U^2}^4$ (exploiting exact $h \leftrightarrow N-h$ parity, unit-tested against naive full $h = 0 \dots N-1$ sums) across `24` prime-order curves $E(\mathbb{F}_p)$ (`8..11b`) for all `4` signals ($S_{\text{int}}$, $S_{\text{ap}}$, $S_{\text{mul}}$, and centered continuous $g(k) = (x([k]P) - \mu_x)/p$) against `24` matched negation-symmetric (`f(N-k) = f(k)`) random permutation nulls per curve/signal: do ALL `4` signals satisfy $\|f\|_{U^2}/\text{null} \approx 1.00$ AND $\|f\|_{U^3}/\text{null} \approx 1.00$ with `max |pooled Z| < 2.0` `[pcc:unverified]`?
- **Q3 (Exact Elliptic Doubling `|B +_E B|`, Additive Energy `E_E(B)` & Sum-Product Decoupling, `24` Curves `12..16b`):**
  - Across `24` prime-order curves $E(\mathbb{F}_p)$ (`12..16b`) and factor bases $B \subset E(\mathbb{F}_p) \setminus \{\mathcal{O}\}$ of size $|B| \approx 0.5\sqrt{p}$ built from $S_{\text{int}}$, $S_{\text{ap}}$, and $S_{\text{mul}}$: do $S_{\text{int}}$ and $S_{\text{ap}}$ retain tiny $\mathbb{F}_p$-additive doubling ($K_{\mathbb{F}_p} = 2.00$) and $S_{\text{mul}}$ retain exact $\mathbb{F}_p^*$-multiplicative doubling ($K_{\text{mul}} = 1.00$ on full subgroup), while ALL THREE explode under the elliptic group law to maximal birthday/Sidon doubling ($|B +_E B| / E_{\text{birthday}} = 1.000 \pm 0.01$) and null additive energy ($|Z(E_E(B))| < 2.0$ pooled against `20` matched negation-symmetric random subsets per curve/base) `[pcc:unverified]`?
- **Q4 (Constructive Lean 4 Formalization):**
  - Can we formalize and prove constructively in zero-dependency core Lean 4 (`v4.34.1`, `>= 55` theorems, `0 sorry`, standard axioms only): (1) exact finite Cauchy–Schwarz and BSG energy–doubling lower bound $|B|^4 \le |B + B| \cdot E_+(B)$, (2) exact Gowers $U^3$ 3rd discrete-derivative quadratic-phase annihilation $\Delta_{h_1}\Delta_{h_2}\Delta_{h_3}(a k^2 + b k + c) = 0$ and 8-point cube expansion, (3) exact Freiman interval energy identity $3 E_+([0..L-1]) = 2 L^3 + L$ and negation-symmetric trivial energy $3 m^2 - 3 m$, and (4) exact Sidon / near-Sidon expansion lower bound and $m = 2$ relation-density ceiling preserving $\Omega(\sqrt{N})$ `[pcc:unverified]`?

## 2. Exact Mathematical Definitions & Algorithms

### 2.1 Exact Bluestein Chirp-Z DFT and Gowers `U^2` & `U^3` Norms
For $f : \mathbb{Z}/N\mathbb{Z} \to \mathbb{R}$ (centered so $\sum_{k=0}^{N-1} f(k) = 0$):
- Normalized DFT: $\hat{f}(\xi) = \frac{1}{N} \sum_{k=0}^{N-1} f(k) e^{-2\pi i k \xi / N}$, computed exactly via Bluestein's chirp-Z transform on a power-of-2 radix-2 FFT of length $M = 2^{\lceil \log_2(2N-1) \rceil}$ with precomputed chirp and convolution kernel tables (cross-checked to `< 1e-11` relative error against naive $O(N^2)$ DFT in unit tests).
- Exact Gowers $U^2$ norm:
  $$\|f\|_{U^2}^4 = \sum_{\xi=0}^{N-1} |\hat{f}(\xi)|^4, \qquad \|f\|_{U^2} = \bigl(\|f\|_{U^2}^4\bigr)^{1/4}.$$
- Exact Gowers $U^3$ norm: define the multiplicative discrete derivative $\Delta_h f(x) = f(x) \cdot f((x + h) \bmod N)$ for real $f$. Then
  $$\|f\|_{U^3}^8 = \frac{1}{N} \sum_{h=0}^{N-1} \|\Delta_h f\|_{U^2}^4 = \frac{1}{N}\left(\|\Delta_0 f\|_{U^2}^4 + 2 \sum_{h=1}^{(N-1)/2} \|\Delta_h f\|_{U^2}^4\right), \qquad \|f\|_{U^3} = \bigl(\|f\|_{U^3}^8\bigr)^{1/8},$$
  using the exact shift-conjugation symmetry $\|\Delta_{N-h} f\|_{U^2}^4 = \|\Delta_h f\|_{U^2}^4$ for odd prime $N$ (unit-tested against both the full $h = 0 \dots N-1$ loop and the direct $O(N^4)$ 8-point cube definition on small primes!).

### 2.2 Negation-Symmetric Null Discipline
On any prime-order curve $E(\mathbb{F}_p)$ of odd prime order $N$ with generator $P$, elliptic negation satisfies $x([N-k]P) = x([k]P)$ for all $1 \le k \le N-1$. Consequently, every $x$-coordinate function $f(k)$ on $\mathbb{Z}/N\mathbb{Z}$ is automatically even ($f(N - k) = f(k)$), giving a strictly real DFT with kurtosis `3.0` rather than `2.0` for unconstrained random functions. To eliminate this trivial negation artifact:
- In **Panel 2**, every null draw permutes the $(N-1)/2$ antipodal index pairs $\{k, N-k\}$ uniformly at random (keeping $k = 0$ fixed for $\mathcal{O}$), preserving exact support size, exact empirical distribution of $g(k)$, and exact $f(N-k) = f(k)$ negation symmetry.
- In **Panel 3**, every null subset $B_{\text{rand}} \subset E(\mathbb{F}_p) \setminus \{\mathcal{O}\}$ is sampled by choosing $|B|/2$ uniformly random antipodal pairs $\{k, N-k\}$ without replacement, preserving exact size $|B|$ and exact $-B_{\text{rand}} = B_{\text{rand}}$ negation symmetry.

### 2.3 Panel 3 Exact Elliptic Doubling & Additive Energy Metrics
For any negation-symmetric factor base $B \subset E(\mathbb{F}_p) \setminus \{\mathcal{O}\}$ of even size $m = |B|$:
- Exact representation counts $r_{B+B}(R) = |\{(P_1, P_2) \in B \times B : P_1 +_E P_2 = R\}|$ are computed by exact discrete-log indexing in $\mathbb{Z}/N\mathbb{Z}$ (cross-checked against direct affine Weierstrass point addition $P_1 +_E P_2$ on 100% of curves via discrete-log table verification $[k]P$!).
- Exact sumset size $|B +_E B| = |\{R : r_{B+B}(R) > 0\}|$ and exact additive energy $E_E(B) = \sum_R r_{B+B}(R)^2$.
- Exact negation-symmetric Sidon ceiling: $|B +_E B| \le m^2 / 2 + 1$.
- Exact negation-symmetric birthday expectation:
  $$E_{\text{birthday}}(m, N) = 1 + (N - 1)\left(1 - \left(1 - \frac{2}{N - 1}\right)^{m^2 / 4}\right).$$
- Exact negation-symmetric trivial additive energy:
  $$E_{\text{trivial}}(m) = 3 m^2 - 3 m.$$
- Exact collision excess ratio: $(E_E(B) - E_{\text{trivial}}(m)) / (\overline{E}_{\text{null}} - E_{\text{trivial}}(m))$, alongside exact Z-score $Z(E_E(B)) = (E_E(B) - \overline{E}_{\text{null}}) / \hat{\sigma}_{\text{null}}$ and pooled Stouffer Z-score $Z_{\text{pooled}} = \frac{1}{\sqrt{C}} \sum_{c=1}^{C} Z_c$ across all $C = 24$ curves.
- Exact $\mathbb{F}_p$-coordinate structure ratios: $\mathbb{F}_p$-additive doubling $K_{\mathbb{F}_p} = |X(B) +_{\mathbb{F}_p} X(B)| / |X(B)|$ (and $K_{\mathbb{F}_p, \text{set}}$ for the defining $\mathbb{F}_p$ set $S$) and $\mathbb{F}_p^*$-multiplicative doubling $K_{\text{mul}} = |S_{\text{mul}} \cdot_{\mathbb{F}_p^*} S_{\text{mul}}| / |S_{\text{mul}}|$ (`= 1.000` for any subgroup $H \subset \mathbb{F}_p^*$).

## 3. Experimental Panels & Frozen Corpora (`SEEDS.json`)

1. **Panel 1 — Positive Controls:**
   - **1A (`8` primes `8..11b`):** Freiman interval $A = [0, L-1]$ ($L = \lfloor N/4 \rfloor$), `20` random nulls per prime.
   - **1B (`16` primes `8..11b`):** Quadratic-phase set $S_{\text{quad}} = \{k : (a k^2 + b k) \bmod N < \lfloor N/2 \rfloor\}$, `20` random nulls per prime.
   - **1C (`15` primes `12..16b`):** $\mathbb{F}_p^*$ smooth factor base $B = \{1, \dots, L\}$ ($L = \lfloor 0.5\sqrt{p} \rfloor$), prime base $\mathcal{P}_L = \{q \le L\}$, exact $\mathbb{F}_p$ doubling, multiplicative table $|B \cdot B|$ vs `10` random subsets, and exact $L$-smoothness rate over $\mathbb{F}_p^*$ vs random $m = 2$ pair density.
2. **Panel 2 — Exact Gowers `U^2` & `U^3` on `24` Prime-Order `E(F_p)` Curves (`8..11b`):**
   - `6` curves each at `8b, 9b, 10b, 11b` with verified prime order $N = \#E(\mathbb{F}_p)$, $j(E) \notin \{0, 1728\}$, and a nontrivial multiplicative subgroup $H \subset \mathbb{F}_p^*$ of order $d \mid (p-1)$ near $\sqrt{p}$.
   - `4` signals per curve (`S_int`, `S_ap`, `S_mul`, continuous `g(k)`), each compared against `24` matched negation-symmetric random permutations.
3. **Panel 3 — Exact Elliptic Doubling, Additive Energy & Sum-Product Decoupling on `24` Prime-Order `E(F_p)` Curves (`12..16b`):**
   - `24` curves across `12..16b` with verified prime order $N$ and subgroup $H \subset \mathbb{F}_p^*$ of order $d \in [0.35\sqrt{p}, 0.75\sqrt{p}]$.
   - `3` structured coordinate bases (`S_int`, `S_ap`, `S_mul`, each targeting $|B| \approx 0.5\sqrt{p}$), each compared against `20` matched negation-symmetric random subsets of identical size $|B|$.
4. **Panel 4 — Zero-Dependency Core Lean 4 Formalization (`lean/GowersSumProdObstruction.lean`):**
   - `leanprover/lean4:v4.34.1`, `>= 55` constructive theorems, `0 sorry`, standard axioms only, `lake build < 15 s`.

## 4. Invalidating & Censoring Conditions
- Any Bluestein DFT vs naive $O(N^2)$ DFT discrepancy `> 1e-10`, or any halved-$h$ $U^3$ vs full-$h$ / 8-point-cube discrepancy `> 1e-10`, invalidates the Gowers engine.
- Any Control 1A/1B/1C failure (e.g., Control 1B failing to stay `U^2`-blind or failing massive `U^3` detection) invalidates the measurement apparatus.
- Any curve failing primality of $N = \#E(\mathbb{F}_p)$ or `[k]P` discrete-log bijection against affine Weierstrass addition invalidates Panels 2–3.
- Any `sorry`, custom axiom, `native_decide`, or build failure invalidates Panel 4.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
