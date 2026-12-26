# Protocol: Low-Density `CJLOSS` (`1991`) Lattice Knapsack Attacks & Restricted-Basis Group-MITM vs Cold Prime-Order `E(F_p)` ECDLP (`PRIME-CJLOSS-KNAPSACK-LATTICE-DENSITY-VS-EC-20261225`)

- **Study ID:** `PRIME-CJLOSS-KNAPSACK-LATTICE-DENSITY-VS-EC-20261225`
- **Expspec ID:** `EXP-CJLOSS-001`
- **Branch:** `research/prime-cjloss-knapsack-lattice-vs-ec-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical number, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 80` constructive `0-sorry` theorems), public synthetic knapsack instances and synthetic prime-order curves only.

## 1. Research Questions

The Coster–Joux–LaMacchia–Odlyzko–Schnorr–Stern (`CJLOSS`, 1991) centered `LLL` lattice attack solves almost all low-density subset-sum (knapsack) instances of density $d = n / \log_2(\max_i a_i) < 0.9408$ in polynomial time, decisively beating exponential $O(2^{n/2})$ Meet-in-the-Middle (`MITM`). Similarly, when an elliptic-curve secret scalar $k = \sum_{i=1}^n \varepsilon_i a_i \bmod N$ ($\varepsilon_i \in \{0,1\}$) is restricted to a known sub-$\log_2(N)$ basis ($n < \log_2 N$), Group-MITM recovers $k$ in $O(2^{n/2}) \ll O(\sqrt{N})$. We audit rigorously why **neither** mechanism breaks cold prime-order $E(\mathbb{F}_p)$ ECDLP:

- **Q1 (Positive Control A — Live `CJLOSS` Centered `LLL` Density Cliff & `MITM` Crossover):** Does our zero-dependency Rust `CJLOSS` (`1991`) centered `2*eps_i - 1 in {-1, +1}` `LLL` (`delta = 0.99`) solver achieve `95%..100%` exact recovery for low densities `d <= 0.65` across `416` integer ($\mathbb{Z}$) and modular ($\mathbb{Z}/N\mathbb{Z}$) subset-sum instances (`n in {12, 16, 20, 24}`, `d in [0.35, 1.25]`), beat exact $O(2^{n/2})$ integer `MITM` cleanly at `n = 20..28` (`d = 0.50`), and exhibit the theoretical `CJLOSS` density phase-transition cliff across `d in [0.85, 0.9408]` collapsing toward `0%` once `d >= 1.00` `[pcc:unverified]`?
- **Q2 (Positive Control B — Restricted-Basis Group-MITM on Planted Sub-`log_2(N)` `E(F_p)` Keys):** When $Q = \sum_{i=1}^n \varepsilon_i P_i$ is planted in a known basis $P_i = [a_i]G$ with $n \in \{8, 10, 12, 14\} < b \in \{18, 20, 22, 24\}$ (`16` prime-order curves), does live Gray-code Group-MITM recover `16/16` (`100%`) verified `[k_rec]G == Q` keys in $O(2^{n/2}) \ll O(\sqrt{N})$, beating cold `W = 16` `<-1>`-negation Pollard $\rho$ by `>= 5x..100x` `[pcc:unverified]`?
- **Q3 (Core Cold Prime-Field `E(F_p)` Double Wall — `32` Curves `12b..20b`):**
  - **Wall 1 (Coordinate Non-Additivity):** Across `240` planted low-density subset-sum keys (`d in {0.35, 0.50, 0.65}` on `16b..20b` prime-order curves, where modular `CJLOSS` on `(a_i, k) mod N` achieves `~100%` recovery), does running the exact same `CJLOSS` lattice on observable coordinates `(x(P_1), ..., x(P_n), x(Q)) mod p` collapse to `0/240` (`0.0%`) EC recoveries while the `x`-additivity residual $x(\sum \varepsilon_i P_i) - \sum \varepsilon_i x(P_i) \bmod p$ across `32` curves (`2,560` samples) is indistinguishable from uniform (`max |Z| < 2.0`) vs `100%` exact zero residual in additive $(\mathbb{Z}/p\mathbb{Z}, +)$ `[pcc:unverified]`?
  - **Wall 2 (Information-Theoretic Density Floor `d >= 1.00` & `2^{n/2} = sqrt(N)` Floor):** Across `24` cold prime-order curves (`12b..18b`, `100%` verified `[k_rec]G == Q`), does full binary coverage $2^n \ge N$ force $d = n / \log_2 N \ge 1.00 > 0.9408$ on `24/24` curves, causing `cold_binary_basis_mitm` to scale at $\alpha \approx 0.50$ with $\Theta(\sqrt{N})$ RAM (dominated in memory by $O(1)$-RAM `rho_neg_w16`, $\alpha \approx 0.50$) and `x_coord_cjloss_probe` to recover `0/24`, while planted `planted_restricted_basis_mitm` ($n = \lfloor b/2 \rfloor$) scales at $\alpha \approx 0.25 \ll 0.50$ `[pcc:unverified]`?
- **Q4 (Machine-Checked Core Lean 4 Formalization):** Can we formalize and prove `>= 80` constructive `0-sorry` theorems in zero-dependency core Lean 4 (`v4.34.1`, standard axioms only, `< 15 s` build) certifying the exact `CJLOSS` centered-lattice norm reduction ($\sum (2\varepsilon_i - 1)^2 = n$ and $2\sum \varepsilon_i a_i - \sum a_i = \sum (2\varepsilon_i - 1)a_i$), the Pigeonhole information-theoretic density floor ($2^n \ge N \implies d \ge 1 > 0.9408$), the AM-GM Group-MITM $\Omega(\sqrt{N})$ lower bound ($(2^{n_1} + 2^{n_2})^2 \ge 4N$), and the $E(\mathbb{F}_p)$ $x$-coordinate non-additivity obstruction `[pcc:unverified]`?

## 2. Panel 1: Positive Control A — Exact Zero-Dep `CJLOSS` (`1991`) Centered `LLL` Across `d in [0.35, 1.25]`

### 2.1 Exact `CJLOSS` (`1991`) Centered Lattice Construction & `LLL` Engine
- Given weights $a_1, \dots, a_n$ and target $S = \sum_{i=1}^n \varepsilon_i a_i$ (over $\mathbb{Z}$ or $\bmod N$), set penalty weight $C = \lceil \sqrt{n} \rceil + 1$ so $4 C^2 > n + 1$.
- **Over $\mathbb{Z}$ (`(n+1) x (n+2)` exact integer basis in `i128`):**
  - Row $i \in \{1, \dots, n\}$: $(0, \dots, 2, \dots, 0,\; 0,\; 2 C a_i)$ with $2$ in column $i$.
  - Row $n+1$: $(1, 1, \dots, 1,\; 1,\; 2 C S)$.
  - Planted target vector $v = \sum_{i=1}^n \varepsilon_i b_i - b_{n+1} = (z_1, \dots, z_n, -1, 0)$ where $z_i = 2\varepsilon_i - 1 \in \{-1, +1\}$ and $\|v\|^2 = n + 1$.
- **Over $\mathbb{Z}/N\mathbb{Z}$ (`(n+2) x (n+2)` full-rank exact integer basis):**
  - Same $n+1$ rows plus row $n+2$: $(0, \dots, 0,\; 0,\; 2 C N)$ ($\det = 2^{n+1} C N > 0$).
  - If $\sum \varepsilon_i a_i = S + q N$, then $v = \sum \varepsilon_i b_i - b_{n+1} - q b_{n+2} = (z_1, \dots, z_n, -1, 0)$ with $\|v\|^2 = n + 1$.
- **LLL Engine:** Exact `i128` integer basis updates paired with zero-dep `106`-bit double-double (`DD`) Gram–Schmidt orthogonalization (`delta = 0.99`, Lovász condition + full size reduction), followed by scanning every reduced basis row $w$ with $w_{\text{last}} = 0$, $w_n \in \{-1, +1\}$, and $w_i \in \{-1, +1\}$ for all $i < n$, decoding $\hat{\varepsilon}_i = (1 - w_n w_i) / 2 \in \{0, 1\}$.
- Every decoded vector is checked both for exact secret match ($\hat{\varepsilon} = \varepsilon^*$) and valid subset-sum identity ($\sum \hat{\varepsilon}_i a_i = S$ or $\equiv S \pmod N$).

### 2.2 Density Sweep Grid (`416` Instances) & `CJLOSS` vs `MITM` Crossover
- **Over $\mathbb{Z}$ (`320` instances):** $n \in \{12, 16, 20, 24\} \times d \in \{0.35, 0.50, 0.65, 0.75, 0.85, 0.94, 1.05, 1.25\} \times 10$ instances/cell, sampling $a_i \in [1, \lfloor 2^{n/d} \rfloor]$ uniformly with $\max_i a_i$ anchored in the top half of $[1, 2^{n/d}]$ so realized density matches target $d$.
- **Modular $\mathbb{Z}/N\mathbb{Z}$ (`96` instances):** $n \in \{12, 16, 20, 24\} \times d \in \{0.35, 0.50, 0.65, 0.85, 1.05, 1.25\} \times 4$ instances/cell with prime modulus $N \approx 2^{n/d}$ and $a_i \in [1, N-1]$.
- **`CJLOSS` vs `MITM` Scaling Control (`20` instances):** At $d = 0.50$ across $n \in \{12, 16, 20, 24, 28\}$ (`4` instances/dim), compare exact `CJLOSS` LLL against exact $O(2^{n/2})$ Gray-code integer `MITM` in exact operation counts and wall time.

## 3. Panel 2: Positive Control B — Restricted-Basis Group-MITM on Planted Sub-`log_2(N)` `E(F_p)` Keys

- **`16` Synthetic Prime-Order Curves (`b in {18, 20, 22, 24}`):**
  Paired with restricted basis dimensions $n \in \{8, 10, 12, 14\}$ strictly smaller than $b$ (`b - n >= 8` on all `16` pairs: `4` at `18b`, `4` at `20b`, `4` at `22b`, `4` at `24b`).
- On each curve: sample $n$ basis scalars $a_i \in [1, N-1]$, publish $P_i = [a_i]G$, sample nonzero $\varepsilon^* \in \{0, 1\}^n$, set $k^* = \sum \varepsilon^*_i a_i \bmod N$ and $Q = [k^*]G$.
- Compare two live verified solvers (both MUST verify `[k_rec]G == Q`):
  1. **`restricted_basis_mitm`:** Splits $n = \lfloor n/2 \rfloor + \lceil n/2 \rceil$, enumerates left/right subset sums via Gray-code incremental affine EC add/sub (`1` EC op per subset), matches in hash table, recovers $\hat{\varepsilon}$ and $k_{\text{rec}} = \sum \hat{\varepsilon}_i a_i \bmod N$.
  2. **`rho_neg_w16` (cold baseline):** Canonical `<-1>`-negation-map Pollard $\rho$ (`W = 16` adding walk, `O(1)` RAM) attacking `(E, G, Q)` without access to $\{P_i\}$.
- Shared cost model: exact `ec_ops`, `fmul`, `finv`, `ops30 = fmul + 30 * finv`, `wall_ms`, `peak_bytes`.

## 4. Panel 3: Core Cold Prime-Field `E(F_p)` Double-Wall Audit (`32` Curves, `12b..20b`)

### 4.1 Curve Corpus (`32` Prime-Order Curves)
Deterministically sampled from `SEEDS.json` (`4` curves each at `b in {12, 14, 15, 16, 17, 18, 19, 20}`). Every curve is short-Weierstrass $y^2 = x^3 + Ax + B_c$ over prime $\mathbb{F}_p$ with non-singular discriminant, $j(E) \notin \{0, 1728\}$, non-anomalous ($N \ne p$), and exact verified prime order $N = \#E(\mathbb{F}_p)$.

### 4.2 Wall 1 — Coordinate-Only `x(P)` `CJLOSS` Collapse & Additive Residual Uniformity
- **Matched `CJLOSS` Comparison (`240` instances across `20` curves `16b..20b`):** `4` instances per `(curve, d)` for $d \in \{0.35, 0.50, 0.65\}$ (`80` instances per density), with $n = \text{round}(d \cdot b) \in [6, 13]$, $a_i \in [1, N-1]$, $P_i = [a_i]G$, $k^* = \sum \varepsilon^*_i a_i \bmod N$, $Q = [k^*]G$.
  - Run modular `CJLOSS` on `(a_i, k*) mod N` (integer-scalar control) vs exact same modular `CJLOSS` on observable abscissas `(x(P_1), ..., x(P_n), x(Q)) mod p` (recording both true EC recovery $\sum \hat{\varepsilon}_i P_i = Q$ and spurious modular $x$-sum matches).
- **Additive Residual Uniformity (`2,560` samples across all `32` curves `12b..20b`):**
  - Compute $r = (x(\sum \varepsilon_i P_i) - \sum \varepsilon_i x(P_i)) \bmod p$ and normalized $u = r / p \in [0, 1)$.
  - Evaluate mean $Z$-score, variance $Z$-score, and `10`-bin uniformity $Z$-scores (`max |Z|`), contrasted against the additive group $(\mathbb{Z}/p\mathbb{Z}, +)$ where $r \equiv 0 \pmod p$ on `100%` of samples.

### 4.3 Wall 2 — Cold Density Floor (`d >= 1.00`) & Live End-to-End Benchmarks (`24` Curves, `12b..18b`)
On the `24` curves of bit-length `12b..18b` (`4` curves each at `12, 14, 15, 16, 17, 18`):
- Record exact binary-basis coverage dimension $n_{\text{full}} = \lceil \log_2 N \rceil$ and realized density $d_{\text{cold}} = n_{\text{full}} / \log_2 N \ge 1.00 > 0.9408$.
- Run `4` live solvers on every curve (all verified solvers MUST pass `[k_rec]G == Q`):
  1. **`rho_neg_w16`:** Cold `W = 16` `<-1>`-negation Pollard $\rho$ on `4` deterministic cold targets/curve (`96` total verified solves, `O(1)` RAM).
  2. **`cold_binary_basis_mitm`:** Full binary basis $P_i = [2^i]G$ ($i = 0, \dots, n_{\text{full}}-1$), exact Gray-code Group-MITM (`24/24` verified solves, $\Theta(\sqrt{N})$ RAM).
  3. **`x_coord_cjloss_probe`:** Observable-coordinate modular `CJLOSS` on `(x([2^i]G), x(Q_cold)) mod p` (`24` curves).
  4. **`planted_restricted_basis_mitm`:** Live positive control on a planted key with $n_{\text{half}} = \lfloor b/2 \rfloor$ (`24/24` verified solves, $\alpha \approx 0.25$).
- Fit OLS log-log scaling slopes $\hat{\alpha}$ (`ops30`, `ec_ops`, `wall_ms`) with `95%` confidence intervals (`t_{0.975, df=22} = 2.0739`).

## 5. Panel 4: Zero-Dependency Core Lean 4 Formalization (`lean/CjlossKnapsackLatticeVsEc.lean`)

- Toolchain: `leanprover/lean4:v4.34.1`, zero external dependencies, `lake build < 15 s`, `>= 80` constructive theorems, `0 sorry`, standard axioms only.
- Proves:
  1. Exact `CJLOSS` centered-lattice norm reduction (`(2*eps - 1)^2 = 1`, `sqNormInt (centerVec eps) = n`, `2 * subsetSum eps a - listSum a = dotInt (centerVec eps) a`, penalty separation, and sign-invariant decoder correctness),
  2. Exact information-theoretic density floor (`2^n >= N` via constructive finite Pigeonhole Principle on `allBitVecs n`, proving `d >= 1.00 > 0.9408`, incomplete sub-`log_2 N` bases, binary basis optimality, and collision existence when `2^n > N`),
  3. Exact Group-MITM $\Omega(\sqrt{N})$ lower bound via AM-GM (`(2^{n_1} + 2^{n_2})^2 >= 4 * 2^n >= 4 N`), strict imbalance penalty, MITM split bijection, and restricted-basis sub-$\sqrt{N}$ speedup,
  4. Exact `E(F_p)` coordinate non-additivity obstruction vs homomorphic additive maps, plus the combined Double-Wall theorem.

## 6. Invalidating & Censoring Conditions
- Any `CJLOSS` decoded witness that fails $\sum \hat{\varepsilon}_i a_i = S$ (or $\bmod N$) invalidates the lattice engine.
- Any `MITM` or `rho_neg_w16` solve failing `[k_rec]G == Q` invalidates Panels 2 or 3.
- Any `sorry`, custom `axiom`, or `native_decide` invalidates Panel 4.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
