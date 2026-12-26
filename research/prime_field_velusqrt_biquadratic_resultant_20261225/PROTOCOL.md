# Protocol: Prime-Field `E(F_p)` `VeluSqrt` (`O(sqrt(ell))`) Biquadratic Resultant Evaluation vs Cold Factor-Base Decomposition & Hypothetical `O(sqrt(|B|))`-Oracle `Omega(N^{2/3})` Barrier (`PRIME-VELUSQRT-BIQUADRATIC-RESULTANT-20261225`)

- **Study ID:** `PRIME-VELUSQRT-BIQUADRATIC-RESULTANT-20261225`
- **Expspec ID:** `EXP-PVBR-001`
- **Branch:** `research/prime-velusqrt-biquadratic-resultant-20261225`
- **Base Commit:** `56c04064b5`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical number, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 55` constructive theorems, `0 sorry`, standard axioms only), synthetic public curves only.

## 1. Research Questions

`VeluSqrt` (Bernstein–De Feo–Leroux–Smith, ANTS 2020) evaluates a degree-$\ell$ elliptic-curve isogeny in $\tilde{O}(\sqrt{\ell})$ operations via baby-step/giant-step biquadratic resultants $\mathrm{Res}(h_J, E_I)$ powered by the exact $S_3$ sum-product identity. We test rigorously whether `VeluSqrt`'s biquadratic resultant machinery can accelerate prime-field $E(\mathbb{F}_p)$ ECDLP relation collection or scalar inversion below $\Omega(\sqrt{N})$:

- **Q1 (Positive Control — Live `VeluSqrt` vs Classical Vélu Isogeny Evaluation):** Across all `7` odd prime degrees $\ell \in \{13, 29, 53, 101, 197, 389, 769\}$ on explicit NTT-friendly Montgomery curves $E_A / \mathbb{F}_p$ ($p$ `24..28b`, $2^{14} \mid (p-1)$) with certified rational $\ell$-torsion $T \in E_A(\mathbb{F}_p)[\ell]$, does our zero-dependency Rust `VeluSqrt` engine achieve `100.0%` (`1,400/1,400`) exact point-for-point equality $x(\phi_\ell^{\text{VeluSqrt}}(P)) = x(\phi_\ell^{\text{Classic}}(P))$, codomain $E_{A'}(\mathbb{F}_p)$ membership, and genuine sub-linear `fmul` scaling (`OLS alpha ~ 0.50..0.60` vs `~1.00` for Classical Vélu), beating Classical Vélu cleanly at $\ell \in \{197, 389, 769\}$ `[pcc:unverified]`?
- **Q2 (Structured vs Cold `x`-Interval Factor-Base Biquadratic Compression & Cold ECDLP Benchmark):** Across `24` NTT-friendly prime-order short-Weierstrass curves $E_{a,b}(\mathbb{F}_p)$ (`12..18b`), does a known-scalar arithmetic-progression base $B_{\text{AP}} = \{[1]G, \dots, [L]G\}$ admit exact $O(\sqrt{L}\log^2 L)$ biquadratic resultant membership testing (`100.0%`, `480/480` parity) ONLY because its scalars already form a known interval, whereas a size-matched cold $x$-interval factor base $B_x = \{P \in E(\mathbb{F}_p) : x(P) < X_{\max}\}$ exhibits Sidon-like trivial additive energy, near-zero `I +_E J` compression (greedy cover cost $\Theta(|B_x|)$), and polynomial resultant BSGS $\gcd(h_I, h_J)$ scales at $O(\sqrt{N}\log^2 N)$ strictly slower than hash-table BSGS and $W = 16$ Pollard $\rho$ across `64/64` verified cold solves (`12..18b`) `[pcc:unverified]`?
- **Q3 (Hypothetical `O(sqrt(|B|))`-Oracle Ceiling Audit):** Calibrated against live `12..18b` empirical $m = 2, 3$ hit rates, does even a hypothetical FREE $O(\sqrt{|B|})$-per-target `VeluSqrt` oracle for cold $B_x$ still hit an unavoidable $\Omega(N^{4/5})$ total-work wall with sparse quadratic linear algebra ($|B|^2$) and $\Omega(N^{2/3})$ even with hypothetical linear-time linear algebra ($|B|$) — strictly worse than $\Omega(\sqrt{N})$ Pollard $\rho$ at every cryptographic scale up to $N = 2^{256}$ `[pcc:unverified]`?
- **Q4 (Machine-Checked Constructive Proof in Lean 4):** Can we formalize and prove constructively in zero-dependency core Lean 4 (`v4.34.1`, `>= 55` theorems, `0 sorry`, standard axioms only): (i) the exact Montgomery and short-Weierstrass biquadratic $S_3$ sum-product identities and reciprocal symmetry, (ii) the `VeluSqrt` $I \pm J$ baby-step/giant-step grid coverage and disjointness theorems, (iii) zero-spillover and additive-energy compression lower bounds, and (iv) the exact integer-power $\Omega(N^{2/3})$, $\Omega(N^{4/5})$, and $\Omega(N^{4/7})$ oracle lower bounds proving even a hypothetical `VeluSqrt` $m = 2$ speedup cannot beat $\Omega(\sqrt{N})$ `[pcc:unverified]`?

## 2. Panel 1: Positive Control — Live `VeluSqrt` vs Classical Vélu (`ell in {13, 29, 53, 101, 197, 389, 769}`)

### 2.1 Curve & Torsion Construction (`7` Montgomery Curves, `24..28b`)
For each $\ell \in \{13, 29, 53, 101, 197, 389, 769\}$ and corresponding target bit-length in `[24, 25, 26, 26, 27, 28, 28]` from `SEEDS.json`:
- Deterministically sample an NTT-friendly prime $p = c \cdot 2^{14} + 1$ of exact target bit-length.
- Find a generic Montgomery curve $E_A: y^2 = x^3 + A x^2 + x$ ($A \ge 3$, $A^2 \ne 4 \pmod p$, $j \notin \{0, 1728\}$) whose exact group order $N_E = \#E_A(\mathbb{F}_p)$ (computed via Hasse-interval BSGS and verified) satisfies $\ell \mid N_E$.
- Extract a certified rational $\ell$-torsion generator $T \in E_A(\mathbb{F}_p)[\ell]$ with $T \ne \mathcal{O}$ and $[\ell]T = \mathcal{O}$.
- Sample `200` distinct evaluation points $P \in E_A(\mathbb{F}_p) \setminus (\langle T \rangle \cup \{(0,0)\})$ per degree (`1,400` points total).

### 2.2 Evaluated Isogeny Algorithms
On identical `(E_A, T, P)` inputs, run BOTH:
1. **`velu_classic` (`O(ell)`):** Walks $[1]T, [2]T, \dots, [(\ell-1)/2]T$ via projective Montgomery differential addition (`xADD` / `xDBL`), accumulates the Costello–Hisil ratio $\alpha \cdot (\prod_s (\alpha x_s - 1) / \prod_s (\alpha - x_s))^2$, and records exact `fmul`, `finv`, `ops30 = fmul + 30 * finv`, and wall time.
2. **`velu_sqrt` (`O(sqrt(ell) log^2 ell)`):** Uses the exact BDLS odd-index partition $J = \{1, 3, \dots, 2b-1\}$ ($|J| = b$), $I = \{2b(2i+1) : 0 \le i < b'\}$ ($|I| = b'$), $K = \{4bb'+1, \dots, \ell-2\}$ ($|K| < 2b$), computes only the $O(\sqrt{\ell})$ kernel points $\{x([i]T)\}_{i \in I}$, $\{x([j]T)\}_{j \in J}$, $\{x([k]T)\}_{k \in K}$ via differential addition, forms the exact Montgomery biquadratic quadratics $E_{0,i} + E_{1,i} Z + E_{2,i} Z^2$ (with $E_{0,i} = (\alpha x_i - 1)^2$, $E_{1,i} = -2((\alpha x_i + 1)(\alpha + x_i) + 2 A \alpha x_i)$, $E_{2,i} = (\alpha - x_i)^2$), builds $E_I(Z) = \prod_{i \in I}(E_{0,i} + E_{1,i} Z + E_{2,i} Z^2)$ via a balanced product tree (Karatsuba / native radix-2 NTT), obtains $\widetilde{E}_I(Z)$ by exact coefficient reversal, evaluates both $E_I$ and $\widetilde{E}_I$ on $h_J(Z) = \prod_{j \in J}(Z - x_j)$ via subproduct-tree fast multipoint evaluation (resultant evaluation), multiplies the $|K|$ leftover factors, and outputs $x(\phi_\ell(P))$.

### 2.3 Verification & Metrics
- Exact point-for-point equality `x(VeluSqrt(P)) == x(VeluClassic(P))` across `1,400/1,400` points (`100.0%`).
- Codomain curve verification: every image abscissa $x'$ lies on the Costello–Hisil codomain Montgomery curve $E_{A'}(\mathbb{F}_p)$ ($x'^3 + A' x'^2 + x'$ is a square in $\mathbb{F}_p$), plus homomorphism checks $x(\phi_\ell(P + Q)) = x(\phi_\ell(P) \pm \phi_\ell(Q))$.
- OLS log-log scaling slopes of `fmul` and `ops30` vs $\ell$ for both `velu_sqrt` and `velu_classic`, and exact speedup ratios at $\ell \in \{197, 389, 769\}$.

## 3. Panel 2: Structured vs Cold `x`-Interval Factor-Base Compression & Cold ECDLP (`24` Curves, `12..18b`)

### 3.1 Prime-Order Curve Corpus (`24` Curves)
Deterministically sample `24` NTT-friendly prime-order short-Weierstrass curves $E_{a,b}: y^2 = x^3 + a x + b$ over $\mathbb{F}_p$ across bit-lengths `12..18b` (`2^{10} | (p-1)`, strictly prime order $N = \#E_{a,b}(\mathbb{F}_p)$, $j \notin \{0, 1728\}$, `100%` NTT-vs-schoolbook parity verified on every curve).
On each curve, fix size-matched factor bases of cardinality $m = |B_{\text{AP}}| = |B_x| = b^2$ (with $b = 6, 7, 8, 9, 11, 13, 16$ for `12..18b`, so $m \in \{36, 49, 64, 81, 121, 169, 256\}$):
- **Structured base $B_{\text{AP}} = \{[1]G, [2]G, \dots, [m]G\}$** (known-scalar arithmetic progression).
- **Cold $x$-interval base $B_x = \{P \in E(\mathbb{F}_p) : x(P) < X_{\max}, \text{ canonical sign}\}$** (first $m$ distinct curve abscissas).

### 3.2 Panel 2A: Structured $B_{\text{AP}}$ Positive Control (`480` Queries)
- Decompose $B_{\text{AP}} = I_{\text{AP}} +_E J_{\text{AP}}$ with $|I_{\text{AP}}| + |J_{\text{AP}}| = 2\sqrt{m}$ (compression ratio $2/\sqrt{m}$).
- Evaluate membership $Q \in \pm B_{\text{AP}} \pm B_{\text{AP}}$ on `20` queries/curve (`10` planted hits + `10` cold non-hits; `480` total) using BOTH exhaustive pairwise check and $O(\sqrt{m}\log^2 m)$ short-Weierstrass biquadratic $S_3$ resultant evaluation $\mathrm{Res}(h_{J}, E_{Q, I}) = 0$.
- Verify `100.0%` (`480/480`) exact parity and note that $B_{\text{AP}} + B_{\text{AP}}$ has scalar diameter $2m$, already trivially solved by $O(\sqrt{m})$ Pollard Kangaroo.

### 3.3 Panel 2B: Cold $B_x$ Additive-Compression Audit (`24` Curves)
For both $B_{\text{AP}}$ and $B_x$ on every curve, measure:
1. Exact maximum shift overlap $M = \max_{\Delta \ne \mathcal{O}} |B \cap (B + \Delta)|$ and normalized overlap $M / |B|$ (and signed $\pm B$ overlap).
2. Exact additive energy $E(B) = \sum_\Delta r_{B - B}(\Delta)^2$ and Sidon energy ratio $E(B) / (2 m^2 - m)$ ($\approx 1.0$ for Sidon-like sets vs $\approx m/3$ for $B_{\text{AP}}$).
3. Exact zero-spillover theoretical generator lower bound $(2/M)|B|$ (from Theorem 4.1) and empirical greedy additive-rectangle cover cost $\text{cover\_cost}(B) / |B|$ (comparing `VeluSqrt` compression savings $1 - \text{cover\_cost}/|B|$ for $B_x$ vs $B_{\text{AP}}$).

### 3.4 Panel 2C: Cold ECDLP Benchmark (`64/64` Verified Solves, `12..18b`)
Across `16` curves spanning `12..18b` $\times$ `4` independent cold targets/curve (`64` instances), run and verify `[k_rec]G == Q` for:
1. **`poly_resultant_bsgs`:** Builds $h_I(X) = \prod_{j=0}^{B-1}(X - x([j]G))$ and $h_J(X) = \prod_{i=0}^{M-1}(X - x(Q - [i B]G))$ ($B = M = \lceil \sqrt{N} \rceil$) via native NTT subproduct trees and computes $\gcd(h_I, h_J)$ via fast polynomial GCD / Half-GCD to recover $k_{\text{rec}}$.
2. **`hash_bsgs`:** Matched $B = M = \lceil \sqrt{N} \rceil$ with hash-table lookup.
3. **`pollard_rho_w16`:** $W = 16$ r-adding walk with Brent cycle detection and $O(1)$ working memory (`< 2 KiB`).
Fit OLS log-log scaling slopes on `ops30`, `fmul`, and `wall_ms` with `95%` confidence intervals.

## 4. Panel 3: Hypothetical `O(sqrt(|B|))`-Oracle Ceiling Audit (`m = 2, 3`, `N = 2^{16}..2^{256}`)

1. **Live Calibration (`12..18b`):** Measure empirical $m = 2$ and $m = 3$ decomposition hit rates for cold $B_x$ across `2,000` random targets/curve (`48,000` trials total) and verify agreement with $|B_x|^m / (m! \, N)$.
2. **Asymptotic & Discrete Oracle Audit (`2^{16}..2^{256}`):** Even granting a FREE $O(\sqrt{|B|})$ per-target oracle ($C_{\text{attempt}} = \sqrt{|B|}$, zero polylog overhead):
   - $m = 2$, quadratic sparse LA ($W_{\text{LA}} = |B|^2$): $\min_{|B|} \max(2N/\sqrt{|B|}, |B|^2) = (2N)^{4/5} = \Omega(N^{0.80})$.
   - $m = 2$, hypothetical linear-time LA ($W_{\text{LA}} = |B|$): $\min_{|B|} \max(2N/\sqrt{|B|}, |B|) = (2N)^{2/3} = \Omega(N^{0.6667})$.
   - $m = 3$ via looped $m = 2$ oracle ($C_{\text{attempt}} = |B|^{3/2}$): reduces identically to $6N/\sqrt{|B|}$ ($\Omega(N^{4/5})$ and $\Omega(N^{2/3})$).
   - $m = 3$ via magical $O(\sqrt{|B|})$ trivariate oracle with quadratic sparse LA ($|B|^2$): $\min_{|B|} \max(6N/|B|^{3/2}, |B|^2) = (6N)^{4/7} = \Omega(N^{0.5714}) \gg \Omega(N^{0.50})$.

## 5. Panel 4: Zero-Dependency Core Lean 4 Formalization

- File: `lean/VeluSqrtBiquadraticResultant.lean` (`leanprover/lean4:v4.34.1`, zero external deps, `lake build < 15 s`, `>= 55` constructive theorems, `0 sorry`, standard axioms only).
- Formalizes: exact Montgomery and short-Weierstrass biquadratic $S_3$ sum-product identities & reciprocal symmetry; `VeluSqrt` $I \pm J$ grid coverage/disjointness; subproduct-tree resultant vanishing and denominator cancellation; zero-spillover and Sidon additive-energy compression lower bounds; exact integer-power $\Omega(N^{2/3})$, $\Omega(N^{4/5})$, and $\Omega(N^{4/7})$ hypothetical-oracle lower bounds and concrete $2^{256}$ cryptographic separations vs Pollard $\rho$.

## 6. Invalidation & Censoring Conditions
- Any Panel 1 `VeluSqrt` vs `VeluClassic` mismatch, codomain failure, or homomorphism failure invalidates Panel 1.
- Any NTT vs schoolbook discrepancy, Panel 2A parity failure, or Panel 2C `[k_rec]G != Q` failure invalidates Panel 2.
- Any `sorry`, custom axiom, or `native_decide` invalidates Panel 4.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
