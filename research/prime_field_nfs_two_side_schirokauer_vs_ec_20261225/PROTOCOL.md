# Protocol: `L_p[1/3]` Two-Side Quadratic Number Field Sieve (`NFS`) with Exact Schirokauer Maps for `F_p^*` DLP vs Prime-Field `E(F_p)` Lift & Homomorphism Obstruction (`PRIME-NFS-TWO-SIDE-SCHIROKAUER-VS-EC-LIFT-20261225`)

- **Study ID:** `PRIME-NFS-TWO-SIDE-SCHIROKAUER-VS-EC-LIFT-20261225`
- **Expspec ID:** `EXP-PNFS-001`
- **Wave:** `78A`
- **Branch:** `research/prime-nfs-two-side-schirokauer-vs-ec-20261225`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, count, or finding is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

---

## 1. Research Questions

In multiplicative prime-field discrete logarithm ($\mathbb{F}_p^*$ DLP), the two-side Number Field Sieve (`NFS`, Gordon 1993; Schirokauer 1993; Joux–Lercier 2003) achieves subexponential $L_p[1/3]$ complexity via three interlocking algebraic pillars (`[pcc:unverified]`):

1. **Base-$m$ Polynomial Selection & Simultaneous Norm Shrinkage:** Choosing a monic polynomial $f(x) \in \mathbb{Z}[x]$ of degree $d$ with $f(m) \equiv 0 \pmod p$ and coefficients $|c_i| = O(p^{1/d})$ shrinks BOTH the rational norm $|a - b m|$ and the algebraic norm $|N(a - b\alpha)|$ to $O(p^{1/d})$ (exact $2\times$ bit-length shrinkage for $d = 2$ `[pcc:unverified]`).
2. **Exact Two-Side Ring Homomorphism $\phi : \mathbb{Z}[\alpha] \to \mathbb{F}_p$:** The evaluation map $\phi(a - b\alpha) = a - b m \bmod p$ preserves BOTH addition and multiplication, converting every two-side $B$-smooth coprime pair $(a, b)$ into an exact linear relation among virtual logarithms mod $\ell$ (`[pcc:unverified]`).
3. **Additive Schirokauer Maps mod $\ell$:** In $(\mathbb{Z}/\ell^2\mathbb{Z})[x]/(f(x))$, $\lambda(u) = (u^{\varepsilon} - 1)/\ell \bmod \ell$ ($\varepsilon = \ell - 1$ if $f$ splits mod $\ell$, $\varepsilon = \ell^2 - 1$ if inert) is an exact additive homomorphism $\lambda(u v) \equiv \lambda(u) + \lambda(v) \pmod \ell$ that kills the fundamental unit and class-group obstructions (`[pcc:unverified]`).

We audit whether ANY of these three mechanisms transfers to ordinary prime-order elliptic curves $E(\mathbb{F}_p)$ (`[pcc:unverified]`):

- **Q1 (Live Positive Control A — Exact Two-Side Quadratic `NFS` for `F_p^*` DLP, `16b..30b`):** Does a genuine, zero-dependency Rust degree-$2$ `NFS` with base-$m$ real-quadratic polynomial selection ($f(m) = p$, $\Delta_f > 0$ fundamental), two-side line sieving, exact $(\mathbb{Z}/\ell^2\mathbb{Z})[\alpha]$ Schirokauer map $\lambda_1$, sparse Markowitz linear algebra mod $\ell$, and rational-reconstruction individual-log descent recover `100%` of `F_p^*` discrete logarithms across `16b..30b` safe primes ($p = 2\ell + 1$) with sub-rho OLS scaling $\hat{\alpha}_{\text{NFS}} < 0.35 \ll 0.50 = \hat{\alpha}_\rho$, beating matched `F_p^*` `W = 16` Pollard $\rho$ in BOTH total operations and wall-clock time at the upper bit-sizes (`26b..30b`) (`[pcc:unverified]`)?
- **Q2 (Core Cold Prime-Field `E(F_p)` Audit — Rational-Reconstruction Norm Shrinkage vs Zero Group Homomorphism, `12b..20b`, `32` Prime-Order Curves):**
  1. Across `48,000` cold $E(\mathbb{F}_p)$ points (`32` prime-order curves $\times$ `1,500` points), does Euclidean rational reconstruction $x(P) \equiv a/b \pmod p$ achieve the exact same $\sim 0.50 \log_2 p$ norm shrinkage and $\sim 1.00\times$ Dickman simultaneous $B$-smoothness rate as $\mathbb{F}_p^*$ while yielding **`0.0%` (`0 / 48,000`)** valid group relations and `~1.00x` null $S_3$ `2`-split target enrichment (`max |Z| < 2.5`) (`[pcc:unverified]`)?
  2. Does exact $\gcd(N, p) = 1$ ($\operatorname{Hom}(E(\mathbb{F}_p), \mathbb{F}_p^+) = \{0\}$) hold on `32/32` (`100%`) ordinary prime-order curves (contrasted with `100%` exact Schirokauer additivity in `F_p^*` and `100%` Smart $p$-adic $\pmod{p^2}$ additivity on `8` anomalous `#E(F_p) = p` controls), and does matched cold `E(F_p)` `m = 2` `S_3` index calculus scale at $\hat{\alpha} \ge 0.65$ and lose `100%` to cold `E(F_p)` `W = 16` `<-1>`-negation Pollard $\rho$ ($\hat{\alpha} \approx 0.50$) (`[pcc:unverified]`)?
- **Q3 (Machine-Checked Formalization — Core Lean 4 `v4.34.1`):** Can we prove the exact two-side quadratic NFS ring homomorphism (`Z[alpha] -> Z/pZ`), exact quadratic norm multiplicativity `N(u * v) = N(u) * N(v)`, exact 1D and 2D Schirokauer-map additivity and unit-norm trace identity mod $\ell^2$, prime-order `Hom(Z/NZ, Z/pZ) = {0}` for distinct primes $N \ne p$, rational-reconstruction non-homomorphism witness on $E(\mathbb{F}_p)$, and the `m = 2` prime-field $\Omega(N^{2/3})$ vs $O(\sqrt{N})$ separation in zero-dependency core Lean 4 (`v4.34.1`, `>= 80` theorems, `0 sorry`, standard axioms only, `< 15 s` build) (`[pcc:unverified]`)?

---

## 2. Panel 1: Live Positive Control A — Exact Two-Side Quadratic `NFS` (`d = 2`) for `F_p^*` DLP (`16b..30b`)

### 2.1 Prime & Instance Selection (`32` Cold Single-Target Instances)
Across `8` bit-sizes $b \in \{16, 18, 20, 22, 24, 26, 28, 30\}$, deterministically select `4` safe primes $p = 2\ell + 1$ per bit-size (`32` primes total, `1` cold target per prime = `32` cold instances `[pcc:unverified]`):
- Both $p$ and $\ell = (p - 1)/2$ are odd primes.
- Generator $g \in \mathbb{F}_p^*$ is the smallest quadratic residue $> 1$ of exact order $\ell$ ($g^\ell \equiv 1 \pmod p$, $g \not\equiv 1 \pmod p$).
- Secret exponent $k^* \in [2, \ell - 2]$ is drawn from `SEEDS.json`; target is $h = g^{k^*} \bmod p$. All solvers are strictly scalar-blind (receiving only `(p, ell, g, h)`).

### 2.2 Exact Degree-$2$ Base-$m$ Real-Quadratic Polynomial Selection
For each prime $p$:
- Choose $m = \lceil \sqrt{p} \rceil + \delta$ ($\delta \ge 0$, smallest shift) with $c_1 \in \{0, 1\}$, $c_0 = p - m^2 - c_1 m < 0$, so that:
  1. $f(x) = x^2 + c_1 x + c_0$ satisfies $f(m) = p \equiv 0 \pmod p$ identically,
  2. $\Delta_f = c_1^2 - 4 c_0 > 0$ is a **fundamental discriminant** ($\mathcal{O}_K = \mathbb{Z}[\alpha]$ is the exact maximal order of the real quadratic field $K = \mathbb{Q}(\alpha)$, unit rank $r_1 + r_2 - 1 = 1$, zero conductor/singular primes, zero projective primes),
  3. $\ell \nmid \Delta_f$ ($\ell$ is unramified in $\mathcal{O}_K$).
- Record exact norm shrinkage ratios $\log_2(|a - b m|) / \log_2(p)$ and $\log_2(|a^2 + c_1 a b + c_0 b^2|) / \log_2(p)$ across all collected relations (`[pcc:unverified]`).

### 2.3 Two-Side Sieving, Exact Schirokauer Map, & Linear Algebra
- **Rational factor base:** primes $r \le B_R(b)$.
- **Algebraic factor base:** degree-1 prime ideals $\mathfrak{q} = (q, r_q)$ with $q \le B_A(b)$ and $f(r_q) \equiv 0 \pmod q$ (exact quadratic roots mod $q$ via Tonelli–Shanks / brute force for small $q$).
- **Two-side line sieve:** For $b_{\text{sieve}} = 1, 2, \dots$ and $a \in [-A, A]$, add $\log_2 r$ along $a \equiv b_{\text{sieve}} m \pmod r$ on the rational sieve and $\log_2 q$ along $a \equiv b_{\text{sieve}} r_q \pmod q$ on the algebraic sieve; for candidates passing both thresholds with $\gcd(|a|, b_{\text{sieve}}) = 1$, run exact trial division on both $|a - b_{\text{sieve}} m|$ and $|a^2 + c_1 a b_{\text{sieve}} + c_0 b_{\text{sieve}}^2|$.
- **Exact Schirokauer Map:** Compute $\varepsilon = \ell - 1$ if $\left(\frac{\Delta_f}{\ell}\right) = +1$ else $\ell^2 - 1$. In $(\mathbb{Z}/\ell^2\mathbb{Z})[x]/(f(x))$ using exact `u128` arithmetic, compute $(a - b\alpha)^\varepsilon = 1 + \ell(\lambda_0 + \lambda_1 \alpha) \pmod{\ell^2}$ and include the canonical real-quadratic Schirokauer column $\lambda_1(a - b\alpha) \in \mathbb{Z}/\ell\mathbb{Z}$.
  - **Additivity Control:** On every prime, test `64` random coprime pairs $(u, v) \in \mathbb{Z}[\alpha]^2$ (`2,048` pairs total) verifying $\lambda_0(u v) \equiv \lambda_0(u) + \lambda_0(v) \pmod \ell$ and $\lambda_1(u v) \equiv \lambda_1(u) + \lambda_1(v) \pmod \ell$ (`100.0%` exact `[pcc:unverified]`).
  - **Unit-Ablation Control:** Verify on the `16b..22b` primes that omitting the Schirokauer column fails to recover $k^*$ due to the real-quadratic fundamental unit $\eta_1$, whereas including $\lambda_1$ achieves `100.0%` recovery (`[pcc:unverified]`).
- **Sparse Markowitz Elimination & Rational-Reconstruction Descent:** Solve the sparse $(F_R + F_A + 1)$-column system mod $\ell$ for the virtual logs $x_r = \log_\ell(r)$, then express $h \cdot g^e \equiv u/v \pmod p$ via Euclidean rational reconstruction ($|u|, |v| \le \sqrt{p}$) until both $|u|$ and $|v|$ are $B_R$-smooth, recovering $k_{\text{rec}} \bmod \ell$ and checking $g^{k_{\text{rec}}} \equiv h \pmod p$.

### 2.4 Matched `F_p^*` Baselines (Exact Same `32` Instances)
1. **Matched `F_p^*` `W = 16` Pollard $\rho$ (`fp_rho_w16`):** Teske $W = 16$-multiplier walk in $\langle g \rangle \subset \mathbb{F}_p^*$ with Brent cycle detection, counting every modular multiplication and wall time (`[pcc:unverified]`).
2. **Single-Side `F_p^*` Index Calculus (`fp_single_ic`):** Classic $L_p[1/2]$ single-side smoothness of $g^e \bmod p \in [1, p-1]$ (no $2\times$ base-$m$ norm shrinkage) over rational primes $\le B_1(b)$, sparse elimination mod $\ell$, and single-side smoothing of $h \cdot g^e \bmod p$ (`[pcc:unverified]`).

Count EVERY operation (sieve hits, trial divisions, Schirokauer exponentiations, linear-algebra field ops, descent steps) and wall time for all three solvers, and fit OLS $\log_2(\text{ops}) = \hat{\beta} + \hat{\alpha} \cdot \log_2(\ell)$ across `16b..30b` (`[pcc:unverified]`).

---

## 3. Panel 2: Core Cold Prime-Field `E(F_p)` Audit (`12b..20b`, `32` Prime-Order Curves + `8` Anomalous Controls)

### 3.1 Prime-Order `E(F_p)` Corpus (`32` Curves, `12b..20b`)
Deterministic selection from `SEEDS.json` of `32` ordinary strictly prime-order elliptic curves ($y^2 = x^3 + A x + B$ over $\mathbb{F}_p$, exact prime order $N = \#E(\mathbb{F}_p) \ne p$, cofactor $h = 1$, $\gcd(N, p) = 1$):
- `23` generic curves ($j \notin \{0, 1728\}$) + `9` ordinary CM $j = 0$ curves across $b \in \{12, 13, 14, 15, 16, 17, 18, 19, 20\}$ (`4` curves each at `12, 14, 16, 18, 20b`; `3` curves each at `13, 15, 17, 19b` `[pcc:unverified]`).

### 3.2 Audit 2A: Rational-Reconstruction Norm Shrinkage vs Zero Group Homomorphism (`48,000` Cold Points)
For each of the `32` curves, sample `1,500` random cold points $P_i = [k_i]G$ (`48,000` points total):
- Run exact Euclidean rational reconstruction on $x(P_i) \bmod p$ to obtain coprime $(a_i, b_i)$ with $a_i \equiv b_i x(P_i) \pmod p$ and $|a_i|, |b_i| \le \lfloor \sqrt{p} \rfloor$.
- Compute homogenized curve norm $N_E(a_i, b_i) = |a_i^3 + A a_i b_i^2 + B b_i^3|$ (with balanced $A, B \in (-p/2, p/2]$).
- Measure:
  1. Exact mean bit-length compression $\log_2(|a_i|)/\log_2(p)$ and $\log_2(|b_i|)/\log_2(p)$ (`~0.44..0.50`, matching $d = 2$ NFS `[pcc:unverified]`).
  2. Simultaneous $B(b)$-smoothness rate of $(|a_i|, |b_i|)$ on $E(\mathbb{F}_p)$ vs `48,000` matched random $\mathbb{F}_p^*$ residues (expected ratio `~1.00x`, Binomial $|Z| < 2.5$ `[pcc:unverified]`).
  3. **Homomorphism relation yield:** `100.0%` valid linear relations in `F_p^*` NFS & rational reconstruction vs `0.0%` (`0 / 48,000`) valid group relations on `E(F_p)` (`[pcc:unverified]`).
  4. **Smooth-$(|a|, |b|)$ Target Prefiltering vs `S_3` `2`-Split Enrichment:** For each curve, define the coordinate-interval factor base $\mathcal{F} = \{Q \in E(\mathbb{F}_p) : x(Q) < X_{\max}\}$ of size $F = \lfloor 0.65 \sqrt{N} \rfloor$ and test whether each sampled point $P_i$ admits a `2`-split $P_i = Q_1 + Q_2$ ($Q_1, Q_2 \in \mathcal{F}$). Compare `2`-split hit rate on targets with $B$-smooth $(|a_i|, |b_i|)$ vs non-smooth targets: compute pooled enrichment ratio and two-proportion $Z$-score per curve and globally (`[pcc:unverified]`).

### 3.3 Audit 2B: Schirokauer-Analogue Obstruction (`Hom(E(F_p), F_p^+) = {0}`) vs Anomalous Smart `p`-Adic Control
- Verify `32/32` (`100.0%`) ordinary prime-order curves satisfy $\gcd(N, p) = 1$, and confirm that projective $\pmod{p^2}$ lifting $[p]\tilde{P}$ fails to land in the formal-group kernel (`0 / 3,200` points enter the $\pmod p$ kernel `[pcc:unverified]`).
- **Positive Control B (Anomalous `#E(F_p) = p` Smart `p`-Adic Lift):** Construct `8` anomalous prime-field curves ($N = \#E(\mathbb{F}_p) = p$, $12b..16b$). Verify `100.0%` exact additivity $\psi_{\text{Smart}}(P + Q) \equiv \psi_{\text{Smart}}(P) + \psi_{\text{Smart}}(Q) \pmod p$ across `512` random pairs and `16/16` (`100.0%`) 1-query exact ECDLP recoveries `[k_rec]G == Q` via $\pmod{p^2}$ Hensel lifting (`[pcc:unverified]`).

### 3.4 Audit 2C: Head-to-Head Cold `E(F_p)` `W = 16` `<-1>`-Rho vs `E(F_p)` `m = 2` `S_3` Index Calculus (`64` Cold Instances)
Across all `32` prime-order curves (`2` cold targets per curve = `64` instances, `12b..20b`, `100%` verified `[k_rec]G == Q` `[pcc:unverified]`):
1. **Cold `E(F_p)` `W = 16` `<-1>`-Negation Pollard $\rho$ (`ec_rho_w16_neg`):** Canonical $y$-negation Teske $W = 16$ walk with Brent cycle detection (`[pcc:unverified]`).
2. **Cold `E(F_p)` `m = 2` `S_3` Index Calculus (`ec_s3_m2_ic`):** Optimal $F = \lceil 1.35 N^{1/3} \rceil$ factor base, $\binom{F}{2}$ pairwise sum index (`O(N^{2/3})`), random-walk relation collection `[u]G + [v]Q = Q_i + Q_j` (`O(N^{2/3})`), and sparse Markowitz elimination mod $N$ (`O(N^{2/3})`), counting every group op and field op (`[pcc:unverified]`).
Compare OLS log-log scaling exponents directly head-to-head against Panel 1's live `F_p^*` two-side `NFS` and `F_p^*` Pollard $\rho$ (`[pcc:unverified]`).

---

## 4. Panel 3: Zero-Dependency Core Lean 4 (`v4.34.1`) Formalization

File: `lean/NfsTwoSideSchirokauerObstruction.lean`, toolchain `leanprover/lean4:v4.34.1`, zero external dependencies, `>= 80` constructive `0-sorry` theorems, no `axiom`, no `native_decide`, standard axioms only (`< 15 s` build `[pcc:unverified]`):
1. Exact two-side quadratic NFS ring `QuadRing c1 c0` and ring-homomorphism theorem `evalPhi m (u * v) ≡ evalPhi m u * evalPhi m v (mod p)` when `p ∣ f(m)`.
2. Exact quadratic norm multiplicativity `quadNorm (u * v) = quadNorm u * quadNorm v`, monic coprime non-divisibility, and degree-1 prime ideal congruence.
3. Exact 1D (`Z/ell^2 Z`) and 2D (`(Z/ell^2 Z)[alpha]`) Schirokauer-map additivity, $\ell$-th power kernel, and exact unit-norm trace identity `2*u.a ≡ c1*u.b (mod ell)`.
4. Prime-order homomorphism triviality `Hom(Z/NZ, Z/pZ) = {0}` and `Hom(Z/pZ, Z/NZ) = {0}` for distinct primes $N \ne p$, contrasted with the anomalous $N = p$ identity homomorphism.
5. Rational-reconstruction multiplicative transfer in $\mathbb{F}_p^*$ vs homogenized Weierstrass congruence and concrete non-homomorphism witness on prime-order $E(\mathbb{F}_p)$.
6. Exact AM-GM cubic lower bound `4 * (F^2 + T)^3 >= 27 * N^2` certifying the prime-field `m = 2` `Omega(N^{2/3})` vs `O(sqrt(N))` Pollard $\rho$ separation.

---

## 5. Invalidating & Censoring Conditions
- Any Panel 1 `F_p^*` solver failing $g^{k_{\text{rec}}} \equiv h \pmod p$ on any of the `32` instances, or any Schirokauer additivity mismatch, invalidates Panel 1.
- Any rational-reconstruction congruence failure, anomalous control failure, or `E(F_p)` E2E verification failure (`[k_rec]G != Q`) invalidates Panel 2.
- Any `sorry`, custom `axiom`, `native_decide`, `< 80` theorems, or build failure invalidates Panel 3.
- Any step exceeding wall timeout is recorded censored and not silently dropped.
