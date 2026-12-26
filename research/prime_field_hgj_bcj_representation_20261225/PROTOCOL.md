# Protocol: Howgrave-Graham-Joux (HGJ) & Becker-Coron-Joux (BCJ) Representation Technique on Prime-Order `E(F_p)` vs Homomorphic Controls (`PRIME-HGJ-BCJ-REPRESENTATION-20261225`)

- **Study ID:** `PRIME-HGJ-BCJ-REPRESENTATION-20261225`
- **Expspec ID:** `EXP-PHGJ-001`
- **Branch:** `research/prime-hgj-bcj-representation-20261225`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

## 1. Research Questions

In integer Subset-Sum over $\mathbb{Z}/2^b\mathbb{Z}$, the Howgrave-Graham-Joux (`HGJ`, Eurocrypt 2010, $O(2^{0.337 b})$) and Becker-Coron-Joux (`BCJ`, Eurocrypt 2011, $O(2^{0.291 b})$) representation techniques beat the $O(2^{0.500 b})$ meet-in-the-middle (MITM) barrier by decomposing a target sum $T = s_1 + s_2$ into $R = 2^{cb}$ redundant representations and projecting intermediate lists onto a quotient modulus $M \approx R$ (`[pcc:unverified]`). We test whether representation splitting ($k = k_1 + k_2$ with `{0, 1}` HGJ or `{-1, 0, +1}` BCJ signed-digit splits of $Q = [k]P$) can beat $O(\sqrt{N})$ Pollard $\rho$ on prime-order $E(\mathbb{F}_p)$:

- **Q1 (Positive Control 1 — `Z / 2^b Z` Subset-Sum):** Does a genuine, 100%-verified, zero-dependency Rust implementation of `HGJ` (`{0, 1}`) and `BCJ` (`{-1, 0, +1}`) representation splitting over $\mathbb{Z}/2^b\mathbb{Z}$ ($b \in \{16, 20, 24, 28\}$) empirically beat plain $O(2^{0.500 b})$ MITM with OLS scaling exponent strictly `< 0.42` (`[pcc:unverified]`)?
- **Q2 (Positive Control 2 vs Prime-Order `E(F_p)` Cancellation & E2E Pricing):**
  1. When an elliptic curve has a smooth cofactor $M \mid \#E(\mathbb{F}_p)$ ($M \in \{16, 32, 64, 128\}$), does the canonical quotient homomorphism $\phi(X) = [N_0]X$ preserve `100.0%` exact conditional complement survival $\Pr[\phi(Q - [k_1]P) = \phi(Q) - c \mid \phi([k_1]P) = c] = 1.0$ (`[pcc:unverified]`)?
  2. On `24` strictly prime-order curves $E(\mathbb{F}_p)$ (`14..22b`, $\gcd(M, N) = 1$), do `4` non-homomorphic coordinate filters (`mod_M_x`, `interval_x`, `hash_prefix_x`, `legendre_sign_bucket`) at $R \in \{4, 8, 16, 32, 64\}$ exhibit exact $1/R$ random-independence complement survival (proving $R \cdot (1/R) = 1$ representation cancellation), and do E2E non-homomorphic HGJ/BCJ solvers fail to beat $O(\sqrt{N})$ BSGS/MITM and matched $W = 16$ cycle-free Pollard $\rho$ (`[pcc:unverified]`)?
- **Q3 (Machine-Checked Algebraic Obstruction):** Can we formalize exact homomorphic projection compatibility, smooth-cofactor and $\mathbb{Z}/2^b\mathbb{Z}$ quotient homomorphisms, prime-order simple-group homomorphism triviality (every homomorphism $\phi : \mathbb{Z}/N\mathbb{Z} \to H$ with $1 \le |H| < N$ is identically constant), and the exact representation-cancellation / AM-GM $\Omega(\sqrt{N})$ lower bound in zero-dependency core Lean 4 (`v4.34.1`, `0 sorry`, `>= 35` theorems) (`[pcc:unverified]`)?

## 2. Panel 1: Positive Control 1 — Live `HGJ` & `BCJ` Representation Solver on `Z / 2^b Z` (`b in {16, 20, 24, 28}`)

### 2.1 Instance Generation (`64` Density-1 Instances)
For each bit-length $b \in \{16, 20, 24, 28\}$, generate `16` deterministic density-1 Subset-Sum instances from `SEEDS.json`:
- Uniform weights $a_0, \dots, a_{b-1} \in \mathbb{Z}/2^b\mathbb{Z}$.
- Planted secret $x^* \in \{0, 1\}^b$ of exact Hamming weight $b/2$.
- Target $T = \sum_{i=0}^{b-1} x^*_i a_i \pmod{2^b}$.
- Every solver is strictly scalar-blind (receives only `(a, T, b)`) and every returned vector $x$ is checked to satisfy $x \in \{0, 1\}^b$, $\sum_i x_i = b/2$, and $\sum_i x_i a_i \equiv T \pmod{2^b}$ (`[pcc:unverified]`).

### 2.2 Solvers Compared
1. **Plain MITM (`mitm`, $O(2^{0.500 b})$):** Split coordinates into halves of size $b/2$. Enumerate all $2^{b/2}$ left subsets into a hash table, then probe right subsets for $T - s_R \pmod{2^b}$ with total weight $b/2$. Count every left insertion and right probe.
2. **Multi-Level `HGJ` (`hgj_01`, `{0, 1}` representations):**
   - Decompose target weight $b/2$ as $x = x^{(1)} + x^{(2)}$ with disjoint $x^{(1)}, x^{(2)} \in \{0, 1\}^b$ of weight $b/4$ (`R_2 = C(b/2, b/4)` representations), projected modulo $2^{m_2}$ ($2^{m_2} \approx R_2$).
   - Build filtered level-2 lists $L_1, L_2$ via a level-1 representation merge $x^{(1)} = y^{(1)} + y^{(2)}$ of weight $b/8$ projected modulo $2^{m_1}$ ($2^{m_1} \approx R_1 = C(b/4, b/8)$), constructed from small base lists on coordinate halves.
   - Outer loop retries independent deterministic coordinate permutations $\pi$ and projection targets $c_1, c_2$ (capped at `max_outer_trials = 512`) until a valid solution is found (`[pcc:unverified]`). Count EVERY base enumeration, hash-table insertion, merge probe, and final check across ALL outer trials.
3. **Multi-Level `BCJ` (`bcj_signed`, `{-1, 0, +1}` signed-digit representations):**
   - Extend the top-level split $x = x^{(1)} + x^{(2)}$ to signed digits $x^{(1)}, x^{(2)} \in \{-1, 0, +1\}^b$ with canceling $(+1, -1)$ / $(-1, +1)$ overlap pairs on the zero positions of $x$, multiplying the representation count $R_{\text{BCJ}} > R_{\text{HGJ}}$ and permitting a strictly larger intermediate projection modulus $2^{m_{\text{BCJ}}} > 2^{m_{\text{HGJ}}}$.
   - Count every list build, merge probe, and candidate check across all outer trials (capped at `512`).
4. **Statistical Analysis:** Compute mean and median total operations and wall time per bit-length $b \in \{16, 20, 24, 28\}$, OLS log-log scaling exponent $\hat{\alpha}$ with `95%` confidence interval for each solver, and operation ratio `MITM / HGJ` and `MITM / BCJ` at `b = 24, 28` (`[pcc:unverified]`).

## 3. Panel 2: Smooth-Cofactor Homomorphic Positive Control vs Prime-Order `E(F_p)` Representation-Cancellation Audit & E2E Solves (`14..22b`)

### 3.1 Smooth-Cofactor Positive Control (`M | #E(F_p)`, `M in {16, 32, 64, 128}`)
- Construct `8` public synthetic elliptic curves (`2` curves per cofactor $M \in \{16, 32, 64, 128\}$) with $\#E(\mathbb{F}_p) = M \cdot N_0$ where $N_0$ is a `14`-bit prime and $P \in E(\mathbb{F}_p)$ has exact full order $M \cdot N_0$.
- Define the exact quotient homomorphism $\phi(X) = [N_0]X \in \langle [N_0]P \rangle \cong \mathbb{Z}/M\mathbb{Z}$.
- Across `4` targets per curve and `512` representations per target (`2048` representations per curve) for both `{0, 1}` HGJ and `{-1, 0, +1}` BCJ splits of $k = k_1 + k_2$:
  - Measure exact conditional complement survival $\Pr[\phi(Q - [k_1]P) = \phi(Q) - \phi([k_1]P)]$.
  - Measure exact filtered list reduction ratio $|L| / |L_{\phi=c}| \approx M$.

### 3.2 Prime-Order `E(F_p)` Corpus (`24` Curves, `14..22b`)
- Deterministic selection from `SEEDS.json` of `24` strictly prime-order curves (`#E(F_p) = N` prime, cofactor `h = 1`, $\gcd(M, N) = 1$):
  - `15` generic curves ($j \notin \{0, 1728\}$): `2` each at `14..19b`, `1` each at `20, 21, 22b`.
  - `9` ordinary CM `j = 0` curves ($y^2 = x^3 + B$, $p \equiv 1 \pmod 3$): `1` each at `14..22b`.

### 3.3 Representation-Cancellation Audit (`4` Non-Homomorphic Filters $\times$ `5` Factors $R$)
On every prime-order curve, test both `{0, 1}` weight-$\lfloor b/2 \rfloor$ HGJ splits and `{-1, 0, +1}` BCJ signed-digit splits of $Q = [k]P$ (`2048` distinct representations per curve and representation family) under `4` deterministic non-homomorphic filters $f : E(\mathbb{F}_p) \to \{0, \dots, R-1\}$ across $R \in \{4, 8, 16, 32, 64\}$:
1. `mod_M_x`: $x(P) \bmod R$.
2. `interval_x`: $\lfloor R \cdot x(P) / p \rfloor$.
3. `hash_prefix_x`: $\text{splitmix64}(x(P)) \bmod R$.
4. `legendre_sign_bucket`: $4 \cdot \lfloor (R/4) \cdot x(P) / p \rfloor + 2 \cdot \mathbb{1}[\chi_2(x(P)) = 1] + \mathbb{1}[y(P) > (p-1)/2]$.

For every `(curve, rep_family, filter, R)`:
- Evaluate exact complement survival $\Pr[f(Q - [k_1]P) = (f(Q) - f([k_1]P)) \bmod R]$ (exact average over $c$ of $\Pr[f(Q - [k_1]P) = t(c) \mid f([k_1]P) = c]$) AND exact fixed-bucket $c = 0$ conditional survival.
- Compute Binomial Z-scores against the random-independence null $p_0 = 1/R$, pooled across all `24` curves per `(filter, R)`, pooled per filter across $R$, and per curve across filters, verifying $R \cdot \hat{p} \approx 1.00$ (`R * (1/R) = 1` exact representation cancellation).

### 3.4 Matched E2E Prime-Order ECDLP Solves (`24` Curves $\times$ `4` Targets = `96` Instances, `14..22b`)
On all `96` scalar-blind targets (checked `[k_rec]P == Q` `[pcc:unverified]`), run and compare:
1. **Plain `2^{b/2}` BSGS/MITM (`bsgs_mitm`):** $m = \lceil \sqrt{N} \rceil$ baby steps + giant-step probes.
2. **Non-Homomorphic HGJ Filtered Merge (`hgj_nonhom_fixed_r`, $R = 8$):** Representation lists of size $L = \lceil \sqrt{R \cdot N} \rceil$ partitioned via `mod_M_x` into $R$ buckets, probing filtered bucket pairs $(c, t)$ until `[k_rec]P == Q` is recovered; record both full group ops (list construction + merge checks) and idealized filtered-merge ops, plus peak memory entries.
3. **Non-Homomorphic BCJ Signed-Digit Filtered Merge (`bcj_nonhom_grow_r`, $R(b) \in \{4, 8, 16\}$ growing with $b$):** Signed-digit `{-1, 0, +1}` representation lists with growing filter modulus $R(b) = 2^{\lfloor (b - 10)/4 \rfloor + 2}$ (`4` for `14..17b`, `8` for `18..21b`, `16` for `22b`), probing filtered pairs until `[k_rec]P == Q` is checked (`[pcc:unverified]`).
4. **Matched `W = 16` Cycle-Free Pollard $\rho$ (`pollard_rho_w16`):** Teske $W = 16$-adding walk with Brent cycle detection and deterministic restart on degenerate collisions (`max_restarts = 16`).

Fit OLS $\log_2(\text{ops}) = \hat{\beta} + \hat{\alpha} \cdot \log_2(N)$ across `14..22b` with `95%` CIs, reporting `ops30` ($= 2^{\hat{\beta} + 30 \hat{\alpha}}$), `S = ops / sqrt(N)`, peak memory, and wall time.

## 4. Panel 3: Zero-Dependency Core Lean 4 Formalization

File: `lean/HgjBcjRepresentationObstruction.lean`, toolchain `leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, standard axioms only (`[pcc:unverified]`). Formalize `>= 35` theorems covering (`[pcc:unverified]`):
- Abstract group laws and exact homomorphic projection compatibility (`phi(a + b) = phi(q) -> (phi(a) = c <-> phi(b) = phi(q) - c)`),
- Exact modular quotient homomorphisms for $\mathbb{Z}/2^b\mathbb{Z}$ ($2^m \mid 2^b$) and smooth-cofactor curves ($M \mid M N_0$),
- Bézout coprime triviality and pigeonhole proof of **prime-order simple-group homomorphism triviality**: for prime $N$ and any group $H$ with $1 \le |H| < N$, every homomorphism $\phi : \mathbb{Z}/N\mathbb{Z} \to H$ is identically zero,
- Exact representation-cancellation identities ($R \cdot (1/R) = 1$, $R \cdot (1/R)^2 = 1/R$) and AM-GM $\Omega(\sqrt{N})$ lower bound (`(|L_1| + |L_2|)^2 >= 4 * N`).

## 5. Invalidating & Censoring Conditions
- Any Panel 1 solver returning an unverified Subset-Sum vector or failing to solve `100%` of `64` instances invalidates Panel 1.
- Any smooth-cofactor positive control curve exhibiting conditional survival `< 1.0000` invalidates the homomorphic control.
- Any E2E ECDLP solver failing `[k_rec]P == Q` on any of the `96` instances invalidates Panel 2 pricing.
- Any `sorry`, custom `axiom`, `native_decide`, or build failure invalidates Panel 3.
- Any step exceeding wall timeout is recorded censored and not silently dropped.
