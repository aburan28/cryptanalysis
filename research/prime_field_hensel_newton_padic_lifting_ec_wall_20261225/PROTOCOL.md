# Preregistered Experimental Protocol: Hensel–Newton $p$-Adic Lifting & Auxiliary-Prime Semaev Orthogonality Wall on Prime-Field $E(\mathbb{F}_p)$ (`PRIME-HENSEL-NEWTON-P-ADIC-MULTIVARIATE-LIFTING-SEMAEV-EC-WALL-20261225`)

- **Study ID:** `PRIME-HENSEL-NEWTON-P-ADIC-MULTIVARIATE-LIFTING-SEMAEV-EC-WALL-20261225`
- **Experiment Spec:** `EXP-PHEN-001` (`schema: crypto.experiment/v1`)
- **Date Frozen:** `2026-12-25`
- **Scope:** Public synthetic elliptic curves over prime-power local rings $E(\mathbb{Z}/q^m\mathbb{Z})$ (positive controls) and prime-order non-anomalous curves $E(\mathbb{F}_p)$ (`y^2 = x^3 + a x + b`, $j \notin \{0, 1728\}$, $|E(\mathbb{F}_p)| = N \neq p$ prime) ONLY. Zero real-world / cryptographic-key claims. All empirical figures, ratios, slopes, counts, and timings carry `[pcc:unverified]`.

---

## 1. Research Questions

1. **Q1 (Panel 1 — Positive Control A: Quadratic Hensel–Newton Lifting & Live $O(m \log q)$ $E(\mathbb{Z}/q^m\mathbb{Z})$ Ring-ECDLP Break):**
   - Across `24` simple-root univariate polynomial instances ($q \in [11, 97]$, lifting modulo $q^{2^t}$ for $t = 0, 1, 2, 3, 4$ up to $q^{16}$), does exact quadratic Newton–Raphson Hensel lifting achieve `24/24` (`100.0%`) exact valuation doubling $v_q(f(x_t)) \ge 2^t$ `[pcc:unverified]`?
   - Across `24` prime-power local-ring elliptic curve instances $E(\mathbb{Z}/q^m\mathbb{Z})$ ($q \in \{11, 13, 17, 19, 23, 29\}$, $m \in \{3, 4, 5\}$, $q^m$ spanning `11..23b`, odd prime base order $N_q = |E(\mathbb{F}_q)| \neq q$), does combining base-$E(\mathbb{F}_q)$ DLP with $m - 1$ digit-by-digit Hensel/formal-group kernel extractions in $E_1(\mathbb{Z}/q^m\mathbb{Z}) \cong \mathbb{Z}/q^{m-1}\mathbb{Z}$ recover `24/24` (`100.0%`) exact discrete logarithms $Q = [k]G \pmod{N_q q^{m-1}}$ with OLS group-operation scaling exponent strictly `<< 0.50` vs $\log_2(|E(\mathbb{Z}/q^m\mathbb{Z})|)$, beating matched $E(\mathbb{Z}/q^m\mathbb{Z})$ Pollard $\rho$ by `> 10x..100x` at `22..23b` `[pcc:unverified]`?
2. **Q2 (Panel 2 — Positive Control B: Upward Hensel Lifting $E(\mathbb{F}_p) \to E(\mathbb{Z}/p^3\mathbb{Z})$ & Exact Direct-Product Splitting):**
   - Across `16` prime-order non-anomalous curves $E(\mathbb{F}_p)$ (`10..14b`, `100` non-identity points per curve, `1,600` points total), does 2-step quadratic Newton lifting `(x, y) mod p -> (x_lift, y_lift) mod p^3` satisfy the curve equation `y_lift^2 == x_lift^3 + a x_lift + b (mod p^3)` on `1,600/1,600` (`100.0%`) points and verify the exact direct-product decomposition $E(\mathbb{Z}/p^3\mathbb{Z}) \cong E(\mathbb{F}_p) \times \mathbb{Z}/p^2\mathbb{Z}$ (`[p^2]P_lift` has exact order $N$, unique Teichmüller lift, and `[N]P_lift` lies strictly inside $E_1(\mathbb{Z}/p^3\mathbb{Z})$ with $p \mid Z$ and exact order dividing $p^2$) on `1,600/1,600` (`100.0%`) points `[pcc:unverified]`?
3. **Q3 (Panel 3A — Prime-Modulus $m = 1$ Downward Wall & Upward-Hensel Kernel Orthogonality on Cold $E(\mathbb{F}_p)$):**
   - Across `28` cold prime-order curves $E(\mathbb{F}_p)$ (`12..18b`, `4` curves/bit, `1,000` cold targets $Q = [k]G$ per curve, `28,000` cold targets total):
     - Do `28/28` primes $p$ have `0` non-trivial factors $1 < q < p$ (blocking downward Hensel lifting unconditionally), and `28/28` satisfy $\gcd(N, p^k) = 1$ for $k = 1, 2, 3$ `[pcc:unverified]`?
     - Does the canonical upward Hensel formal-group projection $\psi(Q) \in E_1(\mathbb{Z}/p^2\mathbb{Z}) \cong \mathbb{Z}/p\mathbb{Z}$ of $Q_{\text{lift}} \in E(\mathbb{Z}/p^2\mathbb{Z})$ leak zero statistically significant information about $k$ (`0/28` curves leak, `mean AUC ~ 0.50`, `MI_bc ~ 0.000` bits, `max |Z| < 3.5`, `0/28` cold solves) `[pcc:unverified]`?
4. **Q4 (Panel 3B — Auxiliary-Prime $q$-Reduction Semaev $S_3$ Orthogonality Wall on Cold $E(\mathbb{F}_p)$):**
   - Across `28` cold prime-order curves (`12..18b`, `1,000` trials per curve, `28,000` total across $q \in \{5, 7, 11, 13\}$), when pairs $(x_1, x_2) \in [0, p)^2$ are sampled strictly from solutions of $S_3(x_1, x_2, x_Q) \equiv 0 \pmod{q}$, does $S_3(x_1, x_2, x_Q) \equiv 0 \pmod{p}$ occur only at pure random chance $\approx 1/p$ (`obs/exp ~ 1.0`, `0/28` curves receive any modular prefilter boost, `0/28` cold solves) `[pcc:unverified]`?
5. **Q5 (Panel 4 & Panel 5 — E2E Head-to-Head vs $W = 16$ Negation Pollard $\rho$ & Core Lean 4 Formalization):**
   - Does $W = 16$ negation Pollard $\rho$ achieve `112/112` exact cold solves across the `28` cold `12..18b` curves (`OLS ~ 0.50`, $O(1)$ RAM) while Hensel ring lifting (`24/24` on $\mathbb{Z}/q^m\mathbb{Z}$, `0/28` on $E(\mathbb{F}_p)$), upward-Hensel probes (`0/28`), and auxiliary-$q$ $S_3$ probes (`0/28`) achieve zero sub-rho advantage on prime-field $E(\mathbb{F}_p)$ `[pcc:unverified]`?
   - Can `>= 150` public constructive theorems in pure Core Lean 4 (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms `[propext, Quot.sound]` only, `lake build < 15 s`) formally certify quadratic Hensel–Newton lifting, prime-modulus non-factorability, inductive coprime prime-power kernel orthogonality $\operatorname{Hom}(\mathbb{Z}/N\mathbb{Z}, \mathbb{Z}/p^k\mathbb{Z}) = \{0\}$ for all $k \ge 1$, CRT auxiliary-prime orthogonality, and concrete `secp256k1` certification `[pcc:unverified]`?

---

## 2. Exact Mathematical Constructions

### 2.1 Exact Arithmetic & Exception-Free Local-Ring Curve Group Law
- All modular arithmetic modulo $M \le 2^{126}$ uses exact zero-dep `#![forbid(unsafe_code)]` `u128` 256-bit widening multiplication (`mul_mod_u128`) and extended Euclidean inversion (`inv_mod_u128`), guaranteeing zero overflow up to $97^{16} < 2^{106}$ and $p^3 < 2^{42}$.
- Projective arithmetic on $E(\mathbb{Z}/q^m\mathbb{Z}): Y^2 Z = X^3 + a X Z^2 + b Z^3$ uses **Renes–Costello–Batina (2016) Algorithm 1 complete short-Weierstrass projective addition**. Because every base curve $E(\mathbb{F}_q)$ has odd prime order $N_q \neq q$ (`q >= 11`, so $2, 3$ are units and $x^3 + ax + b$ has zero roots in $\mathbb{F}_q$), RCB Algorithm 1 is **100% exception-free and complete** on all pairs in $E(\mathbb{Z}/q^m\mathbb{Z}) \times E(\mathbb{Z}/q^m\mathbb{Z})$, including the entire formal-group kernel $E_1(\mathbb{Z}/q^m\mathbb{Z})$.
- Canonical normalization of $(X:Y:Z) \in E(\mathbb{Z}/q^m\mathbb{Z})$:
  - If $q \nmid Z$: affine representative $(X Z^{-1}, Y Z^{-1}, 1) \pmod{q^m}$.
  - If $q \mid Z$ (kernel $E_1$): $q \nmid Y$ is guaranteed; canonical formal-group representative $(X Y^{-1}, 1, Z Y^{-1}) \pmod{q^m}$ with formal parameter $t = -X Y^{-1} \pmod{q^m}$ ($q \mid t$) and identity $\mathcal{O} = (0:1:0)$.

### 2.2 Panel 1: Positive Control A (Quadratic Hensel–Newton & $E(\mathbb{Z}/q^m\mathbb{Z})$ Ring-ECDLP)
1. **Quadratic Hensel–Newton Lifter (`24` instances):** `12` primes $q \in \{11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 53, 97\} \times 2$ polynomials (`1` quadratic square-root $f(y) = y^2 - c$ from a curve point, `1` cubic $f(x) = x^3 + c_2 x^2 + c_1 x + c_0$ with simple root $x_0 \bmod q$). Iterate $x_{t+1} = x_t - f(x_t) (f'(x_t))^{-1} \bmod q^{2^{t+1}}$ for $t = 0, 1, 2, 3$, verifying $v_q(f(x_t)) \ge 2^t$ at $t = 0, 1, 2, 3, 4$ (up to $q^{16}$).
2. **$E(\mathbb{Z}/q^m\mathbb{Z})$ Ring-ECDLP (`24` instances):** Across $q \in \{11, 13, 17, 19, 23, 29\}$ and $m \in \{3, 4, 5\}$ (`q^m` spanning `11..23b`), pick curve $E/\mathbb{Z}$ with prime $N_q = |E(\mathbb{F}_q)| \neq q$ and generator $G \in E(\mathbb{Z}/q^m\mathbb{Z})$ of full order $N_q q^{m-1}$. Given $Q = [k]G$:
   - Recover $k_0 = k \bmod N_q$ via $E(\mathbb{F}_q)$ BSGS ($O(\sqrt{N_q})$).
   - Project to $E_1(\mathbb{Z}/q^m\mathbb{Z})$ via $H_0 = [N_q]G$, $R_0 = [N_q]Q$.
   - Extract base-$q$ digits $d_0, \dots, d_{m-2}$ via $d_j = (t(R_j)/q^{j+1}) \cdot (t(H_j)/q^{j+1})^{-1} \bmod q$, updating $R_{j+1} = R_j - [d_j]H_j$ and $H_{j+1} = [q]H_j$.
   - Combine $(k_0, \sum d_j q^j)$ by CRT to recover exact $k \bmod N_q q^{m-1}$, verifying $[k_{\text{rec}}]G = Q$. Compare group-operation count against matched $E(\mathbb{Z}/q^m\mathbb{Z})$ Pollard $\rho$ on the exact same `24` instances.

### 2.3 Panel 2: Positive Control B (Upward Hensel $E(\mathbb{F}_p) \to E(\mathbb{Z}/p^3\mathbb{Z})$)
- Across `16` prime-order non-anomalous curves $E(\mathbb{F}_p)$ (`10..14b`), `100` distinct non-identity points per curve (`1,600` points total): lift $x \mapsto x_{\text{lift}} = x + r_1 p + r_2 p^2 \bmod p^3$ and apply `2` Newton steps on $f(y) = y^2 - (x_{\text{lift}}^3 + a x_{\text{lift}} + b)$ to obtain $P_{\text{lift}} \in E(\mathbb{Z}/p^3\mathbb{Z})$.
- Verify `1,600/1,600`: (i) curve equation mod $p^3$, (ii) $[p^2]P_{\text{lift}}$ has exact order $N$ and canonical Teichmüller lift $T(P) = [(p^2)^{-1} \bmod N][p^2]P_{\text{lift}}$ reduces to $P \bmod p$ with $[N]T(P) = \mathcal{O}$, (iii) $[N]P_{\text{lift}} \in E_1(\mathbb{Z}/p^3\mathbb{Z})$ ($p \mid Z$, $[p^2][N]P_{\text{lift}} = \mathcal{O}$), and (iv) exact idempotent reconstruction $P_{\text{lift}} = [e_N]P_{\text{lift}} + [e_p]P_{\text{lift}}$.

### 2.4 Panel 3A & 3B: Cold Prime-Field $E(\mathbb{F}_p)$ Orthogonality Walls (`28` curves, `12..18b`)
- **Panel 3A (`28,000` cold targets):** Certify `0` non-trivial factors $1 < q < p$ (`28/28`) and $\gcd(N, p^k) = 1$ for $k = 1, 2, 3$ (`28/28`). For `1,000` cold targets $Q = [k]G$ per curve, compute canonical upward Hensel lift $Q_{\text{lift}} \in E(\mathbb{Z}/p^2\mathbb{Z})$ and formal-group digit $\psi(Q) = (-X([N]Q_{\text{lift}}) Y([N]Q_{\text{lift}})^{-1} / p) \bmod p$. Measure ROC AUC (predicting $k \ge N/2$), Miller–Madow bias-corrected mutual information $\mathrm{MI}_{\mathrm{bc}}$ (`8 x 8` quantile bins, bits), and Pearson Z-score between $\psi(Q)$ and $k$.
- **Panel 3B (`28,000` auxiliary-$q$ Semaev $S_3$ trials):** Across the same `28` curves and $q \in \{5, 7, 11, 13\}$ (`250` trials per $q$ per curve = `1,000` per curve), sample exact solutions $(r_1, r_2) \in \mathbb{F}_q^2$ to $S_3(r_1, r_2, x_Q \bmod q) \equiv 0 \pmod{q}$, lift uniformly to $(x_1, x_2) \in [0, p)^2$ preserving residues mod $q$, and test $S_3(x_1, x_2, x_Q) \equiv 0 \pmod{p}$. Compare hit rate against exact expectation $\sum 1000/p$ and a matched `28,000`-trial uniform random null.

### 2.5 Panel 4 & Panel 5: E2E $W = 16$ Negation Pollard $\rho$ & Core Lean 4 Formalization
- **Panel 4:** Run $W = 16$ negation Pollard $\rho$ on `4` cold targets per curve across all `28` cold `12..18b` curves (`112` solves), verifying `[k_rec]G == Q` on `112/112` solves, measuring OLS slope of $\log_2(\text{ops})$ vs $\log_2(N)$ and $S_\rho = \text{ops}/\sqrt{N}$, and contrasting head-to-head with Hensel ring lifting, upward-Hensel probes, and auxiliary-$q$ $S_3$ probes.
- **Panel 5:** `lean/HenselNewtonPadicLiftingEcWall.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `>= 150` public constructive theorems, `0 sorry`, `0 axiom`, `0 native_decide`, standard axioms `[propext, Quot.sound]` only, `lake build < 15 s`).

---

## 3. Validity, Invalidation, and Stop Rules

- **Bounded Runtime:** `timeout 15 cargo test --release` `< 2 s`, `timeout 30 <binary>` `< 3 s`, `benchrec` wall time `< 10 s` (strictly `< 20 s`), `timeout 120 lake build < 15 s`.
- **Invalidation Triggers:**
  1. Any quadratic Hensel lifting valuation failure (`< 24/24`) or `E(Z/q^m Z)` ring-ECDLP verification failure (`< 24/24`).
  2. Any Panel 2 `mod p^3` equation or direct-product projection failure (`< 1,600/1,600`).
  3. Any prime-modulus factorization or $\gcd(N, p^k) \neq 1$ failure on the `28` cold curves.
  4. Any Pollard $\rho$ solve failing `[k_rec]G == Q` (`< 112/112`).
  5. Any `sorry`, `axiom`, `native_decide`, non-standard axiom, or `< 150` public theorems in `lean/HenselNewtonPadicLiftingEcWall.lean`.
- **Seed Immutability:** `SEEDS.json` is committed in Commit 1 and never edited thereafter.
