# Protocol: Prime-Field `E(F_p)` Modular Parametrization (`X_0(N) -> E`), Manin Symbols, Lift Conductor Explosion & Planted Small-Conductor Mordell–Weil Barrier (`PRIME-MODULAR-SYMBOLS-CONDUCTOR-FLOOR-20261225`)

- **Study ID:** `PRIME-MODULAR-SYMBOLS-CONDUCTOR-FLOOR-20261225`
- **Expspec ID:** `EXP-PMSCF-001`
- **Branch:** `research/prime-modular-symbols-conductor-floor-20261225`
- **Status:** Pre-registered before implementation, Lean formalization, or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical number, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

---

## 1. Scientific Mission & Research Questions

We investigate whether characteristic-zero modular-curve structure — specifically the modular parametrization $\varphi_E : X_0(N_{\mathrm{cond}}) \to E$, the Manin-symbol presentation $M_2(\Gamma_0(N_{\mathrm{cond}}))$, Hecke operators $T_\ell$, and small-height Mordell–Weil / Heegner rational points on a global lift $\tilde{E}/\mathbb{Q}$ — can bypass generic LLL lifting height blowup to yield sub-Pollard-$\rho$ ($o(\sqrt{N})$) relations or discrete-log recovery on prime-order elliptic curves $E(\mathbb{F}_p)$.

We break this into four independently falsifiable questions:

- **Q1 (Positive Control — Live Manin Symbols & Exact Eichler–Shimura):** Does our zero-dependency exact-rational implementation of $\mathbb{P}^1(\mathbb{Z}/N\mathbb{Z})$, the 2-term ($x + x S = 0$), 3-term ($x + x U + x U^2 = 0$), and $I$-involution ($x - x I = 0$) Manin relations, the exact cuspidal boundary map $\delta^+ : M_2^+(\Gamma_0(N)) \to B_2^+(\Gamma_0(N))$, and exact Heilbronn–Merel Hecke matrices $T_\ell$ reproduce $\dim S_2^+(\Gamma_0(N)) = g(X_0(N))$ on `9/9` levels $N \in \{11, 14, 15, 17, 19, 20, 21, 32, 37\}$, match exact Frobenius traces $a_\ell(E) = \ell + 1 - \#E(\mathbb{F}_\ell)$ across `100%` of `(curve, ell)` pairs for all `10` curves (`11a1`–`37b1`), and confirm exact linear conductor scaling $|\mathbb{P}^1(\mathbb{Z}/N\mathbb{Z})| = \psi(N) \ge N + 1$?
- **Q2 (Global Lift Conductor & Naive-Height Floor):** Exhausting all non-singular minimal rational short-Weierstrass curves $\tilde{E}: y^2 = x^3 + A x + B$ in the naive-height box $H(A, B) = \max(4|A|^3, 27 B^2) \le 108{,}000{,}000$ ($|A| \le 300, |B| \le 2000$, strictly containing $|A| \le 200, |B| \le 2000$ with $> 100{,}000$ distinct $j$-invariants over $\mathbb{Q}$) and reducing mod $p$ across `30` primes (`8..17b`, `3` primes per bit-length):
  1. Does exact $j$-invariant coverage of $\mathbb{F}_p$ follow the coupon-collector height-box scaling $1 - \exp(-c_J H^{5/6}/p)$, with OLS slope of $\log H_{50}(p)$ vs $\log p$ matching **`6/5 = 1.20`**?
  2. Across `480` random prime-order target curves $E_0 / \mathbb{F}_p$ (`16` per prime), do minimum-height discriminant $|\Delta_{\min}(E_0)|$, minimum-radical conductor lower bound $N_{\mathrm{lb}} = \mathrm{rad}(|\Delta_{\min}|)$, and minimum Manin-symbol dimension $\psi(N_{\mathrm{lb}}) = |\mathbb{P}^1(\mathbb{Z}/N_{\mathrm{lb}}\mathbb{Z})|$ scale as $\Omega(p^{6/5})$ (and strictly $\Omega(p)$ even after minimizing over squarefree radical across all box hits), diverging strictly above Pollard $\rho$'s $O(p^{1/2})$ by a factor $\Omega(p^{7/10})$?
- **Q3 (Best-Case Oracle Control — Free Small-Conductor Rank-1 & Rank-2 Lifts):** Even if an adversary is handed FOR FREE a tiny-conductor global lift $E/\mathbb{Q}$ (`37a1`, `43a1`, `53a1`, `61a1` of rank `1` and `389a1` of rank `2`, $N_{\mathrm{cond}} \le 389$) together with its exact Mordell–Weil generators, reduced mod `35` good prime-order reductions (`14..22b`, `7` primes per curve):
  1. **Control 3A:** Does exact `BigInt` rational arithmetic confirm `100%` exact $E(\mathbb{Q}) \to E(\mathbb{F}_p)$ reduction homomorphism $([m]P_0) \bmod p = [m](P_0 \bmod p)$ for $m = 1 \dots 30$, while confirming quadratic canonical height growth $h_{\mathrm{naive}}([m]P_0) \sim 2\hat{h}(P_0) m^2$ (exponential denominator bit-length growth exceeding `100` decimal digits)?
  2. **Target 3B:** On `120` scalar-blind cold targets $Q = [k]P_0$ across `14..20b` (`30` curve instances $\times$ `4` targets) plus `120` planted small-scalar controls ($k \in \{2, 3, 4, 5\}$), does bounded-denominator lift search ($d \le D_{\max}$) and 2D Gauss/LLL rational reconstruction on $Q + [i]P_0$ (`64` shifts per target, `7,680` cold shift probes) achieve `100%` planted recovery while yielding generic $O(B^{r/2}/p)$ cold hit rates (`0` sub-$\rho$ cold solves) and strictly worse total work than matched $W = 16$ cycle-free Pollard $\rho$ (`120/120` verified solves, `0` A/A drift)?
- **Q4 (Constructive Lean 4 Formalization):** Does zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `lake build` `< 15 s`, `0 sorry`, standard axioms only) formally prove `>= 55` constructive theorems covering `SL_2(Z)` Manin relations (`S^2 = -I`, `U^3 = I`, `I`-compatibility), exact $|\mathbb{P}^1(\mathbb{Z}/p\mathbb{Z})| = p + 1$ and $\psi(N) > N$, the exact integer box-counting / pigeonhole $\Omega(p^{6/5})$ conductor floor and $\Omega(p^{7/10})$ super-$\rho$ separation, exact rank-$1$ and rank-$r$ quadratic height-ball cardinality bounds forcing $B = \Omega(N^2)$, and homomorphism preservation plus the generic discrete-log barrier with a free small-conductor lift?

---

## 2. Panel 1: Exact Manin Symbols & Eichler–Shimura Positive Control

- **Levels:** $N \in \{11, 14, 15, 17, 19, 20, 21, 32, 37\}$.
- **Space Construction:** Enumerate canonical $\mathbb{P}^1(\mathbb{Z}/N\mathbb{Z})$ representatives $(c : d)$ with $\gcd(c, d, N) = 1$, verify $|\mathbb{P}^1(\mathbb{Z}/N\mathbb{Z})| = \psi(N) = N \prod_{q \mid N}(1 + 1/q)$, and build exact rational (`BigRat`) relation matrices for:
  - 2-term relation: $x + x S = 0$ with $S = \begin{pmatrix} 0 & -1 \\ 1 & 0 \end{pmatrix}$;
  - 3-term relation: $x + x U + x U^2 = 0$ with $U = \begin{pmatrix} 0 & -1 \\ 1 & -1 \end{pmatrix}$;
  - $+1$ conjugation quotient: $x - x I = 0$ with $I = \begin{pmatrix} -1 & 0 \\ 0 & 1 \end{pmatrix}$.
- **Cuspidal Subspace $S_2^+(\Gamma_0(N))$:** Lift each $(c : d)$ to $\gamma = \begin{pmatrix} a & b \\ c & d \end{pmatrix} \in \mathrm{SL}_2(\mathbb{Z})$ and map $(c : d) \mapsto [a/c]_{\Gamma_0(N)}^+ - [b/d]_{\Gamma_0(N)}^+$ into $I$-invariant $\Gamma_0(N)$-cusp classes, classified by divisor $d = \gcd(q, N)$ and invariant $\pm p(q/d) \bmod \gcd(d, N/d)$. Compute $\ker(\delta^+)$ via exact rational RREF and verify $\dim S_2^+(\Gamma_0(N)) = g(X_0(N)) \in \{1,1,1,1,1,1,1,1,2\}$.
- **Hecke Operators $T_\ell$ ($\ell \in \{2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31\}$, $\ell \nmid N$):** Construct the exact Heilbronn–Merel matrix set $\mathcal{M}_\ell = \{ \begin{pmatrix} a & b \\ c & d \end{pmatrix} : ad - bc = \ell,\; a > b \ge 0,\; d > c \ge 0 \}$, compute the exact rational action matrix of $T_\ell$ on $S_2^+(\Gamma_0(N))$, verify $T_\ell$ preserves $S_2^+(\Gamma_0(N))$, extract exact rational eigenvalues (for $g = 1$ directly; for $N = 37, g = 2$ via simultaneous rational eigenspace decomposition of $T_2$ separating `37a1` ($a_2 = -2$) and `37b1` ($a_2 = 0$)), and cross-check every eigenvalue against exact point counts $a_\ell(E) = \ell + 1 - \#E(\mathbb{F}_\ell)$ on all `10` elliptic curves.

---

## 3. Panel 2: Exhaustive Global Lift Box & Conductor Explosion (`8..17b`)

- **Exhaustive Curve Box:** Enumerate every $(A, B) \in \mathbb{Z}^2$ with $B \ge 0$, $4 A^3 + 27 B^2 \ne 0$, and $H(A, B) = \max(4|A|^3, 27 B^2) \le H_{\max} = 108{,}000{,}000$ ($|A| \le 300, 0 \le B \le 2000$), filtering non-minimal $(d^4 A', d^6 B')$ and deduplicating by exact rational $j$-invariant $j(A, B) \in \mathbb{Q}$ while retaining the minimum-height representative (and recording exact $\Delta = -16(4A^3 + 27 B^2)$). Sort all unique-$j$ rational curves in ascending order of $H(A, B)$.
- **Prime & Target Corpus:** From `SEEDS.json`, deterministically generate `30` primes (`3` per bit-length across `8..17b`) and `16` random prime-order short-Weierstrass target curves $E_0 / \mathbb{F}_p$ per prime (`480` target curves total, $j(E_0) \notin \{0, 1728\}$).
- **Exact Measurements per Prime $p$:**
  1. Using an $O(p)$ precomputed modular-inverse table, stream the entire sorted unique-$j$ catalog mod $p$ once, recording exact $j$-coverage fraction $f_p(H_k)$ at every rung $H_k$ in `height_ladder`, and exact $H_{50}(p)$ (minimum height covering $\ge \lceil p / 2 \rceil$ distinct $j$-invariants in $\mathbb{F}_p$).
  2. For each of the `16` target curves $E_0 / \mathbb{F}_p$, record BOTH:
     - the exact minimum-height lift $\tilde{E}_H$ hitting $j(\tilde{E}_H) \equiv j(E_0) \pmod p$ (its $H_{\min}$, $|\Delta|$, exact factored $\mathrm{rad}(|\Delta|)$, and exact $\psi(\mathrm{rad}(|\Delta|)) = |\mathbb{P}^1(\mathbb{Z}/\mathrm{rad}(|\Delta|)\mathbb{Z})|$);
     - the exact minimum-radical lift $\tilde{E}_{\mathrm{rad}}$ across ALL hits in $H \le H_{\max}$ (its $\mathrm{rad}_{\min}$, $\psi(\mathrm{rad}_{\min})$, and height $H$).
  3. Fit OLS log-log slopes vs $\log p$ for $H_{50}(p)$, mean/median $H_{\min}(E_0)$, $|\Delta_{\min}|$, $\mathrm{rad}_{\min}$, and $\psi(\mathrm{rad}_{\min})$, and compute the ratio $\psi(\mathrm{rad}_{\min}) / \sqrt{p}$ at every bit-length.

---

## 4. Panel 3: Free Small-Conductor Rank-1 & Rank-2 Mordell–Weil Oracle Control (`14..22b`)

- **Fixed Curves:**
  - `37a1` ($N=37, r=1$): $y^2 + y = x^3 - x$, $P_0 = (0, 0)$.
  - `43a1` ($N=43, r=1$): $y^2 + y = x^3 + x^2$, $P_0 = (0, 0)$.
  - `53a1` ($N=53, r=1$): $y^2 + xy + y = x^3 - x^2$, $P_0 = (0, 0)$.
  - `61a1` ($N=61, r=1$): $y^2 + xy = x^3 - 2x + 1$, $P_0 = (1, 0)$.
  - `389a1` ($N=389, r=2$): $y^2 + y = x^3 + x^2 - 2x$, $P_1 = (-1, 1)$, $P_2 = (0, 0)$.
- **Control 3A (Homomorphism & Height Blowup, `14..22b`):** For each curve, select `7` primes (`14, 15, 16, 17, 18, 20, 22b`, `35` prime-order curve reductions total) where $p \nmid N_{\mathrm{cond}}$ and $\#E(\mathbb{F}_p)$ is prime (computed by exact Hasse-interval BSGS and verified on `3` independent points). Using exact `BigInt` rational Weierstrass arithmetic, compute $[m]P_0$ for $m = 1 \dots 30$ (and $[m]P_2$ plus $a P_1 + b P_2$ for $|a|, |b| \le 6$ on `389a1`), verify `100%` exact reduction homomorphism $([m]P_0) \bmod p = [m](P_0 \bmod p)$ across all `35` primes, and fit quadratic height growth $h_{\mathrm{naive}}([m]P_0) \sim 2\hat{h}(P_0) m^2$ and denominator decimal digits.
- **Target 3B (Cold Target Lift-Search vs Matched `W = 16` Pollard $\rho$, `14..20b`):** On the `30` instances (`5` curves $\times$ `6` bit-lengths `14, 15, 16, 17, 18, 20b`), generate `4` scalar-blind cold targets $Q = [k]P_0$ (`120` targets) plus `4` planted small-scalar controls ($k \in \{2, 3, 4, 5\}$, `120` planted controls).
  - Run BOTH bounded-denominator search ($d = 1 \dots D_{\max}$ with $D_{\max} = \lfloor p^{1/4} \rfloor$) and exact 2D Gauss/LLL rational reconstruction on $L(x_R, p) = \begin{pmatrix} p & 0 \\ x_R & 1 \end{pmatrix}$ across `64` shifts $R_i = Q + [i]P_0$ (`7,680` cold shift probes), verifying any candidate rational lift on $E(\mathbb{Q})$ and comparing against the exact Mordell–Weil ball count $M_{\mathrm{ball}}(D_{\max})$ of rational points with $d \le D_{\max}$.
  - Run matched scalar-blind Teske $W = 16$ cycle-free Pollard $\rho$ (with Brent cycle detection and deterministic A/A duplicate run) on all `120` cold targets, certifying `[x_rec]P_0 == Q` on `120/120` (`100%`) instances and `0` A/A drift, and compare measured $S_\rho$ against lift-search expected $S_{\mathrm{lift}} = (N / M_{\mathrm{ball}}(D_{\max})) / \sqrt{N}$.

---

## 5. Panel 4: Constructive Lean 4 Formalization

- File: `lean/ModularSymbolsConductorFloor.lean`, toolchain `leanprover/lean4:v4.34.1`, zero external dependencies, `lake build` `< 15 s`, `>= 55` theorems, `0 sorry`, standard axioms only (`#print axioms` verified).

---

## 6. Invalidating & Falsification Conditions

- **Invalidation:** Any Manin-symbol dimension or Eichler–Shimura eigenvalue mismatch in Panel 1; any $E(\mathbb{Q}) \to E(\mathbb{F}_p)$ homomorphism failure in Control 3A; any planted small-scalar lift failure (`< 100%`) in Target 3B; any unverified Pollard $\rho$ solve (`< 120/120`) or non-zero A/A drift; any `sorry`, non-standard axiom, or Lean build failure.
- **Falsifier (`FALSIFIER-PMSCF`):** Triggered if Panel 2 OLS slope of $\log H_{50}(p)$ vs $\log p$ drops below `1.05` or $\psi(\mathrm{rad}_{\min}) / \sqrt{p}$ fails to grow with $p$, OR if Panel 3 cold target lifting beats $O(M_{\mathrm{ball}}(D_{\max}) / N)$ by $z \ge 3.0$ or achieves sub-$\rho$ total work on any bit-length $b \ge 16$.
