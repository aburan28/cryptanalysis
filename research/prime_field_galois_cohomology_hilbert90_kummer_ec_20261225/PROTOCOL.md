# Protocol: Galois Cohomology, Hilbert's Theorem 90, Kummer $m$-Descent Coboundaries, and the Extension-Invariant Vanishing Wall on Cold Prime-Order $E(\mathbb{F}_p)$ (`PRIME-GALOIS-COHOMOLOGY-HILBERT90-KUMMER-DESCENT-EC-WALL-20261225`)

- **Study ID:** `PRIME-GALOIS-COHOMOLOGY-HILBERT90-KUMMER-DESCENT-EC-WALL-20261225`
- **Expspec ID:** `EXP-PKUM-001`
- **Branch:** `research/prime-galois-cohomology-hilbert90-kummer-ec-20261225`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, slope, entropy, MI, AUC, or timing claim in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

## 1. Scientific Motivation & Research Questions

In arithmetic geometry, **Hilbert's Theorem 90** ($H^1(\operatorname{Gal}(L/K), L^*) = 0$) parameterizes every norm-$1$ element $u \in L^*$ as a coboundary $u = \alpha / \sigma(\alpha)$ in `O(1)` field operations, and the **Kummer exact sequence**
$$0 \longrightarrow E[m] \longrightarrow E(\overline{\mathbb{F}}_p) \xrightarrow{\;[m]\;} E(\overline{\mathbb{F}}_p) \longrightarrow 0$$
induces the connecting coboundary homomorphism
$$\delta_m : E(\mathbb{F}_p) / m E(\mathbb{F}_p) \hookrightarrow H^1(G_{\mathbb{F}_p}, E[m])$$
that powers $2$-descent, $3$-descent, and Selmer groups.

This campaign methodically tests and formally proves **why** Kummer $m$-descent ($m \in \{2, 3, 4, 5, 7\}$), Hilbert-90 norm-$1$ factorization, **and even base-changing cold $E(\mathbb{F}_p)$ to its full $2$-torsion splitting field $L = \mathbb{F}_{p^3}$** (where $E[2](L) \cong (\mathbb{Z}/2\mathbb{Z})^2$ becomes completely rational and $\delta_2^L$ is genuinely non-trivial on $E(\mathbb{F}_{p^3})$!) collapse to the **identically trivial coboundary $\delta_m^L(Q) = 0$** on every cold prime-order $E(\mathbb{F}_p)$ curve:

- **Q1 (Positive Control A — Live Hilbert-90 Norm-1 Factorization & Kummer `2`-/`3`-Descent on Cofactor Curves):**
  - (1A) Across `24` primes (`12..20b`), does constructive Hilbert-90 factorization over $\mathbb{F}_{p^2}^* = \mathbb{F}_p[\sqrt{\delta}]$ verify `24,000/24,000` (`100.0%`) exact factorizations $N(u) = 1 \implies u = \alpha / \alpha^p$ in `O(1)` field operations (`[pcc:unverified]`)?
  - (1B) Across `24` curves with full rational `2`-torsion $y^2 = (x - e_1)(x - e_2)(x - e_3)$ (`4 | #E(F_p)`, `12..20b`), does the exact Kummer `2`-descent coboundary $\delta_2(P) = \left(\left(\frac{x(P)-e_1}{p}\right), \left(\frac{x(P)-e_2}{p}\right)\right)$ verify `2,400/2,400` (`100.0%`) exact `k mod 2` recovery (`MI_bc = 1.000` bit, `AUC = 1.000`, coboundary-call `OLS = 0.0000`) (`[pcc:unverified]`)?
  - (1C) Across `24` curves with rational `3`-torsion (`3 | #E(F_p)` and $p \equiv 1 \pmod 3$, `12..20b`), does the exact Kummer `3`-descent cubic-residue coboundary $\delta_3(P) = (y(P) - \lambda x(P) - \nu)^{(p-1)/3} \in \mu_3(\mathbb{F}_p)$ verify `2,400/2,400` (`100.0%`) exact `k mod 3` recovery (`MI_bc = log2(3) = 1.585` bits, `OLS ~ 0.04..0.09 << 0.50`) (`[pcc:unverified]`)?
- **Q2 (Positive Control B — Live Combined `2`+`3` Kummer `CRT` Cofactor Extraction):**
  - Across `16` curves with `6 | #E(F_p)` ($p \equiv 1 \pmod 3$, `12..20b`), does combining $\delta_2(Q)$ and $\delta_3(Q)$ via `CRT` recover `k mod 6` instantaneously in `O(log p)` on `1,600/1,600` (`100.0%`) targets (`MI_bc = log2(6) = 2.585` bits, `OLS ~ 0.04..0.09 << 0.50`) (`[pcc:unverified]`)?
- **Q3 (Panel 3A & Panel 3B — Prime-Order Kummer-Quotient Vanishing & Killer `F_{p^3}` Base-Change Coboundary Vanishing):**
  - (3A) Across `28` cold prime-order $E(\mathbb{F}_p)$ curves (`12..18b`, prime $N > 12$), do `140/140` (`100.0%`) curve-$m$ pairs satisfy $\gcd(N, m) = 1$ for $m \in \{2, 3, 4, 5, 7\}$, `28/28` have irreducible $f(x) = x^3 + a x + b$ (`0` rational `2`-torsion), `28/28` have `0` rational `3`-torsion (`deg(gcd(psi_3, x^p - x)) == 0`), and `28,000/28,000` (`100.0%`) cold targets satisfy $Q = [m]([m^{-1} \bmod N]Q)$ for all $m \in \{2, 3, 4, 5, 7\}$ (`E(F_p) / m E(F_p) = {0}`) (`[pcc:unverified]`)?
  - (3B) Explicitly constructing the cubic $2$-torsion splitting field $L = \mathbb{F}_{p^3} = \mathbb{F}_p[t]/(t^3 + a t + b)$ for all `28` cold curves (where $e_1 = t, e_2 = t^p, e_3 = t^{p^2} \in L$ give full $E[2](L) \cong (\mathbb{Z}/2\mathbb{Z})^2$), is $\delta_2^L(R) = (x(R) - t)^{(p^3 - 1)/2} \in \{\pm 1\}$ genuinely non-trivial on random $R \in E(\mathbb{F}_{p^3})$ across `28/28` curves (hitting both `+1` and `-1`, and verifying the exact $E(\mathbb{F}_{p^3})$ group homomorphism), while collapsing to **`28,000/28,000` (`100.0%`) identically `+1`** (`0` `-1` values, `H = 0.000000` bits, `MI_bc = 0.000000` bits) on all `28,000` cold $\mathbb{F}_p$-rational targets $Q = [k]G \in E(\mathbb{F}_p)$ (`[pcc:unverified]`)?
- **Q4 (Panel 4 & Panel 5 — E2E Head-to-Head Benchmarks & Core Lean 4 Formalization):**
  - Does `W = 16` negation Pollard $\rho$ verify `112/112` cold solves across the `28` curves (`12..18b`, `OLS ~ 0.50`, `O(1)` RAM) while Kummer `2`/`3`/`6`-descent collapses to `0.000000` bits and `0/28` solves even over $\mathbb{F}_{p^3}$, AND can extension-invariant Kummer vanishing (`kummer_vanishes_over_all_extensions`), Hilbert-90 norm-`1` factorization and `Hom(E(F_p), F_{p^2}^*) = {1}`, cofactor parity/CRT recovery, cubic splitting-field norm identity, and concrete `secp256k1` certification (`m in {2..13}`) be proved in `>= 150` zero-`sorry` Core Lean 4 (`v4.34.1`) theorems (`[pcc:unverified]`)?

## 2. Panel 1: Positive Control A — Hilbert-90 & Kummer `2`-/`3`-Descent

- **(1A) Hilbert-90 over $\mathbb{F}_{p^2}^* = \mathbb{F}_p[i]/(i^2 - \delta)$ (`24` primes `12..20b`, `1,000` norm-`1` elements/prime = `24,000` total):**
  - Deterministic non-residue $\delta \in \mathbb{F}_p^*$; Frobenius $\sigma(a + bi) = a - bi$; norm $N(a + bi) = a^2 - \delta b^2$.
  - Sample norm-`1` elements via $u = z / \sigma(z)$ for random $z \in \mathbb{F}_{p^2}^*$ (plus explicit boundary points $u = 1$ and $u = -1$ on every prime).
  - Factorize $u \mapsto \alpha$ in `O(1)`: $\alpha = 1 + u$ for $u \ne -1$, and $\alpha = i$ for $u = -1$. Verify $N(u) = 1$, $\alpha \ne 0$, and $\alpha \cdot \sigma(\alpha)^{-1} = u$ on `24,000/24,000` (`100.0%`) (`[pcc:unverified]`).
- **(1B) Kummer `2`-Descent (`24` curves `12..20b`, `100` targets/curve = `2,400` total):**
  - Construct $E: y^2 = (x - e_1)(x - e_2)(x - e_3)$ with distinct $e_1, e_2, e_3 \in \mathbb{F}_p$, $e_1 + e_2 + e_3 = 0$ (so `4 | #E(F_p)`).
  - Select base point $G \in E(\mathbb{F}_p)$ with $\delta_2(G) \ne (+1, +1)$ (verifying even order `ord(G)`).
  - Sample `100` targets $Q = [k]G$ per curve (`k` uniform in `[1, ord(G)-1]`), compute exact $\delta_2(Q) \in \{\pm 1\}^2$, predict `k mod 2 = 0` iff $\delta_2(Q) = (+1, +1)$, and verify `2,400/2,400` (`100.0%`) exact recovery, `MI_bc = 1.000` bit, `AUC = 1.000`, coboundary-call `OLS = 0.0000` (`[pcc:unverified]`).
- **(1C) Kummer `3`-Descent (`24` curves `12..20b`, $p \equiv 1 \pmod 3$, `100` targets/curve = `2,400` total):**
  - Parameterize exact rational $3$-torsion curves $x_T = \lambda^2/3$, $a = 3 x_T^2 + 2\lambda \nu$, $b = \nu^2 - x_T^3$, $T = (x_T, \lambda x_T + \nu)$ (guaranteeing $[3]T = \mathcal{O}$ and $x^3 + a x + b - (\lambda x + \nu)^2 = (x - x_T)^3$).
  - Exact Kummer `3`-descent coboundary $\delta_3(P) = (y(P) - \lambda x(P) - \nu)^{(p-1)/3} \in \mu_3(\mathbb{F}_p)$ (with boundary $\delta_3(\mathcal{O}) = 1$ and $\delta_3(T) = (-2 y_T)^{-(p-1)/3}$).
  - Select $G \in E(\mathbb{F}_p)$ with $\delta_3(G) = \omega \ne 1$, sample `100` uniform targets $Q = [k]G$ per curve, recover $k \bmod 3 \in \{0, 1, 2\}$ via $\delta_3(Q) \in \{1, \omega, \omega^2\}$, and verify `2,400/2,400` (`100.0%`) exact recovery, `MI_bc ~ log2(3) = 1.585` bits, and `O(log p)` field-mul `OLS << 0.50` (`[pcc:unverified]`).

## 3. Panel 2: Positive Control B — Combined `2`+`3` Kummer `CRT` Cofactor Extraction

- Corpus: `16` curves (`2` each at `12, 13, 14, 15, 16, 17, 18, 20b`, $p \equiv 1 \pmod 3$) with BOTH full rational `2`-torsion $(e_1, e_2, e_3)$ AND rational `3`-torsion $T = (x_T, y_T)$ (hence `12 | #E(F_p)`, so `6 | #E(F_p)`).
- Select $G \in E(\mathbb{F}_p)$ with $\delta_2(G) \ne (+1, +1)$ and $\delta_3(G) \ne 1$.
- Across `1,600` targets (`100` per curve), compute $r_2 = k \bmod 2$ from $\delta_2(Q)$ and $r_3 = k \bmod 3$ from $\delta_3(Q)$, combine via `CRT`: $k \bmod 6 = (3 r_2 + 4 r_3) \bmod 6$, and verify `1,600/1,600` (`100.0%`) exact recovery, `MI_bc ~ log2(6) = 2.585` bits, and `O(log p)` `OLS << 0.50` (`[pcc:unverified]`).

## 4. Panel 3: Cold Prime-Order `E(F_p)` Kummer Vanishing & $\mathbb{F}_{p^3}$ Splitting-Field Base-Change Wall

Corpus: `28` cold prime-order $E(\mathbb{F}_p)$ curves (`4` each at `12, 13, 14, 15, 16, 17, 18b`, prime $N = \#E(\mathbb{F}_p) > 12$, $N \ne p$; twist $3$-torsion also avoided so $\psi_3$ is root-free over $\mathbb{F}_p$). Note that prime $N > 3$ unconditionally guarantees $E[2](\mathbb{F}_p) = E[3](\mathbb{F}_p) = \{\mathcal{O}\}$; excluding twist $3$-torsion additionally ensures $\deg(\gcd(\psi_3, x^p - x)) = 0$ on `28/28` curves.

### 4.1 Panel 3A — Exact Prime-Order Kummer-Quotient Vanishing (`E(F_p) / m E(F_p) = {0}`)
- Verify `140/140` (`28 x 5`) satisfy $\gcd(N, m) = 1$ for $m \in \{2, 3, 4, 5, 7\}$.
- Verify `28/28` have irreducible cubic $f(x) = x^3 + a x + b$ ($\deg(\gcd(f, x^p - x)) = 0$, `0` rational `2`-torsion) and `28/28` have $\deg(\gcd(\psi_3, x^p - x)) = 0$ (`0` rational `3`-torsion).
- Across `28,000` cold targets $Q = [k]G$ (`1,000` per curve), verify `28,000/28,000` (`100.0%`) satisfy $Q = [m]([m^{-1} \bmod N]Q)$ for EVERY $m \in \{2, 3, 4, 5, 7\}$ (`140,000/140,000` exact divisibility checks) (`[pcc:unverified]`).

### 4.2 Panel 3B — Killer Base-Change Test: Exact $\mathbb{F}_{p^3}$ Splitting-Field `2`-Descent Coboundary
- Explicitly construct $L = \mathbb{F}_{p^3} = \mathbb{F}_p[t]/(t^3 + a t + b)$ for every one of the `28` cold curves; verify $e_1 = t, e_2 = t^p, e_3 = t^{p^2}$ are exact distinct roots of $f(x) = 0$ in $L$ (`28/28`).
- **Non-triviality witness on $E(\mathbb{F}_{p^3})$:** Sample `100` random $L$-rational points $R \in E(\mathbb{F}_{p^3})$ per curve (`2,800` total, verifying $y_R^2 = x_R^3 + a x_R + b$ in $L$ via Tonelli–Shanks in $\mathbb{F}_{p^3}$ and checking the group homomorphism $\delta_2^L(R_1 + R_2) = \delta_2^L(R_1) \delta_2^L(R_2)$ on `28` curve pairs). Verify `28/28` curves hit BOTH `+1` and `-1` under $\delta_2^L(R) = (x(R) - t)^{(p^3 - 1)/2}$ (roughly `50%/50%`) (`[pcc:unverified]`).
- **Cold $\mathbb{F}_p$-rational vanishing test:** Evaluate $\delta_2^L(Q) = (x(Q) - t)^{(p^3 - 1)/2}$ (and the norm check $N_{L/\mathbb{F}_p}(x(Q) - t) = y(Q)^2$) on all **`28,000` cold $\mathbb{F}_p$-rational targets $Q = [k]G \in E(\mathbb{F}_p)$**: verify **`28,000/28,000` (`100.0%`) yield $\delta_2^L(Q) == +1$ identically**, `0` `-1` values, `H = 0.000000` bits, `MI_bc = 0.000000` bits, and `0/28` curves leaked (`[pcc:unverified]`).

## 5. Panel 4 & Panel 5: E2E Benchmarks & Core Lean 4 Formalization

- **Panel 4 (E2E Benchmarks):** On the `28` cold curves (`12..18b`, `4` targets per curve = `112` instances), benchmark cycle-free `W = 16` negation Pollard $\rho$: verify `112/112` exact `[k_rec]G == Q`, `OLS` slope in `[0.42, 0.58]`, `O(1)` RAM (`< 1 KiB`), vs `0/28` curves / `0.000000` bits for Kummer `2`/`3`/`6`-descent and $\mathbb{F}_{p^3}$ base-change `2`-descent (`[pcc:unverified]`).
- **Panel 5 (Core Lean 4 Formalization):** `lean/GaloisCohomologyHilbert90KummerEcWall.lean` under `leanprover/lean4:v4.34.1`, zero external dependencies (NO Mathlib), `>= 150` public constructive theorems, `0 sorry`, `[propext, Quot.sound]` only, `lake build < 15 s` (`[pcc:unverified]`). Proves:
  1. Exact extension-invariant Kummer vanishing (`kummer_vanishes_over_all_extensions`): $\gcd(N, m) = 1 \implies Q = [m]([m^{-1} \bmod N]Q) \implies \iota(Q) \in m E(L) \implies \delta_m^L(\iota(Q)) = 0$ for EVERY extension $L/\mathbb{F}_p$;
  2. Exact Hilbert-90 algebraic identity (`Norm(alpha / alpha^p) = 1`, constructive factorization for $u \ne -1$ and $u = -1$) and $\operatorname{Hom}(E(\mathbb{F}_p), \mathbb{F}_{p^2}^*) = \{1\}$ for $\gcd(N, p^2 - 1) = 1$;
  3. Exact cubic splitting-field norm identity $(x - e_1)(x - e_2)(x - e_3) = y^2 \implies (x - t)^{(p^3-1)/2} = +1$;
  4. Exact cofactor Kummer parity/cubic/CRT recovery ($m \mid N \implies E/mE \cong \mathbb{Z}/m\mathbb{Z}$) vs triviality when $\gcd(N, m) = 1$;
  5. Concrete `secp256k1` certification: $\gcd(\text{secp256k1\_N}, m) = 1$ for all $m \in \{2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13\}$, $\gcd(\text{secp256k1\_N}, P^2 - 1) = 1$, and `2^{128}` Pollard $\rho$ barrier (`[pcc:unverified]`).

## 6. Invalidating & Censoring Conditions
- Any Panel 1 Hilbert-90 failure (`< 24,000/24,000`), Kummer `2`-descent failure (`< 2,400/2,400`), or Kummer `3`-descent failure (`< 2,400/2,400`) invalidates Positive Control A.
- Any Panel 2 Kummer `CRT` failure (`< 1,600/1,600`) invalidates Positive Control B.
- Any Panel 3B curve where $\delta_2^L$ fails to hit both `+1` and `-1` on $E(\mathbb{F}_{p^3})$ invalidates the non-triviality control; any `-1` on cold $E(\mathbb{F}_p)$ falsifies the vanishing theorem.
- Any unverified Pollard $\rho$ solve (`[k_rec]G != Q`) in Panel 4 invalidates E2E benchmarks.
- Any `sorry`, custom axiom, `native_decide`, or `lake build` failure invalidates Panel 5.
