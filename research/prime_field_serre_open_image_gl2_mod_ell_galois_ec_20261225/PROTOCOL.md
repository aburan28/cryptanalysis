# Protocol: Serre's Open Image Theorem, `GL_2(F_ell)` Frobenius Conjugacy Classes, Schoof–CRT Trace Reconstruction, and the `E[N]` Eigenspace Isolation Wall on Cold Prime-Order $E(\mathbb{F}_p)$ (`PRIME-SERRE-OPEN-IMAGE-GL2-MOD-ELL-GALOIS-REP-EC-WALL-20261225`)

- **Study ID:** `PRIME-SERRE-OPEN-IMAGE-GL2-MOD-ELL-GALOIS-REP-EC-WALL-20261225`
- **Expspec ID:** `EXP-PGAL-001`
- **Branch:** `research/prime-serre-open-image-gl2-mod-ell-galois-ec-20261225`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, slope, entropy, MI, AUC, Z-score, or timing claim in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

## 1. Scientific Motivation & Research Questions

In arithmetic geometry, **Serre's Open Image Theorem** classifies the `mod-ell` Galois representation
$$\rho_{E,\ell} : \operatorname{Gal}(\overline{\mathbb{Q}}/\mathbb{Q}) \longrightarrow \operatorname{GL}_2(\mathbb{F}_\ell)$$
acting on the $\ell$-torsion $E[\ell] \cong \mathbb{F}_\ell^2$. At a prime $p$ of good reduction, the Frobenius endomorphism $\pi_p$ acts on $E[\ell]$ as a $2 \times 2$ matrix $M_{\pi,\ell} \in \operatorname{GL}_2(\mathbb{F}_\ell)$ with
$$\operatorname{Tr}(M_{\pi,\ell}) \equiv t \pmod{\ell}, \qquad \det(M_{\pi,\ell}) \equiv p \pmod{\ell},$$
so its characteristic polynomial $\chi_{E,\ell}(X) = X^2 - t X + p \pmod{\ell}$ satisfies the exact determinant identity
$$\det(I - M_{\pi,\ell}) \equiv 1 - t + p = \#E(\mathbb{F}_p) \pmod{\ell}.$$

This campaign methodically tests and formally separates **why** the complete family of $\operatorname{GL}_2(\mathbb{F}_\ell)$ Frobenius conjugacy classes recovers $\#E(\mathbb{F}_p)$ at `100.0%` via Schoof–CRT and breaks Borel-reducible smooth-order curves ($\det(I - M_{\pi,\ell}) \equiv 0 \pmod{\ell}$) via Pohlig–Hellman, **yet** yields ZERO `1`-eigenvalues, ZERO scalar leakage, and ZERO sub-rho shortcut on cold prime-order $E(\mathbb{F}_p)$ — and why even at $\ell = N$ itself, $M_{\pi,N} = \operatorname{diag}(1, p \bmod N)$ algebraically isolates the $\mathbb{F}_p$-rational `1`-eigenspace $G_1 = E(\mathbb{F}_p)$ from the exponentially distant $\mathbb{F}_{p^k}$ `p`-eigenspace $G_2$:

- **Q1 (Panel 1 — Positive Control A: Live `GL_2(F_ell)` Frobenius Analyzer, Schoof–CRT `#E(F_p)` Recovery, & Borel Smooth-Order PH):**
  - (1A) Across `24` curves (`12..18b`) and $\ell \in \{2, 3, 5, 7, 11, 13, 17\}$ ($\prod \ell = 510{,}510 > 4\sqrt{2^{24}}$), does our exact `GL_2(F_ell)` Frobenius analyzer + Schoof polynomial ring computation (`F_p[x]/(psi_ell)`) achieve `24/24` (`100.0%`) exact CRT recovery of `#E(F_p) = p + 1 - t` (`168/168` exact trace residues `t mod ell`) with `OLS` slope in `log2(p)` `<< 0.50` `[pcc:unverified]`?
  - (1B) Across `16` Borel-reducible smooth-order curves (`14..22b`, `19`-smooth `#E(F_p)`), does `det(I - M_{pi, ell}) == 0 mod ell <-> ell | #E(F_p)` hold on `128/128` (`100.0%`) curve-prime pairs ($\ell \in \{2, 3, 5, 7, 11, 13, 17, 19\}$), and does live EC Pohlig–Hellman verify `16/16` curves (`800/800` exact targets) at `OLS < 0.15 << 0.50` `[pcc:unverified]`?
- **Q2 (Panel 2 — Positive Control B: Live `M_{pi, N} = diag(1, p mod N)` Eigenspace Splitting on `k = 2` Supersingular Curves):**
  - Across `16` `k = 2` supersingular curves $E: y^2 = x^3 + x$ ($p \equiv 3 \pmod 4$, $p \equiv -1 \pmod N$, `12..20b`), does Frobenius satisfy $\pi(P) = P$ on $G_1 = E(\mathbb{F}_p)[N]$ (`1,600/1,600`) and $\pi(Q) = -Q = [p]Q$ on $G_2 = \phi(G_1) \subset E[N](\mathbb{F}_{p^2})$ (`1,600/1,600`), verifying $G_1 \cap G_2 = \{\mathcal{O}\}$ (`16/16`) and solving `16/16` targets via the non-degenerate Tate pairing $e_N(G_1, G_2)$ `[pcc:unverified]`?
- **Q3 (Panel 3A & 3B — Cold Prime-Order `E(F_p)` Zero-Borel-Eigenvalue, `G_2` Isolation, & Division-Orbit Scalar Independence Wall):**
  - (3A) Across `28` cold prime-order $E(\mathbb{F}_p)$ curves (`12..18b`, prime $N > 19$), do `196/196` (`100.0%`) curve-prime pairs ($\ell \in \{2, 3, 5, 7, 11, 13, 17\}$) satisfy $\det(I - M_{\pi,\ell}) \equiv N \not\equiv 0 \pmod{\ell}$ (`0/196` Borel `1`-eigenvalues), with odd-prime split-vs-non-split Cartan balance matching Chebotarev (`~ 50/50`), AND at $\ell = N$ do `28/28` curves satisfy $p \not\equiv 1 \pmod N$ with exponential $k = \operatorname{ord}_N(p)$ (`min k >> 12`, `median k/N ~ 0.50`) and `0/28` curves admitting any $\mathbb{F}_p$-rational $p$-eigenvector ($G_2 \cap E(\mathbb{F}_p) = \{\mathcal{O}\}$) `[pcc:unverified]`?
  - (3B) Across `28,000` cold targets $Q = [k]G$ (`1,000` per curve), are `GL_2(F_ell)` Frobenius conjugacy classes `100.0%` target-independent (`MI = 0.000000` bits), AND do point-level $\ell$-division-polynomial Legendre residues $\left(\frac{\psi_\ell(x(Q))}{p}\right)$ ($\ell \in \{3, 5, 7\}$) leak `0/28` curves (`mean AUC ~ 0.50`, `mean MI_bc ~ 0.000` bits, `max |Z| < 3.5`, `0/28` cold solves) `[pcc:unverified]`?
- **Q4 (Panel 4 & 5 — E2E Head-to-Head Benchmarks & Core Lean 4 Formalization):**
  - Does `W = 16` negation Pollard $\rho$ verify `112/112` exact cold solves on the `28` cold curves (`12..18b`, `OLS ~ 0.50`, `O(1)` RAM) while Borel-PH (`0/28` cold), Schoof–CRT (`0/28` cold ECDLP), and `E[N]` $G_2$-eigenspace bit-width floor $\operatorname{ord}_N(p)\log_2 p$ (`OLS ~ 1.00 >> 0.50`) fail to undercut generic $\Omega(\sqrt{N})$, AND can `frob_det_one_minus_eq_order`, `prime_order_no_small_borel_eigenvalue`, `frob_eigenspaces_disjoint`, `g2_rational_iff_ord_divides`, and concrete `secp256k1` certification ($\ell \in \{2..29\}$) be proved in `>= 150` zero-`sorry` Core Lean 4 (`v4.34.1`) theorems `[pcc:unverified]`?

## 2. Panel 1: Positive Control A — `GL_2(F_ell)` Frobenius Analyzer, Schoof–CRT, & Borel Smooth-Order PH

- **(1A) Live Schoof–CRT `#E(F_p)` Recovery (`24` curves `12..18b`, `ell in {2, 3, 5, 7, 11, 13, 17}`):**
  - Construct `24` curves across `12..18b` (`3` each at `12..15b`, `4` each at `16..18b`).
  - For each $\ell \in \{2, 3, 5, 7, 11, 13, 17\}$ ($\prod \ell = 510{,}510 > 4\sqrt{2^{24}} = 16{,}384$), compute $t \bmod \ell$ directly via Schoof's algorithm in $\mathbb{F}_p[x]/(\psi_\ell(x))$ (for $\ell = 2$, $t \equiv 0 \pmod 2 \iff \deg(\gcd(x^3 + ax + b, x^p - x)) > 0$; for odd $\ell$, evaluate $\pi_p^2(x, y) + [p_\ell](x, y) = [\tau]\pi_p(x, y)$ modulo $\psi_\ell(x)$).
  - Reconstruct $t \in [-2\sqrt{p}, 2\sqrt{p}]$ via CRT and `#E(F_p) = p + 1 - t`; cross-verify against independent exact point counting (`24/24` curves, `168/168` trace residues). Classify each `M_{pi, ell}` into Borel (`1`-eigenvalue), split Cartan, non-split Cartan, or unipotent/ramified. Measure `OLS` slope of `log2(schoof_fmuls)` vs `log2(p)` (`<< 0.50`) `[pcc:unverified]`.
- **(1B) Borel-Reducible Smooth-Order Curves & EC Pohlig–Hellman (`16` curves `14..22b`, `19`-smooth `#E(F_p)`, `800` targets):**
  - Generate `16` cyclic smooth-order curves (`2` each at `14, 15, 16, 17, 18, 19, 20, 22b`) with `19`-smooth `#E(F_p)`.
  - For every curve and every $\ell \in \{2, 3, 5, 7, 11, 13, 17, 19\}$ (`128` pairs), verify `det(I - M_{pi, ell}) == 0 mod ell <-> ell | #E(F_p)` (`128/128` = `100.0%`).
  - Solve `50` targets $Q = [k]G$ per curve (`800/800` targets) via exact prime-power EC Pohlig–Hellman + CRT, verifying `[k_rec]G == Q` on `800/800` and `OLS` slope of `log2(ph_ops)` vs `log2(ord(G))` `< 0.15 << 0.50` `[pcc:unverified]`.

## 3. Panel 2: Positive Control B — `M_{pi, N} = diag(1, p mod N)` Eigenspace Splitting on `k = 2` Curves

- Corpus: `16` supersingular `k = 2` curves $E: y^2 = x^3 + x$ (`2` each at `12, 13, 14, 15, 16, 17, 18, 20b`, $p \equiv 3 \pmod 4$, $\#E(\mathbb{F}_p) = p + 1$, prime subgroup order $N \mid (p + 1)$ so $p \equiv -1 \pmod N$).
- Construct $\mathbb{F}_{p^2} = \mathbb{F}_p[i]/(i^2 + 1)$, generator $G \in G_1 = E(\mathbb{F}_p)[N]$, and distortion image $\phi(G) = (-x_G, i y_G) \in G_2 \subset E[N](\mathbb{F}_{p^2})$.
- On `100` random points per eigenspace per curve (`1,600` in $G_1$ and `1,600` in $G_2$):
  - Verify $\pi(P) = P$ on `1,600/1,600` $G_1$ points and $\pi(Q) = -Q = [p]Q$ on `1,600/1,600` $G_2$ points.
  - Verify $G_1 \cap G_2 = \{\mathcal{O}\}$ (`16/16` curves, `0` nonzero $\mathbb{F}_p$-rational points in $G_2$).
- Compute the reduced Tate pairing $e_N(P, R) = f_{N,P}(R)^{(p^2 - 1)/N} \in \mu_N(\mathbb{F}_{p^2})$ via Miller's algorithm; verify non-degeneracy $e_N(G, \phi(G)) \ne 1$, order $N$, bilinearity $e_N([k]G, \phi(G)) = e_N(G, \phi(G))^k$, and recover `k` via $\mathbb{F}_{p^2}^*$ BSGS on `16/16` targets (`[k_rec]G == Q`) `[pcc:unverified]`.

## 4. Panel 3: Cold Prime-Order `E(F_p)` Zero-Borel, `G_2` Isolation, & Division-Orbit Wall

Corpus: `28` cold prime-order $E(\mathbb{F}_p)$ curves (`4` each at `12, 13, 14, 15, 16, 17, 18b`, prime $N = \#E(\mathbb{F}_p) > 19$, $N \ne p$, ordinary $t \ne 0$).

### 4.1 Panel 3A — Zero-Borel-Eigenvalue & `G_2` Eigenspace Unreachability
- Across all `196` curve-prime pairs (`28 x 7`, $\ell \in \{2, 3, 5, 7, 11, 13, 17\}$):
  - Verify `196/196` (`100.0%`) satisfy $\det(I - M_{\pi,\ell}) \equiv N \not\equiv 0 \pmod{\ell}$ (`0/196` Borel `1`-eigenvalues, zero Pohlig–Hellman factors) and cross-verify against Schoof `t mod ell`.
  - Record exact `GL_2(F_ell)` conjugacy-class counts (for $\ell = 2$, `28/28` non-split Cartan; for odd $\ell \in \{3..17\}$, empirical split-vs-non-split Cartan fraction matching Chebotarev `~ 50/50`).
- At $\ell = N$:
  - Verify `28/28` curves have $p \not\equiv 1 \pmod N$ ($\gcd(p - 1, N) = 1$, distinct eigenvalues $\{1, p \bmod N\}$ of $M_{\pi,N}$).
  - Compute exact $k = \operatorname{ord}_N(p)$ (via exact factorization of $N - 1$), verifying `min k >> 12`, `median k/N` near `0.50`, and `0/28` curves having any $\mathbb{F}_p$-rational $p$-eigenvector ($G_2 \cap E(\mathbb{F}_p) = \{\mathcal{O}\}$) `[pcc:unverified]`.

### 4.2 Panel 3B — `GL_2(F_ell)` Curve-Invariance & Division-Orbit Scalar Independence
- Sample `1,000` cold targets $Q = [k]G$ per curve (`28,000` total across `28` curves).
- Verify `100.0%` target-invariance of `GL_2(F_ell)` Frobenius conjugacy classes (`0.000000` bits MI across `28,000` targets).
- Compute exact short-Weierstrass division-polynomial Legendre residues $r_\ell(Q) = \left(\frac{\psi_\ell(x(Q))}{p}\right) \in \{-1, +1\}$ for $\ell \in \{3, 5, 7\}$ on all `28,000` targets (`84,000` evaluations, verifying `0/84,000` zeros since $\gcd(N, \ell) = 1$).
- For every curve and $\ell \in \{3, 5, 7\}$, measure `AUC`, bias-corrected mutual information `MI_bc` (Miller–Madow, clamped `>= 0`), and two-sided `|Z|` predicting scalar parity `k mod 2`, plus the 3-bit tuple `(r_3, r_5, r_7)`: verify `0/28` curves leaked (`mean AUC ~ 0.50`, `mean MI_bc ~ 0.000` bits, `max |Z| < 3.5`, `0/28` cold solves) `[pcc:unverified]`.

## 5. Panel 4 & Panel 5: E2E Benchmarks & Core Lean 4 Formalization

- **Panel 4 (E2E Head-to-Head Benchmarks):** On the `28` cold curves (`12..18b`, `4` targets/curve = `112` targets), benchmark cycle-free `W = 16` negation Pollard $\rho$: verify `112/112` (`100.0%`) exact `[k_rec]G == Q`, `OLS` slope in `[0.42, 0.58]` (`~ 0.50`), `O(1)` RAM (`< 1 KiB`), head-to-head against Borel smooth-order PH (`16/16` smooth `OLS < 0.15` vs `0/28` cold), Schoof–CRT (`24/24` curve order vs `0/28` cold ECDLP), and `E[N]` $G_2$-eigenspace bit-width floor $\operatorname{ord}_N(p)\log_2 p$ (`OLS ~ 1.00 >> 0.50`) `[pcc:unverified]`.
- **Panel 5 (Core Lean 4 Formalization):** `lean/SerreOpenImageGl2ModEllGaloisEcWall.lean` under `leanprover/lean4:v4.34.1`, zero external dependencies (NO Mathlib), `>= 150` public constructive theorems, `0 sorry`, `[propext, Quot.sound]` only, `lake build < 15 s` `[pcc:unverified]`. Proves:
  1. `frob_det_one_minus_eq_order`: Exact $2 \times 2$ determinant identity $\det(I - M) = 1 - \operatorname{Tr}(M) + \det(M) = \#E(\mathbb{F}_p)$, proving constructively that `1` is an eigenvalue of $M_{\pi,\ell} \bmod \ell$ iff $\ell \mid \#E(\mathbb{F}_p)$;
  2. `prime_order_no_small_borel_eigenvalue`: Prime $N = \#E(\mathbb{F}_p)$ and $1 < \ell < N \implies \det(I - M_{\pi,\ell}) \not\equiv 0 \pmod{\ell}$ unconditionally;
  3. `frob_eigenspaces_disjoint` & `g2_rational_iff_ord_divides`: Whenever $p \not\equiv 1 \pmod N$ ($\gcd(p-1, N) = 1$), $G_1 \cap G_2 = \{\mathcal{O}\}$, and $G_2 \subset E(\mathbb{F}_{p^d}) \iff \operatorname{ord}_N(p) \mid d$;
  4. Concrete `secp256k1` certification: $\det(I - M_{\pi,\ell}) \equiv \text{secp256k1\_N} \not\equiv 0 \pmod{\ell}$ for all $\ell \in \{2, 3, 5, 7, 11, 13, 17, 19, 23, 29\}$, $p \not\equiv 1 \pmod N$, small-$d$ MOV immunity, and the `2^{128}` Pollard $\rho$ barrier `[pcc:unverified]`.

## 6. Invalidating & Censoring Conditions
- Any Panel 1A Schoof–CRT mismatch (`< 24/24` or `< 168/168`) or Panel 1B Borel parity / PH failure (`< 128/128` or `< 800/800`) invalidates Positive Control A.
- Any Panel 2 eigenspace check (`< 1,600/1,600` on $G_1$ or $G_2$) or Tate pairing solve failure (`< 16/16`) invalidates Positive Control B.
- Any Borel `1`-eigenvalue (`det(I - M) == 0 mod ell`) or $\mathbb{F}_p$-rational $p$-eigenvector on cold prime-order curves falsifies Panel 3A; any verified scalar leakage (`max |Z| >= 3.5` with reproducible curve bias or `MI_bc >= 0.02` bits) falsifies Panel 3B.
- Any unverified Pollard $\rho$ solve (`[k_rec]G != Q`) in Panel 4 invalidates E2E benchmarks.
- Any `sorry`, custom axiom, `native_decide`, or `lake build` failure invalidates Panel 5.
