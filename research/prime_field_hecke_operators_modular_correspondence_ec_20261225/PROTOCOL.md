# Protocol: Prime-Field `E(F_p)` Hecke Operators `T_ell` & Modular Correspondence Tate-Isogeny and Scalar-Commutativity Wall (`PRIME-HECKE-OPERATORS-MODULAR-CORRESPONDENCE-T_ELL-EC-WALL-20261225`)

- **Study ID:** `PRIME-HECKE-OPERATORS-MODULAR-CORRESPONDENCE-T_ELL-EC-WALL-20261225`
- **Expspec ID:** `EXP-PHEC-001`
- **Branch:** `research/prime-hecke-operators-modular-correspondence-ec-20261225`
- **Base Commit:** `e5fb390e21`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical number, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`, `0` clippy warnings under `-D warnings`, release tests `< 2 s`, full benchmark `< 5 s`) and pure Core Lean 4 (`lean/HeckeOperatorsModularCorrespondenceEcWall.lean`, `leanprover/lean4:v4.34.1`, NO Mathlib, `>= 165` constructive theorems, `0 sorry`, `0` custom axioms, `0` `native_decide`, `#print axioms` strictly within `[propext, Quot.sound]`, `lake build < 15 s`).

## 1. Scientific Question

Hecke operators $T_\ell$ and modular correspondences organize the arithmetic of elliptic curves across three classical settings:
1. **Modular cusp forms** $S_2(\Gamma_0(M))$, where each rational elliptic curve $E/\mathbb{Q}$ of conductor $M$ corresponds to a Hecke eigenform $f_E(q) = \sum_{n \ge 1} a_n q^n$ satisfying $T_\ell f_E = a_\ell(E) f_E$ and $T_{\ell_1} T_{\ell_2} = T_{\ell_2} T_{\ell_1}$;
2. **Supersingular isogeny graphs** over $\mathbb{F}_{p^2}$, where the Brandt adjacency matrices $B(\ell)$ satisfy exact Eichler–Deuring mass $\sum_i 1/|\operatorname{Aut}(E_i)| = (p-1)/24$, row-sum $\ell+1$, and $B(2) B(3) = B(3) B(2)$;
3. **Geometric $\ell$-isogeny correspondences** on $E(\mathbb{F}_p)$, where an $\mathbb{F}_p$-rational $\ell$-isogeny $\phi: E \to E'$ and its dual $\hat{\phi}: E' \to E$ define the geometric Hecke correspondence $T_\ell^{\mathrm{rat}}(P) = \sum_{\phi} \hat{\phi}(\phi(P))$ and the full correspondence $T_\ell(P) = \sum_{\deg \phi = \ell} \hat{\phi}(\phi(P))$.

We test rigorously whether Hecke operators $T_\ell$, modular correspondences, or multi-hop rational isogeny chains can accelerate prime-order $E(\mathbb{F}_p)$ ECDLP below Pollard $\rho$ ($\Omega(\sqrt{N})$), or whether they hit a **Tate-Isogeny & Scalar-Commutativity Wall** where:
- Every rational $\ell$-isogeny $\phi: E \to E'$ preserves exact group order $\#E'(\mathbb{F}_p) = \#E(\mathbb{F}_p) = N$ (Tate's Isogeny Theorem) and exact discrete logarithm $\phi([k]G) = [k]\phi(G)$;
- Every dual composition $\hat{\phi}(\phi(P)) = [\ell] P$ and geometric Hecke sum $T_\ell^{\mathrm{rat}}(P) = [c_\ell \cdot \ell] P$ acts purely as a global curve-level scalar endomorphism commuting with $[k]$, producing zero $k$-dependent eigenvalue separation and zero coordinate/smoothness advantage;
- Finite automorphism / CM endomorphism orbits (such as $j = 0$ cubic automorphisms $\psi(x, y) = (\omega x, y)$ with negation, orbit size $r = 6$) yield at most a strictly $O(1)$ constant-factor speedup ($\sqrt{r}$, e.g. $\sqrt{6} \approx 2.45\times$, $< 2$ bits on `secp256k1`), preserving $\Omega(\sqrt{N})$ scaling.

## 2. Five-Panel Experimental Design

### Panel 1: Positive Control A — Exact Hecke Operators $T_\ell$ on $S_2(\Gamma_0(M))$ & Supersingular Brandt Matrices $B(\ell)$
- **Panel 1A (`12` Rational Elliptic Curves $E/\mathbb{Q}$):** On Cremona minimal models `11a1`, `14a1`, `15a1`, `17a1`, `19a1`, `20a1`, `21a1`, `24a1`, `26a1`, `27a1`, `32a1`, `37a1`, compute exact Frobenius traces $a_p(E) = p + 1 - \#E(\mathbb{F}_p)$ for all primes $p \le 97$, assemble the multiplicative Hecke $q$-expansion $f_E(q) = \sum_{n \ge 1} a_n q^n$, and verify `100%`:
  - Exact Hecke eigenform identity $(T_\ell f_E)(n) = a_{\ell n} + \ell a_{n/\ell} = a_\ell a_n$ for all $n \in \{1 \dots 60\}$ and $\ell \in \{2, 3, 5, 7\}$ with $\ell \nmid M$;
  - Exact Hecke commutativity $(T_{\ell_1} T_{\ell_2} f_E)(n) = (T_{\ell_2} T_{\ell_1} f_E)(n)$ for all good pairs $\ell_1, \ell_2 \in \{2, 3, 5, 7\}$ and $n \in \{1 \dots 60\}$;
  - Exact Ramanujan–Petersson bound $a_p(E)^2 \le 4p$ on `100%` of good primes $p \le 97$.
- **Panel 1B (`12` Supersingular Primes $p \in \{37, 43, 47, 53, 59, 67, 71, 79, 83, 89, 101, 107\}$):** Enumerate all supersingular $j$-invariants over $\mathbb{F}_{p^2}$ via Vélu $2$- and $3$-isogeny BFS starting from a verified supersingular curve (Hasse invariant polynomial / known $j \in \{0, 1728\}$), assemble exact Brandt adjacency matrices $B(2)$ and $B(3)$, and verify `100%` across all `12` primes:
  - Exact Eichler–Deuring mass formula $\sum_i \frac{1}{|\operatorname{Aut}(E_i)|} = \frac{p - 1}{24}$ in exact integer/rational arithmetic;
  - Exact row-sums `3` for $B(2)$ and `4` for $B(3)$ on every vertex;
  - Exact weighted detailed-balance symmetry $w_k B(\ell)_{i,k} = w_i B(\ell)_{k,i}$ where $w_i = |\operatorname{Aut}(E_i)|/2 \in \{1, 2, 3\}$;
  - Exact Hecke matrix commutativity $B(2) B(3) = B(3) B(2)$.

### Panel 2: Positive Control B — Geometric Vélu $\ell$-Isogeny Correspondence $\hat{\phi} \circ \phi = [\ell]$ & CM Endomorphism Orbit Reduction
- **Panel 2A (`24` Ordinary Curves `12..18b` with Rational $\ell$-Torsion, $\ell \in \{2, 3, 5\}$):** Across `24` ordinary curves (`8` each for $\ell \in \{2, 3, 5\}$, `100` points/curve = `2,400` points), construct exact Vélu $\ell$-isogeny $\phi: E \to E'$ and exact dual $\hat{\phi}: E' \to E$ (via Kohel–Vélu on $\ker \hat{\phi} \subset E'[\ell]$ with exact rescaling $\iota(x, y) = (\ell^{-2}x, \ell^{-3}y)$), verifying `100%`:
  - Exact homomorphism $\phi(P + Q) = \phi(P) + \phi(Q)$ (`2,400/2,400`);
  - Exact dual identity $\hat{\phi}(\phi(P)) = [\ell] P$ (`2,400/2,400`);
  - Exact order preservation $\#E'(\mathbb{F}_p) = \#E(\mathbb{F}_p)$ (`24/24`, Tate's Isogeny Theorem).
- **Panel 2B (`12` Prime-Order $j = 0$ Curves `12..18b`, $p \equiv 1 \pmod 3$, CM/GLV Orbit Rho):** Verify exact $\psi([k]G) = [\lambda k \bmod N]G$ for $\psi(x, y) = (\omega x, y)$ on `100` scalars/curve (`1,200/1,200`), and run live Pollard $\rho$ (`8` targets/curve = `96` targets) under three equivalence modes: (i) raw rho (orbit size `1`), (ii) negation-only rho (orbit size `2`), and (iii) CM + negation 6-orbit rho (orbit size `6`). Verify `96/96` exact `[k_rec]G == Q` on all three modes, measure the constant-factor speedup (`~ sqrt(3) = 1.73x` over negation-only, `~ sqrt(6) = 2.45x` over raw), and verify OLS log-log slope `~ 0.50` across all three (strictly $O(1)$ factor, never sub-rho).

### Panel 3A: Cold Prime-Order `E(F_p)` Geometric Hecke Scalar-Commutativity & Zero-Information Wall
- **Corpus:** `28` cold prime-order ordinary $E(\mathbb{F}_p)$ curves (`4` curves per bitwidth `12, 13, 14, 15, 16, 17, 18`, $j \notin \{0, 1728\}$, prime order $N = \#E(\mathbb{F}_p) \neq p$) admitting at least one $\mathbb{F}_p$-rational $\ell$-isogeny for a small Elkies prime $\ell \in \{3, 5, 7, 11\}$ (with kernel polynomial $h(x) \in \mathbb{F}_p[x]$ dividing $\psi_\ell(x)$, evaluated via exact Kohel–Vélu formulas over $\mathbb{F}_p$).
- **Probes (`1,000` targets/curve = `28,000` points):**
  - Exact homomorphism $\phi([k]G) = [k]\phi(G)$ (`28,000/28,000`);
  - Exact dual identity $\hat{\phi}(\phi(P)) = [\ell] P$ (`28,000/28,000`) and exact geometric Hecke scalar identity $T_\ell^{\mathrm{rat}}(P) = \sum_j \hat{\phi}_j(\phi_j(P)) = [c_\ell \cdot \ell] P$ (`28,000/28,000`);
  - Exact order invariance $\#E'(\mathbb{F}_p) = \#E(\mathbb{F}_p) = N$ (`28/28`, `0/28` lose prime order);
  - Coordinate/trace statistical probe on $x(\phi(Q))$ and $x(T_\ell^{\mathrm{rat}}(Q))$ vs $x(Q)$: `ROC-AUC(LSB(k))` (centered at `0.50`), Miller–Madow bias-corrected mutual information `MI_bc` (`8 x 8` bins, bits), and normalized correlation `Z`-scores (`max |Z| < 3.5` across all `28` curves, `0/28` leaking curves, `0/28` sub-rho Hecke solves).

### Panel 3B: Multi-Hop Hecke Isogeny-Chain Smoothness & Coordinate Invariance (`28` Cold Curves)
- Walk non-backtracking `3`-hop rational Elkies isogeny chains $E_0 \xrightarrow{\phi_1} E_1 \xrightarrow{\phi_2} E_2 \xrightarrow{\phi_3} E_3$ on all `28` cold curves (`84` hops total):
  - Verify exact 3-hop homomorphism $\Phi_3([k]G) = [k]\Phi_3(G)$ (`28,000/28,000`) and exact order invariance `#E_r(F_p) = N` (`84/84` hops);
  - Measure $B$-smoothness fraction of $x(\Phi_3(Q))$ vs $x(Q)$ ($B = \max(5, \lfloor\sqrt{p}/2\rfloor)$) and `LSB(k)` `ROC-AUC` on $E_3$ vs $E_0$: verify `|Welch Z| < 3.0` and `0/28` curves enriched or leaking.

### Panel 4: E2E Head-to-Head Benchmark (`W = 16` Negation Pollard $\rho$ on $E_0$ vs Hecke-Isogenous $E_1$)
- Across all `28` cold curves (`4` targets/curve = `112` targets), run `W = 16` negation-folded Pollard $\rho$ on BOTH original $(E_0, G, Q)$ and Hecke-isogenous $(E_1, \phi(G), \phi(Q))$:
  - Verify `112/112` exact `[k_rec]G == Q` solves on $E_0$ and `112/112` exact matching solves on $E_1$;
  - Verify `O(1)` working memory (`< 1 KiB`, `< 1024 B`);
  - Verify OLS log-log step slope `~ 0.50` on BOTH $E_0$ and $E_1$, statistically indistinguishable step counts (`|Welch Z| < 2.5`), and `0/28` cold Hecke/modular-correspondence solves.

### Panel 5: Pure Core Lean 4 Formalization (`lean/HeckeOperatorsModularCorrespondenceEcWall.lean`)
- **`>= 165`** public constructive theorems (`leanprover/lean4:v4.34.1`, NO Mathlib, `0 sorry`, `0` custom axioms, `0` `native_decide`, `#print axioms` strictly within `[propext, Quot.sound]`, `timeout 15 lake build`).
- Formalizes: Hecke multiplicative identities & commutativity $T_{\ell_1} T_{\ell_2} = T_{\ell_2} T_{\ell_1}$; Brandt matrix symmetry, row-sum, commutativity, & Eichler–Deuring mass; Tate isogeny order- and DLP-preservation; scalar-commutativity zero-information obstruction wall; finite automorphism/CM orbit $\Omega(\sqrt{N/r})$ lower bound; and concrete `secp256k1` ($j = 0$, $r = 6$, $\log_2(\sqrt{6}) < 2$ bits leaving $> 126$ bits of rho hardness).

## 3. Invalidating & Censoring Conditions
- Any Panel 1A/1B identity failure (`< 100%`) or Panel 2A/2B verification failure (`!= 2,400/2,400`, `!= 24/24`, `!= 1,200/1,200`, or `!= 96/96`) invalidates the positive controls.
- Any cold curve failing primality, `[N]G == O`, or rational isogeny self-verification invalidates Panels 3–4.
- Any Panel 4 rho solve failing `[k_rec]G == Q` (`!= 112/112` on $E_0$ or $E_1$) invalidates Panel 4.
- Any `sorry`, custom axiom, or `native_decide` in Lean 4 invalidates Panel 5.
- Any timed-out command is recorded censored and never silently dropped.
