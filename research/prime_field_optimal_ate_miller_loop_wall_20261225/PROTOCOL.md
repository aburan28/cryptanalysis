# Protocol: Optimal-Ate / Tate Miller-Loop Pairing Transfer, Trivial-Codomain Collapse $\mathbb{F}_p^* / (\mathbb{F}_p^*)^N = \{1\}$, and the Huge-Embedding-Degree Wall on Prime-Order $E(\mathbb{F}_p)$ (`PRIME-ELLIPTIC-CURVE-PAIRING-OPTIMAL-ATE-MILLER-LOOP-WALL-20261225`)

- **Study ID:** `PRIME-ELLIPTIC-CURVE-PAIRING-OPTIMAL-ATE-MILLER-LOOP-WALL-20261225`
- **Expspec ID:** `EXP-PATE-001`
- **Branch:** `research/prime-optimal-ate-miller-loop-ec-20261225`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, slope, correlation, MI, AUC, Z-score, or timing claim in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

## 1. Scientific Motivation & Research Questions

On pairing-friendly elliptic curves of small embedding degree $k = \operatorname{ord}_N(p) \le 12$, the **Tate pairing** $e_N(P, Q) = f_{N, P}(Q)^{(p^k - 1)/N}$ and its Frobenius-shortened **Ate / Optimal-Ate pairing** $a_T(Q, P) = f_{t-1, Q}(P)^{(p^k - 1)/N}$ (with shortened Miller loop $\log_2(|t - 1|) \approx \frac{1}{\varphi(k)} \log_2(N)$) transport $E(\mathbb{F}_p)$ ECDLP homomorphically into the multiplicative subgroup $\mu_N \subset \mathbb{F}_{p^k}^*$, where index calculus (`T_2` $\mathbb{Z}[i]$ quadratic line sieve / `NFS` / `exTNFS`) runs in subexponential time, and decide `DDH` in `O(log p)` group operations (`[pcc:unverified]`).

This campaign methodically tests and formally separates **why** neither the full Miller function $f_{N, P}(Q)$, the shortened Ate Miller function $f_{t-1, P}(Q)$, nor raw final-exponentiation-free Miller line evaluations transfer or leak the discrete logarithm $k$ on cold prime-order $E(\mathbb{F}_p)$ curves:

- **Q1 (Panel 1 — Positive Control A: Live Miller Tate & Shortened Ate Pairings + Sub-Rho $\mathbb{F}_{p^2}^*$ Transfer):** On `16` $k = 2$ supersingular curves (`12..20b`, $p = 4N - 1$, $E: y^2 = x^3 + x$, distortion map $\phi(x, y) = (-x, iy)$) and `12` $k = 3$ MNT pairing-friendly curves (`10..16b`, $p = 12\ell^2 - 1$, $t = -1 \pm 6\ell$, $N = p + 1 - t \mid (p^2 + p + 1)$), do zero-dep Rust Miller line-function evaluators over $\mathbb{F}_p, \mathbb{F}_{p^2}, \mathbb{F}_{p^3}$ verify `100.0%` non-degeneracy & bilinearity across `1,600/1,600` ($k = 2$) and `600/600` ($k = 3$) pairs, exact Ate-vs-Tate consistency ($a_T(Q, P)^{c_T} = e_N(Q, P)^m$ with $\log_2(|t - 1|) < \log_2(N)$ on `12/12` $k = 3$ curves), AND `16/16` live Tate-pairing + $T_2(\mathbb{F}_p)$ $\mathbb{Z}[i]$ 1LP quadratic-line-sieve index calculus solves at strictly sub-rho `OLS < 0.32 << 0.50` (`[pcc:unverified]`)?
- **Q2 (Panel 2 — Positive Control B: Live `O(log p)` Pairing `DDH` Oracle):** Across `16` $k = 2$ curves (`1,600` tuples = `800` true + `800` random) and `12` $k = 3$ MNT curves (`600` co-DDH tuples = `300` true + `300` random), does the pairing `DDH` oracle decide `1,600/1,600` (`100.0%`) and `600/600` (`100.0%`) tuples with `OLS` in $\log_2(p)$ `~ 0.08 << 0.50` (`[pcc:unverified]`)?
- **Q3 (Panels 3A & 3B — Cold $E(\mathbb{F}_p)$ Trivial-Codomain $\mathbb{F}_p^* / (\mathbb{F}_p^*)^N = \{1\}$, Huge Embedding-Degree Wall & Raw Miller Independence):** Across `28` cold prime-order $E(\mathbb{F}_p)$ curves (`12..18b`, `28,000` cold targets $Q = [k]G$), do `28/28` curves satisfy $\gcd(N, p^d - 1) = 1$ for all $d \in \{1, 2, 3, 4, 6, 12\}$ with $\operatorname{ord}_N(p) \gg 12$ (median $\operatorname{ord}_N(p)/N \sim 0.50$), do `28,000/28,000` (`100.0%`) satisfy $f_{N, G}(Q)^{p-1} \equiv 1 \pmod p$ and $f_{N, G}(Q) \equiv (f_{N, G}(Q)^{N^{-1} \bmod (p-1)})^N \pmod p$ (constructive proof that $\mathbb{F}_p^* / (\mathbb{F}_p^*)^N = \{1\}$) with `> 99.9%` raw bilinearity failures, AND do raw Miller outputs $f_{N, G}(Q), f_{t-1, G}(Q), f_{3, G}(Q), f_{5, G}(Q)$ and their Legendre symbols yield `0/28` leaks (`AUC ~ 0.50`, `MI_bc ~ 0.000` bits, `max |Z| < 3.5`), `0/28` cold `DDH` breaks, and `0/28` (`0/112`) cold solves (`[pcc:unverified]`)?
- **Q4 (Panels 4 & 5 — E2E Head-to-Head Benchmarks & Core Lean 4 Formalization):** Does `W = 16` negation Pollard $\rho$ verify `112/112` exact cold solves (`OLS ~ 0.50`, `O(1)` RAM) while cold $\mathbb{F}_{p^k}$ single-element representation bit-width $k \log_2(p)$ scales at `OLS ~ 1.00 >> 0.50` and both `T_2` IC and raw-Miller probes fail `0/28` cold curves, AND can $\mathbb{F}_{p^d}^* / (\mathbb{F}_{p^d}^*)^N = \{1\}$ for $\gcd(N, p^d - 1) = 1$, the embedding-degree divisibility criterion, Ate Frobenius eigenvalue $p \equiv t - 1 \pmod N$, bit-width lower bound, and concrete `secp256k1` certification across $d \in \{1, 2, 3, 4, 6, 8, 12\}$ + `2^{128}` Pollard $\rho$ barrier be formally proved in `>= 150` zero-`sorry` Core Lean 4 (`v4.34.1`) theorems (`[pcc:unverified]`)?

## 2. Panel 1: Positive Control A — Live Miller Tate & Shortened Ate Pairings + Sub-Rho $\mathbb{F}_{p^2}^*$ Transfer

- **Corpus A (`16` $k = 2$ curves, `panel1_k2_curve_gen`):** `2` each at `12, 13, 14, 15, 16, 17, 18, 20b`, primes $p = 4 N - 1 \equiv 3 \pmod 4$ with $N$ prime, supersingular curve $E: y^2 = x^3 + x$ ($\#E(\mathbb{F}_p) = p + 1 = 4 N$, $t = 0$, $k = 2$), $\mathbb{F}_{p^2} = \mathbb{F}_p[i]/(i^2 + 1)$, distortion map $\phi(x, y) = (-x, i y) \in G_2 = \ker(\pi - [p])$.
  - **Bilinearity (`1,600` pairs, `panel1_k2_bilin_pairs`):** `100` random `(a, b)` pairs per curve verifying $e_N([a]P, \phi([b]Q)) = e_N(P, \phi(Q))^{a b \bmod N}$ and $e_N(P, \phi(P)) \ne 1$.
  - **Live $T_2(\mathbb{F}_p)$ $\mathbb{Z}[i]$ 1LP Quadratic-Line-Sieve IC (`16` targets, `panel1_k2_ic_targets`):** Transfer `g = e_N(G, phi(G))` and `h = e_N(Q, phi(G))` via live Tate pairing; solve DLP in $\mu_N \subset \mathbb{F}_{p^2}^* / \mathbb{F}_p^*$ via 2D Gauss–Lagrange lattice reduction + quadratic line sieve over Gaussian primes $q \equiv 1 \pmod 4 \le B$ with 1-large-prime birthday matching + incremental echelon elimination over $\mathbb{F}_N$ + sieved target descent; verify `[k_rec]G == Q` on `16/16` (`100.0%`) curves, `OLS(grp+LA ops vs log2(N)) < 0.32 << 0.50`, and compare against matched `W = 16` negation Pollard $\rho$ (`16/16` verified) (`[pcc:unverified]`).
- **Corpus B (`12` $k = 3$ MNT curves, `panel1_k3_curve_gen`):** `12` prime-order MNT $k = 3$ curves spanning `10..16b` ($p = 12\ell^2 - 1$, $t = -1 \pm 6\ell$, prime $N = p + 1 - t \mid (p^2 + p + 1)$), constructed over $\mathbb{F}_{p^3} = \mathbb{F}_p[v]/(v^3 + c_1 v + c_0)$ irreducible with explicit $G_2 = E(\mathbb{F}_{p^3})[N] \cap \ker(\pi - [p])$ generator via cofactor clearing + trace-zero projection $Q = \pi(S) - S$.
  - **Bilinearity & Ate-vs-Tate Consistency (`600` pairs, `panel1_k3_bilin_pairs`):** `50` random `(a, b)` pairs per curve verifying `100.0%` non-degeneracy and bilinearity of BOTH full Tate $e_N(Q, P) = f_{N, Q}(P)^{(p^3 - 1)/N}$ and shortened Ate $a_T(Q, P) = f_{T, Q}(P)^{(p^3 - 1)/N}$ ($T = t - 1$), exact algebraic identity $a_T(Q, P)^{c_T} = e_N(Q, P)^m$ ($c_T = 3 T^2 \bmod N$, $m = (T^3 - 1)/N$), and shortened loop ratio $\log_2(|t - 1|) / \log_2(N) < 0.65$ (`12/12` curves) (`[pcc:unverified]`).

## 3. Panel 2: Positive Control B — Live `O(log p)` Pairing `DDH` Oracle

- Across the `16` $k = 2$ curves (`100` tuples/curve = `800` true + `800` random, `panel2_k2_ddh_tuples`): test `e_N([a]G, phi([b]G)) == e_N(G, phi([c]G))`, verifying `1,600/1,600` (`100.0%`) exact DDH decisions (`0` FP, `0` FN) with pairing `ops` `OLS` in $\log_2(p)$ `~ 0.08` (`<= 0.15 << 0.50`) (`[pcc:unverified]`).
- Across the `12` $k = 3$ MNT curves (`50` tuples/curve = `300` true + `300` random, `panel2_k3_ddh_tuples`): test `a_T([a]Q, [b]P) == a_T(Q, [c]P)`, verifying `600/600` (`100.0%`) exact co-DDH decisions via the shortened Ate loop (`[pcc:unverified]`).

## 4. Panel 3: Cold Prime-Order $E(\mathbb{F}_p)$ Trivial-Codomain & Raw-Miller Wall (`28` Curves, `12..18b`, `28,000` Targets)

Corpus: `28` cold ordinary prime-order $E(\mathbb{F}_p)$ curves (`4` each at `12, 13, 14, 15, 16, 17, 18b`, prime order $N = \#E(\mathbb{F}_p)$, `panel3_cold_curve_gen`).

### 4.1 Panel 3A — Trivial-Codomain $\mathbb{F}_p^* / (\mathbb{F}_p^*)^N = \{1\}$ & Huge Embedding-Degree Wall
- Verify `28/28` curves satisfy $\gcd(N, p^d - 1) = 1$ for all $d \in \{1, 2, 3, 4, 6, 12\}$ and compute exact $k = \operatorname{ord}_N(p)$ (verifying $\operatorname{ord}_N(p) \gg 12$, median $\operatorname{ord}_N(p)/N \sim 0.50$) (`[pcc:unverified]`).
- Across `28,000` cold targets (`1,000`/curve, `panel3a_cold_targets`), evaluate $f_{N, G}(Q) \bmod p$ and $f_{t-1, G}(Q) \bmod p$ directly in $\mathbb{F}_p^*$:
  - Verify `28,000/28,000` (`100.0%`) satisfy $f_{N, G}(Q)^{p-1} \equiv 1 \pmod p$ AND $f_{N, G}(Q) \equiv (f_{N, G}(Q)^{e})^N \pmod p$ where $e = N^{-1} \bmod (p - 1)$ (every output is ALREADY an $N$-th power in $\mathbb{F}_p^*$, constructively demonstrating $\mathbb{F}_p^* / (\mathbb{F}_p^*)^N = \{1\}$) (`[pcc:unverified]`).
  - Across `28,000` random pairs (`1,000`/curve, `panel3a_raw_bilin_pairs`), verify `> 99.9%` raw multiplicative bilinearity/homomorphism failures for BOTH $f_{N, G}$ and $f_{t-1, G}$ without final exponentiation (`[pcc:unverified]`).

### 4.2 Panel 3B — Raw Miller-Output $f_{s, G}(Q)$ & Ate-Loop Residue Independence Wall
- Across the same `28` cold curves (`28,000` targets, `panel3b_miller_probes`), probe `f_{N, G}(Q)`, `f_{t-1, G}(Q)`, `f_{3, G}(Q)`, `f_{5, G}(Q)` and their Legendre symbols `(f_{s, G}(Q)/p)`:
  - Compute high-bit ROC `AUC`, Miller–Madow bias-corrected `MI_bc` (`8 x 8` quantile bins), and Legendre-symbol high-bit Z-score `|Z|`.
  - Test raw-Miller cold `DDH` (`2,800` tuples = `100`/curve, `panel3b_cold_ddh_tuples`).
  - Verify `0/28` curves leak (`mean AUC in [0.48, 0.52]`, `mean MI_bc < 0.015` bits, pooled `MI_bc ~ 0.000` bits, `max |Z| < 3.5`), `0/28` cold `DDH` breaks (`DDH` accuracy `~ 50%`), and `0/28` (`0/112`) cold solves (`[pcc:unverified]`).

## 5. Panel 4: E2E Head-to-Head Benchmarks

Across all `28` cold prime-order $E(\mathbb{F}_p)$ curves (`12..18b`, `4` targets/curve = `112` instances, `panel4_cold_rho_targets`):
1. `W = 16` negation Pollard $\rho$: verify `112/112` exact `[k_rec]G == Q`, `OLS in [0.42, 0.58]` (`~ 0.50`), `O(1)` RAM (`576 B`).
2. Live `k = 2` Tate/Ate $T_2$ IC: `16/16` (`OLS < 0.32`) on `k = 2` control vs `0/28` (`0/112`) on cold $E(\mathbb{F}_p)$.
3. Cold raw-Miller / Ate probes: `0/28` (`0/112`) solves.
4. Cold $\mathbb{F}_{p^k}$ single-element representation bit-width $k \log_2(p)$: `OLS ~ 1.00 >> 0.50` across `12..18b`, orders of magnitude worse than Pollard $\rho$ at `18b` (`[pcc:unverified]`).

## 6. Panel 5: Core Lean 4 Formalization

File: `lean/OptimalAteMillerLoopEcWall.lean`, toolchain `leanprover/lean4:v4.34.1`, zero external dependencies (NO Mathlib), `>= 150` public constructive theorems, `0 sorry`, zero custom axioms / `native_decide`, standard axioms `[propext, Quot.sound]` only, `lake build < 15 s` (`[pcc:unverified]`). Proves:
1. Exact triviality of Tate/Ate codomain (`tate_codomain_trivial_of_coprime`): $\gcd(N, p^d - 1) = 1 \implies \forall a,\; (a^e)^N = a$ and $\mathbb{F}_{p^d}^* / (\mathbb{F}_{p^d}^*)^N = \{1\}$ for every $d < k = \operatorname{ord}_N(p)$;
2. Exact embedding-degree divisibility criterion ($N \mid (p^d - 1) \iff \operatorname{ord}_N(p) \mid d$);
3. Ate Frobenius-eigenvalue identity ($p \equiv t - 1 \pmod N$ on $G_2$ vs $\pi = \mathrm{id}$ on $G_1 = E(\mathbb{F}_p)$) and MNT $k = 3$ loop-shortening identities;
4. Trivial-codomain bilinear collapse & pairing-DDH equivalence;
5. Exact bit-width lower bound $d \log_2(p)$ for a single $\mathbb{F}_{p^d}$ element;
6. Concrete `secp256k1` certification: $\gcd(\text{secp256k1\_N}, \text{secp256k1\_P}^d - 1) = 1$ for all $d \in \{1, 2, 3, 4, 6, 8, 12\}$ and `2^{128}` Pollard $\rho$ barrier (`[pcc:unverified]`).

## 7. Invalidating & Censoring Conditions
- Any Panel 1 bilinearity failure (`< 1,600/1,600` $k = 2$ or `< 600/600` $k = 3$), Ate-vs-Tate mismatch, `< 16/16` $T_2$ IC solves, or $T_2$ IC `OLS >= 0.32` invalidates Positive Control A.
- Any Panel 2 `DDH` misclassification (`< 1,600/1,600` $k = 2$ or `< 600/600` $k = 3$) or `OLS >= 0.20` invalidates Positive Control B.
- Any unverified Pollard $\rho$ solve (`[k_rec]G != Q`) in Panel 1 or Panel 4 invalidates E2E benchmarks.
- Any `sorry`, custom axiom, `native_decide`, or `lake build` failure invalidates Panel 5.
