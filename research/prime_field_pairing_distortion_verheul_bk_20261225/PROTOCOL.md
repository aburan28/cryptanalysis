# Protocol: Prime-Field `E(F_p)` Weil/Tate/Ate Pairing Degeneracy, Verheul's Ordinary Distortion-Map Impossibility, Balasubramanian–Koblitz `k = ord_N(p)` Explosion & Truncated-Miller `F_p` Audit (`PRIME-PAIRING-DISTORTION-VERHEUL-BK-20261225`)

- **Study ID:** `PRIME-PAIRING-DISTORTION-VERHEUL-BK-20261225`
- **Expspec ID:** `EXP-PPDV-001`
- **Branch:** `research/prime-pairing-distortion-verheul-bk-20261225`
- **Base Commit:** `548d30322e`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical number, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) with live exact Miller-loop implementations over `F_p` and `F_{p^k}` (zero mocks), plus zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 55` constructive theorems, `0 sorry`, standard axioms only).

## 1. Research Questions

Weil, Tate, and Ate pairings reduce ECDLP in $E(\mathbb{F}_p)[r]$ to finite-field DLP in $\mu_r(\mathbb{F}_{p^k}^*)$ (MOV / Frey–Rück transfer), which is subexponential when the embedding degree $k = \operatorname{ord}_r(p)$ is small and has a self-pairing when a non-$\mathbb{F}_p$-rational distortion map exists. We systematically audit all pairing-transfer, distortion-map, embedding-degree, and truncated $\mathbb{F}_p$-only Miller-function pathways for random prime-order $E(\mathbb{F}_p)$:

- **Q1 (Panel 1 — Live Positive Controls: Supersingular `k = 2` Distortion Transfer & Ordinary `k in {2, 3, 4, 6}` MOV/Frey–Rück Transfer):** Does our zero-dependency Rust Miller-loop engine achieve `100.0%` non-degeneracy, `100.0%` bilinearity, and `100.0%` (`64/64`) live end-to-end MOV transfer inside $\mu_r(\mathbb{F}_{p^2}^*)$ on `16` supersingular $E: y^2 = x^3 + x$ curves (`14..22b`, distortion map $\phi(x, y) = (-x, i y)$), AND `100.0%` non-degeneracy/bilinearity/MOV transfer with `R in E(F_{p^k})[r] \ E(F_p)[r]` alongside `100.0%` self-pairing degeneracy $e_r(P, \psi(P)) = 1$ for every $\mathbb{F}_p$-rational endomorphism $\psi \in \{\mathrm{id}, -1, \omega, i\}$ across `16` ordinary pairing-friendly curves ($k \in \{2, 3, 4, 6\}$, `14..20b`) `[pcc:unverified]`?
- **Q2 (Panel 2 — Verheul Commutative-`End(E)` Self-Pairing Annihilation & Balasubramanian–Koblitz `k = ord_N(p)` Explosion):** Across `32` ordinary curves (`j = 0`, `j = 1728`, explicit degree-2 Vélu CM $D = -8$ endomorphism $\psi = \sqrt{-2}$, and generic ordinary), does EVERY $\psi \in \operatorname{End}(E)$ commute with $\operatorname{Frob}_p$, preserve $E(\mathbb{F}_p)[r]$, act as a scalar $[\lambda_\psi]$ on $\langle P \rangle$, and annihilate both the live reduced Tate and Weil self-pairings (`100.0%` $e_r(P, \psi(P)) = 1, w_r(P, \psi(P)) = 1$)? And across `2,048` random prime-order $E(\mathbb{F}_p)$ curves (`12..24b`), does the exact embedding degree $k = \operatorname{ord}_N(p)$ grow linearly ($k = \Theta(N)$, OLS slope of $\log_2 k$ vs $\log_2 N$ near `1.00`), match Artin's primitive-root density `~0.37395` at $k = N - 1$, and drive both $\log_2(p^k)$ and $L_{p^k}(1/3)$ super-exponentially above $O(\sqrt{N})$ Pollard $\rho$ `[pcc:unverified]`?
- **Q3 (Panel 3 — Truncated / Unexponentiated `F_p`-Only Miller Function Audit):** On `32` prime-order $E(\mathbb{F}_p)$ curves (`12..20b`, `32,768` points across `6` loop lengths $m \in \{3, 5, 7, 16, 32, |t-1|\}$), does evaluating raw $\mathbb{F}_p$-only Miller functions $f_{m, P}(Q)$ without $\mathbb{F}_{p^k}$ extension or final exponentiation: (i) fail bilinearity at the exact uniform rate $1 - 1/p$ vs `0%` in Controls 1A/1B, (ii) show zero correlation, mutual information, or Walsh bias with $k \bmod N$ (`max |Z| < 2.0` pooled vs `200`-permutation null), and (iii) yield zero $m = 2$ relation-rate boost for a Miller-smooth factor base $B_{\text{mil}} = \{Q : f_{m,P}(Q) < p/8\}$ vs matched random factor base (`|Z| < 2.0`), while `64/64` verified `miller_fb_ic` solves lose strictly to `64/64` verified $W = 16$ Pollard $\rho$ solves `[pcc:unverified]`?
- **Q4 (Panel 4 — Constructive Core Lean 4 Formalization):** Can alternating-bilinear self-pairing degeneracy, Verheul's commutative-endomorphism distortion-map impossibility theorem (plus its converse necessity of non-commuting endomorphisms), exact MOV/Frey–Rück reduction soundness & uniqueness, and Balasubramanian–Koblitz extension-field representation lower bounds ($\Omega(N \log p) \gg \Omega(\sqrt{N})$) be proved constructively in zero-dependency core Lean 4 (`v4.34.1`, `>= 55` theorems, `0 sorry`, standard axioms only) `[pcc:unverified]`?

## 2. Panel 1 — Live Positive Controls (`k = 2` Supersingular & `k in {2, 3, 4, 6}` Ordinary)

### 2.1 Control 1A: Supersingular Distortion-Map Pairing (`16` Primes `14..22b`, `64` Live MOV Solves)
- Curve family: $E / \mathbb{F}_p: y^2 = x^3 + x$ with $p = 4r - 1 \equiv 3 \pmod 4$ where both $p$ and $r$ are prime, across `16` primes with bit-lengths `[14, 14, 15, 15, 16, 16, 17, 17, 18, 18, 19, 19, 20, 20, 21, 22]`.
- Group structure: $\#E(\mathbb{F}_p) = p + 1 = 4r$, trace $t = 0$, $k = \operatorname{ord}_r(p) = 2$, extension field $\mathbb{F}_{p^2} = \mathbb{F}_p[i]/(i^2 + 1)$, distortion map $\phi(x, y) = (-x, i y) \in E(\mathbb{F}_{p^2})[r] \setminus E(\mathbb{F}_p)[r]$.
- Exact Miller loop: compute reduced Tate pairing $\hat{e}(P, Q) = f_{r, P}(\phi(Q))^{(p^2 - 1)/r} \in \mu_r(\mathbb{F}_{p^2}^*)$ with exact numerator/denominator line evaluation.
- For `4` deterministic scalar-blind targets $Q_j = [k_j] P$ per prime (`64` total):
  1. Verify non-degeneracy: $g = \hat{e}(P, P) \ne 1$ and $g^r = 1$ (exact order $r$).
  2. Verify bilinearity: $\hat{e}(P, Q_j) == g^{k_j}$.
  3. Solve $g^{k_{\text{rec}}} = \hat{e}(P, Q_j)$ live inside $\mu_r(\mathbb{F}_{p^2}^*)$ via BSGS (blind to $k_j$) and verify $[k_{\text{rec}}] P == Q_j$ on $E(\mathbb{F}_p)$.

### 2.2 Control 1B: Ordinary Small-Embedding-Degree Curves (`16` Curves, `k in {2, 3, 4, 6}`, `14..20b`)
- Construct `4` ordinary curves each for $k = 2, 3, 4, 6$ at `14, 16, 18, 20` bits via exact Cocks–Pinch CM construction:
  - $k \in \{2, 4\}$: $D = 4$ ($j = 1728$, $E: y^2 = x^3 + A x$, $p \equiv 1 \pmod 4$, $\mathbb{F}_p$-rational endomorphisms $\psi \in \{\mathrm{id}, -1, i, -i\}$).
  - $k \in \{3, 6\}$: $D = 3$ ($j = 0$, $E: y^2 = x^3 + B$, $p \equiv 1 \pmod 3$, $\mathbb{F}_p$-rational endomorphisms $\psi \in \{\mathrm{id}, -1, \omega, \omega^2\}$).
- Construct explicit irreducible binomial extension $\mathbb{F}_{p^k} = \mathbb{F}_p[u]/(u^k - \beta)$, sample exact $\mathbb{G}_2$ generator $R \in E(\mathbb{F}_{p^k})[r] \setminus E(\mathbb{F}_p)[r]$ via Frobenius projection $R = \operatorname{Frob}_p(R_0) - R_0$, and verify:
  1. Reduced Tate pairing $e_r(P, R) = f_{r, P}(R)^{(p^k - 1)/r} \in \mu_r(\mathbb{F}_{p^k}^*)$ is `100.0%` non-degenerate ($e_r(P, R) \ne 1$, order $r$), `100.0%` bilinear ($e_r([k]P, R) == e_r(P, R)^k$), and solves `64/64` live MOV transfers inside $\mu_r(\mathbb{F}_{p^k}^*)$ (`[k_rec]P == Q`).
  2. For EVERY $\mathbb{F}_p$-rational endomorphism $\psi \in \{\mathrm{id}, -1, \omega, \omega^2, i, -i\}$ defined on the curve, the divisor-shifted exact reduced Tate pairing $e_r(P, \psi(P)) = (f_{r, P}(\psi(P) + S) / f_{r, P}(S))^{(p^k - 1)/r}$ equals `1` identically (`100.0%` self-pairing degeneracy).

## 3. Panel 2 — Verheul Impossibility (`32` Curves) & Balasubramanian–Koblitz Census (`2,048` Curves)

### 3.1 Panel 2A: Verheul Commutative-`End(E)` Self-Pairing Annihilation (`32` Ordinary Curves)
- Four ordinary curve families (`8` curves each, `14..20b`):
  1. `j0_cm3` ($y^2 = x^3 + B$, $\psi \in \{\mathrm{id}, -1, \omega, \omega^2\}$),
  2. `j1728_cm4` ($y^2 = x^3 + A x$, $\psi \in \{\mathrm{id}, -1, i, -i\}$),
  3. `velu_cm8` ($D = -8$, $j = 8000$, explicit degree-2 Vélu $\mathbb{F}_p$-rational CM endomorphism $\psi = \sqrt{-2}$ with $\psi^2 = [-2]$),
  4. `generic_ordinary` ($j \notin \{0, 1728, 8000, -3375\}$, $\psi \in \{\mathrm{id}, -1, [2], [3], \operatorname{Frob}_p\}$).
- On EVERY curve and EVERY tested $\psi \in \operatorname{End}(E)$:
  1. Verify $\psi(\operatorname{Frob}_p(T)) == \operatorname{Frob}_p(\psi(T))$ on extension-field points $T \in E(\mathbb{F}_{p^k}) \setminus E(\mathbb{F}_p)$.
  2. Verify $\psi(P) \in E(\mathbb{F}_p)[r]$ and exact scalar action $\psi(P) == [\lambda_\psi] P$.
  3. Evaluate BOTH live reduced Tate self-pairing $e_r(P, \psi(P))$ AND live Weil self-pairing $w_r(P, \psi(P))$ via divisor-shifted exact Miller loops over $\mathbb{F}_{p^k}$, verifying `100.0%` exact `1` alongside non-degenerate control $e_r(P, R) \ne 1$ and $w_r(P, R) \ne 1$.

### 3.2 Panel 2B: Balasubramanian–Koblitz `k = ord_N(p)` Census (`2,048` Random Prime-Order Curves `12..24b`)
- Sample `2,048` random ordinary prime-order $E(\mathbb{F}_p)$ curves across `12..24b` (`158` curves each for `12..18b`, `157` each for `19..24b`), verifying prime order $N = \#E(\mathbb{F}_p)$ via exact Shanks–Mestre BSGS + deterministic Miller–Rabin primality + point-order check `[N]P == O`.
- Compute exact $k = \operatorname{ord}_N(p)$ by completely factoring $N - 1$ and verifying $p^k \equiv 1 \pmod N$ and $p^{k/q} \not\equiv 1 \pmod N$ for every prime $q \mid k$.
- Measure:
  - Exact distribution of $k / (N - 1)$ (mean, median, Q1, Q3, min, max),
  - Primitive-root fraction $\Pr[k = N - 1]$ vs Artin's constant `0.3739558`,
  - Small-embedding fractions $\Pr[k \le \log_2^2 N]$ and $\Pr[k \le 100]$,
  - OLS slope of $\log_2 k$ vs $\log_2 N$ with `95%` CI across all `2,048` curves,
  - Exact finite-field NFS complexity $\log_2 L_{p^k}(1/3, (64/9)^{1/3})$ and field representation bits $\log_2(p^k) = k \log_2 p$ versus Pollard $\rho$ $\frac{1}{2} \log_2 N$.

## 4. Panel 3 — Truncated / Unexponentiated `F_p`-Only Miller Function Audit (`32` Curves `12..20b`)

- Corpus: `32` random prime-order $E(\mathbb{F}_p)$ curves across `12..20b`.
- Loop lengths: $m \in \{3, 5, 7, 16, 32\}$ plus Ate-like $m = \max(2, |t - 1|)$.
- Evaluated purely in $\mathbb{F}_p$ (no $\mathbb{F}_{p^k}$ extension, no final exponentiation) on `1,024` points $Q_i = [k_i]P$ per curve (`32,768` total points):
  1. **Approximate Bilinearity:** On `512` pairs $(Q_1, Q_2)$ per curve (`16,384` total pairs per $m$), compute $f_{m, P}(Q_1 + Q_2) \cdot (f_{m, P}(Q_1) f_{m, P}(Q_2))^{-1} \bmod p$ and record exact mismatch rate (vs theoretical $1 - 1/p$ and vs `0.0%` in Controls 1A/1B).
  2. **Statistical Leakage Audit (`200`-Permutation Null):** Compute pooled Pearson correlation $r(f_{m,P}(Q)/p,\, k/N)$, `8 x 8`-bin discrete mutual information $I(f_{m,P}(Q);\, k)$, and LSB Walsh/XOR bias between $\operatorname{lsb}(f_{m,P}(Q))$ and $\operatorname{lsb}(k)$, standardized as $Z$-scores against `200` deterministic scalar permutations per curve (`SEEDS.json`).
  3. **Miller-Smooth Factor Base & `64/64` Live Solves:**
     - Compare $m = 2$ relation rate of Miller-smooth factor base $B_{\text{mil}} = \{Q : f_{m, P}(Q) < p / 8\}$ vs size-matched random factor base $B_{\text{rand}}$ (`B = ceil(0.35 * sqrt(N))`, `256` targets/curve = `8,192` targets across `32` curves) via two-proportion $Z$-test.
     - Run `64` live scalar-blind ECDLP solves (`2` targets/curve across `32` curves) comparing $W = 16$ Pollard $\rho$ (`pollard_rho_w16`) against live Miller-smooth factor-base $m = 2$ index calculus (`miller_fb_ic`, charging every Miller evaluation and EC operation), verifying `[k_rec]P == Q` on `64/64` targets for both solvers.

## 5. Panel 4 — Constructive Core Lean 4 Formalization

- File: `lean/PrimePairingDistortionVerheulBk.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `lake build < 15 s`, `>= 55` theorems, `0 sorry`, standard axioms only).
- Machine-checks:
  1. Exact alternating-bilinear self-pairing degeneracy (`e(x, x) = 1 -> e(x, [c]x) = 1` for all `c : Nat` and `c : Int`, plus collinear vanishing and cyclic-subgroup triviality),
  2. Verheul's commutative-endomorphism distortion-map impossibility theorem (`psi o Frob = Frob o psi -> psi(E(F_p)[N]) <= E(F_p)[N] -> exists lambda, psi(P) = [lambda]P -> e_N(P, psi(P)) = 1`), closure under sums/compositions/iterates, and converse necessity of non-commuting endomorphisms for any distortion map,
  3. Exact MOV / Frey–Rück reduction soundness & uniqueness (`HasExactOrder (e P R) N -> e ([k]P) R = (e P R)^k` uniquely determines `k < N`) and collapse under degeneracy,
  4. Exact Balasubramanian–Koblitz embedding-degree divisibility and extension-field representation lower bound (`k >= N / c -> log(p^k) = k log p >= (N/c) log p >> sqrt(N)`).

## 6. Invalidating & Censoring Conditions
- Any Control 1A/1B non-degeneracy, bilinearity, or MOV recovery failure (`< 64/64`), or any ordinary self-pairing returning `!= 1`, invalidates Panel 1.
- Any Panel 2A Frobenius non-commutativity, non-scalar action, or non-trivial self-pairing, or any Panel 2B unverified primality or order $k = \operatorname{ord}_N(p)$ failure, invalidates Panel 2.
- Any Panel 3 `pollard_rho_w16` or `miller_fb_ic` solve failing `[k_rec]P == Q` invalidates Panel 3.
- Any `sorry`, custom `axiom`, or `native_decide` invalidates Panel 4.
- Any step exceeding wall timeout is recorded censored and not silently dropped.
