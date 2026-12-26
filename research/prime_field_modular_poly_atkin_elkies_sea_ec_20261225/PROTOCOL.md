# Protocol: Classical Modular Polynomials `Phi_ell`, Schoof–Elkies–Atkin (`SEA`) Splitting, Multi-Hop Vélu Isogeny Volcano Chains, and Exact Tate Isogeny-Class Hardness Invariance on Prime-Field `E(F_p)` (`PRIME-MODULAR-POLYNOMIALS-ATKIN-ELKIES-SEA-VOLCANO-SCALING-EC-20261225`)

- **Study ID:** `PRIME-MODULAR-POLYNOMIALS-ATKIN-ELKIES-SEA-VOLCANO-SCALING-EC-20261225`
- **Expspec ID:** `EXP-PSEA-001`
- **Wave:** Wave 101A
- **Branch:** `research/prime-modular-poly-atkin-elkies-sea-ec-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, slope, timing claim, or finding is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 150` public theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only), synthetic public curves only.

## 1. Core Scientific Questions

In the **Schoof–Elkies–Atkin (`SEA`)** point-counting algorithm, factoring the classical modular polynomial $\Phi_\ell(X, j(E)) \bmod p$ splits small primes $\ell$ into **Elkies primes** ($\left(\frac{D_\pi}{\ell}\right) = +1$, yielding `2` $\mathbb{F}_p$-rational $\ell$-isogenies, degree-$(\ell-1)/2$ kernel polynomials $f_\ell(x) \mid \psi_\ell(x)$, and Frobenius trace $t \equiv \lambda + p \lambda^{-1} \pmod \ell$), **Atkin primes** ($\left(\frac{D_\pi}{\ell}\right) = -1$, `0` $\mathbb{F}_p$-roots), and **ramified / volcano primes** ($\ell \mid D_\pi$, `1` root when $\ell \nmid [\mathcal{O}_K : \mathbb{Z}[\pi]]$ or $\ell + 1$ roots on a volcano crater).

Does ANY component of this `SEA` machinery — classical modular polynomial $\Phi_\ell(X, j(E))$ splitting signatures, Elkies kernel polynomials $f_\ell(x)$ evaluated at target $x(Q)$, or multi-hop Vélu $\ell$-isogeny chains $\phi: E \to E'$ with pushforward $(\phi(G), \phi(Q))$ — yield a sub-rho shortcut or non-zero scalar leakage on cold prime-order $E(\mathbb{F}_p)$ `[pcc:unverified]`?

We structure the experiment into five pre-registered panels:

- **Panel 1 (Positive Control A — Exact Classical Modular Polynomials $\Phi_2(X, Y)$, $\Phi_3(X, Y)$ + Live Elkies/Atkin Classification & Vélu $\ell$-Isogeny Trace Recovery):**
  - Implement exact integer-coefficient classical modular polynomials $\Phi_2(X, Y)$ (degree `3`) and $\Phi_3(X, Y)$ (degree `4`) reduced mod $p$, exact $\mathbb{F}_p[X]$ distinct-degree / Cantor–Zassenhaus root-finding via $\gcd(\Phi_\ell(X, j(E)), X^p - X)$, exact division polynomial $\psi_5(x)$ kernel-factor extraction, and exact Vélu $2$-, $3$-, and $5$-isogeny maps.
  - **Panel 1A (`24` ordinary prime-order curves, `12..20b`, `3` per bit-size `{12, 13, 14, 15, 16, 17, 18, 20}`):** Verify `100.0%` exact splitting parity for $\Phi_2(X, j(E))$ (`0` roots on all `24/24` odd prime-order curves because $D_\pi = t^2 - 4p \equiv 5 \pmod 8 \implies (D_\pi / 2) = -1$), $\Phi_3(X, j(E))$ (exact match across Atkin `0` roots, ramified $3 \parallel D_\pi$ `1` root, and $3$-volcano crater $9 \mid D_\pi$ `4` roots), and $\psi_5(x)$ kernel factors (exact match across `5`-Elkies `2` degree-`2` kernel polys, `5`-Atkin `0`, and `5`-ramified `1`). On every rational $3$-isogeny and $5$-isogeny, construct the exact Vélu map $\phi: E \to E'$, verify $\Phi_3(j(E'), j(E)) \equiv 0 \pmod p$ (`100.0%`), and verify exact Frobenius eigenvalue trace recovery $\lambda + p \lambda^{-1} \equiv t \pmod \ell$ (`100.0%`) `[pcc:unverified]`.
  - **Panel 1B (`12` ordinary SEA point-counting control curves, `12..20b`, allowing small cofactors `2` and `3`):** Explicitly verify true $3$-Elkies (`(D_\pi/3) = +1`, exact `2` distinct $\mathbb{F}_p$-roots of $\Phi_3(X, j(E))$) with both eigenvalues $\lambda \in \{1, 2\}$ recovering $t \bmod 3$, and non-trivial $\Phi_2(X, j(E))$ roots (`1` and `3` roots) with exact Vélu $2$-isogenies satisfying $\Phi_2(j(E'), j(E)) \equiv 0 \pmod p$ (`100.0%`) `[pcc:unverified]`.

- **Panel 2 (Positive Control B — Live Multi-Hop Vélu Isogeny Pushforward $\phi([k]G) == [k]\phi(G)$ & Tate Order Invariance):**
  - Across `24` prime-order curves (`12..20b`, `3` per bit-size `{12, 13, 14, 15, 16, 17, 18, 20}`, situated on $3$-isogeny volcano craters with $9 \mid D_\pi$ and $(D_K/3) = +1$), construct non-backtracking `4`-hop horizontal Vélu $3$-isogeny chains $E_0 \to E_1 \to E_2 \to E_3 \to E_4$ and push forward `2,400` random `(G, Q = [k]G)` pairs (`100` per curve).
  - Verify `2,400/2,400` (`100.0%`) exact scalar preservation $\phi^{(4)}([k]G) == [k]\phi^{(4)}(G)$, `2,400/2,400` (`100.0%`) exact dual-isogeny composition $\hat{\phi}_1(\phi_1(P)) == [3]P$, `96/96` (`100.0%`) exact $\Phi_3(j(E_m), j(E_{m+1})) \equiv 0 \pmod p$, and `120/120` (`100.0%`) exact order invariance `#E_m(F_p) == #E_0(F_p) = N` `[pcc:unverified]`.

- **Panel 3A (Exact Tate Isogeny-Class Invariance Wall on Cold $E(\mathbb{F}_p)$):**
  - Across `28` unbiased cold prime-order $E(\mathbb{F}_p)$ curves (`12..18b`, `4` per bit-size `{12, 13, 14, 15, 16, 17, 18}`, independent seed namespace), compute $\Phi_2$ & $\Phi_3$ splitting signatures, $\psi_5$ splitting signatures, and unbiased Chebotarev Legendre density $\left(\frac{D_\pi}{\ell}\right)$ across the first `30` odd primes $\ell \in \{3, 5, \dots, 127\}$ (`840` curve-prime pairs).
  - Walk all available $\mathbb{F}_p$-rational $3$- and $5$-isogeny neighbors $E' = \phi(E)$: verify `100.0%` of neighbors share identical prime order $N$, identical Frobenius trace $t$, identical discriminant $D_\pi = t^2 - 4p$, and identical embedding degree $\mathrm{ord}_N(p)$ (`0/28` curves escape to supersingular, anomalous, smooth-order, or small-embedding-degree curves), and verify $\Phi_\ell(X, j(E))$ is `100.0%` invariant across all `28,000` cold targets $Q$ `[pcc:unverified]`.

- **Panel 3B (Cold $E(\mathbb{F}_p)$ Elkies Kernel-Polynomial $f_\ell(x(Q))$ & Pushforward Coordinate Independence Wall):**
  - Across all `28` cold prime-order curves (`12..18b`, `1,000` independent targets $Q = [k]G$ per curve = `28,000` targets), evaluate the Elkies/ramified kernel polynomial $f_\ell(x(Q)) \bmod p$ (or $\psi_3(x(Q)) \bmod p$ when Atkin at both `3` and `5`), kernel Legendre symbol $\left(\frac{f_\ell(x(Q))}{p}\right)$, and pushforward coordinates $(x(\phi(Q)), y(\phi(Q)))$.
  - Measure ROC-AUC (with exact Mann–Whitney $Z$-score), Miller–Madow bias-corrected mutual information $\mathrm{MI}_{\mathrm{bc}}$ (`8` bins, bits) against MSB $k \ge N/2$, and Pearson correlation $Z$-score against $k/N$. Confirm `0/28` curves leak $k$ (`AUC ~ 0.50`, `MI_bc ~ 0.000` bits, `max |Z| < 3.5`, `0/28` cold solves) `[pcc:unverified]`.

- **Panel 4 (E2E Head-to-Head Benchmarks):**
  - On all `28` cold prime-order curves (`12..18b`, `4` targets/curve):
    1. `pollard_rho_w16_neg` on original $E$: `112/112` verified solves, `OLS` `ops30` slope `~ 0.50`, `O(1)` RAM.
    2. `pollard_rho_w16_neg_iso` on Vélu-isogenous $E' = \phi(E)$ (every cold curve possessing a rational $3$- or $5$-isogeny, `4` targets/curve, recovering $k$ on $E'$ and verifying $[k]G == Q$ on $E$): `100.0%` verified solves, `OLS` `ops30` slope `~ 0.50`, paired Welch $Z$-score `|Z| < 2.0` on $\log(\mathrm{ops30}(E') / \mathrm{ops30}(E))$ confirming exact isogeny-class hardness invariance.
    3. `sea_trace_control`: SEA small-prime modular-polynomial / Vélu trace recovery ($O(\log p)$ ops for $\ell \in \{2, 3, 5\}$, recovers $t \bmod \ell$, `0/28` ECDLP solves).
    4. `elkies_kernel_probe`: cold Elkies kernel-polynomial and pushforward probe (`0/28` solves) `[pcc:unverified]`.

- **Panel 5 (Core Lean 4 Formalization):**
  - `lean/ModularPolyAtkinElkiesSeaEcWall.lean` (zero-dependency Core Lean 4 `v4.34.1`, `>= 150` public constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only, `lake build < 15 s`), formally certifying coprime isogeny automorphisms, Tate isogeny-class invariance, Elkies eigenvalue quadratic-residue splitting, the prime-order $\ell \in \{2, 3\}$ small-prime wall, random-self-reducibility across isogeny classes, and concrete `secp256k1` certification `[pcc:unverified]`.

## 2. Verification, Replay, and Invalidation Rules

- **Exact verification:** Every single ECDLP solve in Panel 4 must verify `[k_rec]G == Q` on the original prime-order curve $E(\mathbb{F}_p)$; any mismatch invalidates the run.
- **Deterministic replay:** All curve generation, targets, and Pollard rho walks are seeded exclusively from immutable `SEEDS.json` via `splitmix64-v1`.
- **Clean-tree `benchrec`:** Run `python3 tools/benchrec.py` after Commit 2 on a clean working tree (`commit_dirty: false`, `wall_s < 20 s`), followed by Otto verification (`otto verify`, `otto audit --reverify`, `otto lint-prose REPORT.md`).
- **Scope boundary:** All experiments use synthetic public curves and public `secp256k1` parameters; no private keys or secret material are touched.
