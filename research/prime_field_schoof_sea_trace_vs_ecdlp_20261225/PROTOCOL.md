# Protocol: Schoof / Elkies–Atkin (`SEA`) Frobenius Trace `t mod ell` vs Prime-Order `E(F_p)` `k mod ell` Local Non-Definability Wall (`PRIME-SCHOOF-SEA-FROBENIUS-TRACE-VS-ECDLP-20261225`)

- **Study ID:** `PRIME-SCHOOF-SEA-FROBENIUS-TRACE-VS-ECDLP-20261225`
- **Expspec ID:** `EXP-PSEA-001`
- **Branch:** `research/prime-schoof-sea-trace-vs-ecdlp-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 105` theorems, `0 sorry`), public synthetic prime-order and composite-order curves only.

## 1. Core Scientific Question

Schoof's algorithm and its Elkies–Atkin refinement (`SEA`) compute the Frobenius trace $t = \operatorname{Tr}(\pi)$ of an elliptic curve $E/\mathbb{F}_p$ in polynomial time $\tilde{O}(\log^4 p)$ by extracting $t \bmod \ell$ locally from the $\ell$-torsion division polynomial $\psi_\ell(x)$ (and Elkies $\ell$-isogeny eigenvalues $\lambda_\ell \in \mathbb{F}_\ell$) across small primes $\ell$ with $\prod \ell > 4\sqrt{p}$, then reconstructing $t \in [-2\sqrt{p}, 2\sqrt{p}]$ via CRT. Why does this exact local-to-global `mod ell` / CRT / Elkies-isogeny machinery recover $\#E(\mathbb{F}_p) = p + 1 - t$ in polynomial time yet fail to recover $k \bmod \ell$ for ANY small prime $\ell$ on a prime-order curve $E(\mathbb{F}_p)$?

We test and formalize the exact structural separation:
- **Q1 (Positive Control A — Exact Schoof Point Counting & Elkies/Atkin Factorization):** Does our zero-dep Rust Schoof engine (`F_p[x]/(psi_ell(x))` for `ell in {2, 3, 5, 7, 11, 13, 17}` + CRT) recover exact `#E(F_p)` on `28/28` (`100.0%`) prime-order curves (`12..22b`) and `36/36` curves (`12..30b`) with polynomial OLS scaling (`< 0.30 << 0.50`) crossing and beating `O(p^{1/2})` point counting, and does exact Cantor–Zassenhaus factorization extract `100%` of degree-`(ell-1)/2` Elkies kernel factors `h_ell(x) | psi_ell(x)` (`ell in {3, 5, 7}`) with exact Frobenius eigenvalues `lambda_1 + lambda_2 == t mod ell`, `lambda_1 * lambda_2 == p mod ell` `[pcc:unverified]`?
- **Q2 (Positive Control B — Composite-Order `ell | #E(F_p)` Pohlig–Hellman Local `k mod ell` Extraction):** On `24` matched composite-order (`13`-smooth) curves (`12..20b`) where `ell in {3, 5, 7, 11, 13}` divides `#E(F_p)`, does cofactor projection `[#E/ell]Q = [k mod ell]([#E/ell]G)` recover `k mod ell` with `100%` accuracy (`MI_norm = 1.0000`, `1.0000` bits on binary indicators) and solve full ECDLP via CRT at OLS scaling `< 0.20 << 0.50`, beating matched `W = 16` `<-1>`-Pollard rho by `10x..100x+` `[pcc:unverified]`?
- **Q3 (Cold Prime-Order `E(F_p)` Audit — `E(F_p)[ell] = {O}`, Explicit Vélu Elkies Isogeny Invariance, & Zero `psi_ell`/`h_ell` Leakage):** Across `28` cold prime-order curves (`12..18b`, `168` `(curve, ell)` pairs for `ell in {2, 3, 5, 7, 11, 13}`), does `psi_ell(x)` have `0` roots in `X(E(F_p))`, do explicit Vélu Elkies `ell`-isogenies `phi_ell: E -> E'` (`ell in {3, 5, 7}`, `>= 60` `(curve, ell)` pairs) preserve `#E'(F_p) == #E(F_p) = N` and `phi_ell([k]G) == [k]phi_ell(G)` on `100%` of checks, and do `psi_ell(x(Q))`, `(psi_ell(x(Q))/p)`, and `h_ell(x(Q))` across `28,000` cold targets (`1,000`/curve) yield `AUC in [0.493, 0.507]` and `MI_bc <= 0.0002` bits for `k mod ell` (`ell in {2, 3, 5, 7}`) `[pcc:unverified]`?
- **Q4 (End-to-End Live Benchmarks — Point Counting Crossover & ECDLP Arms):** Across `12..30b` point counting (`36` curves) and `12..18b` ECDLP (`28` cold curves, `4` seeds/curve = `112` solves/arm, `100%` verified `[k_rec]G == Q`), does Schoof cross and beat `O(p^{1/2})` point counting while `elkies_isogeny_pushforward_rho` (`> 1.0x` precomputation overhead) and `divpoly_guided_rho_w16` (`> 2.0x` `fmul` overhead) remain locked to the `~0.50` `pollard_rho_w16_neg` wall in contrast to composite-order Pohlig–Hellman (`OLS < 0.20`) `[pcc:unverified]`?
- **Q5 (Machine-Checked Lean 4 Formalization):** Can we formalize the exact Frobenius characteristic equation, Elkies eigenvalue Vieta & discriminant identities, Hasse–CRT uniqueness, coprime `gcd(ell, N) = 1` mod-`ell` non-definability wall (via constructive Bézout shift `(k + j*N) % ell = r` with `(k + j*N) % N = k % N`), and coprime isogeny DLP preservation in zero-dep core Lean 4 (`v4.34.1`, `>= 105` theorems, `0 sorry`, `< 15 s` build) `[pcc:unverified]`?

## 2. Panel 1 — Positive Control A: Exact Schoof Point Counting & Elkies/Atkin Factorization

### 2.1 Prime-Order Corpus (`28` Curves `12..22b` + `8` Crossover Curves `24..30b`)
Deterministically sampled from `SEEDS.json` (`panel1_curve_gen`) across bit-lengths:
- Core Panel 1 (`28` prime-order curves `12..22b`): `[12, 12, 13, 13, 14, 14, 15, 15, 16, 16, 17, 17, 18, 18, 18, 19, 19, 19, 20, 20, 20, 21, 21, 21, 22, 22, 22, 22]`.
- Extended Panel 4A crossover curves (`8` prime-order curves `24..30b`): `[24, 24, 26, 26, 28, 28, 30, 30]` (total `36` curves `12..30b`).
- Each curve $E: y^2 = x^3 + A x + B$ over prime $\mathbb{F}_p$ satisfies $4A^3 + 27B^2 \not\equiv 0 \pmod p$, $j(E) \notin \{0, 1728\}$, $N = \#E(\mathbb{F}_p)$ strictly prime, and $N \ne p$ (non-anomalous).

### 2.2 Exact Schoof & Elkies–Atkin Implementation
- Reduced division polynomials $\tilde{\psi}_n(x)$ computed by exact recurrence over $\mathbb{F}_p[x]$ with exact `fmul`/`finv` counting (`ops30 = fmul + 30 * finv`).
- For each curve, select the smallest prefix of $\{2, 3, 5, 7, 11, 13, 17\}$ with $\prod \ell > 4 \lfloor\sqrt{p}\rfloor + 1$ (using $\{2..13\}$ through `24b` since $30{,}030 > 16{,}384$, and $\{2..17\}$ for `26..30b` since $510{,}510 > 131{,}072$).
- Compute $t \bmod \ell$ via Frobenius $\pi(x, y) = (x^p, f(x)^{(p-1)/2} y)$ and $\pi^2(x, y)$ modulo $\tilde{\psi}_\ell(x)$ checking $\pi^2 + [p \bmod \ell] = [t]\pi$, then reconstruct $t \in [-2\sqrt{p}, 2\sqrt{p}]$ via CRT and `#E_schoof = p + 1 - t`.
- Cross-check `#E_schoof == #E_exact` on `100%` of curves against independent exact point counting (`[p + 1 - t]G == O` + exact Hasse-interval verification).
- For every curve and `ell in {3, 5, 7}`: classify Elkies (`Legendre(t^2 - 4p, ell) == +1`), Atkin (`-1`), or Ramified (`0`); on every Elkies prime compute eigenvalues `lambda_1, lambda_2 in F_ell` (`lambda_1 + lambda_2 == t mod ell`, `lambda_1 * lambda_2 == p mod ell`), run exact Cantor–Zassenhaus factorization of `tilde_psi_ell(x)` over `F_p[x]`, and verify both exact degree-`(ell-1)/2` kernel factors `h_1(x), h_2(x) | tilde_psi_ell(x)` reconstruct as products of CZ irreducible factors!

## 3. Panel 2 — Positive Control B: Composite-Order `ell | #E(F_p)` Pohlig–Hellman (`24` Curves `12..20b`)

- Deterministically sampled from `SEEDS.json` (`panel2_composite_gen`) across bit-lengths:
  `[12, 12, 12, 14, 14, 14, 15, 15, 15, 16, 16, 16, 17, 17, 17, 18, 18, 18, 19, 19, 19, 20, 20, 20]` (`24` curves).
- Each curve has cyclic `E(F_p)` of `13`-smooth order `#E(F_p)` divisible by at least two distinct primes in `{3, 5, 7, 11, 13}`, with checked generator `G` of full order `ord(G) = #E(F_p)` `[pcc:unverified]`.
- Measure exact cofactor projection `[ord(G)/ell]Q = [k mod ell]([ord(G)/ell]G)` across `1,000` random targets per curve for every dividing `ell in {3, 5, 7, 11, 13}` (checking `100.0%` exact `k mod ell` recovery, `MI_norm = 1.0000`, `AUC = 1.0000`, and `1.0000` bits on binary `k mod 2` / indicator labels) `[pcc:unverified]`.
- Run live full Pohlig–Hellman CRT ECDLP recovery vs matched `W = 16` `<-1>`-Pollard rho on identical `(E, G, Q)` targets across all `24` curves, checking `24/24` `[k_rec]G == Q` for both arms and measuring `ops30`, `fmul`, `wall_ms`, and OLS scaling slopes `[pcc:unverified]`.

## 4. Panel 3 — Core Cold Prime-Order `E(F_p)` Audit (`28` Curves `12..18b`)

- Deterministically sampled from `SEEDS.json` (`panel3_cold_curve_gen`) across bit-lengths:
  `4` curves at each of `{12, 13, 14, 15, 16, 17, 18}` = `28` cold prime-order curves (`j not in {0, 1728}`, `N` prime, `N != p`, each having `>= 2` Elkies primes in `{3, 5, 7}` so explicit Vélu Elkies pushforward runs on every curve and yields `>= 60` Elkies `(curve, ell)` pairs!).
- **3A (`E(F_p)[ell] = {O}` Disjointness):** Across all `28 * 6 = 168` `(curve, ell)` pairs (`ell in {2, 3, 5, 7, 11, 13}`), compute `gcd(tilde_psi_ell(x), x^p - x)` (and `f(x)` for `ell = 2`) and check every `F_p`-root `r` for `f(r)` being a quadratic residue mod `p` (i.e. `r in X(E(F_p))`). Test whether **`0/168`** pairs have any root in `X(E(F_p))` and whether `[ell]` is bijective on `E(F_p)` `[pcc:unverified]`.
- **3B (Explicit Vélu Elkies `ell`-Isogeny Pushforward):** For all Elkies `(curve, ell)` pairs (`ell in {3, 5, 7}`, `>= 60` pairs), extract the exact degree-`(ell-1)/2` kernel polynomial `h_ell(x)`, construct the Vélu `ell`-isogenous curve `E' = E / ker(h_ell)` and rational pushforward `phi_ell: E(F_p) -> E'(F_p)` via Kohel's closed-form formulas, and check on `20` random targets per pair (`>= 1,200` point pushforwards):
  1. `100%` exact on-curve image `phi_ell(Q) in E'(F_p)` `[pcc:unverified]`,
  2. `100%` exact group-order invariance `#E'(F_p) == #E(F_p) = N` (checked by Schoof AND `[N]phi_ell(G) == O` with `phi_ell(G) != O`) `[pcc:unverified]`,
  3. `100%` exact discrete-log preservation `phi_ell([k]G) == [k]phi_ell(G)` `[pcc:unverified]`.
- **3C (Zero-Leakage Statistical Audit — `28,000` Cold Targets):** Across `1,000` cold random targets `(Q, k)` per curve (`28,000` pooled targets), evaluate:
  - `psi_ell_val` (`2y(Q)` for `ell=2`, `tilde_psi_ell(x(Q))` for `ell in {3, 5, 7}`),
  - `psi_ell_leg` (Legendre symbol mod `p`),
  - `h_ell_val` and `h_ell_leg` (for Elkies pairs `ell in {3, 5, 7}`).
  Compute ROC AUC (predicting binary `k mod ell == 0`, and `k mod 2 == 1` for `ell = 2`) and Miller–Madow bias-corrected mutual information `MI_bc` (bits) against `k mod ell` (`ell` states) across all pooled cells.

## 5. Panel 4 — End-to-End Live Benchmarks

- **4A (Point-Counting Crossover, `36` Curves `12..30b`, covering `12..24b` + `26..30b`):** Compare exact `ops30`, `fmul`, `wall_ms`, and OLS scaling slopes of:
  1. `schoof_psi_crt` (`O~(log^4 p)`, exact `psi_ell` CRT),
  2. `hasse_interval_scan_p12` (`O(p^{1/2})` Hasse-interval scan `t in [-2sqrt(p), 2sqrt(p)]`),
  3. `full_range_bsgs_p12` (`O(p^{1/2})` BSGS over `[1, 2p]`),
  4. `hasse_bsgs_p14` (`O(p^{1/4})` Shanks–Mestre Hasse-interval BSGS, reported transparently as the `O(p^{1/4})` reference).
- **4B (ECDLP Arms on `28` Cold Curves `12..18b` + `24` Composite Controls, `100%` Checked `[k_rec]G == Q` `[pcc:unverified]`):**
  1. `pollard_rho_w16_neg` (`4` seeds/curve -> `112` solves, `W = 16` `<-1>`-rho with deterministic 2-cycle symmetry breaking),
  2. `elkies_isogeny_pushforward_rho` (`112` solves: extract Elkies `h_ell`, construct Vélu `phi_ell: E -> E'`, push `(G, Q) -> (G', Q')`, run `pollard_rho_w16_neg` on `E'`, charging full precomputation + rho),
  3. `divpoly_guided_rho_w16` (`112` solves: `pollard_rho_w16_neg` with `tilde_psi_3(x)` & `tilde_psi_5(x)` partition selection charged honestly in `fmul`),
  4. `pohlig_hellman_composite_control` (`24` composite curves vs matched `pollard_rho_w16_neg`).

## 6. Panel 5 — Core Lean 4 Formalization

- File: `lean/SchoofSeaFrobeniusVsEcdlp.lean` (`leanprover/lean4:v4.34.1`, zero external deps, `< 15 s` build, `>= 105` public theorems, `0 sorry`, standard axioms only).
- Machine-checks: (1) Frobenius characteristic equation `pi^2 - t*pi + p = 0` & `2x2` endomorphism identities, (2) Elkies eigenvalue Vieta & discriminant `(lambda_1 - lambda_2)^2 = t^2 - 4p`, (3) Hasse–CRT uniqueness (`|t_1|, |t_2| <= B`, `M > 2B`, `t_1 == t_2 mod M -> t_1 = t_2`) & coprime product CRT, (4) Coprime mod-`ell` non-definability wall (constructive Bézout `j < ell` with `(k + j*N) % ell = r` and `(k + j*N) % N = k % N` vs `ell | N` Pohlig–Hellman well-definedness biconditional), and (5) `E(F_p)[ell] = {O}` & coprime isogeny DLP preservation.

## 7. Invalidating & Censoring Conditions
- Any Schoof point count mismatch `#E_schoof != #E_exact`, any CZ factorization remainder `!= 0`, or any Elkies eigenvalue mismatch invalidates Panel 1.
- Any composite Pohlig–Hellman failure `[k_rec]G != Q` invalidates Panel 2.
- Any Vélu pushforward off-curve point, order mismatch, or `phi_ell([k]G) != [k]phi_ell(G)` invalidates Panel 3.
- Any ECDLP solve failing `[k_rec]G == Q` invalidates Panel 4.
- Any `sorry`, custom axiom, `native_decide`, or theorem count `< 105` invalidates Panel 5.
- Any step exceeding wall timeout is recorded censored and never silently dropped.
