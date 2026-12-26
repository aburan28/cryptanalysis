# Protocol: Maurer–Wolf Auxiliary-Curve `E_{aux}(F_N)` `CDH -> DLP` Reduction, Den Boer `F_N^*` Control, and Cold Prime-Order `E(F_p)` `CDH`/`DDH` Non-Computability Wall (`PRIME-MAURER-WOLF-CDH-DLP-AUXILIARY-CURVE-WALL-20261225`)

- **Study ID:** `PRIME-MAURER-WOLF-CDH-DLP-AUXILIARY-CURVE-WALL-20261225`
- **Expspec ID:** `EXP-PCDH-001`
- **Branch:** `research/prime-maurer-wolf-cdh-dlp-aux-curve-20261225`
- **Base Commit:** `0f676a343`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical number, count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 120` public constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only), public synthetic prime-order curves only.

## 1. Research Question

Maurer (1994) and Maurer–Wolf (1999) proved that a Computational Diffie–Hellman (`CDH`: `(G, [a]G, [b]G) |-> [a*b]G`) oracle collapses **any** prime-order elliptic-curve discrete logarithm (`ECDLP`) on $E(\mathbb{F}_p)$ of order $N$ to $O(\mathrm{poly}(\log N))$ — **even when neither $N - 1$ nor $N + 1$ has small prime factors** — by choosing a smooth-order **auxiliary elliptic curve $E_{\mathrm{aux}}(\mathbb{F}_N)$ over the scalar field $\mathbb{F}_N$** and running Pohlig–Hellman on $E_{\mathrm{aux}}(\mathbb{F}_N)$ purely in the exponent using the `CDH` oracle. We verify both the live Maurer–Wolf $E_{\mathrm{aux}}(\mathbb{F}_N)$ reduction and the den Boer smooth-$(N - 1)$ reduction (`SQDH <-> CDH` polarization included) in zero-dependency Rust, and contrast them sharply against the cold prime-order $E(\mathbb{F}_p)$ `CDH`/`DDH` non-computability wall and a `>= 120`-theorem zero-dependency core Lean 4 formalization `[pcc:unverified]`.

- **Q1 (Panel 1 — Live Maurer–Wolf $E_{\mathrm{aux}}(\mathbb{F}_N)$ Positive Control A):** On `20` prime-order $E(\mathbb{F}_p)$ curves (`12b..20b`), all chosen so both $N - 1$ and $N + 1$ carry a large prime factor ($>\sqrt{N}$), does exact implicit-exponent arithmetic (homogeneous projective $E_{\mathrm{aux}}(\mathbb{F}_N)$ addition/doubling, implicit Legendre test, implicit Tonelli–Shanks square root, and recursive divide-and-conquer Pohlig–Hellman in the exponent via a strict black-box `CDH` oracle) achieve `20/20` (`100.0%`) exact `[k_rec]G == Q` recovery in $O(\mathrm{poly}(\log N))$ (`OLS < 0.20 << 0.50` vs matched $W = 16$ Pollard $\rho$ `OLS ~ 0.50`), beating Pollard $\rho$ cleanly at `18b..20b` `[pcc:unverified]`?
- **Q2 (Panel 2 — Live Den Boer `F_N^*` Reduction + `SQDH <-> CDH` Polarization Control B):** On `16` prime-order curves (`12b..20b`) with smooth $N - 1$ ($\mathrm{lpf}(N-1) \le 29$), does live den Boer Pohlig–Hellman in $\mathbb{F}_N^*$ in the exponent recover `16/16` (`100.0%`) exact `[k_rec]G == Q` keys in $O(\mathrm{poly}(\log N))$ (`OLS < 0.15 << 0.50`), and does `SQDH <-> CDH` polarization $[4^{-1} \bmod N]([(a+b)^2]G - [(a-b)^2]G) = [ab]G$ verify `1,600/1,600` (`100.0%`) triples `[pcc:unverified]`?
- **Q3 (Panel 3 — Core Prime-Field Cold $E(\mathbb{F}_p)$ `CDH`/`DDH` Non-Computability Wall):** Across `28` cold prime-order curves (`12b..18b`, `28,000` tuples), do (3A) coordinate-algebraic / rational / OLS / parity `CDH` predictors yield `0/28` curves (`0/28,000` exact hits, `AUC ~ 0.50`, `MI_bc ~ 0.000` bits), (3B) cold `DDH` distinguishers fail on `0/28` curves (`AUC ~ 0.50`, `MI_bc ~ 0.000` bits) in stark contrast to `16/16` (`1,600/1,600`, `100.0%`, `AUC = 1.0000`, `MI_bc ~ 1.000` bit) supersingular $k = 2$ distortion Tate-pairing `DDH` breaks, and (3C) short affine combinations $c_0 G + c_1 [a]G + c_2 [b]G$ ($|c_i| \le 8$) match random $1/N$ chance with zero universal coefficient triple `[pcc:unverified]`?
- **Q4 (Panel 4 — End-to-End Live Solver Benchmarks):** Comparing all `5` live arms end-to-end (`maurer_wolf_eaux_cdh_to_dlp_control`, `den_boer_smooth_nm1_cdh_control`, `cold_ec_pollard_rho_w16_neg` `112/112` solves at $O(\sqrt{N})$ and $O(1)$ RAM, `cold_ec_coord_cdh_maurer_probe`, and `cold_ec_ddh_distinguisher_probe`), does replacing the black-box `CDH` oracle with cold coordinate predictors collapse Maurer–Wolf immediately to `0/28` solves `[pcc:unverified]`?
- **Q5 (Panel 5 — Machine-Checked Core Lean 4 Formalization):** Does `lean/MaurerWolfCdhDlpAuxiliaryCurveWall.lean` certify `>= 120` public constructive theorems (`0 sorry`, `leanprover/lean4:v4.34.1`, standard axioms `[propext, Quot.sound]` only, build `< 15 s`) covering exact `SQDH <-> CDH` polarization, the implicit-exponent ring homomorphism, exact $E_{\mathrm{aux}}(\mathbb{F}_N)$ curve/chord-tangent/projective commutation and Maurer–Wolf recovery, den Boer reduction correctness, affine-linear non-representability of bilinear $a \cdot b$ (generic-group `CDH`/`DDH` wall), pairing `DDH` completeness/soundness, and Shoup's $\Omega(\sqrt{N})$ / `secp256k1` $2^{256}$ certification `[pcc:unverified]`?

## 2. Panel 1: Live Maurer–Wolf $E_{\mathrm{aux}}(\mathbb{F}_N)$ Positive Control A (`20` Curves `12b..20b`)

### 2.1 Curve Corpus (`20` Prime-Order Curves with Non-Smooth $N - 1$ & $N + 1$)
Deterministically sampled from `SEEDS.json` (`panel1_curve_gen`) across bit-lengths:
`[12, 12, 13, 13, 14, 14, 15, 15, 16, 16, 17, 17, 18, 18, 18, 19, 19, 19, 20, 20]`.
Every curve $E(\mathbb{F}_p): y^2 = x^3 + a x + b$ satisfies:
- Exact prime order $N = \#E(\mathbb{F}_p)$ with $N \ne p$ (ordinary, non-anomalous) and $j(E) \notin \{0, 1728\}$.
- **Large prime factor in both $N - 1$ and $N + 1$:** $\mathrm{lpf}(N - 1) > \lfloor\sqrt{N}\rfloor$ AND $\mathrm{lpf}(N + 1) > \lfloor\sqrt{N}\rfloor$, ruling out both den Boer ($\mathbb{F}_N^*$) and Lucas/twist ($N + 1$) smooth reductions.
- Deterministically paired with a verified **cyclic $29$-smooth auxiliary elliptic curve** $E_{\mathrm{aux}}(\mathbb{F}_N): Y^2 = X^3 + A X + B$ over $\mathbb{F}_N$ (`max_prime_factor(#E_aux) <= 29`) with certified generator $P_{\mathrm{gen}}$ of exact order $M_{\mathrm{aux}} = \#E_{\mathrm{aux}}(\mathbb{F}_N)$.

### 2.2 Strict Black-Box `CDH` Oracle & Implicit-Exponent Arithmetic
- `CdhOracle` exposes ONLY `cdh(P, Q) -> [a*b mod N]G` (given $P = [a]G$, $Q = [b]G$) and increments an exact query counter; the Maurer–Wolf solver never sees $k_{\mathrm{secret}}$ or any internal discrete log.
- Implicit-exponent operations over `E(F_p)`:
  - `imp_add`, `imp_sub`, `imp_neg`, `imp_mul_const` (pure group ops),
  - `imp_mul(X, Y) = cdh(X, Y)`, `imp_sq(X) = cdh(X, X)`, `imp_pow(X, e)`, `imp_inv(X) = imp_pow(X, N - 2)`,
  - `imp_legendre(X) = imp_pow(X, (N - 1)/2) in {-1, 0, +1}`,
  - `imp_sqrt(X)` via exact Tonelli–Shanks in the exponent (all odd prime $N$), verified `imp_sq(R) == X`,
  - **Homogeneous projective $E_{\mathrm{aux}}(\mathbb{F}_N)$ point arithmetic in the exponent** `(X : Y : Z)` with `O(1)` `CDH` calls per addition/doubling (avoiding per-step `imp_inv`) and single final `imp_inv` affine normalization,
  - **Shift & Lift:** scan $d = 0, 1, 2, \dots$ for $X_d = Q + [d]G$ until $\mathrm{RHS} = X_d^3 + A X_d + B$ has `imp_legendre(RHS) >= 0`, lift to implicit point $P_{\mathrm{imp}} = (X_d, Y_d)$ on $E_{\mathrm{aux}}(\mathbb{F}_N)$,
  - **Recursive Divide-and-Conquer Pohlig–Hellman in the Exponent:** extract $m \bmod q_i^{e_i}$ for each $q_i^{e_i} \parallel M_{\mathrm{aux}}$ via small $q_i$-entry implicit tables ($q_i \le 29$), reconstruct $m \bmod M_{\mathrm{aux}}$ via CRT, evaluate $P_{\mathrm{rec}} = [m]P_{\mathrm{gen}}$ explicitly on $E_{\mathrm{aux}}(\mathbb{F}_N)$, and recover $k_{\mathrm{rec}} = (x(P_{\mathrm{rec}}) - d) \bmod N$, checking `[k_rec]G == Q`.
- Matched $W = 16$ cycle-free Pollard $\rho$ (`pollard_rho_w16`) runs on the exact same `20` `(E, G, Q)` targets to measure direct OLS scaling (`< 0.20` vs `~0.50`) and `18b..20b` speedup.

## 3. Panel 2: Live Den Boer `F_N^*` Control + `SQDH <-> CDH` Polarization (`16` Curves `12b..20b`)

- Deterministically construct `16` prime-order curves `E(F_p)` across `[12, 12, 13, 14, 14, 15, 15, 16, 16, 17, 17, 18, 18, 19, 19, 20]` with $29$-smooth $N - 1$ ($\mathrm{lpf}(N-1) \le 29$) and certified primitive root $g \in \mathbb{F}_N^*$.
- Run live **den Boer Pohlig–Hellman in $\mathbb{F}_N^*$ in the exponent** via recursive divide-and-conquer `imp_pow` using `CdhOracle`, verifying `16/16` (`100.0%`) `[k_rec]G == Q` recovery and `OLS < 0.15 << 0.50`.
- Run **`SQDH <-> CDH` polarization** on `100` deterministic triples per curve (`1,600` total): using a strict `SqdhOracle` (`sqdh(P) = [a^2]G`), verify $[4^{-1} \bmod N](\mathrm{sqdh}(A + B) - \mathrm{sqdh}(A - B)) == [ab]G$ on `1,600/1,600` (`100.0%`) triples.

## 4. Panel 3: Cold Prime-Order `E(F_p)` `CDH`/`DDH` Non-Computability Wall (`28` Curves `12b..18b`, `28,000` Tuples)

- Corpus: `28` cold prime-order ordinary curves (`4` per bit-length `12b..18b`, $N \ne p$, $j \notin \{0, 1728\}$, embedding degree $> 20$), `1,000` deterministic triples per curve = `28,000` tuples.
- **3A (Zero Coordinate-Space `CDH` Computability):** Evaluate `5` coordinate-algebraic / rational / linear-combination / trained OLS / parity predictors of `[a*b]G` and `lsb(x([a*b]G))` on all `28,000` cold triples. Measure exact point hits (`0/28` curves), bit-prediction `AUC`, and Miller–Madow bias-corrected mutual information `MI_bc`.
- **3B (Cold `DDH` Indistinguishability vs Live `k = 2` Distortion Tate Pairing):**
  - Positive control: `16` supersingular curves $E(\mathbb{F}_p): y^2 = x^3 + x$ ($p \equiv 3 \pmod 4$, $\#E = p + 1 = h r$ with `12b..18b` prime $r$), live distortion map $\psi(x, y) = (-x, i y)$ over $\mathbb{F}_{p^2}$, exact Miller reduced Tate pairing $\hat{e}(P, Q) = \mathrm{tate}_r(P, \psi(Q))^{(p^2-1)/r}$. Test `100` balanced `DDH`/random tuples per curve (`1,600` total) via $\hat{e}(A, B) == \hat{e}(G, T)$.
  - Cold wall: `28,000` balanced `DDH`/random tuples (`1,000`/curve across `28` cold curves) tested with coordinate cross-ratio, Legendre parity, and trained linear-logistic score. Compare `AUC`, `MI_bc`, and Bonferroni-significant distinguisher count (`16/16` pairing vs `0/28` cold).
- **3C (Generic-Group Affine-Linear Non-Representability of `a * b`):** Across all `28,000` cold triples, exhaustively check all `17^3 = 4,913` short affine combinations $c_0 G + c_1 [a]G + c_2 [b]G$ ($|c_i| \le 8$) plus `|c_i| <= 2` (`125` combos), comparing empirical hit rates against the exact theoretical random expectation $|S|/N$ and verifying no single fixed triple `(c_0, c_1, c_2)` beats random `1/N` chance.

## 5. Panel 4: End-to-End Live Solver Benchmarks

Compare `5` live arms:
1. `maurer_wolf_eaux_cdh_to_dlp_control` (`20/20`, `12b..20b`, `O(poly(log N))`),
2. `den_boer_smooth_nm1_cdh_control` (`16/16`, `12b..20b`, `O(poly(log N))`),
3. `cold_ec_pollard_rho_w16_neg` (`28` curves $\times$ `4` targets = `112/112` verified, `12b..18b`, `O(sqrt(N))`, `O(1)` RAM `< 2 KiB`),
4. `cold_ec_coord_cdh_maurer_probe` (`28` cold curves, live Maurer–Wolf with cold coordinate `CDH` predictor replacing the oracle -> `0/28` solves),
5. `cold_ec_ddh_distinguisher_probe` (`28` cold curves vs `16` `k = 2` pairing controls).

## 6. Panel 5: Zero-Dependency Core Lean 4 Formalization (`>= 120` Theorems, `0 sorry`)

- File: `lean/MaurerWolfCdhDlpAuxiliaryCurveWall.lean` (`leanprover/lean4:v4.34.1`, zero external deps, `< 15 s` build, `>= 120` public constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only).
- Formalizes: (1) `SQDH <-> CDH` polarization identity and `O(1)` equivalence, (2) implicit-exponent ring homomorphism `(E(F_p), +, CDH) ≅ (F_N, +, *)`, (3) exact `E_{aux}(F_N)` affine & homogeneous projective addition in the exponent and Maurer–Wolf shift/CRT recovery, (4) den Boer `F_N^*` Pohlig–Hellman exactness, (5) affine-linear non-representability of bilinear `a * b` over any non-trivial ring/field (`0 = 1` contradiction), Schwartz–Zippel `<= 2/N` hit bound, `DDH` affine blindness, bilinear pairing `DDH` completeness/soundness, and Shoup's `Omega(sqrt(N))` / `secp256k1` `2^{256}` work certification.

## 7. Invalidating & Censoring Conditions
- Any Panel 1 Maurer–Wolf solve failing `[k_rec]G == Q`, any curve having smooth $N - 1$ or $N + 1$ ($\mathrm{lpf} \le \sqrt{N}$), or any auxiliary curve order failing `29`-smoothness or exact group order verification invalidates Panel 1.
- Any Panel 2 den Boer solve failing `[k_rec]G == Q` or any `SQDH <-> CDH` polarization mismatch (`< 1,600/1,600`) invalidates Panel 2.
- Any `k = 2` pairing `DDH` control error (`< 1,600/1,600`) or any `cold_ec_pollard_rho_w16_neg` failure (`< 112/112`) invalidates Panels 3–4.
- Any `sorry`, custom axiom, `native_decide`, or `< 120` public theorems invalidates Panel 5.
- Any command exceeding its mandatory timeout (`15 s` tests, `30 s` binary) is recorded censored and never silently dropped.
