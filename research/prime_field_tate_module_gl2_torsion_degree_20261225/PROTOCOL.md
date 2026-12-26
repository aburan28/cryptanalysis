# Protocol: Mod-`ell` Galois Representations `rho_{E, ell}`, Balasubramanian–Koblitz `N`-Torsion Field Degree, and Cold Prime-Order `E(F_p)` Weil Self-Pairing Collapse (`PRIME-TATE-MODULE-GL2-GALOIS-TORSION-DEGREE-20261225`) `[pcc:unverified]`

- **Study ID:** `PRIME-TATE-MODULE-GL2-GALOIS-TORSION-DEGREE-20261225`
- **Expspec ID:** `EXP-PGL2-001`
- **Wave:** Wave 86A
- **Branch:** `research/prime-tate-module-gl2-torsion-degree-20261225`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical quantity, threshold, count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

## 1. Scientific Question

For an elliptic curve $E/\mathbb{Q}$ and prime $\ell$, the mod-$\ell$ Galois representation $\rho_{E,\ell}: G_{\mathbb{Q}} \to \mathrm{GL}_2(\mathbb{F}_\ell)$ governs the splitting of the $\ell$-torsion field $\mathbb{Q}(E[\ell])$: by Serre's open image theorem, non-CM curves have surjective image onto $\mathrm{GL}_2(\mathbb{F}_\ell)$ for almost all $\ell$, whereas curves with a global $\ell$-isogeny (such as `11a1` at $\ell = 5$) have image inside a Borel subgroup, and CM curves (such as `32a1`) have image inside the normalizer of a Cartan subgroup. Over a finite prime field $\mathbb{F}_p$, the local Frobenius action $\mathrm{Frob}_p \in \mathrm{GL}_2(\mathbb{Z}/N\mathbb{Z})$ on the full $N$-torsion $E[N] \cong (\mathbb{Z}/N\mathbb{Z})^2$ determines the torsion-field extension degree $[\mathbb{F}_p(E[N]) : \mathbb{F}_p] = \mathrm{ord}_N(p)$ (Balasubramanian–Koblitz when $k = \mathrm{ord}_N(p) > 1$), which gates whether a linearly independent second basis point $P_2 \in E(\mathbb{F}_{p^k})[N] \setminus E(\mathbb{F}_p)$ is accessible for a non-degenerate Weil pairing $e_N(G, P_2) \neq 1$ and MOV transfer into $\mathbb{F}_{p^k}^*$ `[pcc:unverified]`.

We test across five experimental and formal panels `[pcc:unverified]`:
- **Q1 (Panel 1 — Positive Control A, $\mathrm{GL}_2(\mathbb{F}_\ell)$ Chebotarev Dichotomy):** Across good primes $p \le 4{,}500$ (with core slice $p \le 3{,}500$, `450+` good primes) at $\ell \in \{5, 7\}$, do `11a1` (Borel `5`-isogeny), `32a1` (CM normalizer of Cartan), and `37a1`/`389a1` (non-CM open image) cleanly separate with exact $\mathrm{GL}_2(\mathbb{F}_\ell)$ Chebotarev statistics `[pcc:unverified]`?
- **Q2 (Panel 2 — Positive Control B, $k = 2$ Torsion Field & Live Weil-Pairing MOV Sub-Rho):** On `16` supersingular $k = 2$ curves ($y^2 = x^3 + x$, $p \equiv 3 \pmod 4$, prime subgroup $N \mid (p + 1)$, `12b..22b`), does explicit $E(\mathbb{F}_{p^2})[N]$ basis construction $\{G, P_2 = \iota(G)\}$ plus our exact zero-dep Miller-loop Weil pairing $e_N$ verify `100%` alternating/non-degenerate/bilinear identities across `1,600` pairs and drive live `16/16` MOV ECDLP recovery via $\mathbb{Z}[i]$ smooth-norm index calculus in $\mathbb{F}_{p^2}^*$ at strictly sub-rho OLS slope `< 0.35 << 0.50` `[pcc:unverified]`?
- **Q3 (Panel 3 — Core Cold Prime-Field $E(\mathbb{F}_p)$ Audit):** Across `32` cold prime-order $E(\mathbb{F}_p)$ curves (`12b..20b`), `16` Borel `11a1` reductions (`#E(F_p) = 5*N`, $N$ prime `12b..18b`), and `16` surjective `37a1` prime-order reductions (`12b..18b`), does cold prime-order $E(\mathbb{F}_p)$ simultaneously enforce:
  1. **3A:** $N^2 \nmid \#E(\mathbb{F}_p)$ on `32/32` curves and exponential torsion-field blowup $k = \mathrm{ord}_N(p) = \Theta(N)$ (`0/32` with $k \le 32$, median $k/N > 0.20$, OLS slope $\log_2 k$ vs $\log_2 N$ in `[0.90, 1.05]`),
  2. **3B:** `3,200/3,200` (`100.0%`) exact Miller-loop Weil self-pairing collapse $e_N(G, [k]G) = 1$ in $\mathbb{F}_p^*$ (`0.000` bits of mutual information), and
  3. **3C:** identical $k = \mathrm{ord}_N(p)$ distribution and zero cold ECDLP leakage (`AUC in [0.493, 0.507]`, `MI_bc <= 0.0002` bits) for Borel `11a1` despite its global $5$-isogeny `[pcc:unverified]`?
- **Q4 (Panel 4 — End-to-End Live Benchmarks):** Across `12b..18b` (`100%` verified `[k_rec]G == Q`), how do `k2_weil_pairing_mov_control` (`16/16`), `cold_random_rho_w16_neg` (`28 x 4 = 112/112`), `borel_11a1_rho_w16_neg` (`16 x 4 = 64/64`, vs matched `37a1` `64/64`), and `cold_fpk_representation_floor` (`32/32`) compare in exact scaling exponent and normalized operations `[pcc:unverified]`?
- **Q5 (Panel 5 — Core Lean 4 Formalization):** Can all core algebraic, matrix-power, Balasubramanian–Koblitz, prime-order non-divisibility, alternating Weil self-pairing collapse, Borel discriminant square, CM trace-zero, and $\Omega(N)$ vs $O(\sqrt{N})$ theorems be formally proved in `lean/TateModuleGl2TorsionDegree.lean` with `>= 105` public theorems, `0 sorry`, zero external dependencies, under Lean 4 `v4.34.1` in `< 15 s` `[pcc:unverified]`?

## 2. Panel 1 — Exact $\mathrm{GL}_2(\mathbb{F}_\ell)$ Chebotarev Dichotomy `[pcc:unverified]`

- **Curves:** Exact LMFDB minimal Weierstrass models over $\mathbb{Q}$:
  - `11a1`: $y^2 + y = x^3 - x^2 - 10x - 20$ (conductor $11$; rational $5$-torsion, Borel image at $\ell = 5$, surjective at $\ell = 7$),
  - `32a1`: $y^2 = x^3 - x$ (conductor $32$; CM by $\mathbb{Z}[i]$, normalizer of Cartan at $\ell = 5, 7$),
  - `37a1`: $y^2 + y = x^3 - x$ (conductor $37$; non-CM, surjective at $\ell = 5, 7$),
  - `389a1`: $y^2 + y = x^3 + x^2 - 2x$ (conductor $389$; non-CM, surjective at $\ell = 5, 7$).
- **Primes:** All primes $5 \le p \le 4{,}500$ not dividing the curve conductor and $p \neq \ell$ (`~605+` good primes per curve; core slice $p \le 3{,}500$ has `~485+` good primes, both reported explicitly).
- **Exact Frobenius charpoly:** Compute exact $a_p = -\sum_{x=0}^{p-1} \left(\frac{4(x^3+a_2 x^2+a_4 x+a_6)+(a_1 x+a_3)^2}{p}\right)$ and charpoly $X^2 - a_p X + p \pmod \ell$ with discriminant $D = (a_p^2 - 4p) \bmod \ell$.
- **Exact $\mathrm{GL}_2(\mathbb{F}_\ell)$ reference densities** (cross-checked by exhaustive matrix enumeration over all $|\mathrm{GL}_2(\mathbb{F}_\ell)| = (\ell^2 - 1)(\ell^2 - \ell)$ invertible $2 \times 2$ matrices) `[pcc:unverified]`:
  - Split `(D/ell) = +1`: $\frac{\ell - 2}{2(\ell - 1)}$ (`3/8 = 37.50%` at $\ell = 5$, `5/12 = 41.67%` at $\ell = 7$),
  - Nonsplit `(D/ell) = -1`: $\frac{\ell}{2(\ell + 1)}$ (`5/12 = 41.67%` at $\ell = 5$, `7/16 = 43.75%` at $\ell = 7$),
  - Ramified `D = 0`: $\frac{\ell}{\ell^2 - 1}$ (`5/24 = 20.83%` at $\ell = 5$, `7/48 = 14.58%` at $\ell = 7$),
  - Trace zero `a_p = 0 mod ell`: $\frac{\ell}{\ell^2 - 1}$ (`5/24 = 20.83%` at $\ell = 5$, `7/48 = 14.58%` at $\ell = 7$).
- **Statistics:** Exact 3-category Pearson $\chi^2$ (`df = 2`) with exact tail $p = e^{-\chi^2/2}$, binomial Wald $Z$ for nonsplit deficit (`11a1`) and trace-zero excess (`32a1`), and $\sqrt{\chi^2}$ separation.

## 3. Panel 2 — Positive Control B: $k = 2$ Explicit $E(\mathbb{F}_{p^2})[N]$ Basis & Live Weil-Pairing MOV Sub-Rho `[pcc:unverified]`

- **Corpus:** `16` deterministically generated supersingular curves $E/\mathbb{F}_p: y^2 = x^3 + x$ with $p \equiv 3 \pmod 4$, $\#E(\mathbb{F}_p) = p + 1 = 4 c_0 N$, and odd prime subgroup order $N$ spanning bit lengths `[12, 12, 13, 14, 14, 15, 16, 16, 17, 18, 18, 19, 20, 20, 21, 22]`. Since $p \equiv -1 \pmod N$ and $N \ge 3$ is prime, $k = \mathrm{ord}_N(p) = 2$ identically.
- **Explicit basis & Frobenius matrix:** Work in $\mathbb{F}_{p^2} = \mathbb{F}_p[i]/(i^2 + 1)$. Take $G = (x_G, y_G) \in E(\mathbb{F}_p)[N] \setminus \{\mathcal{O}\}$ and $P_2 = \iota(G) = (-x_G, i y_G) \in E(\mathbb{F}_{p^2})[N] \setminus E(\mathbb{F}_p)$. Explicitly verify $\mathrm{Frob}_p(G) = G$, $\mathrm{Frob}_p(P_2) = -P_2 = [p]P_2$, matching the exact diagonal matrix $\begin{pmatrix} 1 & 0 \\ 0 & p \end{pmatrix} \pmod N$.
- **Exact Miller-loop Weil pairing:** Implement both the unshifted pairing $e_N^{\text{raw}}(P, Q) = (-1)^N f_{N, P}(Q) / f_{N, Q}(P)$ (for linearly independent $P, Q$) and the general shifted pairing
  $$e_N(P, Q) = \frac{f_{N, P}(Q + S) / f_{N, P}(S)}{f_{N, Q}(P - S) / f_{N, Q}(-S)}$$
  valid for all $P, Q \in E[N]$ (including $Q \in \langle P \rangle$), cross-checking exact equality between unshifted and shifted formulas on independent pairs. Across `1,600` random pairs (`100` per curve), verify `100%` alternating $e_N(P, P) = 1$, non-degeneracy $\mathrm{ord}(e_N(G, P_2)) = N$, and bilinearity $e_N([a]G, [b]P_2) = e_N(G, P_2)^{a b \bmod N}$.
- **Live MOV solver (`Z[i]` smooth-norm index calculus in $\mathbb{F}_{p^2}^*$):**
  1. Map target $(G, Q)$ to $\alpha = e_N(G, P_2), \beta = e_N(Q, P_2) \in \mu_N \subset \mathbb{F}_{p^2}^*$.
  2. For random exponents $r$, apply exact 2D Gauss/Lagrange lattice reduction to $(x y^{-1} : 1) \pmod p$ for $\alpha^r = x + y i$, producing coprime $(a', b') \in \mathbb{Z}^2$ with norm $a'^2 + b'^2 \lesssim 1.155 p$ whose odd prime factors are exclusively split primes $q \equiv 1 \pmod 4$.
  3. Collect $B$-smooth relations over split Gaussian primes $\pi_q$ ($q \equiv 1 \pmod 4, q \le B$), verify every relation exactly in $\mathbb{F}_{p^2}^*$ after clearing $\mathbb{F}_p^*$ and torsion units via the $4(p - 1)$-th power, solve the exact linear system mod $N$ by Gaussian elimination, perform smooth descent on $\beta \cdot \alpha^s$, and verify `[k_rec]G == Q` on $E(\mathbb{F}_p)$.
  4. Charge all Miller steps, $\mathbb{F}_{p^2}$ multiplications, lattice reductions, trial divisions, Gaussian elimination ops, and descent steps honestly; compare OLS log-log slope against matched `W = 16` cycle-free `<-1>`-rho (`4` seeds per curve, `64/64` verified) `[pcc:unverified]`.

## 4. Panel 3 — Core Cold Prime-Field $E(\mathbb{F}_p)$ Audit `[pcc:unverified]`

- **3A (Torsion-Field Explosion):** On `32` deterministically generated cold prime-order curves $E(\mathbb{F}_p)$ (`#E(F_p) = N` prime, non-anomalous $N \neq p$, bit lengths `12b..20b`: `4` curves each at `12..18b` + `2` each at `19..20b`), verify `32/32` $N^2 \nmid \#E(\mathbb{F}_p)$, compute exact $k = \mathrm{ord}_N(p)$ via exact prime factorization of $N - 1$ (certifying $p^k \equiv 1 \pmod N$ and $p^{k/q} \not\equiv 1 \pmod N$ for every prime $q \mid k$), and fit OLS $\log_2 k$ vs $\log_2 N$.
- **3B (Weil Self-Pairing Collapse in $E(\mathbb{F}_p)$):** Across `3,200` cold pairs `(G, Q = [k]G)` (`100` per curve across all `32` curves), evaluate the exact shifted Miller-loop Weil pairing $e_N(G, Q)$ directly over $\mathbb{F}_p$ (never extending to $\mathbb{F}_{p^k}$), verifying `3,200/3,200` exact $e_N(G, Q) = 1$ and `0.000` bits mutual information.
- **3C (Borel `11a1` Cold Invariance):** Select `16` primes `p` where `11a1` reduced mod $p$ has `#E(F_p) = 5 * N` with prime subgroup order $N$ matching bit schedule `[12, 12, 13, 13, 14, 14, 15, 15, 16, 16, 16, 17, 17, 17, 18, 18]` (the cofactor $5$ is forced globally by `11a1`'s rational $5$-torsion), plus `16` matched prime-order reductions of `37a1` (`#E(F_p) = N` prime) and `16` matched cold random curves.
  - Compare $k = \mathrm{ord}_N(p)$ distributions across all three families.
  - Explicitly construct the rational Vélu $5$-isogeny $\phi_5: \mathrm{11a1}_p \to \mathrm{11a3}_p$ from a verified $5$-torsion kernel point $T \in E(\mathbb{F}_p)[5]$, verify homomorphism equivariance $\phi_5([k]G) = [k]\phi_5(G)$ on `100%` of test targets, and sample `4,000` random cold scalars $k$ per curve (`64,000` pooled samples) to measure `AUC` and Miller–Madow bias-corrected `MI_bc` (`8` bins) of $x(\phi_5([k]G))/p$ for predicting the parity/MSB of $k$ `[pcc:unverified]`.

## 5. Panel 4 — End-to-End Live Benchmarks `[pcc:unverified]`

Head-to-head live benchmark with `100%` `[k_rec]G == Q` verification across four arms `[pcc:unverified]`:
1. `k2_weil_pairing_mov_control`: `16/16` live MOV solves (`12b..22b`) vs matched `W = 16` `<-1>`-rho (`64/64`) `[pcc:unverified]`.
2. `cold_random_rho_w16_neg`: `28` cold curves (`12b..18b`) $\times$ `4` seeds = `112/112` verified solves using cycle-free `W = 16` negation-map (`<-1>`) Teske Pollard rho with exact group-op accounting `[pcc:unverified]`.
3. `borel_11a1_rho_w16_neg`: `16` Borel `11a1` reductions (`12b..18b`) $\times$ `4` seeds = `64/64` verified solves compared via Welch two-sample $Z$ on normalized $S = \text{ops}/\sqrt{N}$ against both `37a1` (`16 x 4 = 64/64`) and `cold_random_rho_w16_neg` (`112/112`) `[pcc:unverified]`.
4. `cold_fpk_representation_floor`: exact lower bound $k = \mathrm{ord}_N(p)$ $\mathbb{F}_p$-multiplications for a single dense $\mathbb{F}_{p^k}$ multiplication (and $k \lfloor \log_2 N \rfloor$ for a single Miller loop) across all `32/32` cold curves (`12b..20b`).

## 6. Panel 5 — Zero-Dependency Core Lean 4 Formalization `[pcc:unverified]`

File: `lean/TateModuleGl2TorsionDegree.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `>= 105` public theorems, `0 sorry`, `0 axiom`, `0 native_decide`, `< 15 s` build):
1. `2 x 2` integer matrix ring (`Mat2`), determinant/trace multiplicativity, Cayley–Hamilton, modular congruence.
2. Upper-triangular Frobenius matrix `[[1, b], [0, p]]` exact power induction `[[1, b * geomSum p m], [0, p^m]]` and geometric-series identity `(p - 1) * geomSum p m = p^m - 1`.
3. Balasubramanian–Koblitz `k > 1` diagonalizability theorem (`p^k == 1 mod N` and `gcd(p - 1, N) = 1` implies `M^k == I mod N`, converse minimality, and anomalous `p == 1 mod N` unipotent Jordan counterexample).
4. Prime-order `E[N] ⊂ E(F_p)` impossibility (`IsPrime N -> ¬ (N * N ∣ N)` and cofactor-5 extension `¬ (N * N ∣ 5 * N)` for `N > 5`).
5. Abstract alternating bilinear pairing self-collapse (`e(P, P) = 1` implies `e(P, [k]P) = 1` and `e([a]P, [b]P) = 1`, zero distinguishability, plus non-degenerate MOV transfer `e([k]G, P_2) = e(G, P_2)^k`).
6. Borel matrix discriminant square identity `(a + d)^2 - 4(a d) = (a - d)^2`, conjugation invariance, CM anti-diagonal trace-zero identity, and coprime $\ell$-isogeny discrete-log invariance.
7. Representation-floor arithmetic dominance (`k = Theta(N)` dominates `sqrt(N)`).

## 7. Invalidation & Falsification Conditions

The study is invalidated or falsified if any of the following occur `[pcc:unverified]`:
- Any Frobenius trace $a_p$ or $\mathrm{GL}_2(\mathbb{F}_\ell)$ matrix count fails exact cross-check;
- Any of the `1,600` Panel 2 Weil pairing checks fails alternating/non-degeneracy/bilinearity or shifted/unshifted parity;
- Any ECDLP solver across Panels 2 or 4 fails `[k_rec]G == Q` verification;
- `k2_weil_pairing_mov_control` fails to achieve live sub-rho `OLS < 0.35`;
- Any cold prime-order curve exhibits $e_N(G, [k]G) \neq 1$ over $\mathbb{F}_p$;
- `11a1` cold ECDLP exhibits `AUC` outside `[0.493, 0.507]`, `MI_bc > 0.0002` bits, or `|Welch Z| >= 2.0` vs `37a1`/cold random;
- `lean/TateModuleGl2TorsionDegree.lean` contains any `sorry`, custom `axiom`, or `native_decide`, or has `< 105` public theorems.
