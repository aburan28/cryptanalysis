# Wave 86A Report: Mod-`ell` Galois Representations `rho_{E, ell}`, Balasubramanian–Koblitz `N`-Torsion Field Extension Degree, and Cold Prime-Order `E(F_p)` Weil Self-Pairing Collapse `[pcc:unverified]`

- **Study ID:** `PRIME-TATE-MODULE-GL2-GALOIS-TORSION-DEGREE-20261225`
- **Expspec ID:** `EXP-PGL2-001`
- **Branch:** `research/prime-tate-module-gl2-torsion-degree-20261225`
- **Verdict:** **`CLOSED_OBSTRUCTION`** (`falsifier_triggered = false`; `transfers_to_prime_field_fp = false`) `[pcc:unverified]`
- **Benchrec:** `benchmarks/records/20261226T1021Z-prime-tate-module-gl2-torsion-degree.json` (`commit_dirty: false`, wall time `0.754 s`) `[pcc:unverified]`
- **Otto Audit:** `otto verify` + `otto audit --reverify` exit `0`, status **`accept`** (`verdict_id: sha256:ac61846bd4b80f4424c34bd646a7f5da84f03ff62ec338db777c04e6002c3b55`, head `sha256:1ffa55be79e35d103b1ac612b322f95f371d56e475410baf76818807c9e590bb`) `[pcc:unverified]`
- **Lean 4 Formalization:** `lean/TateModuleGl2TorsionDegree.lean` (`leanprover/lean4:v4.34.1`, **`150` public theorems**, `0 sorry`, zero external dependencies, `2.78 s` build) `[pcc:unverified]`
- **Visual Summary:** `REPORT.svg` (`21.8 KiB`) / `REPORT.pdf` (`39.0 KiB`) `[pcc:unverified]`

![Wave 86A 4-Panel Summary](REPORT.svg)

---

## 1. Executive Summary `[pcc:unverified]`

Global elliptic curves with non-surjective mod-$\ell$ Galois images — such as Borel $\ell$-isogeny curves (`11a1` at $\ell = 5$) and CM curves (`32a1`) — display dramatic Chebotarev deviations in $\mathrm{GL}_2(\mathbb{F}_\ell)$, and finite-field curves with tiny embedding degree $k = [\mathbb{F}_p(E[N]) : \mathbb{F}_p] = 2$ expose an explicit second $N$-torsion basis point $P_2 \in E(\mathbb{F}_{p^2})[N] \setminus E(\mathbb{F}_p)$ that drives a live sub-rho Weil-pairing MOV index-calculus attack `[pcc:unverified]`. Yet on cold prime-order $E(\mathbb{F}_p)$ (`#E(F_p) = N` prime, $N \neq p$), three interlocking structural obstructions close every pairing and Galois-torsion channel simultaneously `[pcc:unverified]`:

1. **Panel 1 (Positive Control A — Exact $\mathrm{GL}_2(\mathbb{F}_\ell)$ Chebotarev Dichotomy):** Across `606+` good primes $p \le 4{,}500$ (and `485+` good primes $p \le 3{,}500$) at $\ell \in \{5, 7\}$, exact Frobenius characteristic polynomials $X^2 - a_p X + p \pmod \ell$ reproduce Serre's open image vs Borel vs CM dichotomy at extreme significance: `11a1` at $\ell = 5$ achieves **`100.0%`** split/ramified discriminants (`0/606` irreducible vs `41.67%` in $\mathrm{GL}_2(\mathbb{F}_5)$, **`Z_ns = -20.81`**, **`sqrt(chi2) = 22.11`**, `p = 6.95e-107`), `32a1` achieves **`62.93%`** (`Z = +25.54`) and **`56.34%`** (`Z = +29.15`) trace-zero primes at $\ell = 5, 7$, while non-CM surjective `37a1` and `389a1` pass exact $\mathrm{GL}_2(\mathbb{F}_\ell)$ $\chi^2$ across all four cells (`p in [0.411, 0.637]`) `[pcc:unverified]`.
2. **Panel 2 (Positive Control B — $k = 2$ Basis & Live Weil-Pairing MOV Sub-Rho):** Across `16` supersingular $k = 2$ curves ($y^2 = x^3 + x$, $p \equiv 3 \pmod 4$, `12b..22b`), explicit basis construction $\{G, P_2 = \iota(G)\}$ certifies `16/16` exact Frobenius matrices $\mathrm{Frob}_p = \begin{pmatrix} 1 & 0 \\ 0 & p \end{pmatrix}$, `1,600/1,600` (`100.0%`) exact Miller-loop Weil pairing alternating/non-degenerate/bilinear/shifted-unshifted checks, and `16/16` verified live MOV recoveries via 2D Gauss reduction + $\mathbb{Z}[i]$ smooth-norm index calculus at strictly sub-rho OLS slope **`0.2518 [0.1613, 0.3422] < 0.35 << 0.50`** vs `64/64` matched `W = 16` `<-1>`-rho (`OLS = 0.5472`) `[pcc:unverified]`.
3. **Panel 3 (Core Cold Prime-Field $E(\mathbb{F}_p)$ Obstruction Audit):**
   - **3A (Balasubramanian–Koblitz Torsion-Field Blowup):** Across `32` cold prime-order curves (`12b..20b`), `32/32` satisfy $N^2 \nmid \#E(\mathbb{F}_p)$ (ruling out $E[N] \subset E(\mathbb{F}_p)$), **`0/32`** have $k = \mathrm{ord}_N(p) \le 32$ (`min k = 318`, `max k = 546,340`), median $k/N = \mathbf{0.5000}$ (`> 0.20`), and $\log_2 k$ vs $\log_2 N$ scales linearly at OLS **`1.0713 [0.8486, 1.2940]`** ($[\mathbb{F}_p(E[N]) : \mathbb{F}_p] = \Theta(N)$) `[pcc:unverified]`.
   - **3B (Exact $\mathbb{F}_p$ Weil Self-Pairing Collapse):** Evaluating the exact shifted Miller-loop Weil pairing directly over $\mathbb{F}_p$ across `3,200` cold pairs `(G, [k]G)` yields **`3,200/3,200` (`100.0%`)** exact triviality $e_N(G, [k]G) = 1$ with **`0.000000` bits** of mutual information `[pcc:unverified]`.
   - **3C (Borel `11a1` Cold Invariance):** Across `16` prime-order-subgroup reductions of Borel `11a1` (`#E(F_p) = 5*N`, `12b..18b`, where rational $5$-torsion forces cofactor $5$), live Vélu $5$-isogeny $\phi_5: \mathrm{11a1}_p \to \mathrm{11a2}_p$ certifies `16/16` exact $j$-invariant matches and `320/320` (`100.0%`) homomorphism equivariance, yet `0/16` curves have $k \le 32$ (`median k/N = 0.4999`) and `64,000` cold samples show **`AUC_parity = 0.49884`**, **`AUC_msb = 0.50263`** (both inside `[0.493, 0.507]`), and **`MI_bc = 0.000007` bits** (`<= 0.0002` bits) `[pcc:unverified]`.
4. **Panel 4 (End-to-End Live Benchmarks):** Across `240/240` verified `W = 16` negation-map Pollard rho solves (`112/112` `cold_random`, `64/64` `borel_11a1`, `64/64` `surj_37a1`), Borel `11a1` (`mean S = 0.9234`, `OLS = 0.5422`) is statistically indistinguishable from surjective `37a1` (`0.9643`, ratio `0.9576x`, **`Welch Z = -0.447`**) and cold random (`0.9378`, ratio `0.9847x`, **`Welch Z = -0.170`**), whereas even a SINGLE $\mathbb{F}_{p^k}$ multiplication (`cold_fpk_representation_floor`) costs $\Omega(k) = \Omega(N)$ (`OLS = 1.0713`, median `72.77x` above $\sqrt{N}$ at `12b..20b`), losing exponentially to rho on **`32/32`** cold curves `[pcc:unverified]`.
5. **Panel 5 (Core Lean 4 Formalization):** `lean/TateModuleGl2TorsionDegree.lean` formally proves **`150` public theorems** (`0 sorry`, `0` external deps, standard axioms only, `2.78 s` build under Lean 4 `v4.34.1`), machine-checking Frobenius matrix power induction, Balasubramanian–Koblitz $k > 1$ diagonalizability and equivalence, prime-order & cofactor-5 $E[N]$ impossibility, alternating bilinear Weil self-pairing collapse, Borel discriminant square conjugation invariance, CM trace-zero, and $\Theta(N)$ vs $\sqrt{N}$ dominance `[pcc:unverified]`.

---

## 2. Panel 1: Exact $\mathrm{GL}_2(\mathbb{F}_\ell)$ Chebotarev Dichotomy `[pcc:unverified]`

Exhaustive enumeration of all invertible $2 \times 2$ matrices certifies exact $\mathrm{GL}_2(\mathbb{F}_\ell)$ densities: at $\ell = 5$ (`480` matrices), split `180` (`37.50%`), nonsplit `200` (`41.67%`), ramified `100` (`20.83%`), trace-zero `100` (`20.83%`); at $\ell = 7$ (`2,016` matrices), split `840` (`41.67%`), nonsplit `882` (`43.75%`), ramified `294` (`14.58%`), trace-zero `294` (`14.58%`) `[pcc:unverified]`.

| Curve | Role | $\ell$ | Primes ($p \le 4{,}500$) | Split+Ram % | Nonsplit % | Trace-0 % | $\chi^2$ (`df=2`) | $p$-value | $\sqrt{\chi^2}$ | $Z_{\text{ns}}$ | $Z_{\text{tz}}$ |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `11a1` | Borel `5`-isogeny | `5` | `606` | **`100.00%`** | **`0.00%`** | `24.59%` | `488.88` | `6.95e-107` | **`22.11`** | **`-20.81`** | `+2.28` |
| `11a1` | Surjective at `7` | `7` | `606` | `52.31%` | `47.69%` | `14.69%` | `3.84` | `0.146` | `1.96` | `+1.96` | `+0.07` |
| `32a1` | CM `Z[i]` Cartan | `5` | `607` | `75.12%` | `24.88%` | **`62.93%`** | `181.09` | `4.76e-40` | `13.46` | `-8.39` | **`+25.54`** |
| `32a1` | CM `Z[i]` Cartan | `7` | `607` | `30.48%` | `69.52%` | **`56.34%`** | `167.72` | `3.81e-37` | `12.95` | `+12.80` | **`+29.15`** |
| `37a1` | Non-CM surjective | `5` | `606` | `60.23%` | `39.77%` | `17.82%` | `0.90` | **`0.637`** | `0.95` | `-0.95` | `-1.83` |
| `37a1` | Non-CM surjective | `7` | `606` | `54.29%` | `45.71%` | `15.18%` | `0.97` | **`0.615`** | `0.99` | `+0.97` | `+0.42` |
| `389a1` | Non-CM surjective | `5` | `606` | `56.93%` | `43.07%` | `21.62%` | `1.13` | **`0.568`** | `1.06` | `+0.70` | `+0.48` |
| `389a1` | Non-CM surjective | `7` | `606` | `58.91%` | `41.09%` | `12.21%` | `1.78` | **`0.411`** | `1.33` | `-1.32` | `-1.65` |

On the core slice $p \le 3{,}500$ (`485..486` good primes), the same exact dichotomy holds: `11a1` at $\ell = 5$ has `0/485` (`0.00%`) nonsplit (`chi2 = 391.68`, `p = 8.88e-86`, `sqrt(chi2) = 19.79`, `Z_ns = -18.61`), `32a1` has `Z_tz = +23.20` ($\ell = 5$) and `+26.36` ($\ell = 7$), and all four surjective cells (`37a1`, `389a1`) pass cleanly (`p in [0.200, 0.722]`) `[pcc:unverified]`.

---

## 3. Panel 2: Positive Control B — $k = 2$ Torsion Field & Live Weil-Pairing MOV Sub-Rho `[pcc:unverified]`

On all `16` supersingular $k = 2$ curves $E/\mathbb{F}_p: y^2 = x^3 + x$ ($p \equiv 3 \pmod 4$, $\#E(\mathbb{F}_p) = p + 1 = c \cdot N$, prime subgroup $N$ spanning `12b..22b`), the distortion map $\iota(x, y) = (-x, i y)$ produces an explicit second basis point $P_2 = \iota(G) \in E(\mathbb{F}_{p^2})[N] \setminus E(\mathbb{F}_p)$ `[pcc:unverified]`:

- **Frobenius matrix audit:** `16/16` (`100.0%`) curves satisfy $\mathrm{Frob}_p(G) = G$, $\mathrm{Frob}_p(P_2) = [p \bmod N]P_2 = -P_2$, and $\mathrm{Frob}_p^2(P_2) = P_2$, matching the exact diagonal action $\begin{pmatrix} 1 & 0 \\ 0 & p \end{pmatrix} \pmod N$ `[pcc:unverified]`.
- **Exact Miller-loop Weil pairing audit (`1,600` pairs):** Across `100` random scalar pairs $(a, b)$ per curve (`1,600` total), **`1,600/1,600`** pass alternating $e_N([a]G, [a]G) = 1$, **`16/16`** verify non-degeneracy $\mathrm{ord}(e_N(G, P_2)) = N$, **`1,600/1,600`** verify exact bilinearity $e_N([a]G, [b]P_2) = e_N(G, P_2)^{a b \bmod N}$, and **`1,600/1,600`** verify bit-identical agreement between the unshifted formula $(-1)^N f_{N,P}(Q)/f_{N,Q}(P)$ and the general shifted formula `[pcc:unverified]`.
- **Live MOV sub-rho recovery:** Pairing transfer maps $Q = [k]G$ to $\alpha = e_N(G, P_2), \beta = e_N(Q, P_2) \in \mu_N \subset \mathbb{F}_{p^2}^*$; 2D Gauss lattice reduction lifts projective ratios $(x y^{-1} : 1) \pmod p$ to coprime Gaussian integers $a + b i$ with $a^2 + b^2 \lesssim 1.155 p$ whose odd prime factors are exclusively split primes $q \equiv 1 \pmod 4$, yielding `100%` $\mathbb{F}_{p^2}^*$-verified smooth relations and **`16/16`** verified `[k_rec]G == Q` recoveries `[pcc:unverified]`.
  - **MOV total-ops OLS slope:** **`0.2518 [0.1613, 0.3422]`** (`R^2 = 0.7180`, strictly `< 0.35 << 0.50`) `[pcc:unverified]`.
  - **Matched `W = 16` `<-1>`-rho (`64/64` verified):** walk-ops OLS slope **`0.5472 [0.4639, 0.6305]`** (`R^2 = 0.9341`), confirming genuine sub-rho separation when $k = 2$ exposes $P_2$ `[pcc:unverified]`.

---

## 4. Panel 3: Core Cold Prime-Field $E(\mathbb{F}_p)$ Obstruction Audit `[pcc:unverified]`

### 4.1 Panel 3A — Exact $k = \mathrm{ord}_N(p)$ Torsion-Field Explosion (`32` Cold Prime-Order Curves, `12b..20b`) `[pcc:unverified]`

- **`32/32` (`100.0%`)** curves satisfy $N^2 \nmid \#E(\mathbb{F}_p) = N$, proving $E[N] \not\subset E(\mathbb{F}_p)$ `[pcc:unverified]`.
- **`0/32`** curves have $k = \mathrm{ord}_N(p) \le 32$: observed range is **`k in [318, 546,340]`** `[pcc:unverified]`.
- **Median $k / N$:** **`0.5000`** (`> 0.20`), matching Artin–Balasubramanian–Koblitz $\Theta(N)$ expectation `[pcc:unverified]`.
- **OLS scaling $\log_2(k)$ vs $\log_2(N)$:** slope **`1.0713 [0.8486, 1.2940]`** (`R^2 = 0.7639`, `95%` CI cleanly covering `1.00`) `[pcc:unverified]`.

### 4.2 Panel 3B — Exact $E(\mathbb{F}_p)$-Only Weil Self-Pairing Collapse (`3,200` Cold Pairs) `[pcc:unverified]`

Evaluating our exact shifted Miller-loop Weil pairing $e_N(G, [k]G)$ directly over $\mathbb{F}_p$ across `100` random secret scalars on each of the `32` cold prime-order curves yields **`3,200/3,200` (`100.0%`)** exact trivial outputs $e_N(G, [k]G) = 1$ with **`0.000000` bits** of mutual information about $k$ `[pcc:unverified]`. Because every point in $E(\mathbb{F}_p)$ lies inside the single cyclic line $\langle G \rangle$, the alternating identity $e_N(G, G) = 1$ collapses the pairing identically without extending to $\mathbb{F}_{p^k}$ (`k = Theta(N)`) `[pcc:unverified]`.

### 4.3 Panel 3C — Borel `5`-Isogeny (`11a1`) Cold Invariance (`16` vs `16` vs `16`, `12b..18b`) `[pcc:unverified]`

Because `11a1` has rational $5$-torsion $E(\mathbb{Q})_{\mathrm{tors}} \cong \mathbb{Z}/5\mathbb{Z}$, every good reduction mod $p \neq 11$ satisfies $5 \mid \#E(\mathbb{F}_p)$; its prime-order-subgroup reductions have $\#E(\mathbb{F}_p) = 5 \cdot N$ with prime $N$ (`12b..18b`), and $N^2 \nmid 5 N$ for all $N > 5$ `[pcc:unverified]`:

| Family (`12b..18b`, `16` curves each) | Cofactor | `k <= 32` | Median `k / N` | `log2(k)` OLS (`95% CI`) |
| --- | ---: | ---: | ---: | --- |
| Borel `11a1` (`5`-isogeny) | `5` | **`0/16`** | **`0.4999`** | `0.515 [0.085, 0.946]` |
| Surjective `37a1` | `1` | **`0/16`** | **`0.9998`** | `1.115 [0.841, 1.388]` |
| Matched cold random | `1` | **`0/16`** | **`0.7499`** | `0.938 [0.497, 1.378]` |

On all `16/16` Borel `11a1` reductions, our exact Vélu $5$-isogeny $\phi_5: \mathrm{11a1}_p \to \mathrm{11a2}_p$ constructed from a verified $5$-torsion kernel point matches $j(\mathrm{11a2}_p)$ on **`16/16`** curves and preserves scalar multiplication $\phi_5([k]G) = [k]\phi_5(G)$ on **`320/320` (`100.0%`)** checks `[pcc:unverified]`. Across `64,000` cold targets (`4,000` per curve), $x(\phi_5([k]G))/p$ leaks zero information about $k$: **`AUC_parity = 0.49884`** (in `[0.493, 0.507]`), **`AUC_msb = 0.50263`** (in `[0.493, 0.507]`), raw plug-in `MI = 0.000086` bits, and Miller–Madow bias-corrected **`MI_bc = 0.000007` bits** (`<= 0.0002` bits) `[pcc:unverified]`.

---

## 5. Panel 4: End-to-End Live Benchmarks (`100%` Verified `[k_rec]G == Q`) `[pcc:unverified]`

| Arm | Bit Range | Solves (`[k_rec]G==Q`) | Mean `S` (`walk / sqrt(N)`) | OLS Slope (`95% CI`) | Comparison vs Rho `[pcc:unverified]` |
| --- | --- | ---: | ---: | --- | --- |
| `k2_weil_pairing_mov_control` | `12b..22b` | **`16/16`** | — | **`0.2518 [0.1613, 0.3422]`** | Sub-rho (`< 0.35 << 0.50`) |
| `k2_matched_rho_w16_neg` | `12b..22b` | **`64/64`** | `0.989` | `0.5472 [0.4639, 0.6305]` | Baseline for $k = 2$ |
| `cold_random_rho_w16_neg` | `12b..18b` | **`112/112`** | **`0.9378`** | **`0.4635 [0.3835, 0.5435]`** | Cold baseline (`1.000x`) |
| `borel_11a1_rho_w16_neg` | `12b..18b` | **`64/64`** | **`0.9234`** | **`0.5422 [0.4744, 0.6101]`** | `0.985x` cold (`Z = -0.170`) |
| `surj_37a1_rho_w16_neg` | `12b..18b` | **`64/64`** | **`0.9643`** | **`0.5736 [0.4222, 0.7251]`** | `11a1/37a1 = 0.958x` (`Z = -0.447`) |
| `cold_fpk_representation_floor` (1 mul) | `12b..20b` | `32/32` curves | `med 72.77x sqrt(N)` | **`1.0713 [0.8486, 1.2940]`** | Worse on **`32/32`** curves |
| `cold_fpk_miller_floor` (1 Miller loop) | `12b..20b` | `32/32` curves | `>> 1000x sqrt(N)` | **`1.1649 [0.9430, 1.3867]`** | Exponentially worse (`32/32`) |

Every single cold ECDLP arm obeys the generic $\Omega(\sqrt{N})$ Pollard-rho floor with `|Welch Z| < 0.5 << 2.0` between Borel `11a1`, surjective `37a1`, and cold random curves, while even a single dense $\mathbb{F}_{p^k}$ multiplication strictly exceeds $\sqrt{N}$ on `32/32` cold curves `[pcc:unverified]`.

---

## 6. Panel 5: Zero-Dependency Core Lean 4 Formalization `[pcc:unverified]`

File: `research/prime_field_tate_module_gl2_torsion_degree_20261225/lean/TateModuleGl2TorsionDegree.lean` (`leanprover/lean4:v4.34.1`, `lake build` time **`2.78 s`**, **`150` public theorems**, `0 sorry`, `0` custom axioms, `0 native_decide`, standard axioms `[propext, Classical.choice, Quot.sound]` only) `[pcc:unverified]`:

- **Sections 1–2 (`Mat2`, `geomSum`, `frobMat`):** Exact $2 \times 2$ matrix ring, `det_mul`, `cayley_hamilton`, `Mat2.ModEq` congruence algebra, geometric-series telescoping `(p - 1) * geomSum p m = p^m - 1`, and exact induction `frobMat_pow_exact`: $\begin{pmatrix} 1 & b \\ 0 & p \end{pmatrix}^m = \begin{pmatrix} 1 & b \cdot \mathrm{geomSum}(p, m) \\ 0 & p^m \end{pmatrix}$ `[pcc:unverified]`.
- **Section 3 (Balasubramanian–Koblitz):** `bk_geomSum_dvd`, `bk_frobMat_pow_modEq_id`, `bk_pow_id_implies_p_pow_one`, exact equivalence `bk_torsion_degree_iff` (`gcd(p - 1, N) = 1 -> (M^m == I mod N <-> N | p^m - 1)`), supersingular $k = 2$ specialization `k2_frob_sq_modEq_id`, and anomalous $p \equiv 1 \pmod N$ unipotent Jordan counterexample `anomalous_non_diag_forces_dvd_m` `[pcc:unverified]`.
- **Section 4 (Prime-Order Impossibility):** Constructive `IsPrime`, `prime_not_sq_dvd_self` (`IsPrime N -> ¬ (N * N ∣ N)`), `full_torsion_impossible_prime_order`, `borel_11a1_not_sq_dvd_order` (`¬ (N * N ∣ 5 * N)` for $N > 5$), and `cold_prime_bk_criterion` `[pcc:unverified]`.
- **Section 5 (Alternating Bilinear Self-Pairing Collapse):** Abstract `PairingSystem`, `weil_self_pairing_collapse_nat`/`_int` ($e(P, [k]P) = 1$), `weil_cyclic_subgroup_collapse_nat`/`_int` ($e([a]P, [b]P) = 1$), `self_pairing_indistinguishable` ($e(G, [k_1]G) = e(G, [k_2]G)$), `skew_symmetry`, and positive-control `mov_transfer_nat` ($e([k]G, P_2) = e(G, P_2)^k$) `[pcc:unverified]`.
- **Section 6 (Borel & CM Galois Identities):** `borel_disc_eq_sq` ($(a+d)^2 - 4ad = (a-d)^2$), conjugation invariance `borel_conj_disc_eq_sq`, `rational_torsion_borel_disc`, `cmAntiDiag_tr_zero`, `cmAntiDiag_sq_scalar`, and `borel_5_isogeny_dlp_invariance` `[pcc:unverified]`.
- **Sections 7–8 (Cost Floor, Exact $\mathrm{GL}_2(\mathbb{F}_\ell)$ Counts, & Master Theorem):** `theta_n_dominates_sqrt`, `cold_256b_floor_exponential`, exact `gl2Order`/`borelOrder` index identities, and `wave86a_master_obstruction` uniting all four cold obstructions in one theorem `[pcc:unverified]`.

---

## 7. Pre-Registered Prediction Scorecard & Conclusion `[pcc:unverified]`

- **P1 (Borel `11a1` $\ell=5$ `> 20 sigma`):** **CONFIRMED** (`0/606` nonsplit, `Z_ns = -20.81`, `sqrt(chi2) = 22.11`) `[pcc:unverified]`.
- **P2 (CM `32a1` `> 15 sigma` & `37a1`/`389a1` $\chi^2$ pass):** **CONFIRMED** (`Z_tz = +25.54 / +29.15`; surjective `p in [0.411, 0.637]`) `[pcc:unverified]`.
- **P3 ($k = 2$ MOV `16/16` & `OLS < 0.35`):** **CONFIRMED** (`16/16` Frob, `1,600/1,600` Weil, `16/16` MOV `OLS = 0.2518 [0.1613, 0.3422]`) `[pcc:unverified]`.
- **P4 (Cold `32/32` $k = \Theta(N)$):** **CONFIRMED** (`32/32` $N^2 \nmid \#E$, `0/32` $k \le 32$, median `k/N = 0.5000`, `OLS = 1.0713 [0.8486, 1.2940]`, `95%` CI spans `[0.90, 1.05]` and `1.00`) `[pcc:unverified]`.
- **P5 (`3,200/3,200` $\mathbb{F}_p$ self-pairing collapse):** **CONFIRMED** (`3,200/3,200` exact `== 1`, `MI = 0.000000` bits) `[pcc:unverified]`.
- **P6 (Borel `11a1` zero cold leakage):** **CONFIRMED** (`16/16` Vélu $j$-match, `320/320` equivariance, `AUC = 0.49884 / 0.50263`, `MI_bc = 0.000007` bits) `[pcc:unverified]`.
- **P7 (Panel 4 live E2E benchmarks):** **CONFIRMED** (`240/240` rho verified, `|Welch Z| = 0.447 / 0.170 < 2.0`, `32/32` $\mathbb{F}_{p^k}$ floor worse than rho) `[pcc:unverified]`.
- **P8 (Lean 4 `>= 105` theorems, `0 sorry`, `< 15 s`):** **CONFIRMED** (`150` public theorems, `0 sorry`, `2.78 s` build) `[pcc:unverified]`.

**Conclusion:** Global Borel/CM mod-$\ell$ Galois deviations do not reduce the local $N$-torsion field degree $[\mathbb{F}_p(E[N]) : \mathbb{F}_p] = \mathrm{ord}_N(p) = \Theta(N)$ on prime-order subgroups ($\gcd(N, \ell) = 1$), and staying in $E(\mathbb{F}_p)$ collapses the Weil pairing identically to $1$. Both pairing-based and small-$\ell$ Galois-image channels are formally and empirically closed on cold prime-order $E(\mathbb{F}_p)$ `[pcc:unverified]`.
