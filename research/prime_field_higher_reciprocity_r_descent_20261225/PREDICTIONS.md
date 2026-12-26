# Pre-Registered Predictions (`PRIME-HIGHER-RECIPROCITY-R-DESCENT-CHARACTER-VANISHING-EC-20261225`)

All quantitative thresholds, bounds, and falsification criteria below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Panel 1 — Higher Power-Residue Characters & Gauss/Eisenstein Reciprocity Positive Control A):**
  - Across `20` primes (`14b..22b`) with `420 | (p - 1)` and `2,000` random targets (`100` per prime), $\chi_2, \chi_3, \chi_4, \chi_5, \chi_7$ recover `2,000/2,000` (`100.0%`) exact residues $k \bmod r$ for each $r \in \{2, 3, 4, 5, 7\}$ and `2,000/2,000` (`100.0%`) exact combined CRT residues **`k mod 420`** (`MI_bc >= 8.40` bits near $\log_2(420) = 8.714$ bits; finite-sample `100`-draw cap at $\log_2 100$ per prime, pooled over `2,000` targets `>= 8.45` bits; OLS $\log_2(\text{ops})$ vs $b$ slope `< 0.15 << 0.50`) (`[pcc:unverified]`).
  - Gauss quartic reciprocity in $\mathbb{Z}[i]$ holds on `300/300` (`100.0%`) unordered pairs of `25` distinct primary Gaussian primes, and Eisenstein cubic reciprocity in $\mathbb{Z}[\omega]$ holds on `300/300` (`100.0%`) unordered pairs of `25` distinct primary Eisenstein primes (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any failed CRT recovery (`< 2,000/2,000`) or any failed Gauss/Eisenstein reciprocity pair (`< 300/300`) (`[pcc:unverified]`).

- **P2 (Panel 2 — Live Tate–Lichtenbaum `2`-, `3`-, & `5`-Descent Positive Control B):**
  - **2A (`3`-Descent via $L_T(Q)$):** Across `12` cofactor-3 curves (`12b..20b`, $p \equiv 1 \pmod 3$), $\chi_3(L_T(Q))$ recovers `1,200/1,200` (`100.0%`) exact $k \bmod 3$ with pooled $\text{MI}_{\text{bc}} \in [1.55, 1.59]$ bits ($\log_2 3 = 1.585$ bits), `1,200/1,200` exact homomorphism pairs, and OLS $\log_2(\text{ops})$ vs $b$ slope `< 0.15` (`[pcc:unverified]`).
  - **2B (`2`-Descent & `5`-Descent via Miller $f_{5,T}(Q)$):** Across `12` cofactor-2 curves (`1,200/1,200` exact $k \bmod 2$, $\text{MI}_{\text{bc}} \in [0.97, 1.01]$ bits) and `12` cofactor-5 curves (`1,200/1,200` exact $k \bmod 5$, $\text{MI}_{\text{bc}} \in [2.28, 2.33]$ bits near $\log_2 5 = 2.322$ bits, OLS `< 0.15`), every target and homomorphism check passes `100.0%` (`[pcc:unverified]`).
  - *Instrument failure threshold:* Fewer than `1,200/1,200` exact recoveries in any of $r \in \{2, 3, 5\}$ or any homomorphism failure (`[pcc:unverified]`).

- **P3 (Panel 3A — Cold Prime-Order `r`-Divisibility & Zero Rational `r`-Torsion Wall):**
  - Across all `28` cold prime-order curves (`12b..18b`, `60 | (p - 1)`, $\gcd(N, p - 1) = 1$), `0/140` `(curve, r)` pairs ($r \in \{2, 3, 4, 5, 7\}$) possess any non-trivial $\mathbb{F}_p$-rational $r$-torsion point (`#E[r](F_p) == 1`), and `28,000/28,000` (`100.0%`) cold targets satisfy $Q == [r]([r^{-1} \bmod N]Q)$ for every $r \in \{2, 3, 4, 5, 7\}$ (`140,000/140,000` checks) (`[pcc:unverified]`).
  - *Falsification of null:* Any non-trivial rational $r$-torsion point or any non-$r$-divisible point on a prime-order curve with $N > 7$ (`[pcc:unverified]`).

- **P4 (Panel 3B — Higher Power-Residue Character Zero-Leakage on `28,000` Cold Targets):**
  - Across all `448` `(curve, observable, r)` cells (`28` curves $\times$ `4` observables $\chi_r(x), \chi_r(y), \chi_r(x - x_G), \chi_r(L_G)$ $\times$ `4` orders $r \in \{2, 3, 4, 5\}$), **`0/28`** cold curves exceed the Bonferroni-adjusted leakage gate (`|Z_test| >= 4.0`), pooled test accuracy stays within `+-0.015` of chance `1/r` (`0.500, 0.333, 0.250, 0.200`), and mean $\text{MI}_{\text{bc}} < 0.005$ bits across all `r` (`[pcc:unverified]`).
  - *Falsification of null / positive lead:* Any curve showing reproducible held-out prediction accuracy of $k \bmod r$ exceeding chance at $|Z_{\text{test}}| \ge 4.0$ or $\text{MI}_{\text{bc}} > 0.05$ bits (`[pcc:unverified]`).

- **P5 (Panel 4 — End-to-End Benchmarks):**
  - `fp_star_crt_power_residue_mod420_o1`: `20/20` primes (`2,000/2,000`), `OLS < 0.15`, `8.714` bits leaked (`[pcc:unverified]`).
  - `ec_3descent_5descent_tate_o1`: `24/24` curves (`2,400/2,400`), `OLS < 0.15`, `1.585 / 2.322` bits leaked (`[pcc:unverified]`).
  - `cold_ec_pollard_rho_w16_neg`: `112/112` (`100.0%`) verified solves (`[k_rec]G == Q`), $O(\sqrt{N})$ OLS slope $\in [0.40, 0.60]$, $O(1)$ RAM (`[pcc:unverified]`).
  - `cold_ec_higher_reciprocity_probe` & `cold_ec_r_descent_quotient_probe`: `0/28` cold curves leaked/solved (`[pcc:unverified]`).

- **P6 (Panel 5 — Core Lean 4 Formalization):**
  - `lean/HigherReciprocityRDescentEcWall.lean` compiles under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 120` public constructive theorems, `0 sorry`, zero external dependencies, and standard axioms `[propext, Quot.sound]` only (`[pcc:unverified]`).
