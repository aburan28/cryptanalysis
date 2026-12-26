# Research Protocol: Higher Power-Residue Characters, Eisenstein/Gauss Reciprocity, & Tate–Lichtenbaum `r`-Descent Character-Vanishing on Prime-Order `E(F_p)`

- **Study ID:** `PRIME-HIGHER-RECIPROCITY-R-DESCENT-CHARACTER-VANISHING-EC-20261225`
- **Experiment ID:** `EXP-PHPR-001`
- **Wave:** Wave 93D (Permanent Prime-Field `E(F_p)` ECDLP Research Campaign)
- **Date:** 2026-12-25
- **Branch:** `research/prime-higher-reciprocity-r-descent-20261225`
- **Directory:** `research/prime_field_higher_reciprocity_r_descent_20261225/`

## 1. Research Question

Higher power-residue characters $\chi_r(x) = x^{(p-1)/r} \bmod p$ (quadratic $r=2$, cubic $r=3$ via $\mathbb{Z}[\omega]$, quartic $r=4$ via $\mathbb{Z}[i]$, quintic $r=5$, septic $r=7$) leak $\log_2(r)$ exact bits of $k \bmod r$ in $O(\log p)$ group/field operations on the multiplicative group $\mathbb{F}_p^*$ whenever $r \mid (p - 1)$, combining via the Chinese Remainder Theorem (CRT) to $\log_2(420) = 8.714$ exact bits of $k \bmod 420$ in $O(\log p)$ when $420 \mid (p - 1)$ (`[pcc:unverified]`). On elliptic curves $E(\mathbb{F}_p)$ with cofactor $r \mid \#E(\mathbb{F}_p)$ and $p \equiv 1 \pmod r$, the Tate–Lichtenbaum / Cassels $r$-descent homomorphism
$$\delta_r : E(\mathbb{F}_p)/rE(\mathbb{F}_p) \longrightarrow \mathbb{F}_p^* / (\mathbb{F}_p^*)^r, \qquad Q \longmapsto \chi_r\big(f_{r,T}(Q)\big)$$
constructed from an $\mathbb{F}_p$-rational $r$-torsion point $T \in E[r](\mathbb{F}_p)$ and its exact Miller function $f_{r,T}$ ($\operatorname{div}(f_{r,T}) = r(T) - r(\mathcal{O})$) likewise leaks $\log_2(r)$ exact bits of $k \bmod r$ in $O(\log p)$ (`[pcc:unverified]`).

**Central question:** Can ANY higher power-residue character $\chi_r$ ($r \in \{2, 3, 4, 5, 7\}$), Eisenstein cubic or Gauss quartic reciprocity projection, or $r$-descent tangent/Miller line extract $k \bmod r$ on a cold prime-order elliptic curve $E(\mathbb{F}_p)$ (even when $60 \mid (p - 1)$ so $\chi_2, \chi_3, \chi_4, \chi_5$ are all non-trivial on $\mathbb{F}_p^*$) — OR does prime order $N = \#E(\mathbb{F}_p)$ with $\gcd(N, p - 1) = 1$ force $E(\mathbb{F}_p)/rE(\mathbb{F}_p) = \{0\}$ and $\operatorname{Hom}(E(\mathbb{F}_p), \mathbb{F}_p^*) = \{1\}$ identically, collapsing every cold character observable to chance $1/r$ and zero mutual information (`[pcc:unverified]`)?

## 2. Five-Panel Experimental Architecture

All random streams, bit schedules, curve generators, and target draws are deterministically seeded from `SEEDS.json` (`splitmix64-v1`, master seed `202612259301`).

### Panel 1 — Higher Power-Residue Characters $\chi_2, \chi_3, \chi_4, \chi_5, \chi_7$ & Gauss/Eisenstein Reciprocity Positive Control A

- **Corpus (`20` primes `14b..22b`):** Deterministic primes $p$ satisfying $420 \mid (p - 1)$ across the frozen `20`-prime bit schedule (`[14,14,15,15,16,16,16,17,17,17,18,18,18,19,19,20,20,21,21,22]`), each paired with a verified primitive root $g \in \mathbb{F}_p^*$ of exact order $p - 1$ (`[pcc:unverified]`).
- **Targets (`2,000` total = `100` per prime):** Draw random $k \in [1, p - 2]$, compute $h = g^k \bmod p$, and recover $k \bmod r$ for each $r \in \{2, 3, 4, 5, 7\}$ by evaluating $\chi_r(g)$ and $\chi_r(h)$ via modular exponentiation in $O(\log p)$ multiplications (`[pcc:unverified]`). Reconstruct $k \bmod 420$ via exact CRT on $(4, 3, 5, 7)$ (`[pcc:unverified]`).
- **Reciprocity laws:**
  - **Gauss Quartic Reciprocity in $\mathbb{Z}[i]$:** Generate `25` distinct primary odd Gaussian primes $\pi = a + bi$ ($b$ even, $a + b \equiv 1 \pmod 4$, $N(\pi) = a^2 + b^2 = p \equiv 1 \pmod 4$) and verify on all $\binom{25}{2} = 300$ pairs that $(\pi_1 / \pi_2)_4 = (-1)^{\frac{N(\pi_1)-1}{4}\frac{N(\pi_2)-1}{4}} (\pi_2 / \pi_1)_4$ (`[pcc:unverified]`).
  - **Eisenstein Cubic Reciprocity in $\mathbb{Z}[\omega]$:** Generate `25` distinct primary Eisenstein primes $\pi = a + b\omega$ ($a \equiv 2 \pmod 3$, $3 \mid b$, $N(\pi) = a^2 - ab + b^2 = p \equiv 1 \pmod 3$) and verify on all $\binom{25}{2} = 300$ pairs that $(\pi_1 / \pi_2)_3 = (\pi_2 / \pi_1)_3$ (`[pcc:unverified]`).
- **Recorded metrics:** Exact recovery counts (`2,000/2,000` per $r$ and CRT mod `420`), bias-corrected mutual information $\text{MI}_{\text{bc}}$ (`1.000, 1.585, 2.000, 2.322, 2.807, 8.714` bits), field-op OLS exponent vs bit-length $b$ (`~0.00 << 0.50`), and `300/300` reciprocity identities (`[pcc:unverified]`).

### Panel 2 — Live Tate–Lichtenbaum `2`-, `3`-, & `5`-Descent on Cofactor-Divisible `E(F_p)` Positive Control B

- **Panel 2A (`3`-Descent via Exact `3`-Torsion Tangent Line $L_T(Q)$):** `12` elliptic curves (`12b..20b`) with $p \equiv 1 \pmod 3$, $3 \mid \#E(\mathbb{F}_p)$, non-trivial $T \in E[3](\mathbb{F}_p)$, and generator $G$ with $\chi_3(L_T(G)) \ne 1$, where $L_T(x, y) = y - y_T - \lambda_T(x - x_T)$ has exact divisor $3(T) - 3(\mathcal{O})$ (`[pcc:unverified]`). Across `100` random targets per curve (`1,200` total), evaluate $\chi_3(L_T(Q))$ (using the exact Tate shift $L_T(Q+S)/L_T(S)$ whenever $Q \in \{\mathcal{O}, T\}$) and verify `1,200/1,200` (`100.0%`) exact $k \bmod 3$ recovery, $\text{MI}_{\text{bc}} \approx \log_2(3) = 1.585$ bits, and $O(\log p)$ OLS slope (`~0.00`) (`[pcc:unverified]`).
- **Panel 2B (`2`-Descent & `5`-Descent via Miller $f_{5,T}(Q)$):**
  - `12` curves (`12b..20b`) with $2 \mid \#E(\mathbb{F}_p)$, non-trivial $T = (x_0, 0) \in E[2](\mathbb{F}_p)$, and $\chi_2(x(G) - x_0) = -1$: verify `1,200/1,200` (`100.0%`) exact $k \bmod 2$ recovery via $\chi_2(x(Q) - x_0)$ (`MI_bc ~ 1.000` bits) (`[pcc:unverified]`).
  - `12` curves (`12b..20b`) with $5 \mid \#E(\mathbb{F}_p)$, $p \equiv 1 \pmod 5$, non-trivial $T \in E[5](\mathbb{F}_p)$, and $\chi_5(f_{5,T}(G)) \ne 1$, where $f_{5,T}(Q) = \ell_{T,T}(Q)^2 \ell_{2T,2T}(Q) / v_{2T}(Q)^2$ has exact divisor $5(T) - 5(\mathcal{O})$: verify `1,200/1,200` (`100.0%`) exact $k \bmod 5$ recovery (`MI_bc ~ 2.322` bits, OLS `~0.00`) (`[pcc:unverified]`).
  - Homomorphism check: verify $\tau_r(T, P+Q) = \tau_r(T, P)\tau_r(T, Q)$ on `100` random pairs per curve (`[pcc:unverified]`).

### Panel 3 — Core Prime-Field Cold Prime-Order `E(F_p)` Character-Vanishing & `r`-Divisibility Wall (`28` Curves `12b..18b`, `28,000` Targets)

- **Corpus (`28` cold prime-order curves):** Four curves per bit-length $b \in \{12, 13, 14, 15, 16, 17, 18\}$, every prime satisfying $60 \mid (p - 1)$ (so $\chi_2, \chi_3, \chi_4, \chi_5$ are ALL non-trivial on $\mathbb{F}_p^*$), prime group order $N = \#E(\mathbb{F}_p) > 7$, and $\gcd(N, p - 1) = 1$ (`[pcc:unverified]`).
- **Panel 3A (Exact $E(\mathbb{F}_p)/rE(\mathbb{F}_p) = \{0\}$ Automorphism & Zero Rational $r$-Torsion Check):**
  - Across all `28 * 5 = 140` `(curve, r)` pairs ($r \in \{2, 3, 4, 5, 7\}$), verify `#E[r](F_p) == 1` (`0/140` non-trivial $\mathbb{F}_p$-rational $r$-torsion points) via both $\gcd(N, r) = 1$ and explicit division-polynomial root checks for $r \in \{2, 3, 5\}$ (`[pcc:unverified]`).
  - Across `1,000` random cold targets per curve (`28,000` total), compute $s_r = r^{-1} \bmod N$ and explicitly verify $Q == [r]([s_r]Q)$ for every $r \in \{2, 3, 4, 5, 7\}$ (`28,000/28,000 = 100.0%` exact $r$-divisibility, proving $E(\mathbb{F}_p)/rE(\mathbb{F}_p) = \{0\}$) (`[pcc:unverified]`).
- **Panel 3B (Higher Power-Residue Character Zero-Leakage Audit on `28,000` Cold Targets):**
  - For each of the `28,000` cold targets and each $r \in \{2, 3, 4, 5\}$, evaluate four coordinate/line observables: $\chi_r(x(Q))$, $\chi_r(y(Q))$, $\chi_r(x(Q) - x(G))$, and $\chi_r(L_G(Q))$ (tangent line at generator $G$) (`448` `(curve, observable, r)` cells) (`[pcc:unverified]`).
  - Measure held-out 50/50 split prediction accuracy of $k \bmod r$ (comparing against chance $1/r$ via two-sided binomial $Z$-score on the 500-point test half), bias-corrected mutual information $\text{MI}_{\text{bc}}$ (Miller–Madow), and Pearson $\chi^2$ test (`(r-1)^2` df) (`[pcc:unverified]`).
  - Flag a curve as leaking if any of its `16` channels exceeds Bonferroni-adjusted threshold $|Z_{\text{test}}| \ge 4.0$ (`p < 6.3e-5`) and verify `0/28` cold curves extract $k \bmod r$ above chance (`[pcc:unverified]`).

### Panel 4 — End-to-End Live Benchmarks (`28` Cold Prime-Order Curves `12b..18b` + `F_p^*`/Descent Controls)

Five live benchmark arms executed in the same zero-dependency release Rust binary under `tools/benchrec.py`:
1. `fp_star_crt_power_residue_mod420_o1` (`20/20` primes, $O(\log p)$, `8.714` bits leaked) (`[pcc:unverified]`)
2. `ec_3descent_5descent_tate_o1` (`24/24` cofactor-divisible curves: `12` $3$-descent + `12` $5$-descent, $O(\log p)$, `1.585 / 2.322` bits leaked) (`[pcc:unverified]`)
3. `cold_ec_pollard_rho_w16_neg` (`112/112` verified solves = `4` targets per each of `28` cold curves, $W = 16$ cycle-free negation-map Pollard $\rho$, $O(\sqrt{N})$, $O(1)$ RAM) (`[pcc:unverified]`)
4. `cold_ec_higher_reciprocity_probe` (`0/28` cold curves leaked/solved via $\chi_2, \chi_3, \chi_4, \chi_5$) (`[pcc:unverified]`)
5. `cold_ec_r_descent_quotient_probe` (`0/28` cold curves leaked/solved via rational $r$-torsion / $E/rE$ descent for $r \in \{2, 3, 4, 5, 7\}$) (`[pcc:unverified]`)

### Panel 5 — Core Lean 4 Formalization (`>= 120` Theorems, `0 sorry`)

Zero-dependency Lean 4 (`leanprover/lean4:v4.34.1`) module `lean/HigherReciprocityRDescentEcWall.lean` proving `>= 120` public constructive theorems with `0 sorry`, zero `axiom`, zero `native_decide`, standard axioms `[propext, Quot.sound]` only, and build time `< 15 s`:
- Multiplicative power-residue character homomorphism $\chi_r(ab) = \chi_r(a)\chi_r(b)$ and exact CRT reconstruction for coprime moduli (`4, 3, 5, 7`, product `420`) (`[pcc:unverified]`).
- Exact ring & norm multiplicativity for $\mathbb{Z}[i]$ (Gaussian integers) and $\mathbb{Z}[\omega]$ (Eisenstein integers), plus quartic reciprocity sign parity (`[pcc:unverified]`).
- **Prime-Order `r`-Divisibility / Zero-Quotient Theorem:** for prime $N$ and $1 \le r < N$, $\gcd(r, N) = 1$ yields $s$ with $rs \equiv 1 \pmod N$, proving multiplication by $r$ is bijective on $\mathbb{Z}/N\mathbb{Z}$, $E[r](\mathbb{F}_p) = \{\mathcal{O}\}$, and $E(\mathbb{F}_p)/rE(\mathbb{F}_p) = \{0\}$ (`[pcc:unverified]`).
- **Character-Vanishing Theorem:** for $\gcd(N, M) = 1$, every additive homomorphism $\mathbb{Z}/N\mathbb{Z} \to \mathbb{Z}/M\mathbb{Z}$ is identically $0$ and every multiplicative homomorphism $E(\mathbb{F}_p) \to \mathbb{F}_p^*$ is identically $1$ (`[pcc:unverified]`).
- Tate–Lichtenbaum divisor-degree exactness ($2(T)-2(\mathcal{O})$, $3(T)-3(\mathcal{O})$, $5(T)-5(\mathcal{O})$ Miller telescoping), cofactor-divisible $r$-descent surjectivity vs prime-order collapse, generic $\Omega(\sqrt{N})$ square-root wall, and exact `secp256k1` (`2^256`) coprimality certification (`[pcc:unverified]`).

## 3. Integrity, Invalidation, and Reporting Gates

- Zero external crates (`Cargo.toml` empty `[dependencies]`), `#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` = `0` warnings, `timeout 15 cargo test --release` `< 2 s` (`[pcc:unverified]`).
- Clean-tree `tools/benchrec.py` (`commit_dirty: false`, `wall_s < 20 s`, target `< 5 s`) (`[pcc:unverified]`).
- Pinned Otto certificate verification (`otto verify` + `otto audit --reverify` exit `0`, `otto lint-prose REPORT.md` exit `0`) (`[pcc:unverified]`).
- Vector `REPORT.svg` and `REPORT.pdf` each `< 64 KiB`, `REPORT.md < 64 KiB`, zero `PCC-*` IDs minted, every empirical claim tagged `[pcc:unverified]` (`[pcc:unverified]`).
