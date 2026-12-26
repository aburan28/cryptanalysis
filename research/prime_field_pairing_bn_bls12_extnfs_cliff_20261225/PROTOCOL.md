# Protocol: Wave 74A — Prime-Field Pairing Curves (`k = 2, 3, 4, 6`, `BN` & `BLS12` `k = 12`), Live Miller-Loop MOV Transfer, & The Exact `exTNFS` vs Pollard Rho Embedding-Degree Cliff (`PRIME-PAIRING-BN-BLS12-EXTNFS-CLIFF-20261225`)

- **Study ID:** `PRIME-PAIRING-BN-BLS12-EXTNFS-CLIFF-20261225`
- **Experiment ID:** `EXP-PPBC-001`
- **Date Frozen:** `2026-12-25`
- **Seed Manifest:** `research/prime_field_pairing_bn_bls12_extnfs_cliff_20261225/SEEDS.json` (immutable after Commit 1)

## 1. Core Scientific Question

Explicit pairing-friendly prime-field elliptic curves—`k = 2` supersingular (`y^2 = x^3 + x`, `p == 3 mod 4`), `k = 3, 4, 6` MNT curves (`MNT3`, `MNT4`, `MNT6`), and **`k = 12` Barreto–Naehrig (`BN`) & `BLS12`** curves—admit a polynomial-time **Miller-loop reduced Tate pairing** `e_r: E(F_p)[r] x E(F_{p^k})[r] -> mu_r \subset F_{p^k}^*`, transferring prime-field `E(F_p)` ECDLP into `F_{p^k}^*` where subexponential `L_{p^k}[1/3]` (`exTNFS` / `SexTNFS`) beats `O(sqrt(r))` Pollard rho whenever `k` lies below the **exact critical embedding-degree cliff `k_crit(log_2 p)`** [pcc:unverified].

This study establishes three sharp results—empirically in zero-dependency Rust (`#![forbid(unsafe_code)]`) and formally in zero-dependency core Lean 4 (`v4.34.1`) [pcc:unverified]:
1. **Live Miller-Loop Pairings & MOV DLP Transfer (`k in {2, 3, 4, 6}`):** Exact zero-dep tower arithmetic (`F_{p^2}, F_{p^3}, F_{p^4}, F_{p^6}`) and Miller's algorithm achieve `100.0%` exact bilinearity `e_r([a]P, [b]Q) == e_r(P, Q)^{a*b}`, `100.0%` non-degeneracy `e_r(P, Q) != 1`, and `100.0%` verified live MOV DLP recovery `[k_rec]G == Q` (including live `Z[i]` Gaussian-integer `F_{p^2}^*` index calculus for `k = 2`) [pcc:unverified].
2. **Exact `BN(u)` & `BLS12(u)` `k = 12` Algebraic Families & The Exact `exTNFS` vs Rho Cliff `k_crit(log_2 p)`:** Concrete prime-field `BN(u)` and `BLS12(u)` curves across `20..60b` satisfy `100.0%` exact `k == 12` (`r | Phi_{12}(p)` and `r \nmid (p^d - 1)` for every proper divisor `d in {1, 2, 3, 4, 6}`), and exact Kim–Barbulescu `exTNFS` (`c = (48/9)^{1/3}`) / `SexTNFS` (`c = (32/9)^{1/3}`) vs Pollard rho cliff evaluation pinpoints `k_crit(256)` (`~ 12.45` `exTNFS`, `~ 17.20` `SexTNFS`), proving why `k <= 6` collapses `256b` security (`< 95b` `exTNFS` / `< 82b` `SexTNFS`), `BN254` (`k = 12, rho = 1`) drops below `128b` (`exTNFS` beats rho), `BLS12-381` (`p = 381b, r = 255b, k = 12, rho = 1.5`) restores `>= 128b` rho dominance, and `k >= 24` restores rho dominance at `256b` [pcc:unverified].
3. **Cold Generic Prime-Order `E(F_p)` Tail Audit & `W = 16` Pollard Rho Baseline (`14..24b`):** Across `256` random cold prime-order `E(F_p)` curves (`14..24b`), exact factorization of `N - 1` and exact `k = ord_N(p)` show `0 / 256` (`0.0%`) curves hitting `k <= 12` (and `0` hitting `k <= 24` at `>= 18b`), empirical median `k / (N - 1) ~ 0.500`, and OLS `log_2(k)` slope `~ 1.00` (`k = Theta(N)`), confirming `100.0%` immunity to MOV/Frey–Rück/`exTNFS`, paired with `64 / 64` verified cold `W = 16` Pollard rho solves (`alpha_rho ~ 0.50`, `O(1)` RAM) [pcc:unverified].

## 2. Panel 1 — Positive Controls: Live Zero-Dep Miller-Loop Tate Pairings & Live MOV DLP Transfer Across `k in {2, 3, 4, 6}` (`10..20b`)

### 2.1 Explicit Curve Families & Tower Fields
Deterministically construct `4` pairing-friendly prime-order-subgroup curves per embedding degree `k in {2, 3, 4, 6}` (`16` curves total across `10..20b`) from `SEEDS.json`:
- **`k = 2` (Supersingular `E: y^2 = x^3 + x`, `p = 4 r - 1` with `p, r` prime, `p` in `{14, 16, 18, 20}` bits):** `#E(F_p) = p + 1 = 4 r`, `F_{p^2} = F_p[i]/(i^2 + 1)`, distortion map `psi(x, y) = (-x, i y)` into `G_2 \subset E(F_{p^2})[r]`, Miller-loop reduced Tate pairing `e_r(P, Q) = f_{r, P}(Q)^{(p^2 - 1)/r} in mu_r \subset T_2(F_p) \subset F_{p^2}^*` [pcc:unverified].
- **`k = 3` (MNT3 prime-order family `p(l) = 12 l^2 - 1`, `t(l) = 6 l - 1`, `r(l) = 12 l^2 - 6 l + 1`, `p` in `{10, 12, 14, 16}` bits):** Exact `E(F_p): y^2 = x^3 + a x + b` with `#E(F_p) = r(l)` prime, `F_{p^3} = F_p[w]/(w^3 - c_1 w - c_0)`, `G_2 = ker(Tr) \subset E(F_{p^3})[r]`, full Miller-loop reduced Tate pairing `f_{r, P}(Q)^{(p^3 - 1)/r}` [pcc:unverified].
- **`k = 4` (MNT4 prime-order family `p(l) = l^2 + l + 1`, `t(l) = l + 1`, `r(l) = l^2 + 1`, `l` even, `p` in `{10, 12, 14, 16}` bits):** Exact `E(F_p): y^2 = x^3 + a x + b` with `#E(F_p) = r(l)` prime, tower `F_{p^2} -> F_{p^4} = F_{p^2}[v]/(v^2 - xi)`, quadratic twist `E'(F_{p^2})[r] -> G_2 \subset E(F_{p^4})[r]`, full Miller-loop reduced Tate pairing `f_{r, P}(Q)^{(p^4 - 1)/r}` [pcc:unverified].
- **`k = 6` (MNT6 prime-order family `p(l) = 4 l^2 + 1`, `t(l) = 2 l + 1`, `r(l) = 4 l^2 - 2 l + 1`, `p` in `{10, 12, 14, 16}` bits):** Exact `E(F_p): y^2 = x^3 + a x + b` with `#E(F_p) = r(l)` prime, tower `F_{p^3} -> F_{p^6} = F_{p^3}[v]/(v^2 - eta)`, quadratic twist `E'(F_{p^3})[r] -> G_2 \subset E(F_{p^6})[r]`, full Miller-loop reduced Tate pairing `f_{r, P}(Q)^{(p^6 - 1)/r}` [pcc:unverified].

### 2.2 Bilinearity, Non-Degeneracy & Live MOV DLP Recovery
- **Bilinearity & Non-Degeneracy Audit:** On each of the `16` curves, verify `e_r(P, Q) != 1`, `e_r(P, Q)^r == 1`, exact embedding degree `ord_r(p) == k`, and `e_r([a]P, [b]Q) == e_r(P, Q)^{(a*b) mod r}` across `200` deterministic random `(a, b) in [1, r-1]^2` pairs per curve (`3,200` bilinearity checks total; target `3,200 / 3,200 = 100.0%`) [pcc:unverified].
- **Live MOV DLP Recovery:** On each of the `16` curves, generate `4` fresh ECDLP instances `Q_tgt = [k^*] P in E(F_p)[r]` (`64` instances total), transfer via Miller's algorithm to `g_mu = e_r(P, R)`, `h_mu = e_r(Q_tgt, R) in mu_r \subset F_{p^k}^*`, solve `g_mu^{k_rec} == h_mu` in `F_{p^k}^*` (using **live zero-dep `Z[i]` Gaussian-integer `F_{p^2}^*` index calculus** for all `16` `k = 2` instances, and exact `mu_r \subset F_{p^k}^*` BSGS for all `48` `k in {3, 4, 6}` instances), and verify **`64 / 64` (`100.0%`)** exact `[k_rec] P == Q_tgt` in `E(F_p)` AND `g_mu^{k_rec} == h_mu` in `F_{p^k}^*` [pcc:unverified].

## 3. Panel 2 — Explicit `BN(u)` & `BLS12(u)` `k = 12` Families & Exact `exTNFS` vs Pollard Rho Critical Cliff `k_crit(log_2 p)`

### 3.1 Concrete `BN(u)` & `BLS12(u)` Prime-Field Curves (`20..60b`)
- **`BN(u)` (`12` curves across `20..60b`):** `p(u) = 36 u^4 + 36 u^3 + 24 u^2 + 6 u + 1`, `t(u) = 6 u^2 + 1`, `r(u) = 36 u^4 + 36 u^3 + 18 u^2 + 6 u + 1`, explicit `E: y^2 = x^3 + b` with `[r(u)] G == O` (`G != O`). Certify `p(u)` and `r(u)` prime via deterministic 64-bit Miller–Rabin and verify **`12 / 12` (`100.0%`) exact `k == 12`**: `r(u) | Phi_{12}(p(u))`, `p(u)^{12} == 1 mod r(u)`, and `p(u)^d != 1 mod r(u)` for ALL `d in {1, 2, 3, 4, 6}` [pcc:unverified].
- **`BLS12(u)` (`12` curves across `20..60b`):** `u = 3 v + 1`, `r(u) = u^4 - u^2 + 1`, `t(u) = u + 1`, `h(u) = (u - 1)^2 / 3`, `p(u) = h(u) r(u) + u`, explicit `E: y^2 = x^3 + b` with `#E(F_p) = h(u) r(u)` and `[r(u)] G == O` (`G = [h(u)] P != O`). Certify `p(u)` and `r(u)` prime and verify **`12 / 12` (`100.0%`) exact `k == 12`** (`r(u) | Phi_{12}(p(u))`, `p(u)^{12} == 1 mod r(u)`, `p(u)^d != 1 mod r(u)` for ALL `d in {1, 2, 3, 4, 6}`) [pcc:unverified].

### 3.2 Exact `exTNFS` / `SexTNFS` / `NFS` vs Pollard Rho Critical Cliff `k_crit(log_2 p)`
Evaluate `log_2 L_{p^k}[1/3, c] = (c / ln 2) * (k b ln 2)^{1/3} * (ln(k b ln 2))^{2/3}` for `c_exTNFS = (48/9)^{1/3}`, `c_SexTNFS = (32/9)^{1/3}`, and `c_NFS = (64/9)^{1/3}` vs Pollard rho `0.5 * log_2 r` across `log_2 p in {64, 128, 192, 256, 384, 512}` and `k in {1, 2, 3, 4, 6, 12, 16, 24, 48}`, solve the exact continuous critical crossing `k_crit(log_2 p)` via bisection to `< 1e-12`, and evaluate exact `BN254` (`p=254b, r=254b, k=12`), `BLS12-381` (`p=381b, r=255b, k=12`), and generic `256b` `E(F_p)` (`k ~ 2^{255}`) security margins [pcc:unverified].

## 4. Panel 3 — Cold Generic Prime-Order `E(F_p)` Embedding-Degree Tail Audit (`256` Curves `14..24b`) & Cold `W = 16` Pollard Rho Baseline

- **Part 3A (`256` Cold Prime-Order `E(F_p)` Curves across `b in {14, 16, 18, 19, 20, 21, 22, 24}`, `32` Curves per Bit Size):** Deterministically sample certified prime-order curves (`#E(F_p) = N` prime via Hasse BSGS + deterministic Miller–Rabin + `[N]G == O`), factor `N - 1` completely, and compute exact `k = ord_N(p)`. Measure fraction hitting `k <= 12` (and `k <= 24` at `>= 18b`), empirical median `k / (N - 1)`, `min k`, and OLS `log_2(k)` vs `log_2(N)` slope [pcc:unverified].
- **Part 3B (`64/64` Verified Cold `W = 16` Pollard Rho Solves across `14..24b`, `8` Targets per Bit Size):** Cold `W = 16` distinguished-point Pollard rho with Montgomery batch inversion (`32`-entry `r`-adding table, `O(1)` RAM), verifying `[k_rec] G == Q` on `64 / 64` instances and fitting `alpha_rho = d log_2(ops) / d log_2(N)` [pcc:unverified].

## 5. Panel 4 — Zero-Dep Core Lean 4 Formalization (`lean/PairingBnBls12ExtnfsCliff.lean`)

- Toolchain: `leanprover/lean4:v4.34.1`, zero external dependencies (`lake build < 15 s`), `>= 65` constructive proved theorems, `0 sorry`, `0` custom axioms, no `native_decide` [pcc:unverified].
- Formalizes: exact `BN(u)` `k = 12` polynomial divisibility (`r_BN(u) | Phi_{12}(p_BN(u))`, `p_BN + 1 - t_BN = r_BN`, exact `D = -3` CM identity); exact `BLS12(u)` `k = 12` polynomial divisibility (`r_BLS12(u) | Phi_{12}(p_BLS12(u))`, `r_BLS12(u) | (p_BLS12 + 1 - t_BLS12)`, exact `D = -3` CM identity); exact supersingular `k = 2` and MNT `k = 3, 4, 6` cyclotomic divisibility identities; exact MOV bilinearity DLP transfer & iff equivalence; and exact embedding-degree lower bound & cyclotomic coprime non-transfer (`ord_N(p) > k_max =>` no nontrivial `F_{p^k}^*`-valued pairing for `k <= k_max`) [pcc:unverified].

## 6. Invalidation & Hygiene Rules

- `SEEDS.json` is frozen at Commit 1 and never modified thereafter.
- Any pairing bilinearity mismatch, any degenerate pairing (`e_r(P, Q) == 1`), any unverified MOV or Pollard rho DLP solve, or any `BN(u)` / `BLS12(u)` curve failing exact `k == 12` invalidates the study.
- Every empirical number, ratio, exponent, and finding carries `[pcc:unverified]`. Zero `PCC-*` IDs are minted.
