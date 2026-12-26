# Preregistered Predictions: `PRIME-PAIRING-BN-BLS12-EXTNFS-CLIFF-20261225`

Frozen in Commit 1 prior to running any experiment or generating any empirical output. All quantitative targets carry `[pcc:unverified]`.

## Panel 1 — Positive Controls: Live Zero-Dep Miller-Loop Tate Pairings & Live MOV DLP Transfer (`k in {2, 3, 4, 6}`, `10..20b`)

- **P1.1 (`100.0%` Exact Miller-Loop Bilinearity & Non-Degeneracy Across `k in {2, 3, 4, 6}`):**
  - Across `16` explicit pairing-friendly curves (`4` curves each for `k = 2` supersingular `y^2 = x^3 + x`, `k = 3` MNT3, `k = 4` MNT4, and `k = 6` MNT6 across `10..20b`), `16 / 16` (`100.0%`) curves certify exact `ord_r(p) == k`, `16 / 16` (`100.0%`) pairings are non-degenerate (`e_r(P, Q) != 1` and `e_r(P, Q)^r == 1`), and **`3,200 / 3,200` (`100.0%`)** random `(a, b)` pairs satisfy `e_r([a]P, [b]Q) == e_r(P, Q)^{(a*b) mod r}` [pcc:unverified].
- **P1.2 (`100.0%` Live MOV DLP Recovery Across `k in {2, 3, 4, 6}` Including Live `k = 2` `Z[i]` Index Calculus):**
  - Across all `16` curves (`4` cold ECDLP instances per curve = `64` instances), live MOV transfer into `mu_r \subset F_{p^k}^*` and finite-field DLP solving (live `Z[i]` Gaussian-integer `F_{p^2}^*` index calculus for all `16` `k = 2` instances, exact `F_{p^k}^*` BSGS for all `48` `k in {3, 4, 6}` instances) achieves **`64 / 64` (`100.0%`)** exact `[k_rec] P == Q_tgt` and `g_mu^{k_rec} == h_mu` verification [pcc:unverified].

## Panel 2 — Explicit `BN(u)` & `BLS12(u)` `k = 12` Families & Exact `exTNFS` vs Pollard Rho Critical Cliff `k_crit(log_2 p)`

- **P2.1 (`100.0%` Exact `k == 12` Verification on Concrete `BN(u)` & `BLS12(u)` Curves Across `20..60b`):**
  - All **`12 / 12` (`100.0%`)** concrete `BN(u)` curves (`20..60b`) and all **`12 / 12` (`100.0%`)** concrete `BLS12(u)` curves (`20..60b`) certify `p(u)` and `r(u)` prime, explicit `y^2 = x^3 + b` generator `[r(u)] G == O`, `r(u) | Phi_{12}(p(u))`, `p(u)^{12} == 1 mod r(u)`, and `p(u)^d != 1 mod r(u)` for EVERY proper divisor `d in {1, 2, 3, 4, 6}` (`24 / 24` exact `k == 12`, `0 / 120` proper-divisor hits) [pcc:unverified].
- **P2.2 (Exact `exTNFS` vs Pollard Rho Cliff `k_crit(log_2 p)`):**
  - At `log_2 p = 256` (`128b` Pollard rho), exact Kim–Barbulescu `exTNFS` (`c = (48/9)^{1/3}`) crosses Pollard rho at **`k_crit(256) in [12.0, 13.0]`** (`~ 12.45`), while `SexTNFS` (`c = (32/9)^{1/3}`) crosses at **`k_crit(256) in [16.5, 18.0]`** (`~ 17.20`): `k <= 6` collapses `256b` security below `95b` (`exTNFS`) / `82b` (`SexTNFS`), `BN254` (`k = 12, p = r = 254b`) drops below Pollard rho (`exTNFS < 127b`, `SexTNFS ~ 110b`), `BLS12-381` (`p = 381b, r = 255b, k = 12`) restores Pollard-rho dominance (`exTNFS > 145b`, `SexTNFS > 128b`), and `k >= 24` restores Pollard-rho dominance at `256b` [pcc:unverified].

## Panel 3 — Cold Generic Prime-Order `E(F_p)` Embedding-Degree Tail Audit (`256` Curves `14..24b`) & Cold `W = 16` Pollard Rho Baseline

- **P3.1 (`0 / 256` Low-Embedding-Degree Hits & `k = Theta(N)` Scaling):**
  - Across `256` random cold prime-order `E(F_p)` curves (`14..24b`), **`0 / 256` (`0.0%`)** hit `k <= 12` and **`0 / 192` (`0.0%`)** at `>= 18b` hit `k <= 24`, empirical median `k / (N - 1) in [0.25, 0.75]` (`~ 0.500`), and OLS slope `d log_2(k) / d log_2(N) in [0.90, 1.10]` (`~ 1.00`, `k = Theta(N)`) [pcc:unverified].
- **P3.2 (`64/64` Verified Cold `W = 16` Pollard Rho Baseline):**
  - Across `14..24b` (`8` bit sizes x `8` targets = `64` cold prime-order instances), cold `W = 16` Pollard rho verifies **`64 / 64` (`100.0%`)** exact `[k_rec] G == Q` recoveries with OLS slope `alpha_rho in [0.43, 0.57]` (`~ 0.50`) and `O(1)` walk memory (`<= 1 KiB`) [pcc:unverified].

## Panel 4 — Zero-Dep Core Lean 4 Formalization

- **P4.1 (Formal Certification):** `lean/PairingBnBls12ExtnfsCliff.lean` compiles cleanly from scratch under `leanprover/lean4:v4.34.1` in `< 15 s` with **`>= 65`** constructive proved theorems, `0 sorry`, `0` custom axioms, and no `native_decide` [pcc:unverified].
