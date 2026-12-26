# Protocol: Imaginary Quadratic Class-Group Hafner–McCurley `L_{|Delta|}[1/2]` Norm Reduction vs Prime-Order `E(F_p)` Wall (`EXP-PHMC-001`)

- **Study ID:** `PRIME-HAFNER-MCCURLEY-IMAG-CLASS-GROUP-NORM-EC-WALL-20261225` (`EXP-PHMC-001`)
- **Wave:** Wave 98B (permanent prime-field `E(F_p)` research campaign)
- **Branch:** `research/prime-hafner-mccurley-imag-class-group-20261225`
- **Owner:** `antigravity-wave98b`
- **Created (UTC):** `2026-12-25`
- **Seeds manifest:** [SEEDS.json](file:///home/adamburan/work/wt-prime-hafner-mccurley-imag-class-group-20261225/research/prime_field_hafner_mccurley_imag_class_group_20261225/SEEDS.json)

## 1. Scientific Question

Imaginary quadratic ideal class groups `Cl(Delta)` (`Delta < 0`, represented by primitive positive-definite binary quadratic forms `(a, b, c)` with `b^2 - 4ac = Delta`) and prime-order elliptic curves `E(F_p)` are both finite abelian groups of identical cardinality `~ p`. Yet `Cl(Delta)` falls to **Hafner–McCurley (1989) `L_{|Delta|}[1/2]` Index Calculus**, whereas prime-order `E(F_p)` remains locked at the generic `Omega(sqrt(N))` Pollard-rho wall `[pcc:unverified]`.

Why? Two exact algebraic mechanisms operate in `Cl(Delta)` and vanish identically in prime-order `E(F_p)`:

1. **Lagrange Half-Bit Norm Compression (`3 a^2 <= |Delta|`):** `SL_2(Z)` reduction shrinks every binary quadratic form `(a, b, c)` to a canonical representative with `-a < b <= a <= c` and `a <= sqrt(|Delta|/3)`, forcing `log2(a) / log2(|Delta|) <= 0.50` on `100.0%` of group elements `[pcc:unverified]`.
2. **Multiplicative Ideal-Norm Factorization:** Whenever the leading norm `a = prod q_i^{e_i}` is `B`-smooth over split primes `q_i`, the congruence `b == s_i * b_{q_i} (mod 2 q_i)` (`s_i in {+1, -1}`) immediately and deterministically factors the group element into prime ideal classes `(a, b, c) == prod P_{q_i}^{s_i * e_i}` (`100.0%` exact) `[pcc:unverified]`.

This study executes a preregistered 5-panel experiment comparing live zero-dependency Rust `Cl(Delta)` Hafner–McCurley DLP & class-number HNF engines against `28` cold prime-order `E(F_p)` curves (`28,000` targets) and certifies the underlying algebraic theorems in zero-dependency Core Lean 4 (`v4.34.1`, `>= 120` public theorems, `0 sorry`) `[pcc:unverified]`.

## 2. Five-Panel Experimental Design

### Panel 1: Live `Cl(Delta)` Gauss Composition, Lagrange Reduction & `L_{|Delta|}[1/2]` Hafner–McCurley DLP Positive Control A
- **Instances:** `18` fundamental discriminants `Delta = -p_D < 0` (`p_D == 3 (mod 4)` prime) spanning `20b..44b` with prime class number `h(Delta) = r` in `10b..22b` (deterministic from `SEEDS.json`) `[pcc:unverified]`.
- **Algebraic Verification:**
  - Verify `100.0%` exact associativity `(f1 * f2) * f3 == f1 * (f2 * f3)`, exact inverse `(a, b, c) * (a, -b, c) == id`, exact Lagrange reduced-norm bound `3 * a^2 <= |Delta|`, and `100.0%` exact ideal-norm factorization `(a, b, c) == prod P_{q_i}^{s_i * e_i}` on every collected smooth relation `[pcc:unverified]`.
- **Live DLP Benchmark:**
  - Run live **Hafner–McCurley `L_{|Delta|}[1/2]` Index Calculus** (smooth-norm relation collection over split prime forms `P_q`, exact Gaussian nullspace solve mod `r = h(Delta)`, and smooth descent of generator `I_gen` and target `I_target = I_gen^{k_true}`) solving `18/18` (`100.0%`) live `Cl(Delta)` DLPs verified by `I_gen^{k_rec} == I_target` `[pcc:unverified]`.
  - Compare against matched `Cl(Delta)` `W=16` Pollard rho (`18/18` discriminants, `4` deterministic targets per discriminant = `72` verified solves) `[pcc:unverified]`.
  - Fit OLS of `log2(group_ops)` vs `log2(h(Delta))` for both engines; verify Hafner–McCurley achieves strictly sub-rho `OLS < 0.32 << 0.50` vs Pollard rho `OLS ~ 0.50`, beating rho cleanly at large `|Delta|` (`36b..44b`) `[pcc:unverified]`.

### Panel 2: Live `Cl(Delta)` Exact Class-Number Recovery From Relation-Lattice HNF Determinant Positive Control B
- **Instances:** `16` fundamental discriminants `Delta < 0` spanning `18b..30b` `[pcc:unverified]`.
- **Procedure:**
  - Compute exact ground-truth `h_enum(Delta)` via complete reduced-form enumeration of all primitive reduced forms `(a, b, c)` with `b^2 - 4ac = Delta` and `3a^2 <= |Delta|` `[pcc:unverified]`.
  - Independently collect verified smooth-form relations in `Lambda = ker(Z^m -> Cl(Delta))`, compute the exact integer **Hermite Normal Form (`HNF`)** via exact arbitrary-precision `BigInt` row reduction, and extract `h_hnf = det(HNF) = prod H[i][i]` using only the analytic Euler-product termination window `[0.6 h*, 1.4 h*]` (zero peeking at `h_enum`) `[pcc:unverified]`.
  - Verify `16/16` (`100.0%`) exact match `h_hnf == h_enum` `[pcc:unverified]`.

### Panel 3: Core Prime-Field Cold `E(F_p)` Zero-Norm-Reduction & Zero-Factorization Wall
- **Instances:** `28` cold ordinary prime-order `E(F_p)` curves (`4` curves each at `12b, 13b, 14b, 15b, 16b, 17b, 18b`), with `1,000` random targets `Q_j = [k_j]G` per curve (`28,000` total targets) and `1,000` random point pairs `(P_j, Q_j)` per curve (`28,000` total pairs) `[pcc:unverified]`.
- **Panel 3A (Zero Multiplicative Leading-Norm Factorization):**
  - Contrast `100.0%` exact `B`-smooth norm factorization in `Cl(Delta)` against `28,000` cold `E(F_p)` targets: filter `19`-smooth `x(Q) = prod q_i^{e_i}`, lift each `q_i` canonically to `P_{q_i} in E(F_p)` when `q_i^3 + a*q_i + b` is a quadratic residue mod `p`, and verify `0/28,000` (`0.0%`) yield valid multiplicative group relations `sum e_i P_{q_i} == Q` `[pcc:unverified]`.
  - Verify `x(P + Q) != (x(P) * x(Q)) mod p` on `> 99.99%` of the `28,000` pairs `[pcc:unverified]`.
- **Panel 3B (Zero Lagrange Norm-Shrinking Reduction & Zero Leakage):**
  - Measure `log2(a) / log2(|Delta|)` across all `Cl(Delta)` reduced forms (`100.0% <= 0.50`, exact Lagrange half-bit compression) vs `x(Q) / p` (`mean ~ 0.50`) and `log2(x(Q)) / log2(p)` (`mean ~ 0.90+`, zero half-bit reduction) across all `28,000` cold `E(F_p)` targets `[pcc:unverified]`.
  - Measure scalar leakage of `19`-smoothness of `x(Q)` against `k_msb` (`k >= N/2`) and `k_lsb` (`k & 1`): exact ROC `AUC ~ 0.50` and Miller–Madow bias-corrected mutual information `MI_bc ~ 0.000` bits `[pcc:unverified]`.
- **Panel 3C (Category Separation Between `Cl(D_pi)` and `E(F_p)`):**
  - On all `28` cold curves, compute Frobenius trace `t = p + 1 - N`, Frobenius discriminant `D_pi = t^2 - 4p < 0`, and exact class number `h(D_pi)` via complete reduced-form enumeration `[pcc:unverified]`.
  - Verify `28/28` (`100.0%`) curves satisfy `gcd(N, h(D_pi)) == 1` and `h(D_pi) << N` (`h(D_pi) ~ sqrt(p)`), proving `Hom(E(F_p), Cl(D_pi)) = {1}` `[pcc:unverified]`.

### Panel 4: End-to-End Live Benchmarks (`5` Arms)
1. `cl_delta_hafner_mccurley_subrho`: `18/18` verified `Cl(Delta)` DLPs, strictly sub-rho `OLS < 0.32 << 0.50` `[pcc:unverified]`.
2. `cl_delta_pollard_rho_baseline`: `18/18` discriminants (`72/72` solves) verified in `Cl(Delta)`, `OLS ~ 0.50` `[pcc:unverified]`.
3. `cold_ec_pollard_rho_w16_neg`: `112/112` verified solves (`4` targets/curve x `28` cold curves), `W=16` negation-map Pollard rho in `O(1)` RAM (`< 2 KiB`), `OLS ~ 0.50` `[pcc:unverified]`.
4. `cold_ec_smooth_x_hmc_probe`: live smooth-`x(Q)` Hafner–McCurley relation attempt on all `28` cold `E(F_p)` curves (`0/28` solves) `[pcc:unverified]`.
5. `cold_ec_cl_dpi_transfer_probe`: live `Cl(D_pi)` transfer attempt on all `28` cold `E(F_p)` curves (`0/28` solves) `[pcc:unverified]`.

### Panel 5: Zero-Dependency Core Lean 4 Formalization (`>= 120` Theorems, `0 sorry`)
- File: `lean/HafnerMcCurleyImagClassGroupEcWall.lean` (`leanprover/lean4:v4.34.1`, zero external deps, build `< 15 s`) `[pcc:unverified]`.
- Formally certifies:
  - Exact binary quadratic form `SL_2(Z)` discriminant invariance (`S`, `T^m`, and general `det = 1` matrices over `Int`) `[pcc:unverified]`.
  - Exact Lagrange reduced-form norm bound `3 * a^2 <= 4 * a * c - b^2 = -Delta` whenever `0 <= a`, `-a <= b <= a <= c` `[pcc:unverified]`.
  - Inverse-form composition identity, ideal-norm multiplicativity `N(I * J) = N(I) * N(J)`, and smooth-norm relation lattice properties `[pcc:unverified]`.
  - Prime-order `E(F_p)` zero-homomorphism wall `gcd(N, H) = 1 -> Hom(Z/NZ, Z/HZ) = {0}` `[pcc:unverified]`.
  - Generic `Omega(sqrt(N))` square-root wall and `2^{256}` `secp256k1` security certification `[pcc:unverified]`.

## 3. Reproducibility & Engineering Gates

- **Zero dependencies:** Rust crate has empty `[dependencies]` and `#![forbid(unsafe_code)]`; `cargo clippy --all-targets -- -D warnings` exits `0` with `0` warnings; Lean 4 has zero external packages and uses only standard axioms `[propext, Quot.sound]` `[pcc:unverified]`.
- **Mandatory timeouts & runtime ceilings:** `timeout 15 cargo test --release` completes in `< 2 s`; `timeout 30 <binary>` under clean-tree `tools/benchrec.py` (`commit_dirty: false`) completes in `< 5 s` (strictly `< 20 s`) `[pcc:unverified]`.
- **Audit & publication gates:** `expspec validate` exits `0`; `otto verify`, `otto audit --reverify`, and `otto lint-prose REPORT.md` all exit `0`; `REPORT.{md,svg,pdf}` each `< 64 KiB`; `tools/prepush_research_gate.py --base origin/main` outputs `STATUS: OK` `[pcc:unverified]`.
