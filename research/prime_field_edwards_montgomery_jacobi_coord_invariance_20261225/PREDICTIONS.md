# Preregistered Predictions: Wave 75C (`PRIME-EDWARDS-MONTGOMERY-JACOBI-COORD-INVARIANCE-20261225`)

- **Study ID:** `PRIME-EDWARDS-MONTGOMERY-JACOBI-COORD-INVARIANCE-20261225` (`EXP-PEMJ-001`)
- **Status:** Frozen prior to implementation and measurement (Commit 1).
- **Hygiene:** Every predicted value, range, ratio, or threshold is tagged `[pcc:unverified]`.

---

## P1 — Live Positive Control A: Exact Birational Isomorphisms & Arithmetic Speedup `[pcc:unverified]`
- **P1.1 (Exact Homomorphisms):** Across all `40` curves (`20` Family M/E + `20` Family H, `12b..20b`), `100.0%` (`20,000/20,000`) of random point pairs and `100.0%` of torsion points satisfy exact round-trip invertibility and exact group homomorphism $\phi(P + Q) = \phi(P) + \phi(Q)$ (`0` mismatches) `[pcc:unverified]`.
- **P1.2 (Arithmetic Constant Speedup):** Across `4,000` verified full-width scalar multiplications per model (`100.0%` output parity with `sw_affine`), Complete Twisted Edwards extended coordinates (`ed_ext`) and Montgomery $x$-only ladder (`mont_xladder`) achieve a real constant-factor reduction of **`1.3x..2.8x`** fewer $\mathbb{F}_p$-multiplications and faster wall-clock time relative to Short Weierstrass projective (`sw_proj`), and **`> 3.0x`** vs `sw_affine` `[pcc:unverified]`.

## P2 — Live Positive Control B: Small-Torsion Cofactor Leakage vs Subgroup Clamping `[pcc:unverified]`
- **P2.1 (Unclamped Full-Curve Leakage):** On `640/640` (`100.0%`) unclamped full-curve instances (`h in {3, 4, 8}`), exact $O(1)$ projection $[r] Q$ recovers $k \bmod h$ with `100.0%` accuracy in $\le h$ group operations (`MI = 2.000` bits for `h = 4`, `3.000` bits for `h = 8`, `1.585` bits for `h = 3`) `[pcc:unverified]`.
- **P2.2 (Clamped Prime-Order Subgroup Zero Leakage):** On `640/640` (`100.0%`) prime-order subgroup instances ($G = [h] E(\mathbb{F}_p)$, `|G| = r` prime), $[r] Q = \mathcal{O}$ identically, producing `0` non-trivial $h$-torsion projections and `0.000000` bits of small-torsion leakage `[pcc:unverified]`.

## P3 — Semaev `S_3` Möbius Invariance & Hessian Collinearity `[pcc:unverified]`
- **P3.1 (Exact Vanishing & Zero Degree Drop):** Across `4,000/4,000` Family M/E collinear triples in $G$, `S_3^W`, `S_3^M`, and `S_3^{E, y}` vanish identically (`100.0%`), satisfy exact `PGL_2` algebraic proportionality `(1 - y_1)^2(1 - y_2)^2(1 - y_3)^2 S_3^M = 4 S_3^{E, y}`, and preserve exact bi-degree `(2, 2, 2)` with total degree `4` (`W`, `M`) and `6` (`E_y`, non-zero $d \cdot y_1^2 y_2^2 y_3^2$ term) — **`0/20`** curves show any degree drop `[pcc:unverified]`.
- **P3.2 (Hessian Collinearity):** Across `4,000/4,000` Family H triples in $G$, `det([X_i, Y_i, Z_i]) = 0` (`100.0%`), while eliminating $Y_i$ via the cubic $X^3 + Y^3 + 1 = 3 D X Y$ involves degree-3 fibers (`0` algebraic simplification) and maps to `S_3^W` with bi-degree `(2, 2, 2)` and total degree `4` (`0/20` degree drops) `[pcc:unverified]`.

## P4 — Coordinate-Model Factor-Base Smoothness, Additive Energy, & 2-Split Yield `[pcc:unverified]`
- **P4.1 (Uniform Smoothness):** Across `64,000` random prime-subgroup points (`32,000` M/E across `W_x`, `M_u`, `Ed_x`, `Ed_y` + `32,000` H across `W_x`, `H_x`), every coordinate projection matches the uniform null `B / p` with pooled `max |Z| < 2.5` (expected `< 2.0`), giving `0` super-uniform coordinate model `[pcc:unverified]`.
- **P4.2 (Additive Energy & 2-Split Invariance):** Across all `5` coordinate projections (`W_x`, `M_u`, `Ed_x`, `Ed_y`, `H_x`), normalized additive energy $E_+(B_{\text{model}}) / E_{\text{Sidon}}$ lands in `[0.95, 1.05]` (`~1.00x`), and matched-`|B|` `S_3` 2-split relation yield matches `rand_null` (`ratio in [0.94, 1.06]`, `max |Z| < 2.5`, `0` cross-model advantage) `[pcc:unverified]`.

## P5 — End-to-End Live ECDLP Benchmarks Across All 4 Models (`12b..18b`) `[pcc:unverified]`
- **P5.1 (100% Verification & Identical Asymptotic Exponents):** `100.0%` of live `<-1>`-Pollard $\rho$ (`W = 16`) and live `S_3` `m = 2` IC (`2`-core + sparse Wiedemann mod $r$) solves pass `[k_rec]G == Q` verification `[pcc:unverified]`.
- **P5.2 (Constant-Factor Only, Zero Sub-Rho Escape):**
  - Across all 4 curve models (`W`, `M`, `Ed`, `H`), matched `<-1>`-rho achieves identical asymptotic scaling `alpha_rho in [0.45, 0.56]` (`~0.50`) with only `O(1)` constant arithmetic factors (`1.2x..2.5x` in `fmul`) `[pcc:unverified]`;
  - Live `S_3` `m = 2` IC achieves `alpha_ic in [0.62, 1.05]` (`~0.67`) across all 4 models with `0` cross-model asymptotic gap and loses strictly to `<-1>`-rho at `18b` (`0` sub-rho escapes) `[pcc:unverified]`.

## P6 — Zero-Dependency Core Lean 4 Formalization `[pcc:unverified]`
- `lean/CoordInvarianceAudit.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with **`>= 80` constructive `0-sorry` theorems**, zero external dependencies, zero `native_decide`, and standard axioms only `[pcc:unverified]`.
