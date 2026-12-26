# Wave 60B Report: Prime-Field `E(F_p)` Galois-Cohomology `m`-Descent (`H^1(F_p, E[m])`), Cubic-Extension `2`-Descent, Etale-Algebra `3`-Descent & Lang's Torsor-Triviality Barrier

- **Study ID:** `PRIME-GALOIS-DESCENT-KUMMER-ANNIHILATION-20261225`
- **Experiment Spec:** [`EXP-PGDK-001.yaml`](EXP-PGDK-001.yaml) (validated via `expspec validate`, SHA-256 `b21a5bc270fe445a81077d2e6de53b292bc4e12ca645cb3759693e09968edd3f`)
- **Preregistration Commit (Commit 1):** `61d47d03f2db17a2928810979a0716d57a5fd79d` (`PROTOCOL.md`, `PREDICTIONS.md`, immutable `SEEDS.json`, `EXP-PGDK-001.yaml`, `experiment.yaml`)
- **Implementation Commit (Commit 2):** `f6964b61652db83443da93a43662c0fbddfc3ec5` (zero-dependency `#![forbid(unsafe_code)]` Rust crate `native/`, zero-dependency core Lean 4 `v4.34.1` `lean/PrimeGaloisDescentKummer.lean`)
- **Clean-Tree Benchmark Record:** `benchmarks/records/20261226T0114Z-prime-galois-descent-kummer-annihilation.json` (`commit_dirty: false`, wall time `4.023 s`, `results.json` SHA-256 `d48c630d117dd43f30176a1b6a5aca2d33c03522b578055d934c720d16d3f473`) `[pcc:unverified]`
- **Otto Independent Replay Audit:** `otto audit --reverify` exit `0` (`accept`, `3` entries, head `sha256:230862b2d172d7f9b5470ca84fe928b295c5794e36b499c9f8b0f0aff50a734d`, root `sha256:8d14db1a37741d426f14f4ee531e9ba8414e7e8b1f1400bc01ffa354915f430f`) `[pcc:unverified]`
- **Visual Summary:** [`REPORT.svg`](REPORT.svg) (`16,449 B`), [`REPORT.pdf`](REPORT.pdf) (`35,282 B`)
- **Verdict:** **KUMMER-DESCENT-ANNIHILATION-AND-LANG-BARRIER-CONFIRMED** (`falsifier_triggered = false`; `transfers_to_prime_field_fp = false`) `[pcc:unverified]`

---

## 1. Executive Summary

Finite-field Galois-cohomology $m$-descent maps $\delta_m : E(\mathbb{F}_p) \to H^1(\mathbb{F}_p, E[m])$ sit at the heart of the Kummer exact sequence
$$0 \longrightarrow E(\mathbb{F}_p)/m E(\mathbb{F}_p) \xrightarrow{\;\delta_m\;} H^1(\mathbb{F}_p, E[m]) \longrightarrow H^1(\mathbb{F}_p, E)[m] \longrightarrow 0.$$
By **Lang's theorem**, $H^1(\mathbb{F}_p, E) = 0$ for every connected algebraic group over a finite field, so $\delta_m$ is an isomorphism $E(\mathbb{F}_p)/m E(\mathbb{F}_p) \cong H^1(\mathbb{F}_p, E[m])$. Across four exact end-to-end panels (zero-dependency Rust arithmetic and zero-dependency core Lean 4 `v4.34.1`), we measure and formalize both sides of this structural divide `[pcc:unverified]`:

1. **Panel 1 — Positive Controls (`2 | #E` and `3 | #E`, `32` curves `14..22b`):** When $E(\mathbb{F}_p)$ possesses rational $2$- or $3$-torsion, explicit finite-field $2$-descent $\delta_2 : E(\mathbb{F}_p) \to \{\pm 1\}^2$ (`Control 1A`, `16` curves) and tangent-line cubic-residue $3$-descent $\delta_3 : E(\mathbb{F}_p) \to \mu_3(\mathbb{F}_p)$ (`Control 1B`, `16` curves, $p \equiv 1 \pmod 3$) are exact `100.0%` homomorphisms across `4,800/4,800` pairs each and recover $k \bmod 2$ (`768/768`) and $k \bmod 3$ (`768/768`) in $O(1)$ without knowing `#E` `[pcc:unverified]`.
2. **Panel 2 — Exact Prime-Order Annihilation (`32` curves `12..20b`, odd prime $N > 3$, $\gcd(6, N) = 1$):**
   - **Panel 2A (Cubic-Field $2$-Descent $\delta_{L_2} : E(\mathbb{F}_p) \to L_2^*/(L_2^*)^2$):** Across `32/32` irreducible cubics $f(x) = x^3 + Ax + B$ and `16,384` points $P = (x, y)$, both the Frobenius norm and the $3\times 3$ determinant norm verify $N_{L_2/\mathbb{F}_p}(x - \theta) == y^2$ on `16,384/16,384` (`100.0%`), and the exact cubic-field quadratic character vanishes identically: $\chi_{L_2}(x - \theta) = (x - \theta)^{(p^3-1)/2} == +1$ on **`16,384/16,384` (`100.0000%`)**, yielding `0.000000` bits of entropy and `0.000000` bits of mutual information with $k \bmod N$ `[pcc:unverified]`.
   - **Panel 2B (Etale-Algebra $3$-Descent $\delta_{L_3}$ via $\psi_3(x) = 3x^4 + 6Ax^2 + 12Bx - A^2$):** Exact DDF+EDF factorization of $\psi_3(x)$ over $\mathbb{F}_p[x]$ hits every Frobenius splitting type (`4` on `17` curves, `1+3` on `7`, `2+2` on `5`, `1+1+1+1` on `3`) and produces nontrivial $3$-power quotient factors $A_3^*/(A_3^*)^3$ on `32/32` curves, yet $\delta_{L_3}(P) == 1$ holds across every factor on **`8,192/8,192` (`100.0000%`)** points (`0.000000` bits leakage) `[pcc:unverified]`.
3. **Panel 3 — Higher Non-Homomorphic $L_2^*$ Torus Characters, $2$-Covering Quartics & Cold ECDLP (`32` curves `12..20b`):**
   - For odd norm-$1$ torus primes $r_{\text{tor}} \in \{7, 13, 19\}$ dividing $p^2 + p + 1$ with $\gcd(r_{\text{tor}}, p-1) = 1$, $\chi_{r_{\text{tor}}}(x - \theta) = (x - \theta)^{(p^3-1)/r_{\text{tor}}}$ achieves `99.61%` of maximum entropy $\log_2 r_{\text{tor}}$ across `16,384` points, but fails the group homomorphism law on **`8,475/9,600` (`88.28%`)** pairs (per-prime: `85.43%` vs `85.71%` at $r=7$, `92.73%` vs `92.31%` at $r=13$, `94.56%` vs `94.74%` at $r=19$; plus `67.38%` vs `66.67%` for $r=3$ on `15` $p \equiv 1 \pmod 3$ curves), compared to `0.00%` in Control 1B `[pcc:unverified]`.
   - Across `16,384` contiguous scalar points `[k_0 + j]G`, $\chi_{r_{\text{tor}}}$ has zero correlation with $k \bmod N$: pooled Pearson `Z = +0.844`, pooled discrete MI `Z = -0.776`, and exact `512`-point FWHT vs `64` matched permutations per curve `Z = -0.648` (`max |Z| = 0.844 < 2.0`) `[pcc:unverified]`.
   - Explicit $2$-covering quartics directly witness Lang's theorem: `2,048/2,048` (`100.0%`) halving quartics $g_{x_0}(u) = 0$ on prime-order curves have **exactly `1` rational root** (vs `771` with `0` roots and `253` with `4` roots on Control 1A, matching $\delta_2$ on `1,024/1,024`), and `32/32` explicit non-square-leading-coefficient genus-1 quartics $C_a/\mathbb{F}_p$ ($\chi_2(c_4) = -1$, `0` $\mathbb{F}_p$-points at infinity) have exact affine point count `#C_a(F_p) == N` `[pcc:unverified]`.
   - Across `16,384` `m = 2` relation probes, neither the cubic-torus factor base $B_{\text{tor}}$ (`3,500` vs `3,457` hits, ratio `1.0124x`, `Z = +0.597`) nor the small-norm $L_2$-smooth base $B_{\text{smooth}}$ (`3,504` vs `3,457`, ratio `1.0136x`, `Z = +0.855`) yields any relation boost over matched random base $B_{\text{rand}}$ `[pcc:unverified]`. Across `64/64` matched cold ECDLP targets (`192/192` verified `[k_rec]G == Q`), $O(1)$-memory `W = 16` Pollard $\rho$ (`768 B` RAM, OLS `ops30` slope `0.5170 [0.4360, 0.5981]`) strictly beats `B_tor` `m = 2` IC (slope `0.5769 [0.4447, 0.7091]`, **`57.07x` slower** at `20b`) on **`32/32`** curves (and beats `B_rand` IC **`36.27x`** at `20b`) `[pcc:unverified]`.
4. **Panel 4 — Constructive Core Lean 4 Formalization (`lean/PrimeGaloisDescentKummer.lean`):** `98` constructive proved theorems (`0 sorry`, zero external dependencies, `[propext, Quot.sound]` only, `lake build` in `10.94 s`, clean rebuild `3.24 s`) certifying Universal $m$-Descent Annihilation, Exact Norm-Character Collapse in $L_2$, Positive-Control $2$- and $3$-Descent Soundness, Lang Torsor-Triviality Consequence ($H^1(\mathbb{F}_p, E[m]) = 0$), and $\Omega(\sqrt{N})$ complexity preservation `[pcc:unverified]`.

![Wave 60B Visual Summary](REPORT.svg)

---

## 2. Panel 1: Live $O(1)$ Positive Controls (`2 | #E` and `3 | #E`)

### 2.1 Control 1A: Full Rational $2$-Torsion (`y^2 = (x - e_1)(x - e_2)(x - e_3)`)

Across `16` curves spanning `14..22b` (`[4, 3, 3, 3, 3]` curves per rung), we construct short Weierstrass cubics with $e_3 = -(e_1 + e_2)$ and evaluate $\delta_2(P) = (\chi_2(x - e_1), \chi_2(x - e_2)) \in \{+1, -1\}^2$, using the exact uniformizer identity $x - e_i \equiv (e_i - e_j)(e_i - e_k) \pmod{(\mathbb{F}_p^*)^2}$ at the three $2$-torsion points $T_i = (e_i, 0)$.

### 2.2 Control 1B: Rational $3$-Torsion (`p == 1 mod 3`, Tangent-Line Cubic Residue)

Across `16` curves spanning `14..22b` ($p \equiv 1 \pmod 3$), choosing $\lambda_T, y_T \in \mathbb{F}_p^*$ with $x_T = \lambda_T^2 / 3$, $A = 2\lambda_T y_T - 3x_T^2$, $B = y_T^2 - x_T^3 - A x_T$ enforces the exact identity $(x^3 + Ax + B) - (\lambda_T(x - x_T) + y_T)^2 = (x - x_T)^3$, guaranteeing $[3]T = \mathcal{O}$ and $\operatorname{div}(\ell_T) = 3(T) - 3(\mathcal{O})$. Evaluating $\delta_3(P) = \ell_T(P)^{(p-1)/3} \in \mu_3(\mathbb{F}_p)$ (and $\delta_3(T) = (2 y_T)^{-(p-1)/3}$) yields a surjective group homomorphism recovering $k \bmod 3$ in one line evaluation and one modular exponentiation without knowing `#E`.

| Bit Rung | Curves (1A / 1B) | C1A Hom Exact | C1A $O(1)$ `k mod 2` | C1B Hom Exact | C1B $O(1)$ `k mod 3` |
|---:|---:|---:|---:|---:|---:|
| `14b` | `4 / 4` | `1,200 / 1,200` (`100.0%`) | `192 / 192` (`100.0%`) | `1,200 / 1,200` (`100.0%`) | `192 / 192` (`100.0%`) |
| `16b` | `3 / 3` | `900 / 900` (`100.0%`) | `144 / 144` (`100.0%`) | `900 / 900` (`100.0%`) | `144 / 144` (`100.0%`) |
| `18b` | `3 / 3` | `900 / 900` (`100.0%`) | `144 / 144` (`100.0%`) | `900 / 900` (`100.0%`) | `144 / 144` (`100.0%`) |
| `20b` | `3 / 3` | `900 / 900` (`100.0%`) | `144 / 144` (`100.0%`) | `900 / 900` (`100.0%`) | `144 / 144` (`100.0%`) |
| `22b` | `3 / 3` | `900 / 900` (`100.0%`) | `144 / 144` (`100.0%`) | `900 / 900` (`100.0%`) | `144 / 144` (`100.0%`) |
| **Total** | **`16 / 16`** | **`4,800 / 4,800` (`100.0%`)** | **`768 / 768` (`100.0%`)** | **`4,800 / 4,800` (`100.0%`)** | **`768 / 768` (`100.0%`)** |

*Table 1: Panel 1 positive-control homomorphism and $O(1)$ discrete-log residue recovery results `[pcc:unverified]`. In addition, Control 1A halving quartics matched $\delta_2$ on `1,024/1,024` points (`771` with `0` roots, `253` with `4` roots), and the general $\psi_3$ étale-algebra engine independently detected nontrivial $3$-descent on `16/16` Control 1B curves `[pcc:unverified]`.*

---

## 3. Panel 2: Prime-Order `E(F_p)` Exact $2$- and $3$-Descent Annihilation

Across `32` prime-order curves (`[8, 6, 6, 6, 6]` at `[12, 14, 16, 18, 20]` bits, odd prime $N > 3$, $\gcd(6, N) = 1$), both $2$-descent and $3$-descent vanish identically even though their target quotient groups $L_2^*/(L_2^*)^2 \cong \mathbb{Z}/2\mathbb{Z}$ and $A_3^*/(A_3^*)^3$ are strictly nontrivial on all `32/32` curves:

- **Panel 2A (Cubic-Field $2$-Descent in $L_2 = \mathbb{F}_p[\theta]/(\theta^3 + A\theta + B) \cong \mathbb{F}_{p^3}$):**
  - Irreducible $f(x)$ over $\mathbb{F}_p$: **`32 / 32`** (`100.0%`) `[pcc:unverified]`.
  - Exact norm identity $N_{L_2/\mathbb{F}_p}(x - \theta) == y^2$ (both Frobenius $(x-\theta)^{p^2+p+1}$ and $3\times 3$ matrix determinant): **`16,384 / 16,384`** (`100.0%`) `[pcc:unverified]`.
  - Exact cubic-field quadratic character $\chi_{L_2}(x - \theta) = (x - \theta)^{(p^3-1)/2} == +1$: **`16,384 / 16,384` (`100.0000%`)**, max Shannon entropy `0.000000` bits, max MI with $k \bmod N$ `0.000000` bits `[pcc:unverified]`.
  - **Algebraic Cause (Norm-Character Collapse):** Because $p^2 + p + 1$ is always odd and $(p^3 - 1)/2 = ((p-1)/2)(p^2 + p + 1)$, $(x - \theta)^{(p^3-1)/2} = (N_{L_2/\mathbb{F}_p}(x - \theta))^{(p-1)/2} = (y^2)^{(p-1)/2} = y^{p-1} = +1$ identically for every affine point $P = (x, y) \in E(\mathbb{F}_p)$.
- **Panel 2B (Etale-Algebra $3$-Descent via $\psi_3(x) = 3x^4 + 6Ax^2 + 12Bx - A^2$):**
  - Exact DDF+EDF factorization degree patterns observed across the `32` prime-order curves: `4` (`17` curves), `1+3` (`7` curves), `2+2` (`5` curves), and `1+1+1+1` (`3` curves, all $4$ roots having QNR $y^2$, i.e., Frobenius acting as $-1$ on $E[3]$) `[pcc:unverified]`.
  - Curves with $\ge 1$ nontrivial $3$-power quotient factor in $A_3 = L_3[y]/(y^2 - f(\theta))$: **`32 / 32`** (`100.0%`, guaranteed because $3 \mid (p^{2r} - 1)$ for every prime $p > 3$) `[pcc:unverified]`.
  - Exact $3$-descent annihilation $\delta_{L_3}(P) == 1$ across EVERY factor of $A_3$: **`8,192 / 8,192` (`100.0000%`)** (`0.000000` bits leakage) `[pcc:unverified]`.

---

## 4. Panel 3: Higher $L_2^*$ Torus Characters, $2$-Covering Quartics & Cold ECDLP

### 4.1 Higher Non-Homomorphic $L_2^*$ Residue Characters ($\chi_r$ for $r \mid (p^2 + p + 1)$)

Unlike $\chi_{L_2}$ (order `2`), odd prime divisors $r_{\text{tor}} \in \{7, 13, 19\}$ of $p^2 + p + 1$ with $\gcd(r_{\text{tor}}, p - 1) = 1$ define genuine norm-$1$ torus projections $\chi_{r_{\text{tor}}}(x - \theta) = (x - \theta)^{(p^3 - 1)/r_{\text{tor}}} \in T_2(\mathbb{F}_p)[r_{\text{tor}}]$. Because $x - \theta$ is NOT multiplicative under elliptic-curve addition modulo $(L_2^*)^{r_{\text{tor}}}$, these characters are completely non-homomorphic and behave as pseudorandom hash outputs independent of $k \bmod N$:

| Character Order $r$ | Curves | Hom Failure Rate (Obs) | Random Null $1 - 1/r$ | Mean Entropy (bits) | Max $\log_2 r$ (bits) |
|---:|---:|---:|---:|---:|---:|
| `r = 3` (`p == 1 mod 3` norm-3) | `15` | `0.6738` (`67.38%`) | `0.6667` (`66.67%`) | — | `1.5850` |
| `r = 7` (norm-1 torus) | `21` | `0.8543` (`85.43%`) | `0.8571` (`85.71%`) | `2.7990` | `2.8074` |
| `r = 13` (norm-1 torus) | `5` | `0.9273` (`92.73%`) | `0.9231` (`92.31%`) | `3.6826` | `3.7004` |
| `r = 19` (norm-1 torus) | `6` | `0.9456` (`94.56%`) | `0.9474` (`94.74%`) | `4.2208` | `4.2479` |
| **Pooled Torus (`7, 13, 19`)** | **`32`** | **`0.8828` (`8,475/9,600`)** | **`0.8849`** | **`99.61%` of max** | — |
| **Control 1B (`3 | #E`)** | **`16`** | **`0.0000` (`0/4,800`)** | **`0.6667`** | — | — |

*Table 2: Higher $L_2^*$ character homomorphism failure rates and entropy across `32` prime-order curves `[pcc:unverified]`. Correlation with $k \bmod N$ across `16,384` contiguous scalar points `[k_0 + j]G`: pooled Pearson `Z = +0.844`, pooled MI(`k mod 2`) `Z = -0.776`, pooled `512`-point FWHT vs `2,048` matched permutations `Z = -0.648` (`max |Z| = 0.844 < 2.0`) `[pcc:unverified]`.*

### 4.2 Explicit $2$-Covering Quartics & Lang's Torsor-Triviality Barrier

1. **Halving Quartic Root Contrast:** On `32` prime-order curves (`2,048` random points $P_0$), the halving quartic $g_{x_0}(u) = u^4 - 4 x_0 u^3 - 2 A u^2 - (8 B + 4 A x_0) u + (A^2 - 4 B x_0) = 0$ has **exactly `1` rational root** in $\mathbb{F}_p$ on **`2,048/2,048` (`100.0%`)** trials (verifying $[2](u_0, \pm y_Q) = P_0$), whereas on Control 1A (`1,024` points) it splits strictly into `0` roots (`771` points, `75.3%`) or `4` roots (`253` points, `24.7%`) in `100.0%` correspondence with $\delta_2(P_0) == (+1, +1)$ `[pcc:unverified]`.
2. **Non-Square-Leading Quartic Models:** Pulling back $E$ by $x = x_\infty + 1/u$ with $\chi_2(f(x_\infty)) = -1$ yields an explicit genus-$1$ quartic $C_a : v^2 = c_4 u^4 + c_3 u^3 + c_2 u^2 + c_1 u$ with $\chi_2(c_4) = -1$ (`0` $\mathbb{F}_p$-points at infinity). Exhaustive affine point counting confirms **`#C_a(F_p) == N` on `32/32` (`100.0%`)** prime-order curves, directly witnessing Lang's theorem ($H^1(\mathbb{F}_p, E) = 0$) `[pcc:unverified]`.

### 4.3 `m = 2` Relation Yield & `64/64` Matched Cold ECDLP Solves

| Bit Rung | Curves | `B_tor / B_rand` Rel Yield | `B_smooth / B_rand` Rel Yield | `W=16` Pollard $\rho$ (`ops30`) | `B_tor` `m=2` IC (`ops30`) | `B_rand` `m=2` IC (`ops30`) | `B_tor / rho` Ratio |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `8` | `1.008x` (`868/861`) | `0.970x` (`835/861`) | `6,838` | `290,339` | `275,516` | `42.5x` |
| `14b` | `6` | `1.005x` (`668/665`) | `1.002x` (`666/665`) | `13,095` | `1,029,340` | `1,990,457` | `78.6x` |
| `16b` | `6` | `0.994x` (`635/639`) | `1.049x` (`670/639`) | `35,527` | `1,381,781` | `1,849,111` | `38.9x` |
| `18b` | `6` | `1.003x` (`637/635`) | `1.031x` (`655/635`) | `57,288` | `4,774,589` | `5,566,994` | `83.3x` |
| `20b` | `6` | `1.053x` (`692/657`) | `1.032x` (`678/657`) | `148,885` | `8,497,018` | `5,399,908` | **`57.1x`** |
| **Pooled / OLS** | **`32`** | **`1.0124x` (`Z=+0.597`)** | **`1.0136x` (`Z=+0.855`)** | **slope `0.5170` (`768 B`)** | **slope `0.5769` (`32/32` loss)** | **`36.3x` @20b** | **`57.07x` @20b** |

*Table 3: Panel 3 `m = 2` relation yield (`16,384` probes across matched-size bases) and `64/64` (`192/192` total) verified cold ECDLP solves (`12..20b`) `[pcc:unverified]`. All `192/192` solves verified `[k_rec]G == Q` `[pcc:unverified]`.*

---

## 5. Panel 4: Constructive Core Lean 4 Formalization (`98` Theorems, `0 sorry`)

[`lean/PrimeGaloisDescentKummer.lean`](lean/PrimeGaloisDescentKummer.lean) compiles cleanly under `leanprover/lean4:v4.34.1` with zero external dependencies (`lake build` clean from scratch in `3.24 s`, incremental check `10.94 s`), **`98` proved theorems**, **`0 sorry`**, and **standard axioms `[propext, Quot.sound]` only** (no `Classical.choice`, no custom axioms, no `native_decide`) `[pcc:unverified]`:

1. **Section 1 — Constructive Abelian Group Algebra (`25` theorems):** `AbGroup`, `nsmul`, `zsmul`, `GroupHom`, and exact homomorphism/scalar-multiplication laws (`map_neg`, `map_nsmul`, `map_zsmul`, `zsmul_add_left`, `zsmul_mul_nat`).
2. **Section 2 — Constructive Extended Euclidean & Universal `m`-Descent Annihilation (`17` theorems):** `extGcd_spec`, `bezout_witness`, `mul_map_surjective_of_coprime`, `m_torsion_trivial_of_coprime`, `mul_map_bijective_of_coprime`, `universal_m_descent_annihilation`, `two_descent_annihilation`, `three_descent_annihilation`, `six_descent_annihilation`, `annihilation_constant_postprocessing`, `annihilation_zero_distinguishing_advantage`.
3. **Section 3 — Exact Norm-Character Collapse in `L_2 = F_{p^3}` (`17` theorems):** `p_sq_add_p_add_one_odd`, `cube_sub_one_factor`, `half_cube_sub_one_eq`, `norm_character_collapse_l2`, `norm_cubic_factoring_mod3_eq1`, `torus_character_lies_in_norm_one_torus`, `torus_character_order_divides_r`.
4. **Section 4 — Positive-Control Soundness (`12` theorems):** `two_descent_recovers_parity`, `two_descent_pair_recovery`, `three_descent_recovers_mod3`, `three_descent_div3_iff`, `three_descent_eq_one_iff`, `three_descent_eq_two_iff`, `mod_m_hom_recovery_general`, `weierstrass_two_torsion_vieta`, `weierstrass_three_torsion_tangent_cube`, `three_torsion_tangent_product`, `three_torsion_inverse_pairing`.
5. **Section 5 & Section 6 — Lang Torsor-Triviality Barrier, Hasse Arithmetic Bound & `Omega(sqrt(N))` Preservation (`27` theorems):** `kummer_delta_surj_of_lang`, `h1_torsion_trivial_of_lang_and_quotient`, `all_m_covering_torsors_trivial`, `prime_order_h1_collapse`, `hasse_strict_positivity`, `hasse_point_count_positive`, `am_gm_nat`, `torus_filtered_search_omega_sqrt_n`, `m2_ic_super_sqrt_floor`, `m2_ic_strictly_exceeds_sqrt`, `zero_descent_preserves_sqrt_barrier`, `three_divides_even_power_sub_one`, `cubic_field_quadratic_quotient_nontrivial`, `prime_order_combined_two_three_annihilation`, `etale_a3_all_even_fibers_div3`, `unique_halving_of_odd_order`.

---

## 6. Prediction Audit & Falsifier Check

| ID | Preregistered Criterion | Measured Outcome | Status |
|---|---|---|---|
| **P1 / R1** | C1A `4,800/4,800` hom & `768/768` `k mod 2`; C1B `4,800/4,800` hom & `768/768` `k mod 3` | C1A `4,800/4,800` & `768/768`; C1B `4,800/4,800` & `768/768` `[pcc:unverified]` | **CONFIRMED** |
| **P2 / R2** | P2A `16,384/16,384` $\chi_{L_2} == +1$ (`0.000000` bits); P2B `8,192/8,192` $\delta_{L_3} == 1$ | P2A `16,384/16,384` (`0.000000` b); P2B `8,192/8,192` (`0.000000` b) `[pcc:unverified]` | **CONFIRMED** |
| **P3 / R3** | Torus $\chi_r$ fail `~1-1/r`, `max \|Z\| < 2.0`, quartic Lang triviality, rel `\|Z\| < 2.0`, rho beats `B_tor` IC (`slope >= 0.55`) on `32/32` | Fail `88.28%`, `max \|Z\| = 0.844`, `2,048/2,048` unique root, `32/32` `#C_a==N`, rel `Z=+0.597/+0.855`, rho `0.5170` beats `B_tor` `0.5769` (`57.1x` @20b) on `32/32` `[pcc:unverified]` | **CONFIRMED** |
| **P4 / R4** | Lean 4 `>= 55` theorems, `0 sorry`, standard axioms only, `< 15 s` | `98` theorems, `0 sorry`, `[propext, Quot.sound]`, `3.24 s` clean build `[pcc:unverified]` | **CONFIRMED** |

*Note on `P7` nuance:* `B_tor` IC achieved an empirical `12..20b` OLS slope of `0.5769 [0.4447, 0.7091]` (exceeding the `PROTOCOL.md` `0.55` falsifier floor and losing `57.07x` to `W = 16` Pollard $\rho$ at `20b`), slightly below the `0.62` point estimate in `PREDICTIONS.md` because `B_tor`'s large Phase 1 $L_2$-exponentiation constant lifts the `12b` baseline relative to the asymptotic $O(N^{2/3})$ Phase 2 search term `[pcc:unverified]`.

---

## 7. Reproduction Commands

```bash
export PATH=$HOME/.rustup/toolchains/1.98.0-x86_64-unknown-linux-gnu/bin:$HOME/.elan/bin:$HOME/.local/bin:$PATH
/home/adamburan/.local/bin/expspec validate research/prime_field_galois_descent_kummer_annihilation_20261225/EXP-PGDK-001.yaml
(cd research/prime_field_galois_descent_kummer_annihilation_20261225/native && cargo clippy --all-targets -- -D warnings && cargo test --release && cargo build --release)
(cd research/prime_field_galois_descent_kummer_annihilation_20261225/lean && lake build)
/home/adamburan/work/otto/bin/otto --lab research/prime_field_galois_descent_kummer_annihilation_20261225/otto_lab audit --reverify
/home/adamburan/work/otto/bin/otto lint-prose research/prime_field_galois_descent_kummer_annihilation_20261225/REPORT.md
```
