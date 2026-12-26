# Protocol: Level-3 Hessian & Level-4 Mumford–Jacobi Theta Quadratic Riemann-Relation Decomposition Systems on Prime-Field E(F_p) vs Weierstrass S_3 / S_4 (`PRIME-THETA-RIEMANN-F4-20261225`)

## 1. Objective & Scope

We test whether embedding an ordinary prime-field elliptic curve $E(\mathbb{F}_p)$ via higher-level theta/projective models—specifically the **level-`3` Hessian cubic** $E_H \subset \mathbb{P}^2$ ($X^3 + Y^3 + Z^3 = 3 d X Y Z$) and the **level-`4` Mumford–Jacobi theta intersection of two quadrics** $E_\Theta = Q_1 \cap Q_2 \subset \mathbb{P}^3$ with exact **Riemann theta addition relations**—reduces `msolve 0.11.0` F4 Gröbner-basis decomposition cost (`d_F4`, peak Macaulay matrix cells, total reduced rows, wall time) or increases `3`-point factor-base relation yield relative to short-Weierstrass Semaev summation polynomials (`S_4` monolithic and `S_3` chained) and matched `W = 16` cycle-free Pollard rho.

All targets are **public synthetic ordinary** (`j != 0, 1728 mod p`) prime-field elliptic curves $E(\mathbb{F}_p)$ with minimal structural cofactor needed for $\mathbb{F}_p$-rational level-`3` or level-`4` theta structures, tested exclusively on their prime-order subgroup $G \subset E(\mathbb{F}_p)$ of odd prime order $N$:
- **Level-`3` Hessian** $E_H(d)$: cofactor `3` when $p \equiv 2 \pmod 3$, and cofactor `9` when $p \equiv 1 \pmod 3$ (full $E[3] \subset E(\mathbb{F}_p)$).
- **Level-`4` Mumford–Jacobi theta** $E_\Theta(a, \beta, c)$ with $2 \beta^2 = a c (a^2 + c^2)$ ($\beta = b^2$, rescaled $\tilde\Theta = (\theta_0 : b\theta_1 : \theta_2 : b\theta_3)$): cofactor `8` when $p \equiv 3 \pmod 4$, and cofactor `16` when $p \equiv 1 \pmod 4$ (full $E[4] \subset E(\mathbb{F}_p)$).

## 2. Exact Algebraic Encodings

1. **Level-`3` Hessian** ($E_H: u^3 + v^3 + 1 - 3 d u v = 0$ on affine chart $Z = 1$, which contains every $P \in G \setminus \{O_H\}$):
   - Isomorphism to short Weierstrass $y^2 = x^3 + A_H x + B_H$ with $A_H = -27 d(d^3 + 8)$, $B_H = 54(d^6 - 20 d^3 - 8)$ via $x = 12(d^3 - 1)/(u + v + d) - 9 d^2$, $y = 36(d^3 - 1)(u - v)/(u + v + d)$.
   - Complete rotated biquadratic addition law on $G \times G$ (including $P = Q$ and $P = -Q$):
     $X_3 = X_1^2 Y_2 X_2 - Z_2^2 Z_1 Y_1$, $Y_3 = Z_1^2 Z_2 X_2 - Y_2^2 X_1 Y_1$, $Z_3 = Y_1^2 Y_2 Z_2 - X_2^2 Z_1 X_1$.
   - Decomposition system `hessian_level3_chained` (`8` variables `u1,v1,u2,v2,u3,v3,uR,vR`): `4` Hessian cubics + `4` rotated addition equations ($R = P_1 + P_2$ and $R = Q + (-P_3)$) + `3` native ratio membership polynomials $f_B(u_i) = 0$ ($u_i = X_i / Z_i$).

2. **Level-`4` Mumford–Jacobi Theta** ($E_\Theta = Q_1 \cap Q_2 \subset \mathbb{P}^3$ on affine chart $\theta_0 = 1$, which contains every $P \in G$, with $\tilde\Theta(P) = (1 : u : v : w)$ and null-point $(1 : \beta : c : \beta)$ satisfying $2 \beta^2 = c(1 + c^2)$):
   - Two defining quadrics: $Q_1 = \beta^2(1 + v^2) - (1 + c^2) u w = 0$ and $Q_2 = c(u^2 + w^2) - 2 \beta^2 v = 0$.
   - Diagonal Jacobi intersection under Hadamard transform $(X_0, X_1, X_2, X_3) = (1+v, 1-v, u+w, u-w)$:
     $\beta^2(1+c)^2 X_0^2 - \beta^2(1-c)^2 X_1^2 = 2c(1+c^2) X_2^2$,
     $\beta^2(1-c)^2 X_0^2 - \beta^2(1+c)^2 X_1^2 = 2c(1+c^2) X_3^2$.
   - Exact rational Weierstrass isomorphism $\eta^2 = (\xi - r_1)(\xi - r_2)(\xi - r_3)$ with $r_1 = (1-c^2)^2$, $r_2 = 2(1+c^2)(1+c)^2$, $r_3 = 2(1+c^2)(1-c)^2$.
   - Exact Riemann 4-point identities (all `128` index tuples $(i,j,k,l)$ with $i+j+k+l = 2m$):
     - Quadratic differential addition `(P+Q, P-Q, O, O) <-> (-Q, Q, P, P)`,
     - Trilinear 3-point addition `(P+Q, O, P, Q) <-> (O, P+Q, Q, P)`,
     - Direct 4-point trilinear relation `(P1, P2, P3, -Q) <-> (-P1, -P2, -P3, Q)` (`16` distinct non-trivial degree-`3` trilinear equations in `u_i, v_i, w_i` for fixed $Q$).
   - Decomposition system `mumford_level4_theta_quadric` (`9` variables `u1,v1,w1,u2,v2,w2,u3,v3,w3`): `6` quadrics ($Q_1, Q_2$ for $P_1, P_2, P_3$) + `16` direct trilinear Riemann equations + `3` native theta-ratio membership polynomials $f_B(u_i) = 0$ ($u_i = \tilde\theta_1 / \tilde\theta_0$).

3. **Weierstrass Baselines & Positive Control**:
   - `weierstrass_s4_monolithic` (`3` variables `x1,x2,x3`): degree-`8` resultant $S_4(x_1, x_2, x_3, x_Q) = 0$ + `3` $f_B(x_i) = 0$.
   - `weierstrass_s3_chained` (`4` variables `x1,x2,x3,xR`): two degree-`4` $S_3(x_1, x_2, x_R) = 0$, $S_3(x_R, x_3, x_Q) = 0$ + `3` $f_B(x_i) = 0$.
   - `planted_theta_split_linear` (positive control, `9` variables): `mumford_level4_theta_quadric` plus the exact degree-`1` projective theta hyperplane $h_0 + h_1 u_i + h_2 v_i + h_3 w_i = 0$ passing through the `3` planted summands $P_1, P_2, P_3$.

## 3. Experimental Panels

- **Panel 1 (`10..18b` Exact Embeddings & Riemann Identities)**: `5` bit-sizes (`10b, 12b, 14b, 16b, 18b` at `p in {1019, 4079, 16319, 65519, 262139}`, plus all `4` Panel 2 primes `{103, 307, 1009, 4099}`), `1,000` random subgroup point pairs `(P, Q)` per curve (`18` curves = `18,000` verified pairs total). Require `100.0%` exact isomorphism, `100.0%` Hessian rotated addition agreement, `100.0%` Jacobi intersection agreement, and `100.0%` Mumford level-`4` quadratic/trilinear/4-point Riemann identity satisfaction.
- **Panel 2 (`msolve 0.11.0` F4 Decomposition Benchmark)**: `p in {103, 307, 1009, 4099}`, `|B| in {4, 6, 8}`, `m = 3` (`2` replicates at `|B| in {4, 6}`, `1` replicate at `|B| = 8` per prime = `20` paired instances per curve family; `60` Hessian-family runs + `80` Mumford-family runs = `140` `msolve 0.11.0` runs, all using identical flags `-g 2 -v 2 -t 1 --signature-f4 0`). Verify `100%` exact solution-set parity against exhaustive finite-base group-law enumeration on every single run. Fit OLS scaling exponents of `peak_f4_cells` and `total_f4_rows` vs `|B|`. Benchmark matched `W = 16` cycle-free Pollard rho (`30` trials per curve) on the exact same prime-order subgroups.
- **Panel 3 (`12..18b` Factor-Base Yield Check & End-to-End Synthetic Solves)**: Across `p in {4079, 16319, 65519, 262139}` (`8` curves), measure `3`-point relation hit rate over `2,000` random targets per curve comparing native Hessian-ratio interval `X/Z in [1..L]` and native Mumford theta-ratio interval `theta_1/theta_0 in [1..L]` against cardinality-matched Weierstrass `x`-interval and `5` uniform random subgroup subset nulls (`Z`-score). Execute complete cold end-to-end discrete-log solves (`[k]G == Q` verified modulo prime $N$) and price collection + linear algebra + `msolve` F4 vs matched `W = 16` cycle-free Pollard rho.
- **Panel 4 (Core Lean 4 Formalization)**: `lean/ThetaRiemannF4.lean` under `leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, standard axioms only, proving `>= 32` theorems covering Hessian cubic symmetry, Mumford–Jacobi quadric/Hadamard/X(4) algebra, Riemann index-parity rationality, factor-base cardinality/relation conservation, and Macaulay ambient variable-inflation dominance (`macaulayDim 3 16 < macaulayDim 8 12`, `macaulayDim 3 16 < macaulayDim 9 11`).

## 4. Falsification & Budget Gates

- **Falsifier**: Any higher-level theta/Hessian arm (`hessian_level3_chained` or `mumford_level4_theta_quadric`) achieves strictly lower `peak_f4_cells` AND strictly faster `wall_ms` than `weierstrass_s4_monolithic` at `|B| = 8` across `>= 75%` of primes (`>= 3/4`), OR any native Hessian/theta ratio interval factor base exhibits a replicated `|Z| >= 3.0` (`p < 0.0027`) `3`-point yield excess above matched random subgroup nulls across `>= 3/4` bit-sizes (`12..18b`) with net end-to-end speedup over `weierstrass_s4_monolithic` or matched `W = 16` Pollard rho.
- **Invalidation**: Any failed isomorphism or Riemann identity check in Panel 1; any solution-set parity mismatch in Panel 2; failure of `planted_theta_split_linear` to lower `d_F4` and recover `100%` of planted roots; any failed cold DLP recovery in Panel 3; any `sorry`, non-standard Lean axiom, or `benchrec` wall time `>= 45 s`.
- **Execution Budget**: Single local `wrx90` run, `$0` cost, `< 45 s` hard wall cap (target `< 25 s`), zero-dependency `#![forbid(unsafe_code)]` Rust.
