# Protocol: Trace-Level `(3,3)`-Gluing & Degree-3 Chebyshev–Kuhn Extension-Field Descent (`GLUING-LEVEL3-AND-KUHN-EXTENSION-20261221`)

- **Study ID:** `GLUING-LEVEL3-AND-KUHN-EXTENSION-20261221`
- **Branch:** `research/prime-gluing-level3-kuhn-20261221`
- **Origin:** `LEAD-TRF-trace-level-gluing-and-kuhn-covers` (follow-up to `research/gluing_conservation_pure_ic_20261210/REPORT.md` `thm01`–`thm40`, `ICM-23`, `ICM-24`, `ICM-27`, `ICM-37`, `ICM-38`).
- **Standing:** Public synthetic toy curves only (`p <= 2039`, `q^2 <= 22801`, `q^3 <= 29791`). Every empirical count, ratio, slope, and timing carries `[pcc:unverified]`. Zero `PCC-*` claims are minted.

## 1. Scientific Question & Mathematical Mechanism

Building directly on the Clifford–Riemann–Roch residual conservation theorem (`thm01`–`thm06`, `thm40`), the level-3 trace anti-isometry criterion (`3 | t_E`, `thm16`/`thm26`/`thm34`), the degree-3 Chebyshev–Kuhn genus-2 cover (`ICM-23`, `thm37`), and Galois-twisted Ciani `(2,2,2)` smooth plane-quartic genus-3 Weil descent (`thm21`–`thm25`, `thm39`), we test the exact open discriminator of `LEAD-TRF-trace-level-gluing-and-kuhn-covers`:

> Does Galois-stable level-3 `(3,3)`-gluing or universal degree-3 Chebyshev–Kuhn coset-chain Cantor Pure-IC over prime fields `F_p` (`3 | t_E`) or quadratic/cubic extension fields `F_{q^m}` (`m in {2, 3}`) on ordinary curves with `3 | t_E` where 2-torsion `C_1` fails the square test (the non-square `C_1` complement of `(2,2)` / Ciani `(2,2,2)` gluing) achieve lower total cold base-field `F_q` multiplications (`FPM`) than native genus-1 Semaev `S_3`, Vélu-routed `(2,2)`/Ciani `(2,2,2)` Weil descent (where admissible), or Pollard `rho`?

### 1.1 Universal General-`(a, b)` Chebyshev–Kuhn Degree-3 Genus-2 Cover (`C_{a,b}^{(3)} -> E_{a,b}`)

Generalizing `thm37` (`a = -3`) to any short-Weierstrass curve `E_{a,b} : y^2 = x^3 + a x + b` over any field `K` (`char(K) != 2, 3`, including `F_p`, `F_{q^2}`, and `F_{q^3}`) without square roots or 2-torsion `C_1` squareness restrictions, define the monic degree-5 imaginary hyperelliptic genus-2 curve:
`C_{a,b}^{(3)} : V^2 = (U^2 + 12 a)(U^3 + 9 a U - 27 b)`.
By the exact ring identities:
1. `(U^3 + 36 a U + 216 b)^2 (U^3 + 9 a U - 27 b) = (U^3 - 108 b)^3 + 81 a (U^3 - 108 b)(U^2 + 12 a)^2 + 729 b (U^2 + 12 a)^3`,
2. `(U^3 + 9 a U)^2 + 108 a^3 = (U^2 + 3 a)^2 (U^2 + 12 a)`,

`C_{a,b}^{(3)}` admits two complementary `K`-rational degree-3 morphisms (`Jac(C_{a,b}^{(3)}) ~_{(3,3)} E_1^{(3)} x E_{a,b}`):
- `phi_2(U, V) = ((U^3 - 108 b) / (9 (U^2 + 12 a)), ((U^3 + 36 a U + 216 b) V) / (27 (U^2 + 12 a)^2))` onto `E_{a,b}`, and
- `phi_1(U, V) = (U^3 + 9 a U, (U^2 + 3 a) V)` onto `E_1^{(3)} : y_1^2 = (x_1^2 + 108 a^3)(x_1 - 27 b)` (matching `C_c : Y^2 = (X^2 - 4)(X^3 - 3 X - c)` under `U = 3 X` when `a = -3, b = c`).

Precomputed/dynamic known factor-base coset offsets `D_off = sum_j c_j [P_j - inf_C]` translate pullbacks `Phi_2([u]G + [v]Q) = phi_2^*([u]G + [v]Q) + W_0` across `Jac(C_{a,b}^{(3)})(K)` with **`0` auxiliary-factor unknown explosion**, while exact pair-polynomial table matching `(u_1, u_0) == (-(b_i + b_j), b_i * b_j)` eliminates per-trial discriminant square-root overhead.

### 1.2 Exact `GL_2(F_3)` Trace & Quadratic-Conjugate Admissibility Laws

1. **Prime-field `(3,3)`-twist-gluing (`F_p`):** An anti-isometric Frobenius reversal `X in GL_2(F_3)` (`det X = 2`, `X M_pi = -M_pi X`) exists on `E[3]` only when `tr(M_pi) == 0 (mod 3)`, i.e., `3 | t_E` (and is additionally obstructed on non-semisimple Jordan blocks `[[0, 1], [0, 0]]` nonexistent in `GL_2(F_3)`; every `M in GL_2(F_3)` with `tr(M) == 0 mod 3` has `det(M) == 1` and order `4` or `det(M) == 2` and order `2`, admitting anti-isometric reversals). Note also that for `3 | t_E` on `E/F_p`, `#E(F_p) = p + 1 - t_E == p + 1 (mod 3)`: when `p == 2 (mod 3)` (`p in {251, 509, 2039}`), `3 | #E(F_p)` forces cofactor `>= 3`, whereas when `p == 1 (mod 3)` (`p in {271, 523, 1021, 2029}`), `#E(F_p) == 2 (mod 3)` admits strictly prime-order `E(F_p)`.
2. **Quadratic-extension `(3,3)`-conjugate gluing (`F_{q^2} -> F_q`):** In bases `{e_1, e_2}` of `E[3]` and `{sigma_q(e_1), sigma_q(e_2)}` of `E^{(q)}[3]`, `Graph(U)` is a `Gal(F_{q^2}/F_q)`-stable Weil anti-isometry iff `M_{pi_{q^2}} = V^2` (`V = U^{-1}`) with `det(V) == -q (mod 3)`. By Cayley–Hamilton, `t_E == tr(V^2) == tr(V)^2 - q (mod 3)`. Hence for `3 | t_E`:
   - When `q == 2 (mod 3)` (`q = 101`), `tr(V)^2 + 1 == 0 (mod 3)` has **no solution** (`0` Galois-stable `(3,3)`-conjugate gluings over `F_q`).
   - When `q == 1 (mod 3)` (`q in {31, 61, 151}`), `tr(V) = +-1` gives `M_{pi_{q^2}}` of order `4` (`charpoly(M) = mu^2 + 1`, irreducible over `F_3`), forcing `E[3]` kernel points into `F_{q^8}`, while `C_{a,b}^{(3)}/F_{q^2}` stays in genus `2` over `F_{q^2}`.

## 2. Frozen Cost Metric & Guard Hygiene

- **Counted base-field cost (`FPM`):** Every field operation in `F_q`, `F_{q^2}`, and `F_{q^3}` decomposes strictly into base-field `F_q` operations `OpMetrics { fmul, fsqr, finv, fadd }`, with primary cold cost `FPM = fmul + fsqr + 10 * finv` (matching `crates/gluing-pure-ic`) and secondary raw count `raw_fq_muls = fmul + fsqr`. All setup, factor-base construction, coset-chain generation, Vélu division-polynomial root scans, isogeny evaluations, relation collection, and `Z/nZ` RREF extraction operations are charged cold from zero state.
- **Ordinary non-special curve guards:** Every curve programmatically asserts `Delta != 0`, `j != 0, 1728`, non-supersingularity (`t_E % char != 0`), non-anomalousness (`#E != q^m`), high MOV embedding degree (`(q^m)^k != 1 mod n` for `1 <= k <= min(12, n - 1)`), and sub-square-root factor base `|B| < 0.45 * sqrt(n)` across all Pure-IC arms.

## 3. Three-Stratum Experimental Design

### 3.1 Stratum 1 — Prime-Field `F_p` (`3 | t_E`) Level-3 / Kuhn Coset-Chain vs `(2,2)`-Self-Gluing vs Native `S_3` vs Pollard Rho
- **Torsion & Prym Audit Panel:** Both `p_ref in {251, 509, 1021, 2039}` (`3 | #E` at `p == 2 mod 3`) and the matched strictly-prime-order `p == 1 mod 3` ladder `p in {271, 523, 1021, 2029}` (`#E(F_p) = n` odd prime, `3 | t_E`). Verify `GL_2(F_3)` trace anti-isometry law (`3 | t_E` iff `det = -1` reversal exists for semisimple `M_pi`), rational-2-torsion Prym odd-order exclusion (`0` odd-order hits), and Clifford–Riemann–Roch residual degree (`deg_residual = 2` on `g = 2` vs `1` on `g = 1` `S_3`).
- **5-Arm Cold Solve Comparison (`p in {271, 523, 1021, 2029}`, `2` seeded A/A replicates `rep in {0, 1}`):**
  1. `kuhn_deg3_coset_g2`: Universal degree-3 Chebyshev–Kuhn `C_{a,b}^{(3)} -> E_{a,b}` Cantor coset-chain Pure-IC (`0` extra unknowns), plus `ICM-23` `C_c : Y^2 = (X^2 - 4)(X^3 - 3 X - c) -> E_1` cross-check.
  2. `twist_gluing_22_g2`: Universal `(2,2)` `delta`-twist-gluing Pure-IC.
  3. `self_gluing_22_g2`: Universal zero-sqrt 0-inversion projective `(2,2)`-self-gluing Pure-IC.
  4. `native_s3_g1`: Matched-`|B|` native genus-1 Semaev `S_3` Pure-IC (`2`-core `col_G`-pivot RREF).
  5. `pollard_rho`: Seeded 3-partition Pollard `rho` cycle walk on `E(F_p)`.

### 3.2 Stratum 2 — Quadratic Extension `F_{q^2}` (`q in {31, 61, 101, 151}`, `3 | t_E`, Non-Square `C_1` Complement)
- **Target curves:** First certified ordinary curve `E/F_{q^2} : y^2 = x(x^2 + B_1 x + C_1)` (`j(E) not in F_q`, `j(E) != 0, 1728`) with non-square `C_1 in F_{q^2} \ (F_{q^2}^*)^2`, non-square `Delta_1 = B_1^2 - 4 C_1` (`#E(F_{q^2}) = 2 * n`, `n` odd prime `> 100`, `#E == 2 mod 4` blocking `(2,2)` conjugate gluing even under odd Vélu walks), and `3 | t_E`.
- **Arms (`2` A/A replicates `rep in {0, 1}`):**
  1. `kuhn_deg3_fq2_coset_g2`: Degree-3 Chebyshev–Kuhn `C_{a,b}^{(3)}/F_{q^2}` Cantor coset-chain Pure-IC (`0` auxiliary-factor unknown explosion), paired with exact `GL_2(F_3)` Galois-conjugate `(3,3)` admissibility classification (`q in {31, 61, 151}` `F_{q^8}`-kernel vs `q = 101` `0`-kernel obstruction).
  2. `native_s3_fq2_g1`: Matched-`|B|` native `F_{q^2}` Semaev `S_3` Pure-IC.
  3. `pollard_rho_fq2`: Pollard `rho` on the order-`n` prime subgroup of `E(F_{q^2})`.
  4. Paired admissible `(2,2)` conjugate-descent control (`admissible_conj22_fq_g2`) at matched `q in {31, 61, 101, 151}` checking whether `F_{q^2} -> F_q` `(2,2)` Weil descent achieves lower `FPM` than native `S_3` when the `S_3`-square condition holds `[pcc:unverified]`.

### 3.3 Stratum 3 — Cubic Extension `F_{q^3}` (`q in {11, 17, 23, 31}`): Non-Square `C_1` Complement vs Vélu-Routed Ciani `(2,2,2)`-Descent & Native `S_3`
- **Sub-panel 3A (Strict `4 not | #E(F_{q^3})`, `3 | t_E` Non-Square `C_1` Complement):** Ordinary `E/F_{q^3}` (`j not in F_q`) with non-square `C_1` and non-square `Delta_1` (`#E == 2 mod 4`, `3 | t_E`, prime subgroup order `n`). Confirm `0` Ciani `(2,2,2)` escapes under exhaustive `F_{q^3}` Vélu `ell in {2, 3, 5}` search (`Sp_6(F_2)` obstruction), and compare `kuhn_deg3_fq3_coset_g2` vs `native_s3_fq3_g1` vs `pollard_rho_fq3` (`2` A/A replicates).
- **Sub-panel 3B (`4 | #E(F_{q^3})` Non-Square-`C_1` / Non-Ciani Origin `E_0` Routed via `F_{q^3}` Vélu Isogeny to Ciani `(2,2,2)` Genus-3 Descent):** Origin `E_0/F_{q^3}` (`#E_0 = 4 * n`, `n` odd prime) failing direct Ciani `C_1`-square / full-2-torsion structure (constructed at Vélu step from a certified Ciani curve `E_Ciani`, so cold division-polynomial Vélu routing `psi : E_0 -> E_Ciani` unblocks `C_Ciani/F_q`). Compare `kuhn_deg3_fq3_coset_g2` vs `velu_routed_ciani_222_fq_g3` (charging 100% of Vélu search + map + Ciani `F_q` `FPM`) vs `native_s3_fq3_g1` vs `pollard_rho_fq3` (`2` A/A replicates).

## 4. Controls

1. **Planted positive control:** Planted scalar `[x_planted]G = Q_planted` (`x_planted = 42 mod (n - 1) + 1`) checked bit-for-bit across every solver engine (`kuhn_deg3`, `self_gluing_22`, `conj22`, `velu_routed_ciani_222`, `native_s3`, `pollard_rho`) with `100%` exact recovery `[x_rec]G == Q_planted` `[pcc:unverified]`.
2. **Negative curve-guard & torsion controls:** Programmatic rejection of `j = 0`, `j = 1728`, singular, and anomalous inputs; `0` rational-2-torsion Prym odd-order matches; `0` `(3,3)`-conjugate kernels at `q == 2 mod 3` (`3 | t_E`); `0` Ciani `(2,2,2)` escapes on `4 not | #E(F_{q^3})` `[pcc:unverified]`.
3. **A/A replicate control:** Two independent seeded target scalars (`rep = 0, 1`) per cell across all three strata; `100%` exact blind scalar agreement across all arms on every `(cell, rep)` instance `[pcc:unverified]`.

## 5. Pre-Registered Falsifier & Decision Rule

- **Falsifier (reopens `LEAD-TRF-trace-level-gluing-and-kuhn-covers`):** Either (i) prime-field `3 | t_E` `(3,3)`-gluing / Kuhn degree-3 coset-chain violates Clifford–Riemann–Roch residual conservation by producing sub-rho cold `FPM` strictly below Pollard `rho` on prime-order `E(F_p)`, OR (ii) over `F_{q^2}` or `F_{q^3}` on the non-square `C_1` complement, degree-3 Kuhn coset-chain / `(3,3)`-conjugate gluing beats **both** native `S_3` **and** Vélu-routed `(2,2)`/Ciani `(2,2,2)` descent in total cold base-field multiplications (`FPM`) `[pcc:unverified]`.
- **Closure for tested mechanism:** Falsifier does not fire (`100%` blind scalar recovery across all strata, prime-field `(3,3)`/Kuhn `FPM` strictly exceeds native `S_3` and Pollard `rho`, and over `F_{q^2}`/`F_{q^3}` degree-3 Kuhn coset-chain loses in cold `FPM` to native `S_3`, Pollard `rho`, and Vélu-routed `(2,2)`/Ciani `(2,2,2)` descent) `[pcc:unverified]`, and `lean/Level3KuhnGluing.lean` builds cleanly with `0 sorry` and standard axioms only.

## 6. Lean 4 Formalization Obligation (`lean/Level3KuhnGluing.lean`)

Core Lean 4 (`leanprover/lean4:v4.34.1`, zero Mathlib / external dependencies, `0 sorry`, standard axioms only):
1. **`GL_2(F_3)` Trace Anti-Isometry & Quadratic-Conjugate Theorems:** Exhaustive/constructive kernel proof over `GL_2(F_3)` that (`exists X in GL_2(F_3), det X == 2 /\ X M == -M X (mod 3)`) implies `tr(M) == 0 (mod 3)` (`3 | t_E`), AND that quadratic-conjugate `(3,3)`-gluing (`M = V^2` with `det V == -q mod 3`) satisfies `tr(M) == tr(V)^2 - q (mod 3)`, proving impossibility when `q == 2 (mod 3)` and `3 | t_E`.
2. **Chebyshev–Kuhn Degree-3 Algebraic Cover Identities:** Universal commutative-ring proof of both the classic Kuhn cover `C_c : Y^2 = (X^2 - 4)(X^3 - 3 X - c) -> E_1 : y^2 = (x^2 - 4)(x - c)` via `(x, y) = (X^3 - 3 X, Y (X^2 - 1))` and the general-`(a, b)` cover `C_{a,b}^{(3)} : V^2 = (U^2 + 12 a)(U^3 + 9 a U - 27 b) -> E_{a,b} : y^2 = x^3 + a x + b`.
3. **Clifford–Riemann–Roch Genus-`g` Degree-`d` Cover Residual-Degree Conservation Law:** Proof that pulling back a degree-`m >= 1` elliptic divisor along a degree-`d >= 2` branched cover `pi : C -> E` of genus `g >= 2` scales degree to `deg(pi^* D) = d * m` while non-special Riemann–Roch projective dimension is `d * m - g`, incurring a strictly positive Prym residual-degree tax `(d * m - (h0 - 1)) - 1 >= (d - 1) * m + g - 1 >= 2` (or `>= 1` excess over genus-1 `S_3` across all special and non-special non-`g^1_2` linear series).
