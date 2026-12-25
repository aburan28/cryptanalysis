# Protocol: Prime-Field `E(F_p)` Radical Montgomery-Ladder Branch Ideals, Elliptic Bloch-Steinberg Polylog Regulators, and SEA `ell`-Torsion Splitting (`PRIME-LADDER-POLYLOG-SEA-20261225`)

- **Study ID:** `PRIME-LADDER-POLYLOG-SEA-20261225`
- **Spec ID:** `EXP-PLPS-001`
- **Branch:** `research/prime-ladder-polylog-sea-20261225`
- **Frozen seed manifest:** `SEEDS.json` (frozen in Commit 1; never modified after Commit 1)
- **Claim ceiling:** Public synthetic toy prime-field curves (`12..20` bits) and Lean 4 algebraic proofs; no asymptotic claim on cryptographic-size curves beyond proved algebraic identities `[pcc:unverified]`.

## 1. Research Questions

We audit three untouched algebraic-geometric / radical-ideal / Galois-representation mechanisms on prime-field elliptic curves `E(F_p)` against matched cycle-free Pollard rho and calibrated positive controls:

1. **Q1 (Panel 1 — `IDEA-111`, Radical Montgomery-Ladder Branch Ideals):**
   Does encoding `b`-bit scalar multiplication `[2^b + delta]P = Q` (`delta in [0, 2^b - 1]`) via the exact `x`-only Montgomery differential-addition ladder with Boolean branch ideals (`c_j^2 - c_j = 0`) and solving with `msolve 0.11.0` F4 over `F_p` achieve a scaling exponent below the matched `W = 16` cycle-free Pollard rho exponent `2^{0.5 b}`, or does F4 suffer exponential Macaulay-matrix blowup `>= 2^{c b}` (`c > 0.5`)?
2. **Q2 (Panel 2 — `IDEA-119`, Elliptic Bloch-Wigner / Steinberg `K_2(F_p(E))` Regulators):**
   Do exact principal-divisor Weil-reciprocity tame symbols `d_P(f, g)`, 4-point cross-ratios `r(P, [2]P, [3]P, Q)`, or finite-field Bloch dilogarithm / 5-term sums `£_2(r)` on scalar trajectories `P, [2]P, ..., Q = [k]P` leak nonzero mutual information (`MI` / permutation null `|Z|`) about `k mod N` or `k mod ell` on prime-order `E(F_p)`, contrasted with `F_p^*` multiplicative discrete log where smooth-factor tame symbols recover `k` `100%`?
3. **Q3 (Panel 3 — SEA `ell`-Torsion `GL_2(F_ell)` Division-Polynomial Splitting):**
   Across `48` synthetic prime-order `E(F_p)` curves (`14..20b`) and `ell in {3, 5, 7, 11}`, do exact Elkies kernel polynomials `f_ell(x) | psi_ell(x)`, Frobenius eigenvalues `lambda_ell in F_ell^*`, Vélu isogenies `phi_ell : E -> E'`, or residue statistics (`f_ell(x(Q))`, `psi_ell(x(Q))` Legendre symbol, `Res(x - x(Q), f_ell(x))`, `1[Q in im(hat_phi_ell)]`) carry nonzero mutual information about `k mod ell` or `k mod 2`, contrasted against cofactor-`ell` curves (`ell | #E(F_p)`) where the detector must achieve `100%` `k mod ell == 0` recovery?
4. **Q4 (Panel 4 — Core Lean 4 Formalization):**
   Can we formally establish `32+` zero-sorry theorems in zero-dependency core Lean 4 (`v4.34.1`, standard axioms only) capturing the Montgomery ladder Boolean branch-ideal invariants and `2^b` cardinality, Steinberg tame-symbol antisymmetry/bilinearity and Weil-reciprocity conservation, and coprime-order orthogonality (`gcd(ell, N) = 1 => ker(phi_ell) cap E[N] = {O}` and `[ell]` bijective on `E[N]`) `[pcc:unverified]`?

## 2. Experimental Design

### Panel 1: Radical Montgomery-Ladder Branch Ideals (`msolve 0.11.0` F4)
- **Curves:** `3` deterministic Montgomery curves `y^2 = x^3 + A x^2 + x` over prime fields `F_p` of sizes `12`, `14`, and `16` bits (`SEEDS.json: panel1_ladder.curve_gen_seeds`), each selected with exact group order `#E(F_p) = 4 * N` (`N` prime, `N > 2^{10}`) and base point `P` of exact prime order `N`.
- **Scalar window:** For each `b in {3, 4, 5, 6, 7, 8}`, sample `2` deterministic `b`-bit offsets `delta in [0, 2^b - 1]` per curve (`6` instances per `b`, `36` total) and set `k = 2^b + delta`, `Q = [k]P`. Starting from `(R_0^{(0)}, R_1^{(0)}) = (P, [2]P)`, every intermediate ladder state `(u_j, v_j)` for `j = 1..b-1` is finite, nonzero, and satisfies `u_j != v_j`, with zero negation collisions since `2^{b+2} < N`.
- **Radical ideal encoding:** Variables `(u_1, v_1, ..., u_{b-1}, v_{b-1}, c_1, ..., c_b)` over `F_p`:
  - Boolean branch equations: `c_j^2 - c_j = 0` (`j = 1..b`).
  - Step `j = 1..b-1`:
    - `(1 - c_j) [4 u_{j-1}(u_{j-1}^2 + A u_{j-1} + 1) u_j - (u_{j-1}^2 - 1)^2] + c_j [4 v_{j-1}(v_{j-1}^2 + A v_{j-1} + 1) v_j - (v_{j-1}^2 - 1)^2] = 0`
    - `x_P (u_{j-1} - v_{j-1})^2 ((1 - c_j) v_j + c_j u_j) - (u_{j-1} v_{j-1} - 1)^2 = 0`
  - Final step `j = b` with `u_b = x(Q)`:
    - `(1 - c_b) [4 u_{b-1}(u_{b-1}^2 + A u_{b-1} + 1) x_Q - (u_{b-1}^2 - 1)^2] + c_b [x_P (u_{b-1} - v_{b-1})^2 x_Q - (u_{b-1} v_{b-1} - 1)^2] = 0`
- **Solver & Metrics:** Run `msolve -v 2 -t 1` with `15 s` per-instance timeout. Parse exact `d_F4` (max F4 round degree), `#rows reduced`, peak Macaulay matrix dimensions (`max_rows x max_cols`, `max_cells`), `degree of ideal`, wall time, and exact recovered bits `(c_1, ..., c_b)` checked against `[k_rec]P == Q` `[pcc:unverified]`.
- **Positive Controls:**
  1. Short-scalar exact recovery (`b in {3, 4, 5}`): `100%` (`18/18`) unique root recovery.
  2. Known-prefix control (`b in {7, 8}` with top `b - 3` bits fixed, `3` free bits): `100%` (`6/6`) unique root recovery with peak matrix collapsing to the `b = 3` regime.
- **Matched Baseline:** Cycle-free `W = 16` Pollard rho (Floyd / kangaroo window walk on `[0, 2^b - 1]` with `Q' = Q - [2^b]P`), `24` seeds per `b`, counting exact group additions (`GAE`). Compute OLS log-log scaling slope of `log2(metric)` vs `b` for both F4 (`#rows reduced`, `max_cells`, `max_dim`) and matched Pollard rho.

### Panel 2: Elliptic Bloch-Wigner / Steinberg `K_2(F_p(E))` Regulator Audit
- **Curves:** `16` synthetic prime-order short Weierstrass curves `E: y^2 = x^3 + a x + b` (`4` curves each at `12, 14, 16, 18` bits, `SEEDS.json: panel2_polylog`).
- **Exact algebraic identities:**
  - `64` principal-divisor pairs per curve (`1,024` total across line-line, line-conic, conic-conic with disjoint affine supports): assert exact Weil reciprocity `prod_{P in E} d_P(f, g) == 1` in `F_p^*`.
  - `32` triples per curve (`512` total): assert exact Cathelineau 4-term finite-field polylogarithm identity `£_1(x) - £_1(y) + x £_1(y/x) + (1 - x) £_1((1 - y)/(1 - x)) == 0 mod p`.
- **Leakage audit:** Across `16,000` `(k, Q)` trajectory samples (`1,000` per curve), compute:
  - Steinberg tame-symbol pairing `d_O` / finite-support product for `(line(P, Q), conic(P, [2]P, Q))` (Legendre symbol & `mod 8` residue),
  - Cross-ratio `r(P, [2]P, [3]P, Q)` (Legendre symbol & `mod 8` residue),
  - Exact finite-field dilogarithm `£_2(r) = sum_{n=1}^{p-1} r^n / n^2 mod p` and 5-term Bloch cross-ratio sum `B_5(r, r')` on all `8,000` samples from `12b` and `14b` curves.
  - Measure empirical `MI` (bits) and permutation null `|Z|` (`200` deterministic label permutations) against `k mod 2`, `k mod 3`, `k mod 5`, and `k_msb`.
- **Positive Control (`F_p^*`):** On `3` primes (`12b, 14b, 16b`), run exact smooth-factor index calculus over `F_p^*` (`20` random targets each = `60` solves) verifying `100%` (`60/60`) exact discrete-log recovery and `1.000`-bit Legendre-character `MI` with `k mod 2`.

### Panel 3: SEA `ell`-Torsion Division-Polynomial Splitting (`ell in {3, 5, 7, 11}`)
- **Curves:** `48` synthetic prime-order `E(F_p)` curves (`12` each at `14, 16, 18, 20` bits; `j != 0, 1728`, `N != p`, `gcd(N, 3*5*7*11) = 1`), giving `192` `(E, ell)` pairs.
- **Exact SEA pipeline:** Construct exact `psi_ell(x) in F_p[x]` (`deg = 4, 12, 24, 60`), run exact Cantor-Zassenhaus DDF + EDF factorization over `F_p[x]`, classify Elkies (`t_E^2 - 4p` QR or `0 mod ell`) vs Atkin (QNR mod `ell`), verify `100%` agreement between discriminant criterion and existence of `F_p`-rational degree-`(ell-1)/2` kernel polynomial `f_ell(x) | psi_ell(x)`, extract exact Frobenius eigenvalues `lambda_ell in F_ell^*`, construct exact Vélu `ell`-isogeny `phi_ell : E -> E'` and verify `#E'(F_p) == #E(F_p)` and homomorphism consistency `phi_ell(P + Q) == phi_ell(P) + phi_ell(Q)`.
- **Side-channel audit:** Across `24,576` `(k, Q)` samples (`512` per curve), evaluate on all Elkies pairs:
  - `f_ell(x(Q))` Legendre symbol & `mod 8` residue (`Res(x - x(Q), f_ell(x)) = (-1)^d f_ell(x(Q))`),
  - `psi_ell(x(Q))` Legendre symbol,
  - `phi_ell(Q).x` Legendre symbol,
  - `ell`-isogeny liftability indicator `1[Q in im(hat_phi_ell)]`.
  - Compute `MI` and permutation null `|Z|` (`200` permutations) against `k mod ell` and `k mod 2`.
- **Positive Control (cofactor-`ell` curves):** `12` curves (`3` per `ell in {3, 5, 7, 11}`) with `ell | #E(F_p)`, `512` samples per curve (`6,144` total). Verify `1[Q in im(hat_phi_ell)]` and `[N]Q` kernel membership detect `k mod ell == 0` with `100%` accuracy (`|Z| >> 20`).

### Panel 4: Core Lean 4 Formalization
- Zero-dependency Lean 4 (`leanprover/lean4:v4.34.1`) module `lean/LadderPolylogSeaAudit.lean`, `lake build` clean, `0 sorry`, audited with `#print axioms` showing standard axioms only, proving `>= 32` theorems covering Panels 1-3.

## 3. Invalidation & Censoring Rules

- Any failure of a positive control (`< 100%` short-scalar / known-prefix F4 recovery, `< 100%` Weil reciprocity or Cathelineau identity, `< 100%` `F_p^*` index-calculus recovery, `< 100%` Elkies/Atkin classification parity or Vélu `#E' == #E`, or `< 100%` cofactor-`ell` detection) invalidates the corresponding panel and halts claims.
- Any `msolve` timeout (`> 15 s`) is recorded explicitly as `censored` and never counted as a completed solve.
- All runs execute deterministically from frozen `SEEDS.json` via the zero-dependency `#![forbid(unsafe_code)]` Rust harness under `native/`.
