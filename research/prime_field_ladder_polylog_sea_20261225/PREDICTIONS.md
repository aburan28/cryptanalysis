# Preregistered Predictions (`PRIME-LADDER-POLYLOG-SEA-20261225`)

Frozen in Commit 1 prior to executing the final Rust harness, `benchrec` record, or Otto A/B verification. Every empirical threshold below is tagged `[pcc:unverified]` until verified by the harness.

## Panel 1: Radical Montgomery-Ladder Branch Ideals (`IDEA-111`)

- **P1.1 (Exact positive-control recovery):** `msolve 0.11.0` F4 achieves `100%` (`18/18`) unique root recovery (`degree of ideal == 1`, `[k_rec]P == Q`) on short scalars `b in {3, 4, 5}` and `100%` (`6/6`) unique root recovery on known-prefix controls (`b in {7, 8}` with `3` unknown bits) `[pcc:unverified]`.
- **P1.2 (Exponential F4 blowup above Pollard rho):** Across `b in {3, 4, 5, 6, 7, 8}`, the OLS log-log scaling exponent `c` of `log2(metric)` vs `b` for F4 `#rows reduced` (`c_rows > 1.0`), peak Macaulay matrix dimension (`c_dim > 0.8`), and peak matrix cells (`c_cells > 1.6`) all strictly exceed the `0.50` Pollard-rho birthday exponent, while matched cycle-free `W = 16` Pollard rho tracks `c_rho in [0.40, 0.60]` `[pcc:unverified]`.
- **P1.3 (Kill / falsification criterion for sub-rho claim):** A sub-rho radical-ladder speedup would require `c_rows < 0.50` AND `c_cells < 1.00` with `100%` exact recovery; observing `c_rows >= 0.90` and `c_cells >= 1.50` refutes `IDEA-111` as a sub-rho prime-field ECDLP mechanism `[pcc:unverified]`.

## Panel 2: Elliptic Bloch-Wigner / Steinberg `K_2(F_p(E))` Regulators (`IDEA-119`)

- **P2.1 (Exact algebraic conservation):** `100%` (`1,024/1,024`) of collinear/conic principal-divisor pairs satisfy exact Weil reciprocity `prod_{P in E} d_P(f, g) == 1 mod p`, and `100%` (`512/512`) of Cathelineau 4-term finite-field polylog tests equal `0 mod p` `[pcc:unverified]`.
- **P2.2 (`F_p^*` positive control):** Smooth-factor index calculus over `F_p^*` recovers `100%` (`60/60`) of discrete logarithms across `12..16b` primes, and the quadratic character `(h | p)` achieves `MI >= 0.95` bits (`|Z| > 20`) with `k mod 2` `[pcc:unverified]`.
- **P2.3 (Null leakage on prime-order `E(F_p)`):** Across `16,000` `(k, Q)` trajectory samples on `16` prime-order `E(F_p)` curves (`12..18b`), every Steinberg tame-symbol, cross-ratio, and finite-field dilogarithm `£_2` / 5-term Bloch regulator statistic exhibits `MI < 0.01` bits and permutation null `|Z| < 3.5` against `k mod 2`, `k mod 3`, `k mod 5`, and `k_msb` `[pcc:unverified]`.

## Panel 3: SEA `ell`-Torsion `GL_2(F_ell)` Division-Polynomial Splitting

- **P3.1 (Exact SEA classification & Vélu isogeny parity):** Across all `192` `(E, ell)` pairs (`48` prime-order curves x `ell in {3, 5, 7, 11}`), `100%` (`192/192`) of Cantor-Zassenhaus factorizations match the `t_E^2 - 4p mod ell` Elkies/Atkin quadratic-character criterion, and `100%` of constructed Vélu `ell`-isogenies preserve exact curve order `#E'(F_p) == #E(F_p)` and the group homomorphism law `[pcc:unverified]`.
- **P3.2 (Cofactor-`ell` positive control):** Across `12` cofactor-`ell` curves (`6,144` samples), the `ell`-isogeny liftability / kernel detector identifies `k mod ell == 0` with `100.0%` accuracy (`MI = H_2(1/ell)` bits, `|Z| > 20`) `[pcc:unverified]`.
- **P3.3 (Null leakage on prime-order `E(F_p)`):** Across `24,576` `(k, Q)` samples on `48` prime-order curves (`gcd(ell, N) = 1`), `1[Q in im(hat_phi_ell)] == 1` identically (`MI = 0.000000`), and all `f_ell(x(Q))`, `psi_ell(x(Q))`, `Res(x - x(Q), f_ell(x))`, and `phi_ell(Q).x` residue/Legendre statistics exhibit `MI < 0.01` bits and Bonferroni-safe permutation null `|Z| < 4.0` against `k mod ell` and `k mod 2` `[pcc:unverified]`.

## Panel 4: Core Lean 4 Formalization

- **P4.1 (Formal proof completeness):** `lean/LadderPolylogSeaAudit.lean` compiles cleanly under `leanprover/lean4:v4.34.1` with zero dependencies, `0 sorry`, standard axioms only, and at least `32` proved theorems covering Montgomery ladder branch ideals, Steinberg/Weil reciprocity, and coprime-order SEA orthogonality `[pcc:unverified]`.
