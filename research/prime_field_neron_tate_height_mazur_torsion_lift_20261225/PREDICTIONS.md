# Pre-Registered Predictions (`PRIME-NERON-TATE-HEIGHT-MAZUR-TORSION-LIFT-20261225`)

All thresholds and expected ranges below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Control 1A — Lutz–Nagell Torsion Integrality & Zero Canonical Height):** Across all `6` explicit integer short-Weierstrass torsion curves (`m in {3, 4, 5, 6, 7, 8}`, `27` non-identity torsion multiples), `[m]T == O` holds on `6/6` (`100.0%`), `x([k]T), y([k]T) in Z` and `(y == 0 || y^2 | (4A^3 + 27B^2))` hold on `27/27` (`100.0%`), naive height remains bounded `O(1)`, and canonical height satisfies `hat{h}(T) == 0.0000` (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any failed `[m]T == O`, any non-integral torsion coordinate, or any Lutz–Nagell divisibility failure `[pcc:unverified]`.

- **P2 (Control 1B — Cremona Quadratic Height Scaling & `O(1)` Height-Ratio Recovery):** Across all `5` Cremona rank-`1`/`2` curves (`37a1, 43a1, 53a1, 61a1, 389a1`) for `k = 1..12` (`60` targets), `h(x([k]P))` vs `k^2` achieves `R^2 >= 0.995` on `5/5` curves, `h(x([k]P)) / k^2` converges to `2 * hat{h}(P)`, Tate doubling bit-lengths reach `>= 600` bits (`> 4,000` bits on `389a1`), and `k_est = round(sqrt(hat{h}(Q) / hat{h}(P)))` recovers exact `k` with `[k_est]P == Q` on `60/60` (`100.0%`) targets `[pcc:unverified]`.
  - *Instrument failure threshold:* Any curve with `R^2 < 0.995` or `< 60/60` exact recovery `[pcc:unverified]`.

- **P3 (Panel 2A — Naive Lift Quadratic Bit-Length Explosion `Theta(k^2 log_2 p)`):** Across all `16` cold prime-order `E(F_p)` curves (`12..24b`, all `N > 16`), exact `BigRat` `[k]G_tilde` (`k = 1..8`, `128` multiples) verifies `128/128` (`100.0%`) `mod p` reduction to `[k]G`, achieves `R^2 >= 0.99` for `h_2(x([k]G_tilde))` vs `k^2` on `16/16` curves, has canonical bit-height `hat{h}_2(G_tilde) / log_2 p >= 0.40` (strict `Omega(log p)`), reaches `> 1,500` bits by `k = 8` at `24b`, and extrapolates to `> 10^{10}` bits at `k = 2^{16}` `[pcc:unverified]`.
  - *Falsification / positive lead:* If any cold prime-order `N > 16` curve admitted a minimal-representative lift with `hat{h}_2(G_tilde) < 0.05 * log_2 p` or sub-quadratic bit growth `R^2 < 0.90` `[pcc:unverified]`.

- **P4 (Panel 2B — `LLL`-Minimized `Xedni` Lift Still Suffers Quadratic `k^2 * Omega(log p)` Blowup):** Across all `16` cold prime-order `E(F_p)` curves (`12..24b`), the `3D` integer-kernel `LLL` Silverman–Tate cubic lift verifies `64/64` (`100.0%`) exact `E_tilde(Q)` membership and `112/112` (`96` `[k]P_1` + `16` `P_1 + P_2`) exact `mod p` group-homomorphism reductions; despite substantial `LLL` basis norm reduction, `h_2(x([k]P_1))` (`k = 1..6`) achieves `R^2 >= 0.985` vs `k^2` on `16/16` curves, `h_2(x([6]P_1))` exceeds `4,000` bits at `24b`, and `h_2(x([6]P_1)) / (36 * log_2 p) >= 2.0` across all `16` curves `[pcc:unverified]`.
  - *Falsification / positive lead:* If `LLL` minimization collapsed `hat{h}_2(P_1)` to `O(1)` independent of `log_2 p` or broke quadratic `k^2` bit growth `[pcc:unverified]`.

- **P5 (Panel 3 — Silverman–Suzuki `0/48` Relation Yield vs `8/8` Positive Control & `64/64` Cold Pollard Rho):**
  - Positive control (`8` planted dependent `4`-tuples on `37a1` & `389a1`): `8/8` (`100.0%`) pass all `6` good auxiliary primes and exact `BigRat` `[0]` verification `[pcc:unverified]`.
  - Cold `LLL`-minimized `Xedni` lifts (`48` lifts across `12..20b`, `57,600` relation tests `|c_i| <= 3`): `0/48` (`0.0%`) produce a genuine `E_tilde(Q)` relation, with multi-prime survivor counts decaying exponentially across `q_1..q_6` to `0` `[pcc:unverified]`.
  - Cold `W = 16` Pollard rho (`16` curves `12..22b`, `64` targets): `64/64` (`100.0%`) verified `[k_rec]G == Q`, OLS `ops30` slope in `[0.45, 0.56]` (consistent with `alpha_rho = 0.50`), and `O(1)` peak memory `< 2 KiB` `[pcc:unverified]`.
  - *Falsification / positive lead:* If `>= 2/48` cold `LLL`-minimized `Xedni` lifts produced genuine nontrivial `E_tilde(Q)` linear dependences `|c_i| <= 3` `[pcc:unverified]`.

- **P6 (Zero-Dependency Core Lean 4 Formalization):** `lean/NeronTateHeightMazurTorsionLift.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 65` constructive theorems, `0 sorry`, and standard axioms only (`propext`, `Quot.sound` at most; no custom axioms, no `native_decide`) `[pcc:unverified]`.
