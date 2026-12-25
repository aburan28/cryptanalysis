# Pre-Registered Predictions (`EXT-LEVEL3-GLUING-KUHN-DESCENT-20261223`)

Frozen in Commit 1 prior to executing any benchmark runs. Zero post-hoc edits permitted.

## P1 — Exact General Degree-2 Jacobian Norm `phi_*`, `[3]P` Round-Trip, & `#Jac = #E * #E'_pry` Certificates (`LEAD-TRF-cover-catalog-jacobian-transfer`)
- **P1a (`phi_*` & `phi_{pry,*}` Group Homomorphism):** Across all `3,840` random degree-2 Mumford divisor pairs `(D_1, D_2)` spanning `F_p`, `F_{q^2}`, and `F_{q^3}` (with `> 35%` irreducible quadratic `u(U)` over `K`), `phi_*(D_1 + D_2) == phi_*(D_1) +_E phi_*(D_2)` and `phi_{pry,*}(D_1 + D_2) == phi_{pry,*}(D_1) +_{E'_{pry}} phi_{pry,*}(D_2)` hold on **`3,840 / 3,840` (`100.0%`)** pairs (`0` mismatches).
- **P1b (`[3]P` Round-Trip & Kani–Rosen `(3,3)` Orthogonality):** Across all `2,400` tested points `P in E(K)` (`800` per `m in {1, 2, 3}`), `phi_*(phi^*(P)) == [3]P` holds at **`100.0%`**, `[3^{-1} mod r] phi_*(phi^*(G_k)) == G_k` recovers `100.0%` of prime-`r` subgroup elements (`ker(phi^*|_{<G>}) = {O_E}`), and `phi_{pry,*}(phi^*(P)) == O_{E'_{pry}}` plus `phi_*(phi_{pry}^*(S)) == O_E` hold with **`0` cross-factor leakage**.
- **P1c (Jacobian Order Factorization):** Exact Weil–Newton–Girard `L`-polynomial evaluation on calibration cells (`F_{1009}`, `F_{43^2}`, `F_{17^3}`) satisfies `#Jac(C_b^{(3)})(K) == #E_b(K) * #E'_{pry,b}(K)` identically, and across all `48 / 48` stratified curves `|K| + 1 - #C(K) == t(E) + t(E'_{pry})`, `[#E * #E'_{pry}] D == 0`, and `[r] phi^*(G) == 0 != phi^*(G)`.

## P2 — 3-Stratum `3 | t_E` Census & Universal `C_b^{(3)}` Coverage of the Non-Square `C_1` Ciani Complement (`LEAD-TRF-trace-level-gluing-and-kuhn-covers`)
- **P2a (Complement Density & Universal `C_b^{(3)}` Applicability):** Across the `4,096` ordinary `j != 0, 1728` curves scanned over `F_p` (`14..20b`), `F_{q^2}` (`q = 43..307`), and `F_{q^3}` (`q = 17..79`), `> 75%` of ordinary curves land in `S1 U S2` (failing the direct 2-torsion `C_1`-square Ciani/`(2,2)` test: `~1/3` in `S1` with `3 | t_E` and `~2/3` in `S2` with `3 \nmid t_E`), while universal Chebyshev–Kuhn `C_{a,b}^{(3)}` achieves **`100.0%` (`4,096 / 4,096`) smooth genus-2 applicability** without any `F_{q^m}` Vélu walk.
- **P2b (`GL_2(F_3)` Trace & Extension Laws):** `18 / 18` trace-zero and `0 / 30` trace-nonzero matrices in `GL_2(F_3)` admit `det = -1` Frobenius reversals; `q == 2 mod 3` quadratic-conjugate `(3,3)`-gluing admits `0` roots under `3 | t_E` vs `12` roots for `q == 1 mod 3`.

## P3 — Prime-Field `F_p` (`m = 1`, `14..20` Bits) Clifford–Riemann–Roch `\widetilde{O}(p)` Conservation
- **P3a:** Every executed blind solve on `F_p` (`S1, S2, S3`, `Stream A + A'`) recovers `[k]P == Q` at **`100.0%`** with `2 |B U L| / sqrt(r) < 0.45` on `kuhn3_coset_2lp_2core` (`0` extra Prym unknowns).
- **P3b:** Because `deg_residual = 2` on `C_b^{(3)} / F_p`, empirical `p_smooth` decays as `\Theta(|B U L|^2 / p^2) = \Theta(1 / p)` across `14..20` bits; at `18` bits (`p = 262,111`), `kuhn3_coset_2lp_2core` requires **`> 50x` more cold `ops30`** than both `W = 16` `cyclefree_pollard_rho` and `m = 5` `(3+2)` MITM (`native_mitm_ic`), with empirical log-log `ops30` slope `> 0.75` (strictly `>= 0.50`, confirming Clifford–Riemann–Roch conservation).

## P4 — Extension-Field `F_{q^2}` (`q = 43..307`) and `F_{q^3}` (`q = 17..79`) Base-Field `U in F_q` Scaling vs Weil Descent & Rho
- **P4a (`100%` Blind Recovery & Strict Pure-IC Ratio):** `100.0%` of executed ECDLP solves across `F_{q^2}` and `F_{q^3}` (`Stream A + A'`) satisfy `[k]P == Q` and `2 |B U L| / sqrt(r) < 0.45` (`|B U L| / sqrt(r) < 0.45` on `S3` glued arms).
- **P4b (No Subfield Descent on `C_b^{(3)} / F_{q^m}` vs True Weil Descent):** Because `b not in F_q` keeps `C_b^{(3)}` of genus `2` over `F_{q^m}` rather than descending to a curve over `F_q`, decomposing `phi^*([a]P + [b]Q)` over `U in F_q` requires `(u_1, u_0) in F_q^2` inside `F_{q^m}^2` (`p_smooth = \Theta(|B U L|^2 / q^{2m})`), so `kuhn3_coset_2lp_2core` requires **`> 20x` more cold `ops30`** than `native_mitm_ic` (`S_3` MITM) and `cyclefree_pollard_rho` across `F_{q^2}` (`q >= 103`) and `F_{q^3}` (`q >= 23`).
- **P4c (Stratum `S3` True Weil Descent Crossover vs `S_3`):** On Stratum `S3`, true `F_{q^2} -> F_q` conjugate `(2,2)` `GhmDivisor` Weil descent (`q >= 151`) and `F_{q^3} -> F_q` Ciani `(2,2,2)` plane-quartic Weil descent (`q >= 43`) beat `kuhn3_coset_2lp_2core` by **`> 25x` in cold `ops30`** (`transfers_to_prime_field_fp: false`).

## P5 — Formal Verification & Determinism Gates
- **P5a:** `lean/Level3GluingKuhnDescent.lean` compiles under `leanprover/lean4:v4.34.1` with `0 sorry`, standard axioms only, and **`>= 22` proved theorems** (`28` targeted).
- **P5b:** Zero-dependency `#![forbid(unsafe_code)]` Rust passes `cargo test --release` and `cargo clippy --all-targets -- -D warnings` with `0` warnings, and `otto audit --reverify` exits `0` with `0` replay mismatches.
