# Preregistered Predictions: `PRIME-HASH-TO-CURVE-SWU-OBLIVIOUS-SAMPLING-DLOG-RIGIDITY-20261225`

Frozen in Commit 1 prior to running any code or generating empirical outputs. All quantitative expectations carry `[pcc:unverified]`.

## Panel 1 — Positive Control A: RFC-9380 Simplified-SWU & Exact `O(log p)` `SWU^{-1}`

- **P1.1 (Exact on-curve soundness & `O(log p)` cost):** Across all `24` prime-order curves (`12..20b`, `a != 0, b != 0`) and `24,000` inputs (`1,000` per curve), `24,000/24,000` (`100.0%`) `SWU(u)` outputs satisfy `y^2 == x^3 + a*x + b mod p`, with field-operation count scaling `O(log p)` (`OLS` slope of `ln(ops)` vs `ln(N)` strictly `< 0.20 << 0.50`) [pcc:unverified].
- **P1.2 (Exact `SWU^{-1}` round-trip soundness & `<= 4` fiber cap):** Across all `24,000` inputs, `u in SWU^{-1}(SWU(u))` holds `24,000/24,000` (`100.0%`), every recovered `u_rec in SWU^{-1}(SWU(u))` satisfies `SWU(u_rec) == SWU(u)` (`100.0%`), `max |#SWU^{-1}(P)| <= 4` (`0` fibers `> 4`), and `SWU^{-1}` field-operation OLS slope is `< 0.20 << 0.50` [pcc:unverified].

## Panel 2 — Positive Control B: Trapdoor `H_trap(u) = [c*u + d]G` & Pedersen Collapse

- **P2.1 (`O(1)` trapdoor discrete-log recovery):** On all `24/24` (`100.0%`) curves (`12..20b`), `H_trap(u) = [(c*u + d) mod N]G` yields exact verified `[k_rec]G == H_trap(u)` in `O(1)` scalar ops (`OLS <= 0.05 << 0.50`) [pcc:unverified].
- **P2.2 (`100%` Pedersen commitment equivocation & extraction):** Across `240/240` (`100.0%`, `10` per curve) Pedersen trials, knowing `t = dlog_G(H_trap(u_0))` forges an exact second opening `(m_2, r_2) != (m_1, r_1)` with `[m_1]G + [r_1]H == [m_2]G + [r_2]H`, and the reverse extractor recovers `t_rec == t` (`240/240`, `100.0%`) [pcc:unverified].

## Panel 3A — Cold `E(F_p)` `SWU^{-1}` Preimage-vs-Scalar Independence Wall

- **P3A.1 (Zero discrete-log leakage from `SWU^{-1}` invariants):** Across `28` cold prime-order curves (`12..18b`) and `28,000` cold targets `Q = [k]G` (`1,000` per curve), `0/28` curves breach the preregistered Bonferroni leakage gate (`|Z| > 4.2`) across all `6` `SWU^{-1}` algebraic invariants (`|#SWU^{-1}(Q)| > 0`, `|#SWU^{-1}(Q)|`, minimal shift `c`, `u_min mod 2`, `(u_min / p)`, `(u_min(Q+G) - u_min(Q)) mod p`): pooled mean `AUC in [0.49, 0.51]`, pooled mean bias-corrected `MI_bc <= 0.005` bits, mean Pearson `|r| <= 0.03`, and `max |Z| < 3.8` [pcc:unverified].

## Panel 3B — Brier–Coron Coverage, Non-Homomorphism, & Cold Relation-Finding Wall

- **P3B.1 (Exhaustive fiber census & Brier–Coron two-call uniformity):** Across `16` small prime-order curves (`p in [151, 509]`), exhaustive enumeration of `SWU(F_p)` yields `0` fibers `> 4`, `100.0%` match with exact `SWU^{-1}` cardinalities, mean image coverage `|SWU(F_p)| / N in [0.34, 0.44]` (centered near `3/8 = 0.375`), `100.0%` coverage under two-call `SWU(u_1) + SWU(u_2)` with small total variation distance (`mean TVD < 0.06`), sampled two-call `chi^2 / (N - 1)` centered near `1.0` (`[0.80, 1.25]`), and homomorphic collision rate `~ 1/N` (`< 0.02`) [pcc:unverified].
- **P3B.2 (Cold relation-finding & Pedersen binding wall):** On all `28` cold curves (`12..18b`), `0/28` curves admit a `dlog_G(SWU(u_0))` recovery or a cold Pedersen equivocation on `C = [m]G + [r]SWU(u_0)` from algebraic `SWU^{-1}` / difference probes [pcc:unverified].

## Panel 4 — E2E Head-to-Head Benchmarks

- **P4.1 (`W = 16` negation Pollard rho vs trapdoor & `SWU^{-1}` probes):** `W = 16` negation Pollard rho solves `112/112` (`100.0%`) cold `SWU` targets (`4` per curve across `28` curves `12..18b`) with verified `[k_rec]G == Q`, `O(1)` walk memory (`W = 16` points), and `OLS` ops scaling slope in `[0.44, 0.56]` (theoretical `0.50`), whereas trapdoor `H_trap` solves `24/24` controls but `0/28` cold `SWU` targets and `SWU^{-1}` inversion probes solve `0/28` cold `SWU` targets [pcc:unverified].

## Panel 5 — Core Lean 4 Formalization

- **P5.1 (Zero-dep Lean 4 formalization):** `lean/SwuHashToCurveObliviousDlogWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 140` public constructive theorems, `0 sorry`, no custom `axiom`, no `native_decide`, and standard axioms `[propext, Quot.sound]` only [pcc:unverified].
