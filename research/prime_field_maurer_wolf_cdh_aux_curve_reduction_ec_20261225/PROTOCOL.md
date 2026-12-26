# Protocol: Wave 108A — Prime-Field `E(F_p)` Maurer–Wolf `CDH <=> SQDH <=> ECDLP` Auxiliary-Curve Reduction vs Cold Oracle-Circularity Wall (`PRIME-MAURER-WOLF-CDH-TO-ECDLP-AUXILIARY-CURVE-REDUCTION-EC-WALL-20261225`)

- **Study ID:** `PRIME-MAURER-WOLF-CDH-TO-ECDLP-AUXILIARY-CURVE-REDUCTION-EC-WALL-20261225`
- **Experiment ID:** `EXP-PMWF-001`
- **Date Frozen:** `2026-12-26`
- **Seed Manifest:** `research/prime_field_maurer_wolf_cdh_aux_curve_reduction_ec_20261225/SEEDS.json` (immutable after Commit 1)

## 1. Scientific Objective

Maurer and Wolf proved that over any cyclic group `G` of prime order `N`, access to a Computational Diffie–Hellman (`CDH`) or Squaring Diffie–Hellman (`SQDH`) oracle reduces the Discrete Logarithm Problem (`ECDLP`) to `O(poly(log N))` oracle queries whenever a `B`-smooth auxiliary elliptic curve `E_aux(F_N)` exists over the scalar field `F_N` (or directly in `F_N^*` when `N - 1` is `B`-smooth). This study tests **both** halves of the Maurer–Wolf theorem on prime-order `E(F_p)` and isolates the exact boundary between oracle-aided polytime reduction and cold coordinate-only `Theta(sqrt(N))` hardness [pcc:unverified]:

1. When a black-box `CDH` / `SQDH` oracle IS available, live implicit-exponent arithmetic and implicit Pohlig–Hellman on a cyclic `37`-smooth auxiliary curve `E_aux(F_N)` smash Pollard rho with polylog query scaling (`OLS << 0.50`) [pcc:unverified].
2. When NO `CDH` / `SQDH` oracle exists (cold coordinate-only prime-order `E(F_p)`), cyclic `37`-smooth auxiliary curves `E_aux(F_N)` STILL exist in abundance (`28/28` = `100.0%` found in milliseconds), proving the barrier is **NOT** finding `E_aux(F_N)`, but an immovable **`CDH`/`SQDH` Oracle-Circularity Wall**: evaluating even a single implicit auxiliary-curve operation or the very first quadratic-residuosity lift bit `((k^3 + A*k + B) / N)` on cold `E(F_p)` is computationally equivalent to breaking `ECDLP` itself, and plugging the visible coordinate `x(Q) mod N` into `E_aux(F_N)` destroys all correlation with `k` [pcc:unverified].

The experiment is structured into **five preregistered panels**:

1. **Panel 1 (Positive Control A — Live Maurer–Wolf `CDH`-Oracle `->` `ECDLP` Reduction via Smooth Auxiliary Elliptic Curve `E_aux(F_N)`):**
   - Across `24` prime-order target curves `E(F_p)` (`12..20b`, prime order `N`, non-anomalous `#E != p`, non-smooth `N - 1` so `E_aux(F_N)` is genuinely required):
     - Construct an explicit cyclic `B`-smooth (`q_max <= 37`) auxiliary elliptic curve `E_aux(F_N): Y^2 = X^3 + A*X + B` over the scalar field `F_N` with certified exact group order `M = #E_aux(F_N)` and generator `P_aux` (`ord(P_aux) == M`, `2*M > N + 1 + 2*sqrt(N)`).
     - Implement **implicit-exponent `F_N` arithmetic** representing an unknown scalar `s in F_N` solely as `[s]G in E(F_p)`: addition/subtraction/constant-scaling via free `E(F_p)` arithmetic, multiplication/squaring via black-box `CDH` oracle, Fermat inversion `[a^{N-2}]G`, implicit Euler QR criterion `[rhs^{(N-1)/2}]G == G`, and exact implicit square root (direct `[rhs^{(N+1)/4}]G` when `N == 3 mod 4`, implicit Tonelli–Shanks when `N == 1 mod 4`), plus implicit Jacobian-coordinate `E_aux(F_N)` group arithmetic.
     - Lift unknown target `Q = [k]G` (with ZERO access to `k` inside the solver!) via `k -> k + c` to an implicit point on `E_aux(F_N)`, run **implicit Pohlig–Hellman** on `E_aux(F_N)` to recover `u mod M`, compute `[u]P_aux` explicitly on `E_aux(F_N)`, and extract exact `k_rec = (x([u]P_aux) - c) mod N`.
     - Verify `24/24` (`100.0%`) exact `[k_rec]G == Q` solves using ONLY black-box `CDH` oracle queries, with strictly sub-rho query scaling (`OLS << 0.50`) [pcc:unverified].
2. **Panel 2 (Positive Control B — Exact `CDH <=> SQDH` Equivalence & Smooth `N - 1` Multiplicative Maurer Reduction):**
   - **Panel 2A (`CDH <=> SQDH` Polarization):** Across `24` prime-order curves (`100` random scalar pairs per curve = `2,400` pairs), verify `2,400/2,400` (`100.0%`) exact `[a*b]G == [2^{-1} mod N]([(a+b)^2]G - [a^2]G - [b^2]G)` (`3` `SQDH` calls -> `1` `CDH` call) and `2,400/2,400` (`100.0%`) reverse `CDH(A, A) == SQDH(A)` (`1` `CDH` call -> `1` `SQDH` call) [pcc:unverified].
   - **Panel 2B (Smooth `N - 1` Direct Multiplicative `F_N^*` Maurer Reduction):** Across `16` prime-order curves (`12..20b`) where `N - 1` is `37`-smooth (`q_max <= 37`), run implicit Pohlig–Hellman directly in `F_N^*` using ONLY black-box `CDH` oracle calls and verify `16/16` (`100.0%`) exact `[k_rec]G == Q` solves with polylog `CDH` query scaling (`OLS << 0.50`) [pcc:unverified].
3. **Panel 3A (Cold Prime-Order `E(F_p)` Auxiliary-Curve Abundance vs Black-Box `SQDH`/`CDH` Oracle Circularity Wall):**
   - Across `28` unfiltered cold prime-order `E(F_p)` curves (`4` curves per bitwidth `12..18b`):
     - First certify **smooth auxiliary-curve abundance**: explicitly find and verify a cyclic `37`-smooth (`q_max <= 37`) auxiliary curve `E_aux(F_N)` for `28/28` (`100.0%`) cold curves in milliseconds [pcc:unverified].
     - Then remove the `CDH`/`SQDH` oracle and evaluate cold coordinate-only `SQDH`/`CDH` predictors on `28,000` cold targets (`1,000` per curve):
       - Exact coordinate hit rate of `x(Q)^2 mod p`, `x(Q)^3 + a*x(Q) + b mod p`, and `x(Q)*y(Q) mod p` against `x([k^2]G)`;
       - Statistical leakage of cold coordinate features (`x(Q)`, `x(Q)^2 mod p`, `x(Q)^3 + a*x(Q) + b mod p`, `Legendre((x(Q)^3 + A*x(Q) + B)/p)`, `LSB(x(Q)^2 mod p)`) against `LSB(k^2 mod N)` and the auxiliary-lift QR bit `Legendre((k^3 + A*k + B) / N)` (`ROC-AUC`, Miller–Madow `MI_bc` in bits, `|Z|`);
       - Cold Maurer–Wolf solve attempt with a coordinate-only `SQDH` proxy (`0/28` solves) [pcc:unverified].
4. **Panel 3B (Naive Coordinate-Space Auxiliary Curve `E_aux(x(Q))` Breakdown Wall):**
   - On the same `28` cold curves (`28,000` targets, `1,000`/curve), lift the visible coordinate `x(Q) mod N` directly onto `E_aux(F_N)` and compute exact explicit smooth Pohlig–Hellman discrete logs `u_vis = dlog_{P_aux}(Lift(x(Q) mod N))` (`28,000/28,000` computed). Measure correlation between `u_vis` and `k` (`ROC-AUC`, `MI_bc`, `|Z|`, direct solve rate), verifying `0/28` leaking curves and `0/28` cold solves [pcc:unverified].
5. **Panel 4 (E2E Head-to-Head Benchmark):**
   - Compare live `W = 16` cycle-free negation Pollard rho (`112/112` verified solves across the `28` cold curves `12..18b`, `O(1)` RAM `< 1 KiB`, `OLS ~ 0.50`) head-to-head against:
     - Cold Maurer–Wolf without `CDH` oracle (`0/28` solves, coordinate proxy & `E_aux(x(Q))` naive lift),
     - Oracle-aided Maurer–Wolf (`24/24` verified solves across `12..20b`, polylog `OLS << 0.50`, plus matched `W = 16` Pollard rho comparison on the `24` curves proving the exact sharp boundary between oracle-aided polytime and cold `Theta(sqrt(N))`) [pcc:unverified].
6. **Panel 5 (Core Lean 4 Formalization):**
   - File: `research/prime_field_maurer_wolf_cdh_aux_curve_reduction_ec_20261225/lean/MaurerWolfCdhAuxCurveReductionEcWall.lean`
   - Toolchain: `leanprover/lean4:v4.34.1`, zero external dependencies (NO Mathlib), `0 sorry`, NO custom `axiom`, NO `native_decide`, standard axioms `[propext, Quot.sound]` only, `lake build < 15 s`.
   - Target: `>= 165` public constructive theorems covering exact `CDH <=> SQDH` polarization over `Int` and `Z/NZ`, implicit-exponent arithmetic (`pow_ora`, Fermat inversion, implicit `E_aux` laws), complete `ECDLP <=_p CDH <=_p SQDH <=_p ECDLP` circularity triangle and Shoup generic `Omega(sqrt(N))` transfer, and concrete `secp256k1` certification [pcc:unverified].

## 2. Reproducibility, Verification & Invalidation Rules

- `SEEDS.json` is frozen in Commit 1 and never modified in subsequent commits.
- Every curve in Panels 1–4 is certified prime-order (`#E(F_p) = N` prime, `[N]G = O`, `G != O`, `2*N > p + 1 + 2*sqrt(p)`).
- Every auxiliary curve `E_aux(F_N)` is certified cyclic of exact `37`-smooth order `M` (`ord(P_aux) == M`, `q_max(M) <= 37`, `2*M > N + 1 + 2*sqrt(N)`).
- Every recovered discrete logarithm `k_rec` is independently certified via `[k_rec]G == Q`, and the Maurer–Wolf solvers receive zero access to `k`.
- **Invalidation triggers:**
  - Any solve failure in Panel 1 (`< 24/24`), Panel 2A (`< 2,400/2,400`), Panel 2B (`< 16/16`), or Panel 4 Pollard rho (`< 112/112`).
  - Any smooth auxiliary curve search failure in Panel 3A (`< 28/28`).
  - Any Lean 4 `sorry`, custom `axiom`, `native_decide`, non-standard axiom, or `< 165` public constructive theorems.
- Every empirical number, ratio, slope, count, or timing claim carries `[pcc:unverified]`. Zero `PCC-*` IDs are minted.
