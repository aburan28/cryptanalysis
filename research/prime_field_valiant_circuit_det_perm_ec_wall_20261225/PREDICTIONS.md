# Preregistered Predictions — Wave 99D (`EXP-PVAL-001`)

**Campaign:** `PRIME-VALIANT-ALGEBRAIC-CIRCUIT-DET-PERM-FORWARD-INVERSE-EC-20261225`
**Frozen prior to implementation and execution.**

1. **P1 (Panel 1 — Exact `VP` vs `VNP` `Det`/`Perm` Separation):**
   - Exact `100%` `F_2` parity (`Det(A) == Perm(A) mod 2`), `100%` `Perm(J_n) == n! mod p` vs `Det(J_n) == 0` (`n >= 2`), and `100%` `Perm(diag) == Det(diag)` across all `9` tested dimensions `n in {2, 4, 6, 8, 10, 12, 14, 16, 18}` `[pcc:unverified]`.
   - Gaussian `Det(A)` scales polynomially (`O(n^3)`), whereas Gray-code Ryser `Perm(A)` scales exponentially with `log2(fmul)` slope in `[1.00, 1.35]` in `n` (and `[1.02, 1.18]` for `n >= 8`), exceeding `200x` exact Gray-code `fmul` overhead at `n = 14` (direct Ryser `> 1,000x` at `n = 14`) and `> 2,000x` exact Gray-code `fmul` overhead at `n = 18` `[pcc:unverified]`.

2. **P2 (Panel 2 — `O(log N)` Forward `E(F_p)` SLP & `O(1)` Möbius/Linear Inversion):**
   - Double-and-add and Brier–Joye Montgomery-ladder `E(F_p)` SLPs agree on `2,400/2,400` (`100%`) random scalar multiplications across `24` prime-order curves (`12..22b`) with forward `ops30` OLS slope in `[0.06, 0.12]` in `log2(N)` `[pcc:unverified]`.
   - Möbius degree-`1` rational circuits (`ad - bc != 0`, with exact Baur–Strassen derivative) and `F_p^+` additive circuits invert `24/24` primes (`2,400/2,400` trials each, `100%`) with `OLS = 0.0000 << 0.50` `[pcc:unverified]`.

3. **P3 (Panel 3A — Division-Polynomial Degree Explosion & Full-Rank Inverse Hankel Wall):**
   - Across `16` small prime-order curves (`p in [101, 509]`), all `256/256` division-polynomial pairs (`k = 1..16`) satisfy exact `deg(phi_k) == k^2`, `deg(den_k) == k^2 - 1`, `gcd(phi_k, den_k) == 1`, and exact evaluation `phi_k(x(G))/den_k(x(G)) == x([k]G)`, confirming `d` doubling steps reach exact degree `4^d` `[pcc:unverified]`.
   - Exhaustive `F_p` inverse interpolation `DLP_G : x([k]G) |-> k` saturates degree `>= M - 2` on `16/16` curves (OLS slope in `[0.97, 1.03]`, `R^2 > 0.999`), and exact Hankel matrices (`floor(M/2) x floor(M/2)`) achieve near-full/full rank `>= floor(M/2) - 1` on `16/16` curves (`0/16` low-rank compressions) vs linear/Möbius positive control Hankel rank `<= 2` `[pcc:unverified]`.

4. **P4 (Panel 3B — Cold Jacobian, Low-Degree SLP, & Determinant-Trace Probe Wall):**
   - Across `28` cold prime-order curves (`12..18b`) and `28,000` cold targets (`1,000` per curve), discrete Jacobians (`D1`, `D2`, `lambda`), degree-`d` (`d in {2, 4, 8, 16}`) SLP polynomials, and `2x2`/`3x3` determinant-trace circuits recover `0/112` held-out targets (`0/28` curves), with mean ROC-AUC in `[0.49, 0.51]`, mean `MI_bc < 0.005` bits, and `max |Z| < 3.5` `[pcc:unverified]`.

5. **P5 (Panel 4 — E2E Head-to-Head Benchmarks):**
   - `W = 16` negation Pollard rho verifies `112/112` exact cold solves across `28` curves (`12..18b`) with `ops30` OLS slope in `[0.44, 0.56]` and `O(1)` memory (`< 2 KiB`), while forward SLP scales at `[0.06, 0.14]`, Möbius control solves `24/24` in `O(1)` (`0/28` on cold `E(F_p)`), and cold SLP/determinant probes solve `0/112` `[pcc:unverified]`.
   - Total native runtime `< 3 s` and clean-tree `benchrec` wall time `< 10 s` (strictly `< 20 s`) `[pcc:unverified]`.

6. **P6 (Panel 5 — Core Lean 4 Formalization):**
   - `lean/ValiantCircuitDetPermEcWall.lean` compiles under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 140` public constructive theorems, `0 sorry`, `0 native_decide`, and standard axioms `[propext, Quot.sound]` only `[pcc:unverified]`.
