# Preregistered Predictions: `PRIME-DINUR-SHAMIR-CUBE-HIGHER-ORDER-DIFF-EC-WALL-20261225` (`EXP-PCUB-001`)

All predictions below are preregistered prior to implementation and execution. Every empirical metric carries `[pcc:unverified]`.

## P1 — Panel 1: Live Dinur–Shamir Cube Attack & Knudsen–Wagner Higher-Order Differential Positive Control A (`F_p` & `F_2`)
- **P1.1 (`F_p` Polynomials):** Across all `48` secret-keyed polynomials (`16` primes `12..20b`, degrees $d \in \{2, 3, 4, 5\}$), Knudsen–Wagner $(d+1)$-th differences vanish identically on `48/48` (`100.0%`, `192/192` shift checks, `0` exceptions) AND Dinur–Shamir $(d-1)$-th superpoly linear recovery recovers the exact secret key `k_rec == k` on `48/48` (`100.0%`) with OLS slope of $\log_2(\text{evals})$ vs $\log_2(p)$ equal to `0.0000` (`<< 0.50`) [pcc:unverified].
- **P1.2 (`F_2` Boolean Cubes):** Across all `24` Boolean degree-`3`/`4` instances ($n = 16$ secret key bits), exact XOR-cube superpoly recovery succeeds on `24/24` (`100.0%`) with `0` key-bit errors and `24/24` exact max-degree zero-sums [pcc:unverified].

## P2 — Panel 2: Live Quadratic & Cubic `F_p^+` Map Collapse vs Generic Birthday Walk
- **P2.1:** Across all `24` primes (`12..20b`), `2`-step $\Delta^1$ linear recovery on quadratic maps and `3`-step $\Delta^2$ linear recovery on cubic maps both achieve `24/24` (`100.0%`) exact recovery with OLS slope `0.0000` vs matched birthday-walk OLS slope $\alpha \in [0.44, 0.56]$ ($\approx 0.50$), yielding `> 100x` evaluation speedup at `20b` [pcc:unverified].

## P3 — Panel 3: Cold $E(\mathbb{F}_p)$ Maximal Finite-Difference Degree & Shifted-Point Cube-Sum Independence Wall
- **P3.1 (Panel 3A — `16` Small Prime-Order Curves `p in [101, 509]`):**
  - `16/16` (`100.0%`) curves exhibit **zero identically vanishing $r$-th differences** for all $r \in \{1, \dots, 16\}$ (`0/256` vanishing `(curve, r)` pairs), with pointwise zero rate within statistical noise of $1/p$ [pcc:unverified].
  - Exact Newton finite-difference degree saturates $\deg_\Delta(x|_{1..N-1}) \ge N - 3$ on `16/16` curves (and $\deg_\Delta(x|_{0..N-1}) \ge N - 2$, predominantly $N - 1$), with `mean deg_Delta / (N - 2) in [0.990, 1.000]`, OLS slope of $\log_2(\deg_\Delta)$ vs $\log_2(N)$ in `[0.98, 1.02]` ($R^2 > 0.9999$), matching matched random permutations of $\mathbb{F}_p$ [pcc:unverified].
- **P3.2 (Panel 3B — `28` Cold Curves `12..18b`, `28,000` Cold Targets, $d \in \{1..5\}$):**
  - `0/28` cold curves exhibit vanishing $\mathbb{F}_p$ or $\mathbb{F}_2$ cube sums (`F_p` zero rate $\approx 1/p$; `F_2` zero rate $\approx 0.50$) [pcc:unverified].
  - `0/28` cold curves exhibit superpoly linear key recovery (`0/28` cold solves), `LSB(k)`/`MSB(k)` `mean AUC in [0.48, 0.52]` ($\approx 0.50$), `MI_bc <= 0.01` bits ($\approx 0.000$ bits), and `max |Z| < 3.5` across all `28` curves and `5` cube dimensions [pcc:unverified].

## P4 — Panel 4: End-to-End Head-to-Head Benchmarks
- Matched `W = 16` cycle-free negation Pollard rho verifies `112/112` (`100.0%`) cold solves across `28` cold curves (`12..18b`) with OLS slope $\alpha \in [0.45, 0.58]$ ($\approx 0.50$) and $O(1)$ RAM, while cold Dinur–Shamir cube attacks achieve `0/28` solves for $d \le 5$ and require $\Omega(2^{N-3})$ evaluations for guaranteed zero-sums [pcc:unverified].

## P5 — Panel 5: Lean 4 Formalization
- `lean/DinurShamirCubeHigherOrderDiffEcWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 150` public constructive theorems, `0 sorry`, `0 admit`, `0 axiom`, `0 native_decide`, and standard axioms `[propext, Quot.sound]` only [pcc:unverified].

## Falsification Criteria
The obstruction hypothesis is falsified if ANY of the following holds:
1. Any cold prime-order $E(\mathbb{F}_p)$ curve in Panel 3A exhibits an identically vanishing $r$-th difference for $r \le 16$ or a Newton degree $\deg_\Delta(x|_{1..N-1}) < N - 5$.
2. Any cold curve in Panel 3B yields systematic linear superpoly recovery or statistically significant `LSB(k)`/`MSB(k)` cube-sum leakage (`|Z| > 5.0` after multiplicity correction or `MI_bc > 0.05` bits).
3. Any Panel 1 or Panel 2 positive control fails `100.0%` exact key recovery or `100.0%` zero-sum verification (invalidating the harness).
