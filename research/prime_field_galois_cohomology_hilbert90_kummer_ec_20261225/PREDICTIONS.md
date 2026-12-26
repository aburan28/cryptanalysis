# Pre-Registered Predictions (`PRIME-GALOIS-COHOMOLOGY-HILBERT90-KUMMER-DESCENT-EC-WALL-20261225`)

All thresholds, expected ranges, and falsification gates below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Panel 1 — Positive Control A: Live Hilbert-90 Norm-1 Factorization & Kummer `2`-/`3`-Descent):**
  - (1A) Across `24` primes (`12..20b`), constructive Hilbert-90 factorization over $\mathbb{F}_{p^2}^*$ verifies `24,000/24,000` (`100.0%`) exact norm-`1` factorizations $u = \alpha / \alpha^p$ in `O(1)` field operations (`[pcc:unverified]`).
  - (1B) Across `24` full-$2$-torsion curves (`4 | #E(F_p)`, `12..20b`), exact Kummer `2`-descent $\delta_2(P) = (\operatorname{Leg}(x - e_1, p), \operatorname{Leg}(x - e_2, p))$ recovers `k mod 2` on `2,400/2,400` (`100.0%`) targets with pooled `MI_bc in [0.990, 1.005]` (`~ 1.000` bit), `AUC = 1.000`, and coboundary-call `OLS = 0.0000` (`[pcc:unverified]`).
  - (1C) Across `24` rational-$3$-torsion curves (`3 | #E(F_p)`, $p \equiv 1 \pmod 3$, `12..20b`), exact Kummer `3`-descent cubic-residue coboundary $\delta_3(P)$ recovers `k mod 3` on `2,400/2,400` (`100.0%`) targets with pooled `MI_bc in [1.560, 1.600]` (`~ log2(3) = 1.585` bits) and `O(log p)` field-op `OLS <= 0.15` (`<< 0.50`) (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any failed Hilbert-90 check (`< 24,000/24,000`), any missed `k mod 2` or `k mod 3` recovery (`< 2,400/2,400`), or `OLS >= 0.20` (`[pcc:unverified]`).

- **P2 (Panel 2 — Positive Control B: Live Combined `2`+`3` Kummer `CRT` Cofactor Extraction):**
  - Across `16` curves with `6 | #E(F_p)` ($p \equiv 1 \pmod 3$, `12..20b`), combining $\delta_2(Q)$ and $\delta_3(Q)$ via `CRT` recovers `k mod 6` on `1,600/1,600` (`100.0%`) targets with pooled `MI_bc in [2.550, 2.600]` (`~ log2(6) = 2.585` bits) and `O(log p)` `OLS <= 0.15` (`<< 0.50`) (`[pcc:unverified]`).
  - *Instrument failure threshold:* Fewer than `1,600/1,600` exact `k mod 6` recoveries, pooled `MI_bc < 2.50` bits, or `OLS >= 0.20` (`[pcc:unverified]`).

- **P3 (Panel 3A — Exact Prime-Order Kummer-Quotient Vanishing Wall `E(F_p) / m E(F_p) = {0}`):**
  - Across `28` cold prime-order `E(F_p)` curves (`12..18b`, prime $N > 12$), `140/140` (`100.0%`) satisfy $\gcd(N, m) = 1$ for $m \in \{2, 3, 4, 5, 7\}$, `28/28` (`100.0%`) have irreducible $f(x) = x^3 + a x + b$ (`0` rational `2`-torsion), `28/28` (`100.0%`) have `0` rational `3`-torsion (`deg(gcd(psi_3, x^p - x)) == 0`), and `28,000/28,000` (`100.0%`) cold targets satisfy $Q = [m]([m^{-1} \bmod N]Q)$ for all $m \in \{2, 3, 4, 5, 7\}$ (`140,000/140,000` total checks) (`[pcc:unverified]`).
  - *Falsification of null:* Any cold prime-order curve with non-trivial `E(F_p)/m E(F_p)` or any target failing universal $m$-divisibility (`[pcc:unverified]`).

- **P4 (Panel 3B — Killer Base-Change Test: Exact `F_{p^3}` Splitting-Field `2`-Descent Coboundary Vanishing):**
  - On all `28` cold curves (`12..18b`), explicitly constructing $L = \mathbb{F}_{p^3} = \mathbb{F}_p[t]/(t^3 + a t + b)$ verifies `28/28` curves have $3$ distinct $L$-rational $2$-torsion roots $(t, t^p, t^{p^2})$ and `28/28` curves show genuinely non-trivial $\delta_2^L(R) = (x(R) - t)^{(p^3 - 1)/2}$ hitting BOTH `+1` and `-1` on random $R \in E(\mathbb{F}_{p^3})$ (`2,800` samples, `-1` fraction in `[0.35, 0.65]`, `28/28` exact $E(\mathbb{F}_{p^3})$ homomorphism checks) (`[pcc:unverified]`).
  - Evaluating $\delta_2^L(Q)$ on ALL `28,000` cold $\mathbb{F}_p$-rational targets $Q = [k]G \in E(\mathbb{F}_p)$ yields **`28,000/28,000` (`100.0%`) identically `+1`** (`0` `-1` values, `H = 0.000000` bits, `MI_bc = 0.000000` bits, `0/28` curves leaked, `28,000/28,000` exact cubic norm $N_{L/\mathbb{F}_p}(x(Q)-t) = y(Q)^2$ checks) (`[pcc:unverified]`).
  - *Falsification of null:* Even a single cold $\mathbb{F}_p$-rational target yielding $\delta_2^L(Q) = -1$ or `MI_bc > 0.0` bits (`[pcc:unverified]`).

- **P5 (Panel 4 — E2E Head-to-Head Benchmarks):**
  - `W = 16` negation Pollard $\rho$ verifies `112/112` (`100.0%`) exact cold solves across `28` curves (`12..18b`) with `OLS` slope in `[0.42, 0.58]` (`~ 0.50`) and `O(1)` RAM (`< 1 KiB`), while Kummer `2`/`3`/`6`-descent and $\mathbb{F}_{p^3}$ base-change `2`-descent yield `0.000000` bits and `0/28` solves on cold `E(F_p)` (`[pcc:unverified]`).

- **P6 (Panel 5 — Core Lean 4 Formalization):**
  - `lean/GaloisCohomologyHilbert90KummerEcWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 150` public constructive theorems, `0 sorry`, zero external dependencies, and standard axioms `[propext, Quot.sound]` only, including `kummer_vanishes_over_all_extensions`, Hilbert-90 factorization, cubic norm identity, and concrete `secp256k1` certification for all $m \in \{2..13\}$ (`[pcc:unverified]`).
