# Pre-Registered Predictions (`PRIME-ELLIPTIC-CURVE-PAIRING-OPTIMAL-ATE-MILLER-LOOP-WALL-20261225`)

All thresholds, expected ranges, and falsification gates below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Panel 1 — Positive Control A: Live Miller Tate & Shortened Ate Pairings + Sub-Rho $T_2(\mathbb{F}_p)$ Transfer):**
  - Across `16` $k = 2$ supersingular curves (`12..20b`), exact Miller Tate pairing verifies `1,600/1,600` (`100.0%`) non-degeneracy & bilinearity $e_N([a]P, \phi([b]Q)) = e_N(P, \phi(Q))^{ab \bmod N}$, and live Tate transfer + $T_2(\mathbb{F}_p)$ $\mathbb{Z}[i]$ 1LP quadratic-line-sieve index calculus verifies `16/16` (`100.0%`) exact `[k_rec]G == Q` solves with strictly sub-rho `OLS(grp+LA ops vs log2(N)) < 0.32 << 0.50` (`[pcc:unverified]`).
  - Across `12` $k = 3$ MNT pairing-friendly curves (`10..16b`), exact Miller Tate $e_N(Q, P)$ and shortened Ate $a_T(Q, P)$ verify `600/600` (`100.0%`) non-degeneracy, bilinearity, and algebraic consistency $a_T(Q, P)^{c_T} = e_N(Q, P)^m$, with shortened loop $\log_2(|t - 1|) < \log_2(N)$ on `12/12` curves (ratio in `[0.50, 0.62]`) (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any bilinearity/consistency failure, `< 16/16` $T_2$ IC solves, or $T_2$ IC `OLS >= 0.32` (`[pcc:unverified]`).

- **P2 (Panel 2 — Positive Control B: Live `O(log p)` Pairing `DDH` Oracle on $k = 2, 3$ Curves):**
  - Across `16` $k = 2$ curves (`1,600` tuples = `800` true + `800` random), pairing `DDH` decides `1,600/1,600` (`100.0%`) with `0` FP / `0` FN and pairing `ops` `OLS` in $\log_2(p)$ in `[0.02, 0.16]` (`~ 0.08 << 0.50`) (`[pcc:unverified]`).
  - Across `12` $k = 3$ MNT curves (`600` co-DDH tuples = `300` true + `300` random), shortened Ate pairing decides `600/600` (`100.0%`) (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any DDH error (`< 1,600/1,600` or `< 600/600`) or `OLS >= 0.20` (`[pcc:unverified]`).

- **P3 (Panel 3A — Cold $E(\mathbb{F}_p)$ Trivial-Codomain $\mathbb{F}_p^* / (\mathbb{F}_p^*)^N = \{1\}$ & Huge Embedding-Degree Wall):**
  - Across `28` cold prime-order $E(\mathbb{F}_p)$ curves (`12..18b`, `28,000` cold targets): `28/28` satisfy $\gcd(N, p^d - 1) = 1$ for all $d \in \{1, 2, 3, 4, 6, 12\}$ with $\operatorname{ord}_N(p) > 12$ and median $\operatorname{ord}_N(p)/N \ge 0.25$ (`~ 0.50`) (`[pcc:unverified]`).
  - `28,000/28,000` (`100.0%`) cold targets satisfy $f_{N, G}(Q)^{p-1} \equiv 1 \pmod p$ AND $f_{N, G}(Q) \equiv (f_{N, G}(Q)^{N^{-1} \bmod (p-1)})^N \pmod p$ (constructive proof that $\mathbb{F}_p^* / (\mathbb{F}_p^*)^N = \{1\}$), while raw $f_{N, G}$ and $f_{t-1, G}$ without final exponentiation fail bilinearity on `> 99.9%` of `28,000` pairs (`[pcc:unverified]`).

- **P4 (Panel 3B — Cold $E(\mathbb{F}_p)$ Raw Miller-Output $f_{s, G}(Q)$ & Ate-Loop Residue Independence Wall):**
  - Across the same `28` cold curves (`28,000` targets), raw Miller outputs $f_{N, G}(Q), f_{t-1, G}(Q), f_{3, G}(Q), f_{5, G}(Q)$ and their Legendre symbols yield `0/28` leaking curves (`mean AUC in [0.48, 0.52]`, `mean MI_bc < 0.015` bits, pooled `MI_bc < 0.002` bits, `max |Z| < 3.5`), `0/28` cold `DDH` breaks (`DDH` accuracy in `[0.46, 0.54]`), and `0/28` (`0/112`) cold solves (`[pcc:unverified]`).
  - *Falsification of null / positive lead:* Any cold curve leaking `|Z| >= 4.0`, `|AUC - 0.50| > 0.04`, `MI_bc > 0.05` bits, or cold `DDH` accuracy `> 0.60` (`[pcc:unverified]`).

- **P5 (Panel 4 — E2E Head-to-Head Benchmarks):**
  - `W = 16` negation Pollard $\rho$ verifies `112/112` (`100.0%`) exact cold solves across `28` curves (`12..18b`) with `OLS in [0.42, 0.58]` (`~ 0.50`) and `O(1)` RAM (`576 B`), whereas `T_2` IC (`16/16` on $k = 2$ control) and raw-Miller/Ate probes fail `0/28` (`0/112`) on cold $E(\mathbb{F}_p)$, and cold $\mathbb{F}_{p^k}$ single-element representation bit-width $k \log_2(p)$ scales at `OLS in [0.85, 1.15]` (`~ 1.00 >> 0.50`), exceeding Pollard $\rho$ ops by orders of magnitude at `18b` (`[pcc:unverified]`).

- **P6 (Panel 5 — Core Lean 4 Formalization):**
  - `lean/OptimalAteMillerLoopEcWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 150` public constructive theorems, `0 sorry`, zero external dependencies, zero `native_decide`, and standard axioms `[propext, Quot.sound]` only, including concrete `secp256k1` certification of $\gcd(N, P^d - 1) = 1$ for $d \in \{1, 2, 3, 4, 6, 8, 12\}$ and the `2^{128}` Pollard $\rho$ barrier (`[pcc:unverified]`).
