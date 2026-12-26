# Pre-Registered Predictions (`PRIME-HENSEL-NEWTON-P-ADIC-MULTIVARIATE-LIFTING-SEMAEV-EC-WALL-20261225`)

All quantitative predictions, thresholds, slopes, and timing bounds below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Panel 1 — Positive Control A: Quadratic Hensel–Newton & $O(m \log q)$ $E(\mathbb{Z}/q^m\mathbb{Z})$ Break):**
  1. All `24/24` (`100.0%`) univariate simple-root instances ($q \in [11, 97]$) satisfy exact quadratic valuation doubling $v_q(f(x_t)) \ge 2^t$ for $t = 0, 1, 2, 3, 4$ (up to $\bmod q^{16}$) `[pcc:unverified]`.
  2. All `24/24` (`100.0%`) prime-power ring instances $E(\mathbb{Z}/q^m\mathbb{Z})$ ($q \in \{11, 13, 17, 19, 23, 29\}$, $m \in \{3, 4, 5\}$, $q^m$ in `11..23b`) recover exact $k \bmod N_q q^{m-1}$ with `[k_rec]G == Q`, OLS group-op log-log slope vs $|E(\mathbb{Z}/q^m\mathbb{Z})|$ strictly `< 0.25` (`<< 0.50`), and beat matched $E(\mathbb{Z}/q^m\mathbb{Z})$ Pollard $\rho$ by `> 10x..100x` at `22..23b` (`> 20x` mean speedup at `>= 22b`) `[pcc:unverified]`.
  - *Instrument failure threshold:* Any valuation failure `< 24/24`, any ring-DLP verification failure `< 24/24`, or Hensel OLS slope `>= 0.30` `[pcc:unverified]`.

- **P2 (Panel 2 — Positive Control B: Upward Hensel Lifting $E(\mathbb{F}_p) \to E(\mathbb{Z}/p^3\mathbb{Z})$):**
  - Across `16` prime-order curves (`10..14b`, `1,600` lifted points), `1,600/1,600` (`100.0%`) satisfy exact `y^2 == x^3 + ax + b (mod p^3)`, `1,600/1,600` (`100.0%`) verify exact order $N$ for the Teichmüller projection `[p^2]P_lift`, `1,600/1,600` (`100.0%`) verify `[N]P_lift in E_1(Z/p^3 Z)` (`p | Z`, exact order dividing $p^2$), and `1,600/1,600` (`100.0%`) satisfy exact direct-product idempotent reconstruction `[pcc:unverified]`.
  - *Instrument failure threshold:* Any point failing `< 1,600/1,600` `[pcc:unverified]`.

- **P3 (Panel 3A — Prime-Modulus $m = 1$ Downward Wall & Upward-Hensel Kernel Orthogonality on Cold $E(\mathbb{F}_p)$):**
  - Across `28` cold prime-order curves (`12..18b`, `28,000` cold targets): `28/28` primes have `0` non-trivial factors $1 < q < p$; `28/28` satisfy $\gcd(N, p^k) = 1$ ($k = 1, 2, 3$); upward-Hensel formal-group coordinate $\psi(Q) \in E_1(\mathbb{Z}/p^2\mathbb{Z})$ yields `0/28` leaking curves, `mean AUC` in `[0.485, 0.515]`, `mean MI_bc <= 0.015` bits (`~ 0.000`), `max |Z| < 3.5`, and `0/28` cold ECDLP solves `[pcc:unverified]`.
  - *Falsification / positive lead:* If any cold curve leaks $k$ with `|Z| >= 4.0` and `AUC >= 0.57` or solves cold ECDLP via upward Hensel lifting `[pcc:unverified]`.

- **P4 (Panel 3B — Auxiliary-Prime $q$-Reduction Semaev $S_3$ Orthogonality Wall on Cold $E(\mathbb{F}_p)$):**
  - Across `28` cold curves (`12..18b`, `28,000` `mod q`-filtered pairs for $q \in \{5, 7, 11, 13\}$): `28,000/28,000` (`100.0%`) satisfy $S_3(x_1, x_2, x_Q) \equiv 0 \pmod{q}$, `112/112` pairs satisfy $\gcd(p, q) = 1$, observed `mod p` hits match random expectation $\sum 1000/p$ (`obs/exp` in `[0.0, 3.0]` around `~ 1.0`, consistent with Poisson chance, `0/28` curves boosted at `Z >= 3.5`), and `0/28` cold solves `[pcc:unverified]`.
  - *Falsification / positive lead:* If `mod q` prefiltering boosts `mod p` $S_3$ hit rate by `>= 5x` over $1/p$ across curves or solves any cold curve `[pcc:unverified]`.

- **P5 (Panel 4 — E2E Head-to-Head vs $W = 16$ Negation Pollard $\rho$):**
  - $W = 16$ negation Pollard $\rho$ verifies `112/112` exact cold solves across `28` curves (`12..18b`) in $O(1)$ RAM with OLS log-log slope in `[0.42, 0.58]` (`~ 0.50`) and mean $S_\rho \in [0.8, 2.2]$, whereas Hensel ring lifting (`24/24` on $\mathbb{Z}/q^m\mathbb{Z}$, `0/28` on $E(\mathbb{F}_p)$), upward-Hensel probes (`0/28`), and auxiliary-$q$ $S_3$ probes (`0/28`) achieve `0` cold prime-field solves; total native benchmark runtime `< 3 s` (`benchrec < 10 s`) `[pcc:unverified]`.

- **P6 (Panel 5 — Core Lean 4 Formalization):**
  - `lean/HenselNewtonPadicLiftingEcWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 150` public constructive theorems, `0 sorry`, `0 axiom`, `0 native_decide`, standard axioms `[propext, Quot.sound]` only, certifying quadratic Hensel–Newton lifting, prime-modulus non-factorability, inductive $\operatorname{Hom}(\mathbb{Z}/N\mathbb{Z}, \mathbb{Z}/p^k\mathbb{Z}) = \{0\}$, CRT auxiliary-prime orthogonality, and concrete `secp256k1` certification `[pcc:unverified]`.
