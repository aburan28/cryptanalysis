# Pre-Registered Predictions (`PRIME-SMOOTH-TWIST-COUPLING-20261225`)

All thresholds and expected ranges below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Smooth-Twist Construction, Shared-$x$ Invariance & Frobenius Splitting):** All `32` synthetic prime-order `E(F_p)` curves (`14..22b`) achieve `largest_prime_factor(#E^d) <= 101`, `gcd(N, #E^d) == 1`, `100.0%` cyclic twist Pohlig--Hellman + BSGS recovery in `< 1 ms` per curve, `100.0%` exact $S_3, L_2, \psi_\ell$ shared-$x$ invariance across `22,400` triples (`11,200` on $E$, `11,200` on $E^d$), and `100.0%` exact Frobenius eigenspace splitting ($\pi(P)=+P$, $\pi(R)=-R$, $\pi(S)+S=[2]P$, $S-\pi(S)=[2]R$, `0` mixing) across `11,200` mixed sums (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any failed shared-$x$ check, any $\gcd(N, \#E^d) \ne 1$, or any twist Pohlig--Hellman solve taking `>= 1 ms` or failing verification `[pcc:unverified]`.

- **P2 (Positive Control — Active Twist-Fault Oracle):** Feeding the twist generator $x(R_d)$ into the unguarded $x$-only scalar-multiplication ladder oracle recovers `32/32` (`100.0%`) exact values of $k \bmod \#E^d(\mathbb{F}_p)$ (up to $\pm$ sign) and `32/32` (`100.0%`) full secret scalars $k \in [1, N-1]$ verified by $[k_{\text{rec}}]G == Q$ in `< 1 ms` per curve (`[pcc:unverified]`).
  - *Instrument failure threshold:* Fewer than `32/32` exact recoveries or any solve failing $[k_{\text{rec}}]G == Q$ `[pcc:unverified]`.

- **P3 (Cold Shared-$S_3$ Impossibility):** Across `102,400` mixed pairs $(x_P \in x(E(\mathbb{F}_p)),\; x_R \in x(E^d(\mathbb{F}_p)))$ (`3,200` per curve across `32` curves), $S_3(x_P, x_R, u) = 0$ yields **`0 / 102,400`** solutions $u \in \mathbb{F}_p$ (and `0 / 102,400` in $x(E(\mathbb{F}_p))$), with `100.0%` having quadratic-non-residue discriminant $\Delta_u \equiv 16 f(x_P) f(x_R) \pmod p$ (`[pcc:unverified]`).
  - *Falsification of null / positive lead:* Any single $\mathbb{F}_p$-rational root $u \in x(E(\mathbb{F}_p))$ of $S_3(x_P, x_R, u) = 0$ with $x_R \in x(E^d(\mathbb{F}_p))$ `[pcc:unverified]`.

- **P4 (Mixed $E(\mathbb{F}_{p^2})$ Relation Decoupling & Zero Mutual Information):** `6,400 / 6,400` (`100.0%`) genuine mixed relations in $E(\mathbb{F}_{p^2})$ split via $\pi$-symmetrization into independent $E(\mathbb{F}_p)$ and $E^d(\mathbb{F}_p)$ relations; exact subgroup projection mutual information across the `32,768` product-grid mixed points is identically `0.000000` bits; and `32,000` harvested twist-only relations yield `0` algebraically induced $E(\mathbb{F}_p)$ relations (matching the independent $1/N$ random chance baseline within statistical noise, empirical MI `< 0.005` bits) (`[pcc:unverified]`).
  - *Falsification of null / positive lead:* Any systematic excess of induced $E(\mathbb{F}_p)$ relations above $1/N$ ($p < 10^{-3}$) or exact subgroup MI `> 0.000001` bits `[pcc:unverified]`.

- **P5 (`msolve 0.11.0` F4 / `S_3` & Matched `W = 16` Pollard $\rho$ Parity):** Across `16` smooth-twist vs `16` bit-length-matched twist-secure prime-order controls (`14..22b`):
  - `msolve 0.11.0` F4 solving of both `curve_s3_triangle` and `twist_injected_s3_triangle` achieves exact `1.00x` parity (ratio inside `[0.98, 1.02]`) on both `d_F4` and `peak_cells` between smooth-twist and twist-secure curves (`[pcc:unverified]`).
  - Matched $W = 16$ cycle-free Pollard $\rho$ verifies `128/128` (`100.0%`) exact solves (`64` smooth-twist + `64` twist-secure) with $S_\rho^{\text{smooth}} / S_\rho^{\text{secure}} \in [0.85, 1.15]$ and Welch $|Z| < 2.0$ (`[pcc:unverified]`).
  - *Falsification of null / positive lead:* Smooth-twist `d_F4` or `peak_cells` dropping below `0.90x` of twist-secure controls, or Pollard $\rho$ ratio $< 0.80$ with $|Z| > 3.0$ `[pcc:unverified]`.

- **P6 (Core Lean 4 Formalization):** `lean/SmoothTwistCoupling.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 5 s` with `>= 35` theorems, `0 sorry`, zero external dependencies, and standard axioms only (`[pcc:unverified]`).
