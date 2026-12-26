# Pre-Registered Predictions (`PRIME-MAURER-WOLF-CDH-AUX-CURVE-REDUCTION-20261225`)

All thresholds and expected intervals below are frozen prior to implementation and execution (`[pcc:unverified]`).

- **P1 (Panel 1 — Live Positive Control A: Exact Maurer–Wolf `CDH => DLP` via Smooth $E_{\text{aux}}(\mathbb{F}_N)$):**
  - Across all `24` core curves (`12b..22b`, `120` targets) and all `32` extended curves (`12b..26b`, `160` targets), deterministic cyclic smooth-order $E_{\text{aux}}(\mathbb{F}_N)$ curves are constructed inside the Hasse interval with `100.0%` (`160/160`) verified exact recovery `[k_rec]G == Q` via implicit Euler-criterion embedding, implicit Tonelli–Shanks square root, implicit $E_{\text{aux}}$ arithmetic, and implicit Pohlig–Hellman (`[pcc:unverified]`).
  - Exact OLS scaling slope of counted `CDH` oracle calls satisfies **`alpha_maurer_cdh < 0.25`** (and `alpha_maurer_eaux < 0.20`) on both `12b..22b` and `12b..26b`, strictly below matched `W = 16` $\langle -1 \rangle$-quotient Pollard $\rho$ (`alpha_rho in [0.45, 0.56]`) (`[pcc:unverified]`).
  - Maurer–Wolf beats `W = 16` $\langle -1 \rangle$-$\rho$ in `E_aux` implicit group operations by `>= 10x..50x` at `20b..22b` (and `>= 50x` at `24b..26b`), and beats `<-1>`-$\rho$ in raw `CDH` oracle calls by `>= 2.0x..5.0x` at `20b..22b` widening to `>= 8x..20x` at `24b..26b` (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any failed `[k_rec]G == Q` recovery, non-smooth $E_{\text{aux}}$ order, or `alpha_maurer_cdh >= 0.30` `[pcc:unverified]`.

- **P2 (Panel 2 — Live Positive Control B: `k = 2` Bilinear `DDH` Oracle vs Cold `E(F_p)` `DDH` Indistinguishability):**
  - **2A Supersingular `k = 2` Bilinear Control (`12` curves, `12b..18b`, `2,400` balanced tuples):** Live Miller-loop Tate pairing with distortion map $\psi(x, y) = (-x, i y)$ decides `DDH` with **`100.0%` exact accuracy (`2,400/2,400`, `AUC = 1.000000`, `0` FP, `0` FN)** in $O(\log N)$ $\mathbb{F}_{p^2}$ operations (`[pcc:unverified]`).
  - **2B Cold Prime-Order `E(F_p)` `DDH` Audit (`24` curves, `12b..18b`, `19,200` balanced tuples, `6` discriminators):** All `6` coordinate-only `DDH` discriminators yield **`AUC in [0.49, 0.51]`**, Miller–Madow bias-corrected **`MI_bc <= 0.0005` bits** (`~0.0000`), and pooled **`max |Z| < 2.5`** (expected `< 2.0`) (`[pcc:unverified]`).
  - *Falsification / positive lead:* Any coordinate-only `DDH` discriminator on cold `E(F_p)` achieving `|AUC - 0.50| > 0.015` with `|Z| >= 3.0` `[pcc:unverified]`.

- **P3 (Panel 3A — Coordinate-Only `CDH` Degree-$\le 3$ Polynomial Non-Approximability on Cold `E(F_p)`, `12b..18b`):**
  - **Additive $(\mathbb{F}_p, +)$ Positive Control (`24` instances, `12,000` holdout pairs):** Exact `10 x 10` $\mathbb{F}_p$ degree-$\le 3$ interpolation recovers $g^{-1} x_A x_B \bmod p$ with **`100.0%` exact holdout matches (`12,000/12,000`)** and **`100.0%` `LSB` accuracy (`AUC = 1.0000`)** (`[pcc:unverified]`).
  - **Cold Prime-Order `E(F_p)` (`24` curves, `12,000` holdout pairs):** Exact $\mathbb{F}_p$ degree-$\le 3$ interpolation achieves `~1/p` exact holdout matches (`<= 10` out of `12,000`, `< 0.001` rate) and `LSB` accuracy in `[0.485, 0.515]` (`|Z| < 2.5`); real-valued degree-$\le 3$ OLS achieves holdout `R^2 <= 0.005`, `LSB` `AUC in [0.49, 0.51]`, and `|Z| < 2.5` (`[pcc:unverified]`).

- **P4 (Panel 3B — End-to-End Live Solver Comparison & `CDH <=> DLP` Equivalence Barrier, `12b..20b`):**
  - Across `20` cold prime-order curves (`100` shared targets, `300/300` verified `[k_rec]G == Q`):
    - `maurer_wolf_cdh_oracle` (free `CDH` oracle) achieves OLS slope **`alpha_maurer < 0.25`** (`[pcc:unverified]`).
    - `rho_neg_w16` (coordinate-only, $O(1)$ RAM) achieves OLS slope **`alpha_rho in [0.45, 0.56]`** (`~0.97 sqrt(N)`) (`[pcc:unverified]`).
    - `maurer_wolf_with_rho_emulated_cdh` (replacing `CDH` with live `W = 16` $\langle -1 \rangle$-$\rho$) achieves OLS slope **`alpha_emul > 0.55`** (`~alpha_rho + alpha_maurer`) and loses strictly to direct `rho_neg_w16` on **`100/100`** targets by `> 100x` (matching the exact `CDH`-call overhead factor) (`[pcc:unverified]`).

- **P5 (Zero-Dependency Core Lean 4 Formalization):**
  - `lean/MaurerWolfCdhAuxCurve.lean` builds cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with **`>= 80` constructive theorems**, `0 sorry`, `0` custom axioms, and `0` `native_decide`, certifying implicit field/curve homomorphism laws, Fermat inversion, Euler/Tonelli–Shanks, smooth-order Pohlig–Hellman complexity, `CDH <=> DLP` equivalence, bilinear `DDH` soundness/completeness, and the Shoup GGM quadratic-polynomial $\Omega(\sqrt{N})$ `CDH` lower bound (`[pcc:unverified]`).
