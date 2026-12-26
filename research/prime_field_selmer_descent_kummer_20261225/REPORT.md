# Prime-Field `E(F_p)` `2`- & `3`-Descent Homogeneous Spaces (`C_d`, `C_3`), Local Kummer–Selmer Map `delta_ell`, & Global Lift Height Compression Audit

- **Study ID:** `PRIME-SELMER-DESCENT-KUMMER-LIFT-20261225` (Wave 50D)
- **Verdict:** **CLOSED / OBSTRUCTED (`falsifier_triggered = false`)** — over `Q`, `2`-descent and `3`-descent genuinely shrink rational-point Weil heights by `4.020x` and `9.036x` (`10 / 10` rank-`>= 1` positive controls); over prime-order `E(F_p)` (`12..20b`, `32` curves, `64,000 / 64,000` exact `C_d`/`C_3` covering-map parity), pulling targets back via `[m^{-1} mod N]` (`m in {2, 3, 5, 7}`) is a uniform entropy-preserving bijection yielding `1.000x` invariant naive and LLL (`2D` rational & `3D` projective) lift bit-height (`0 / 32` curves `<= 0.90`), local Kummer–Selmer maps `delta_2` and `delta_3` collapse identically to `0.000000` bits mutual information on every prime-order subgroup (`48` curves, contrasting with `100.0%` `k mod ell` recovery on `24` cofactor-`ell` positive controls), and cold end-to-end `C_d` / `C_3` relation search scales as `N^{0.634}` / `N^{0.630}` against `N^{0.487}` for matched `W = 16` cycle-free Pollard rho (`25.488 s` clean-tree `benchrec` wall time; `53` kernel-checked Lean 4 theorems) `[pcc:unverified]`.

## 1. Panel 1 — `E(Q)` Positive Control (`4x` & `9x` Compression) vs Prime-Field `E(F_p)` Lift-Height Audit

**Panel 1A (`E(Q)` positive control):** Across `10` explicit rank-`>= 1` rational elliptic curves `E / Q` evaluated in exact zero-dependency arbitrary-precision `BigRat` arithmetic (`max_bits <= 830`), every curve satisfies `4 A^3 + 27 B^2 != 0`, non-torsion membership (`[m]R != O` for `m = 1..12`), exact on-curve membership of `P_0, [2]P_0, [3]P_0`, and canonical height quadraticity: mean `h([2]P_0) / h(P_0) = 4.0198` (range `3.9731–4.0700`, `4x` `2`-descent compression) and mean `h([3]P_0) / h(P_0) = 9.0358` (range `8.9192–9.1241`, `9x` `3`-descent compression), passing `10 / 10` (`100.0%`) `[pcc:unverified]`.

**Panel 1B (Prime-field `E(F_p)` `C_d` & `C_3` audit, `32` curves `12..20b`):** On all `32` prime-order curves (`gcd(210, N) = 1`), the Cremona `2`-cover quartic `C_d` satisfies `I = -3 A`, `J = -27 B`, and `phi_2(u, v) = [2](psi_2(u, v))` on `32,000 / 32,000` (`100.0%`) points, while the `SL_3(Z)` dense ternary cubic `C_3` satisfies `F(U, V, W) = 0`, `phi_3 = [3] o psi_3`, and exact collinearity `det([P_1, P_2, P_3]) = 0` on `32,000 / 32,000` (`100.0%`) triples (`64,000 / 64,000` total) `[pcc:unverified]`. Across `8,000` random targets (`250` per curve) and `m in {2, 3, 5, 7}`, all `512` curve-metric-multiplier lift bit-height ratios lie in `[0.9745, 1.0392]` (`0 / 32` curves `<= 0.90`), with global means `h_naive(R_2)/h_naive(Q) = 1.0036`, `h_LLL2_E(R_2)/h_LLL2_E(Q) = 1.0003`, `h_LLL2_Cd(R_2)/h_LLL2_Cd(Q) = 0.9983`, and `h_LLL3_C3(R_3)/h_LLL3_C3(Q) = 0.9987` `[pcc:unverified]`. Coordinate uniformity of `x(R_2) / p` (`KS = 0.0609`, `chi^2_16 = 16.18`, `H_16 = 3.9522` bits) and `x(R_3) / p` (`KS = 0.0571`, `chi^2_16 = 16.77`, `H_16 = 3.9504` bits) matches the finite-sample uniform null (`E[H_16] = 3.9567` bits at `n = 250`) `[pcc:unverified]`.

| Bit Size (`n` curves) | `h_naive(R_2)/h(Q)` | `h_LLL2_E(R_2)/h(Q)` | `h_LLL2_Cd(R_2)/h(Q)` | `h_LLL3_C3(R_3)/h(Q)` | Mean `KS(R_2)` | Mean `chi^2_16(R_2)` | Mean `H_16(R_2)` (bits) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `12b` (`6`) | `1.0013` | `1.0030` | `1.0038` | `0.9968` | `0.0511` | `15.17` | `3.9545` |
| `14b` (`6`) | `1.0136` | `1.0009` | `0.9968` | `0.9991` | `0.0625` | `14.45` | `3.9590` |
| `16b` (`7`) | `0.9978` | `0.9993` | `0.9984` | `0.9987` | `0.0669` | `22.69` | `3.9326` |
| `18b` (`7`) | `1.0069` | `0.9975` | `0.9991` | `1.0000` | `0.0642` | `15.40` | `3.9545` |
| `20b` (`6`) | `0.9990` | `1.0013` | `0.9930` | `0.9985` | `0.0584` | `12.23` | `3.9635` |
| **Global `E(F_p)` (`32`)** | **`1.0036`** | **`1.0003`** | **`0.9983`** | **`0.9987`** | **`0.0609`** | **`16.18`** | **`3.9522`** |
| **Pos Ctrl `E(Q)` (`10`)** | **`0.2488` (`1/4.020`)** | **`0.2488` (`1/4.020`)** | **`0.2488` (`2`-desc)** | **`0.1107` (`1/9.036`)** | — | — | — |

## 2. Panel 2 — Local Kummer–Selmer Map `delta_ell : E(F_p) / ell E(F_p) -> H^1(F_p, E[ell])` (`48` Curves)

Across `48` synthetic curves (`12..20b`), the Kummer–Selmer coboundary exhibits an exact binary dichotomy determined solely by `gcd(ell, subgroup_order)` `[pcc:unverified]`:

| Curve Family (`n` curves) | Full-Group `k mod ell` Recovery | Full-Group `MI` (bits) | Legendre Product `= +1` | Prime-Subgroup `E[N]` Triviality | Prime-Subgroup `MI` (bits) |
|---|---:|---:|---:|---:|---:|
| Cofactor-`2` Pos Ctrl (`12`, `#E = 4 N`) | **`100.0%` (`3,600/3,600`)** | **`1.000000`** | **`100.0%` (`3,600/3,600`)** | **`100.0%` (`3,600/3,600`)** | **`0.000000`** |
| Cofactor-`3` Pos Ctrl (`12`, `#E = 3 N`) | **`100.0%` (`3,600/3,600`)** | **`1.584963`** | — | **`100.0%` (`3,600/3,600`)** | **`0.000000`** |
| Pure Prime-Order (`24`, `gcd(6, N) = 1`) | — (`H^1(F_p, E[ell]) = 0`) | — | — | **`100.0%` (`4,800/4,800` in `F_{p^3}`)** | **`0.000000`** |

Even after passing to the cubic splitting field `F_{p^3} = F_p[theta]/(theta^3 + A theta + B)` on all `24` pure prime-order curves, `delta_2^{(F_{p^3})}(P) = (x(P) - theta)^{(p^3 - 1)/2} = +1` identically on `4,800 / 4,800` (`100.0%`) points (`MI = 0.000000` bits), because every `P in E(F_p)[N]` is already doubled inside `E(F_p)` `[pcc:unverified]`.

## 3. Panel 3 — Descent-Pulled-Back Relation Search vs Matched `W = 16` Cycle-Free Pollard Rho (`12..18b`)

Across `8` prime-order curves (`2` each at `12b, 14b, 16b, 18b`), all `400 / 400` (`100.0%`) cold discrete-log instances verify `[k]G == Q` (`240 / 240` Pollard rho, `80 / 80` `C_d` `2`-cover, `80 / 80` `C_3` `3`-cover with `3,610 / 3,610` exact `det = 0` collinearity verifications) `[pcc:unverified]`. Factor-base hit rates show `0 / 8` replicated `|Z| >= 3.0` excesses over cardinality-matched uniform random subgroup nulls (`C_d`: `Z in [-1.41, +1.65]`; `C_3`: `Z in [-1.18, +2.90]`) `[pcc:unverified]`.

| Curve (`bits`, `p`, `N`) | `|F|` | Rho `ops30` / `ms` | `C_d` `2`-Cover `ops` / `ms` (`Z`) | `C_3` `3`-Cover `ops` / `ms` (`Z`) | `C_d / Rho` Ops |
|---|---:|---:|---:|---:|---:|
| `12b` (`2069`, `2137`) | `17` | `104.4` / `0.056` | `470.8` / `0.064` (`+0.19`) | `517.1` / `0.070` (`+0.16`) | `4.51x` |
| `12b` (`2179`, `2221`) | `17` | `110.3` / `0.058` | `543.1` / `0.072` (`+1.64`) | `507.5` / `0.069` (`-0.81`) | `4.92x` |
| `14b` (`8209`, `8089`) | `26` | `162.3` / `0.077` | `1,031.1` / `0.136` (`-0.93`) | `1,137.9` / `0.149` (`-0.87`) | `6.35x` |
| `14b` (`8311`, `8431`) | `26` | `210.1` / `0.081` | `1,202.1` / `0.156` (`+0.60`) | `1,211.3` / `0.158` (`+0.18`) | `5.72x` |
| `16b` (`32789`, `32713`) | `41` | `409.2` / `0.121` | `2,738.3` / `0.361` (`+1.65`) | `2,872.1` / `0.372` (`-0.18`) | `6.69x` |
| `16b` (`32887`, `33199`) | `41` | `414.3` / `0.122` | `2,847.9` / `0.375` (`+0.38`) | `2,815.2` / `0.364` (`+2.90`) | `6.87x` |
| `18b` (`131101`, `130843`) | `64` | `784.7` / `0.185` | `6,695.7` / `0.919` (`-1.41`) | `6,660.8` / `0.877` (`+0.48`) | `8.53x` |
| `18b` (`131203`, `131317`) | `65` | `722.7` / `0.178` | `6,650.1` / `0.907` (`+0.89`) | `6,827.7` / `0.897` (`-1.18`) | `9.20x` |

- **OLS Log-Log Scaling (`ops ~ c * N^alpha`, `R^2 >= 0.988`):** Matched `W = 16` Pollard rho yields `alpha = 0.4865` (`95%` CI `[0.4340, 0.5391]`), whereas `C_d` `2`-cover relation search yields `alpha = 0.6336` (`95%` CI `[0.6018, 0.6654]`) and `C_3` `3`-cover collinearity search yields `alpha = 0.6301` (`95%` CI `[0.6187, 0.6416]`), tracking the `Theta(N^{2/3})` `2`-summand wall with `0` sub-rho routes `[pcc:unverified]`.

## 4. Panel 4 — Core Lean 4 Formalization (`lean/SelmerDescentKummer.lean`)

`lean/SelmerDescentKummer.lean` compiles from scratch in `2.91 s` under `leanprover/lean4:v4.34.1` with zero external dependencies, `0` incomplete proofs, standard axioms only (`propext`, `Quot.sound`), and **`53` kernel-checked theorems** proving canonical height quadraticity `h(m * x) = m^2 * h(x)` from the parallelogram law (`4x` / `9x` descent towers), prime-order division bijection (`gcd(m, N) = 1`) and exact finite-sum / observable-mean / histogram invariance, local Kummer–Selmer triviality (`Hom(Z/NZ, Z/ell Z) = 0`) vs cofactor-`ell` surjective quotient (`Z/(ell N)Z -> Z/ell Z`), `2`-descent Legendre-product conservation `chi_2(x-e_1) chi_2(x-e_2) chi_2(x-e_3) = 1`, Cremona quartic invariants `I = -3 A, J = -27 B`, `SL_3(Z)` cubic invertibility, and the exact integer AM-GM lower bound `(B^3 + 4 N)^3 >= 108 B^3 N^2` (`Omega(N^{2/3})` vs `O(N^{1/2})`) `[pcc:unverified]`.
