# Level-3 Hessian & Level-4 Mumford–Jacobi Theta Quadratic Riemann-Relation Decomposition Systems on Prime-Field E(F_p) vs Weierstrass S_3 / S_4 (`PRIME-THETA-RIEMANN-F4-20261225`)

**Verdict: `CLOSED_OBSTRUCTED` (`falsifier_triggered = false`).** Embedding ordinary prime-field curves $E(\mathbb{F}_p)$ in higher-level projective theta models—level-`3` Hessian in $\mathbb{P}^2$ (`8` chained affine variables) and level-`4` Mumford–Jacobi quadric intersection in $\mathbb{P}^3$ (`9` affine variables with exact degree-`3` direct trilinear Riemann relations)—lowers `msolve 0.11.0` F4 solving degree from `d_F4 = 16` (`weierstrass_s4_monolithic`) down to `d_F4 = 11` at `|B| = 8`, yet ambient variable inflation (`N: 3 -> 8/9`) causes a **`329.6x`** geometric-mean peak Macaulay cell blowup for Hessian and **`286.6x`** blowup for Mumford–Jacobi (`0 / 8` wins across all `4` primes), while native ratio factor bases (`X/Z` and `theta_1/theta_0`) produce `0 / 8` replicated `|Z| >= 3.0` yield excesses across `12..18b` (`26.586 s` clean-tree `benchrec` wall time; `54` core Lean 4 theorems, `0` incomplete proofs; `otto audit --reverify` accepted, head `sha256:90b5d7d7628f20567340704cca835ea3877d39f64e9fdd0120e7bb1d55fc426b`) `[pcc:unverified]`.

## 1. Exact Algebraic Models & Panel 1 Verification (`10..18b` + Panel 2 Primes)

All `18` test curves are public synthetic ordinary (`j != 0, 1728 mod p`) prime-field curves with minimal structural cofactor required for $\mathbb{F}_p$-rational level-`3` or level-`4` theta structures, tested exclusively on their odd-prime-order subgroup $G \subset E(\mathbb{F}_p)$ of order $N$ `[pcc:unverified]`.

- **Level-`3` Hessian** $E_H: u^3 + v^3 + 1 = 3 d u v$ (cofactor `3` when $p \equiv 2 \pmod 3$, cofactor `9` when $p \equiv 1 \pmod 3$ because full $E[3] \subset E(\mathbb{F}_p)$): birationally isomorphic over $\mathbb{F}_p$ to $y^2 = x^3 - 27 d(d^3 + 8) x + 54(d^6 - 20 d^3 - 8)$, with a complete `2`-chart (rotated + standard) biquadratic projective addition law having empty base locus on $E_H \times E_H$ `[pcc:unverified]`.
- **Level-`4` Mumford–Jacobi Theta** $E_\Theta = Q_1 \cap Q_2 \subset \mathbb{P}^3$ (cofactor `8` when $p \equiv 3 \pmod 4$, cofactor `16` when $p \equiv 1 \pmod 4$ because full $E[4] \subset E(\mathbb{F}_p)$): rescaled coordinates $\tilde\Theta = (\theta_0 : b\theta_1 : \theta_2 : b\theta_3)$ with $\beta = b^2 \in \mathbb{F}_p$ satisfying the modular $X(4)$ quartic $2 \beta^2 = c(1 + c^2)$, defining quadrics $Q_1 = \beta^2(1 + v^2) - (1 + c^2) u w$ and $Q_2 = c(u^2 + w^2) - 2 \beta^2 v$, diagonalizing via Hadamard transform into the Jacobi intersection and satisfying all `128` quadratic differential (`theta_i(P+Q)*theta_j(P-Q)`), trilinear (`(P+Q, O, P, Q)`), and `16` canonical direct `4`-point trilinear Riemann relations for $P_1 + P_2 + P_3 = Q$ `[pcc:unverified]`.
- **Panel 1 exactness result:** Across `18` curves (`9` Hessian + `9` Mumford-L4 covering `p in {103, 307, 1009, 4099}` and `10..18b` primes `{1019, 4079, 16319, 65519, 262139}`), **`18,000 / 18,000` (`100.0%`)** random subgroup pairs pass exact curve equations, round-trip Weierstrass isomorphism, Hessian rotated addition, Jacobi Hadamard quadrics, and all `128` quadratic + trilinear Riemann identities (`0` failures) `[pcc:unverified]`.

## 2. Panel 2 — Head-to-Head `msolve 0.11.0` F4 Decomposition vs Weierstrass `S_4 / S_3` & Pollard Rho

On `p in {103, 307, 1009, 4099}` and `|B| in {4, 6, 8}` (`140` `msolve 0.11.0 -g 2 -v 2 -t 1 --signature-f4 0` runs total: `60` Hessian-family + `80` Mumford-family), **`140 / 140` (`100.0%`)** runs match exhaustive finite-base group-law enumeration identically `[pcc:unverified]`.

| Arm (Ambient Vars `N`) | `d_F4` (`|B|=4,6,8`) | Mean Peak Cells (`|B|=4`) | Mean Peak Cells (`|B|=6`) | Mean Peak Cells (`|B|=8`) | OLS Cells Exp | `|B|=8` Ratio vs `S_4` |
|---|---:|---:|---:|---:|---:|---:|
| `weierstrass_s4_monolithic` (`N=3`, H-curves) | `12, 14, 16` | `7,750` | `76,717` | `283,619` | `5.22` | `1.0x` |
| `weierstrass_s3_chained` (`N=4`, H-curves) | `7, 10, 12` | `22,420` | `145,734` | `700,245` | `4.94` | `2.47x` |
| `hessian_level3_chained` (`N=8`) | `6, 9, 11` | `2,591,142` | `20,409,687` | `89,927,544` | `5.12` | **`329.6x` (gmean)** |
| `weierstrass_s4_monolithic` (`N=3`, M-curves) | `12, 14, 16` | `7,750` | `75,530` | `294,246` | `5.27` | `1.0x` |
| `weierstrass_s3_chained` (`N=4`, M-curves) | `7, 10, 12` | `20,976` | `141,669` | `682,239` | `5.00` | `2.32x` |
| `mumford_level4_theta_quadric` (`N=9`) | `7, 9, 11` | `6,552,911` | `23,770,269` | `81,076,510` | `3.60` | **`286.6x` (gmean)** |
| `planted_theta_split_linear` (`N=9`, pos ctrl) | `4, 6, 8` | `24,806` | `160,792` | `453,238` | `4.22` | `1.54x` (`179x` below M-L4) |

- **Positive control confirmation:** Adding genuine degree-`1` linear theta-hyperplane cuts passing through the `3` planted summands (`planted_theta_split_linear`) drops `d_F4` by `3` full degrees on `20 / 20` runs (`7->4`, `9->6`, `11->8`), collapses peak Macaulay cells by `179x`–`264x` vs unguided `mumford_level4_theta_quadric`, and recovers `20 / 20` (`100.0%`) planted roots `[pcc:unverified]`.
- **Variable-inflation wall:** Despite lowering `d_F4` from `16` (`S_4`) to `11` (`hessian_level3_chained` and `mumford_level4_theta_quadric`), expanding ambient variables `N: 3 -> 8/9` inflates peak Macaulay cells by `329.6x` (Hessian) and `286.6x` (Mumford-L4) and slows `|B| = 8` wall time from `122–235 ms` (`S_4`) to `376–486 ms` (Hessian) and `462–610 ms` (Mumford-L4), yielding `0 / 8` falsifier wins `[pcc:unverified]`.
- **Gap to matched `W = 16` cycle-free Pollard rho:** On the exact same `8` Panel 2 prime-order subgroups (`N in {11..509}`, `30` trials each, `240 / 240` solved), Pollard rho averages `11.7–65.2` group ops and `0.011–0.041 ms` per solve—`> 3,000x` faster than a single `msolve` decomposition call `[pcc:unverified]`.

## 3. Panel 3 — Native Theta-Ratio Factor-Base Yield & Cold E2E Solves (`12..18b`)

Across `p in {4079, 16319, 65519, 262139}` (`8` curves, `2,000` random subgroup targets and `5` cardinality-matched uniform random subgroup nulls per curve), native Hessian `X/Z in [1..L]` (`Z in [-0.184, +0.164]`) and native Mumford `theta_1/theta_0 in [1..L]` (`Z in [-1.844, +1.639]`) intervals yield **`0 / 8`** curves with `|Z| >= 3.0`, matching uniform random subgroup subsets `[pcc:unverified]`. Weierstrass `x`-intervals score slightly below asymmetric random subsets (`Z in [-4.808, -0.299]`) solely because `x`-intervals are negation-closed (`±P`), introducing trivial `P + (-P) + P_k = P_k` collisions inside the pairwise sum table `[pcc:unverified]`.

| Curve (`bits`, `N`) | `|F|` | `hits_native` / `2000` | `hits_weier` / `2000` | `null_mean` | `Z_native` | Cold E2E (`ops` / `ms`) | Matched Rho (`ops30` / `ms`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Hessian `12b` (`1373`) | `15` | `786` | `652` | `785.8` | `+0.01` | `1,344` / `7.16` | `109.6` / `0.054` |
| Hessian `14b` (`5417`) | `24` | `770` | `686` | `777.0` | `-0.18` | `2,226` / `0.28` | `216.9` / `0.211` |
| Hessian `16b` (`21871`) | `38` | `722` | `652` | `723.8` | `-0.08` | `3,621` / `0.50` | `435.1` / `0.324` |
| Hessian `18b` (`87587`) | `46` | `356` | `326` | `353.2` | `+0.16` | `13,575` / `1.95` | `1,141.4` / `0.327` |
| Mumford4 `12b` (`509`) | `12` | `984` | `923` | `1069.6` | `-1.84` | `879` / `0.09` | `70.6` / `0.044` |
| Mumford4 `14b` (`2063`) | `17` | `797` | `657` | `761.4` | `+1.64` | `1,089` / `0.14` | `135.7` / `0.156` |
| Mumford4 `16b` (`8191`) | `27` | `714` | `704` | `710.4` | `+0.17` | `2,546` / `0.36` | `313.6` / `0.205` |
| Mumford4 `18b` (`32833`) | `43` | `690` | `658` | `707.8` | `-0.83` | `5,631` / `0.83` | `608.7` / `0.317` |

All **`8 / 8` (`100.0%`)** cold synthetic ECDLP targets recover the exact discrete logarithm `k mod N` (`[k]G == Q`), requiring `879–13,575` group ops (`8x–12x` more ops than matched `W = 16` Pollard rho even via pairwise lookup, and pricing `32–293` target trials through `msolve` F4 at `~460–610 ms/trial` adds `15–178 s` vs `0.04–0.33 ms` for Pollard rho) `[pcc:unverified]`.

## 4. Panel 4 — Core Lean 4 Formalization (`lean/ThetaRiemannF4.lean`)

`lean/ThetaRiemannF4.lean` builds cleanly in `2.41 s` under `leanprover/lean4:v4.34.1` with zero external dependencies, `0` incomplete proofs, standard axioms only (`propext`, `Classical.choice`, `Quot.sound`), and **`54` kernel-checked theorems** proving Hessian cubic symmetry and rotated doubling, Mumford–Jacobi `Q_1/Q_2` Hadamard diagonalization and modular `X(4)` `4`-torsion characterization, Riemann index-parity rationality under $\beta = b^2$, injective factor-base cardinality and `3`-point relation-set conservation, and strict Macaulay variable-inflation monotonicity (`100 * binom(19, 16) < binom(20, 12)` and `150 * binom(19, 16) < binom(20, 11)`) `[pcc:unverified]`.
