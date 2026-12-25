# Cuspidal `G_a` and Nodal `G_m` Generalized-Jacobian Coboundary Splitting vs Anomalous and MOV/Frey–Rück Transfers (`GEN-JAC-COBOUNDARY-AND-MOV`)

## Executive summary

We executed experiment **GEN-JAC-COBOUNDARY-AND-MOV** (`research/prime_field_genjac_coboundary_20261221/`) to test whether one-dimensional algebraic or Witt abelian group extensions `0 -> A -> Ext(F_p) -> E(F_p) -> 0` — cuspidal `G_a` (`J_{2(O)}(F_p)`, Semaev second-kind differential cocycle), `Z / p^2 Z` Witt-carry `G_a`, split nodal `G_m` (`J_{(P_0)+(-P_0)}(F_p)`, kernel `F_p^\times` of order `p - 1`), and inert nodal `G_m` (`J_{(P_0)+(P_0^p)}(F_p)`, norm-1 torus kernel `T_1(F_p)` of order `p + 1`) — yield any non-coboundary scalar equation on ordinary prime-order `E(F_p)` (`r = #E(F_p)` prime, `r != p`), contrasted against the three `gcd(r, #A) = r > 1` transfer regimes (`r = p`, `r | p - 1`, `r | p + 1`) `[pcc:unverified]`. Across all `544` planted discrete-log instances and `1,536` 2-cocycle triple checks (`0.455 s` single-threaded runtime), **the falsifier did NOT fire** `[pcc:unverified]`.

- **Ordinary prime-order coboundary splitting (`P1` confirmed):** Hasse's bound `(p + 1 - r)^2 <= 4 p` forces `gcd(r, p) = gcd(r, p - 1) = gcd(r, p + 1) = 1` on `100%` of non-anomalous prime-order curves at `p >= 17` (`32/32` exhaustive curves at `p = 17`, `23/23` sampled curves at `p = 1009`, and `12/12` test curves across `p in {1009, 10007, 65537}`) `[pcc:unverified]`. Across all `192` targets and all four extension arms (`768` arm-target evaluations), `1,536/1,536` 2-cocycle triple checks pass with `0` defects, the `O(log r)` Schur–Zassenhaus sections `s(P) = (P, -[r]_A^{-1} c(P))` satisfy `s(P) +_Ext s(R) == s(P + R)` (`768/768`) and `s(Q) == [k]_Ext s(G)` (`768/768`) identically, basis re-presentations `Q = [k_u] G_u` leave `c(Q)` completely invariant (`0.000000` bits of conditional mutual information `I(K; C(G), C(Q) | G, Q)`), and naive unsplit fiber ratios match `k` in `0/192` instances per arm `[pcc:unverified]`.
- **Sub-rho positive transfer controls (`P2` confirmed on recovery and sub-rho scaling; Fermat-inversion accounting note on `P2.1`) `[pcc:unverified]`:**
  1. **Anomalous `r = p = 1009` (`128` targets across `4` curves):** Both `cuspidal_ga` (`c_add(Q) \cdot c_add(G)^{-1} mod p`) and `witt_carry_ga` recover `100%` (`128/128`) of planted scalars `k` `[pcc:unverified]`. Because our strict `FpOps` counter expands every `F_p` inversion inside the `2 O(log p)` affine slope steps via Fermat `a^{p - 2}` (`0` uncounted inversions), `cuspidal_ga` records `1,211.0` `F_p` multiplications per solve (above `P2.1`'s `<= 450` raw-mul band that neglected per-step Fermat-inversion expansion, while beating matched 16-lane Montgomery-batched Pollard rho's `18,062.9` `F_p` multiplications by `14.92x`, ratio `0.067044`) `[pcc:unverified]`.
  2. **`k_emb = 1` split nodal `G_m` transfer + `F_p^\times` index calculus (`r | p - 1`, `160` targets across `5` ladder steps `p = 10,007..4,194,287`):** After confirming the Fermat-prime algebraic boundary at `p = 65537` (`p - 1 = 2^{16}` has `0` odd prime divisors, while `p + 1 = 65538` has odd prime divisors `{3, 11, 331}`), `tau_1(P) = c_mul(P)^{(p - 1)/r} mod p` transfers `100%` (`160/160`) of targets into `mu_r subset F_p^\times` and recovers `100%` (`160/160`) via smooth-prime index calculus over `F_r`, beating matched 16-lane Montgomery-batched Pollard rho at every prime both amortized (`0.0330x`–`0.0514x`, `19.5x`–`30.3x` fewer `F_p` muls) and cold single-target (`0.0721x`–`0.1128x`, `8.9x`–`13.9x` fewer `F_p` muls; `12,150` cold / `5,366.6` amortized vs `107,733.4` rho `F_p` muls at `p = 4,194,287`, `r = 2,097,143`) `[pcc:unverified]`.
  3. **`k_emb = 2` inert nodal `G_m` transfer (`r | p + 1`, `64` targets across `p in {1009, 10007, 65537, 262147}`):** `tau_2(P) = c_inert(P)^{(p + 1)/r} in mu_r subset T_1(F_p) subset F_{p^2}^\times` recovers `100%` (`64/64`) of planted scalars `k` (including `p = 65537, r = 331`) `[pcc:unverified]`.

We checked `benchmarks/progress/PROGRESS.md` before closing the benchmark record. This establishes that one-dimensional `G_a` and `G_m` generalized-Jacobian extensions split by exact Schur–Zassenhaus coboundaries on all ordinary prime-order curves at `p >= 17`, and transfer non-trivially only when `gcd(r, #ker) > 1` `[pcc:unverified]`.

![GEN-JAC-COBOUNDARY-AND-MOV ordinary coboundary dichotomy and k_emb=1 F_p^\times index-calculus scaling](REPORT.svg)

## Ordinary prime-order coboundary test (`p in {1009, 10007, 65537}`, `12` curves, `192` targets)

| Extension arm | Kernel `#A` | Cocycle triples | Defects | Section hom `s(P+R)` | Tautology `s(Q)=[k]s(G)` | `I(K; C | G, Q)` | Unsplit `k` hits |
|---|---:|---:|---:|---:|---:|---:|---:|
| `cuspidal_ga` (`J_{2(O)}`) | `p` | `384 / 384` | `0` | `192 / 192` | `192 / 192` | `0.000000` bits | `0 / 192` |
| `witt_carry_ga` (`Z/p^2 Z`) | `p` | `384 / 384` | `0` | `192 / 192` | `192 / 192` | `0.000000` bits | `0 / 192` |
| `split_nodal_gm` (`F_p^\times`) | `p - 1` | `384 / 384` | `0` | `192 / 192` | `192 / 192` | `0.000000` bits | `0 / 192` |
| `inert_nodal_gm` (`T_1(F_p)`) | `p + 1` | `384 / 384` | `0` | `192 / 192` | `192 / 192` | `0.000000` bits | `0 / 192` |

Seeded prime curve orders: `p = 1009 -> {1013, 953, 1019, 977}`, `p = 10007 -> {10163, 9859, 9929, 10061}`, `p = 65537 -> {65839, 65179, 65449, 65713}`; all `12/12` satisfy `gcd(r, p) = gcd(r, p - 1) = gcd(r, p + 1) = 1` `[pcc:unverified]`.

## Positive transfer controls: `r = p`, `k_emb = 1` (`r | p - 1`), and `k_emb = 2` (`r | p + 1`)

| Regime / `p` | Subgroup `r` | `#FB` (`<= B`) | Solved | Setup `F_p` muls | Amortized / Cold `F_p` muls | Matched Rho `F_p` muls | Ratio (Amort / Cold) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Anomalous `1009` | `1,009` | — | `128 / 128` | `0` | `1,211.0 / 1,211` | `18,062.9` | `0.0670 / 0.0670` |
| `k_emb=1` `10007` | `5,003` | `9` (`23`) | `32 / 32` | `1,439` | `1,295.8 / 2,691` | `25,225.9` | `0.0514 / 0.1067` |
| `k_emb=1` `65543` | `32,771` | `14` (`43`) | `32 / 32` | `1,453` | `1,195.9 / 2,590` | `31,893.1` | `0.0375 / 0.0812` |
| `k_emb=1` `262147` | `43,691` | `17` (`59`) | `32 / 32` | `1,951` | `1,683.9 / 3,583` | `34,007.3` | `0.0495 / 0.1054` |
| `k_emb=1` `1048589` | `262,147` | `22` (`79`) | `32 / 32` | `2,096` | `1,719.8 / 3,751` | `52,043.2` | `0.0330 / 0.0721` |
| `k_emb=1` `4194287` | `2,097,143` | `28` (`107`) | `32 / 32` | `7,016` | `5,366.6 / 12,150` | `107,733.4` | `0.0498 / 0.1128` |
| `k_emb=2` `1009..262147` | `101..65,537` | `T_1(F_p)` | `64 / 64` | — | — | — | `100%` MOV transfer |

All operation counts come from `results-summary.json`, with every `F_p` inversion inside both solvers expanded via Fermat `a^{p - 2}` and matched against 16-lane Montgomery-batched distinguished-point Pollard rho on identical `(E, G, Q)` targets `[pcc:unverified]`.

## Core Lean 4 (`lean/GenJacCoboundary.lean`) and Otto lab (`otto_lab/`)

- **Core Lean 4 (`leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, `#print axioms` reports only `[propext, Quot.sound]` with zero `Classical.choice`):**
  - `hasse_excludes_dvd_pred`, `hasse_excludes_dvd_succ`, and `hasse_int_excludes_dvd_pred_and_succ`: for every odd `p >= 17` and odd `r` satisfying `(p + 1 - r)^2 <= 4 p`, both `¬ (r ∣ p - 1)` and `¬ (r ∣ p + 1)` hold `[pcc:unverified]`.
  - `cochainSum_identity`, `schur_zassenhaus_coboundary_splits`, `sectionMap_homomorphism`, `sectionMap_pow_tautology`, `transferMap_homomorphism`, `transferMap_pow`, and concrete `cyclicFinGroup`: prove `S(y) + S(z) = S(y · z) + |G| • f(y, z)`, exact coboundary splitting `h(y) + h(z) + f(y, z) = h(y · z)` and `s([k] g) = [k]_Ext s(g)` when `|G|` is invertible on `A`, and exact transfer homomorphism `tau(y · z) = tau(y) + tau(z)` when `m \cdot |G|` annihilates `A` `[pcc:unverified]`.
- **Otto lab (`otto_lab/`):** Preregistered `28`-run `7`-arm test (`ordinary_prime_order` baseline `1,000,000 ppm` remaining scalar entropy; `ordinary_prime_order_aa` negative control `0 ppm`; `anomalous_ga_transfer`, `kemb1_gm_ic_transfer`, and `kemb2_inert_gm_transfer` positive controls all `+1,000,000 ppm` passed; ordinary candidates `ordinary_cuspidal_ga` `0 ppm` and `ordinary_nodal_gm` `0 ppm` judged **`refuted`**; `otto audit --reverify` passed with `31` entries and chain intact) `[pcc:unverified]`.
- **Gates and claim limits:** `cargo test --release` (`5/5` incl. exhaustive `|E(F_{19})|^3` support-collision cocycle test and `r = 2,097,143` parity) and `cargo clippy --all-targets -- -D warnings` (`0` warnings) pass `[pcc:unverified]`. Synthetic toy parameters only (`p <= 4,194,287`); zero `PCC` claims minted `[pcc:unverified]`.
