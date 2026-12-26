# Experiment L11 Report: Split-Jacobian Pair Representation Mutual-Information Screen (`L11-SPLIT-JACOBIAN-MI-20261220`)

- **Study ID:** `L11-SPLIT-JACOBIAN-MI-20261220`
- **Branch:** `research/prime-l11-split-jacobian-mi-20261220`
- **Standing:** Public synthetic `(2,2)`-split bielliptic genus-2 curves over `F_p` (`p in {100003, 131071, 199999}`). Every empirical number and claim carries `[pcc:unverified]`. No `PCC-*` identifier is minted.
- **Verdict:** **Closure (negative for L11; falsifier did not fire)** `[pcc:unverified]`. Neither Richelot/Mumford 2-descent theta-null patterns (`theta_e1`, `theta_mumford`) nor `3`/`5`-division-polynomial Legendre/divisibility vectors (`div35`) leak arity-3 decomposability `1_{S_3}(R)` above the 200-permutation null (`null_p99`) on random-abscissa, small-`x`, or prime-order subgroup factor bases, while the planted 2-descent coset positive control achieves `0.417`–`0.430` unbiased bits (`10/10` seeds exceeding `null_p99` on all three primes) `[pcc:unverified]`.

## 1. Frozen Curves and Experimental Setup

All three curves were selected deterministically before measurement by scanning `1 <= s_1 < s_2 < s_3`, setting `a_i = s_i^2 mod p` so all six Weierstrass points `(+-s_i, 0)` of `C: y^2 = (x^2 - a_1)(x^2 - a_2)(x^2 - a_3)` are `F_p`-rational, and requiring `#E_1(F_p) = 4 * r` with `r` prime, `4 * r != p`, and `j(E_1) not in {0, 1728}` `[pcc:unverified]`.

| Prime `p` | Weierstrass roots `s` | `a = s^2` | `#E_1 = 4 * r` (`r` prime) | `#E_2` | `j(E_1)` | Factor base `B = ceil((6r)^{1/3})` |
| --- | --- | --- | --- | --- | --- | --- |
| `100003` | `[1, 2, 6]` | `[1, 4, 36]` | `99436 = 4 * 24859` | `100356` | `26820` | `54` |
| `131071` | `[1, 3, 4]` | `[1, 9, 16]` | `130828 = 4 * 32707` | `131124` | `78242` | `59` |
| `199999` | `[1, 3, 8]` | `[1, 9, 64]` | `200636 = 4 * 50159` | `200340` | `151073` | `68` |

For each prime and each of `10` deterministic seeds (`SEEDS.json`), `N = 4000` pairs `(P, Q) in C(F_p)^2` were sampled with `R = pi_1(P) + pi_1(Q) in E_1(F_p)`, exact `S_3(V)` membership was computed via an exact pair-sum table over `V`, and discrete mutual information `I(1_{S_3}; feature)` in bits was compared against a `200`-permutation null (`null_p99`) `[pcc:unverified]`.

## 2. Headline Mutual-Information Results (`[pcc:unverified]`)

Across all `27` non-planted `(prime, regime, arm)` cells (`random`, `smallx`, `subgroup_rand` x `theta_e1`, `theta_mumford`, `div35`), median `MI_raw <= null_p99` in `27/27` cells, and median unbiased MI is at most `0.001167` bits (`max` across all `270` draws is `0.003803` bits — over `13x` below the `0.05`-bit falsifier threshold) `[pcc:unverified]`.

| Prime `p` | Regime | `S_3` rate | `theta_e1` med raw / `p99` / unb (bits) | `theta_mumford` med raw / `p99` / unb (bits) | `div35` med raw / `p99` / unb (bits) |
| --- | --- | --- | --- | --- | --- |
| `100003` | `random` | `0.2410` | `0.000548` / `0.001886` / `0.000019` | `0.005441` / `0.009383` / `0.000000` | `0.000743` / `0.001995` / `0.000189` |
| `100003` | `smallx` | `0.2424` | `0.000562` / `0.001864` / `0.000050` | `0.005539` / `0.009490` / `0.000013` | `0.000250` / `0.001850` / `0.000000` |
| `100003` | `subgroup_rand` | `0.6728` | `0.000000` / `0.000000` / `0.000000` | `0.001198` / `0.003105` / `0.000000` | `0.000352` / `0.002070` / `0.000000` |
| `100003` | `planted_coset` | `0.1705` | **`0.430720`** / `0.001973` / **`0.430210`** | **`0.431226`** / `0.009139` / **`0.425563`** | `0.000452` / `0.001868` / `0.000000` |
| `131071` | `random` | `0.2348` | `0.000691` / `0.001866` / `0.000118` | `0.006005` / `0.009354` / `0.000413` | `0.000422` / `0.001975` / `0.000000` |
| `131071` | `smallx` | `0.2424` | `0.000636` / `0.001766` / `0.000077` | `0.005102` / `0.009341` / `0.000000` | `0.000359` / `0.001961` / `0.000000` |
| `131071` | `subgroup_rand` | `0.6655` | `0.000000` / `0.000000` / `0.000000` | `0.001234` / `0.003079` / `0.000060` | `0.000555` / `0.002018` / `0.000024` |
| `131071` | `planted_coset` | `0.1655` | **`0.421719`** / `0.001924` / **`0.421122`** | **`0.423098`** / `0.009525` / **`0.417396`** | `0.000320` / `0.001976` / `0.000000` |
| `199999` | `random` | `0.2358` | `0.000403` / `0.001789` / `0.000038` | `0.005375` / `0.009322` / `0.000000` | `0.000324` / `0.002057` / `0.000000` |
| `199999` | `smallx` | `0.2382` | `0.000865` / `0.001881` / `0.000341` | `0.006808` / `0.009509` / `0.001167` | `0.000560` / `0.002018` / `0.000041` |
| `199999` | `subgroup_rand` | `0.6626` | `0.000000` / `0.000000` / `0.000000` | `0.001233` / `0.003246` / `0.000044` | `0.000240` / `0.001954` / `0.000000` |
| `199999` | `planted_coset` | `0.1682` | **`0.421993`** / `0.002032` / **`0.421445`** | **`0.423905`** / `0.009117` / **`0.418195`** | `0.000625` / `0.001990` / `0.000060` |

## 3. Predictions, Controls, Otto Harness, and Exact Cost Accounting

- **P1 (null MI across non-planted regimes):** **PASS** (`27/27` cells have median `MI_raw <= null_p99` and `MI_unbiased < 0.05` bits; A/A shuffled median unbiased MI is `0.000587 / 0.000882 / 0.000206` bits) `[pcc:unverified]`.
- **P2 (planted 2-descent coset positive control):** **PASS** (`theta_e1` and `theta_mumford` reach `0.417`–`0.430` unbiased bits with `10/10` seeds exceeding `null_p99` on all three primes, matching the analytical prediction `h_2(q/4) - (1/4) h_2(q) ~ 0.42` bits; `div35` remains `<= 0.000060` unbiased bits, confirming orthogonality of `3`/`5`-divisibility to the `2`-descent coset) `[pcc:unverified]`.
- **P3 (exactness & Lean verification):** **PASS** (`0` curve, projection, or division-polynomial torsion violations across `240,000` sampled target pairs; `cargo test --release` passes `5/5`; `cargo clippy --all-targets -- -D warnings` passes with `0` warnings) `[pcc:unverified]`.
- **Otto harness (`otto_lab/`):** `180/180` runs executed, `183` ledger entries, `otto audit` reports `chain intact, every decision re-derived` (head `sha256:b5ef362e052422f241ed10f71ecbb51200efc0963c099e994270115308d82480`). Mechanical `otto judge` outcome: **`refuted`** for the leakage hypothesis (`aa` negative control `-28090` ppm passed; `planted` positive control `+27211627` ppm passed; `theta_mumford` `+3725` ppm, `smallx_theta_mumford` `-5417` ppm, `div35` `-325180` ppm all killed) `[pcc:unverified]`.
- **Counted arithmetic cost (10 seeds per prime):** `S_3` membership used `6.47M / 7.10M / 8.20M` group adds (`19.4M / 21.3M / 24.6M` `F_p` muls, `6.47M / 7.10M / 8.20M` `F_p` invs); Mumford evaluation used `480,000` `F_p` muls per prime; `div35` evaluation used `2,240,000` `F_p` muls per prime; total wall time `6883 ms` `[pcc:unverified]`.

## 4. Formal Verification (`lean/SplitJacobian.lean`)

`SplitJacobian.lean` (core Lean 4, `leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, **zero axioms** via `#print axioms`) formally establishes over any commutative ring `R` `[pcc:unverified]`:
1. `pi1_maps_C_to_E1`: `pi_1(x, y) = (x^2, y)` maps `C: y^2 = (x^2 - a_1)(x^2 - a_2)(x^2 - a_3)` onto `E_1: Y^2 = (X - a_1)(X - a_2)(X - a_3)` `[pcc:unverified]`.
2. `pi2_maps_C_to_E2`: `pi_2(x, y) = (x^2, x y)` maps `C` onto `E_2: Y^2 = X(X - a_1)(X - a_2)(X - a_3)` `[pcc:unverified]`.
3. `richelot_product_is_square_on_C` and `descent_product_is_square_on_E1`: the product of the three Richelot factors is a square `y^2` on `C` (and `Y^2` on `E_1`) `[pcc:unverified]`.
4. `biellipticInv_preserves_C`, `biellipticInv_pi1_invariant`, and `biellipticInv_pi2_negates_y`: the bielliptic involution `iota(x, y) = (-x, y)` preserves `C`, leaves `pi_1` invariant, and negates the `Y`-coordinate of `pi_2` `[pcc:unverified]`.
5. `mumford_weierstrass_pair_product`: for `u(w) = (w - x_P)(w - x_Q)` and `a = s^2`, `u(s) * u(-s) = (x_P^2 - a)(x_Q^2 - a)` `[pcc:unverified]`.

## 5. Interpretation Limits

This is a toy-tier screen at `p in {100003, 131071, 199999}` on three `(2,2)`-split bielliptic genus-2 curves with `B = ceil((6r)^{1/3})`. It closes L11 for the tested theta-null / Mumford Weierstrass character and `3`/`5`-divisibility features on balanced random, small-`x`, and prime-order subgroup factor bases; no sub-rho ECDLP claim is made `[pcc:unverified]`.
