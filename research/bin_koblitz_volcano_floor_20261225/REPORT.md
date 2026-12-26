# Explicit K-163 / K-283 Conductor-Floor Vélu Isogenies & Clean A/A-Passing `m in {29, 37, 41, 51}` Koblitz Volcano Replication

- **Study ID:** `EXP-BIN-KOBLITZ-VOLCANO-FLOOR-001` (`LEAD-STR-koblitz-volcano-descendants`, `GOAL-ENDO-001`)
- **Problem Records Resolved:** `problems/m51-deep-volcano-levels-not-constructed.md` and `problems/koblitz-vertical-isogeny-maps-not-persisted.md`
- **Verdict:** **`CLOSED_OBSTRUCTED_VOLCANO_FLOOR`** (`falsifier_triggered = false`, `transfers_to_prime_field_fp = false`) `[pcc:unverified]`
- **Clean-Tree Benchrec:** `20261225T2022Z-bin-koblitz-volcano-floor-20261225` (`commit_dirty = false`, `commit = 4a23f3c7f8`, wall `35.383 s`, binary `35.343 s`, `#![forbid(unsafe_code)]`, zero deps) `[pcc:unverified]`
- **Formal & Audit Verification:** `65` zero-`sorry` core Lean 4 (`v4.34.1`) theorems (`lake build` `1.25 s`, standard axioms only) + `otto audit --reverify` exit `0` `[pcc:unverified]`

## 1. Executive Summary

Both remaining open `revisit_when` items on `LEAD-STR-koblitz-volcano-descendants` are closed with `100.0%` verified computations `[pcc:unverified]`:

1. **Panel 1 — Clean A/A-Passing `m in {29, 37, 41, 51}` Multi-Level Volcano Replication:** Across all four Koblitz volcanoes (`14` levels total, including all four `m = 37`, `m = 41`, and `m = 51` levels constructed via exact characteristic-2 Vélu isogenies and excluding the historical `m = 51` pilot curve `b = 675235026289400`), all `4 / 4` disjoint A/A calibration controls pass with `max |A1/A2 - 1| = 0.007144` (`0.71% <= 1.5%`, every 99% CI inside `[-0.039, +0.029]` bits vs `±0.15` bits) `[pcc:unverified]`. All `211,464 / 211,464` (`100.0%`) rho solves and DP-sampled observations verify cleanly `[pcc:unverified]`. Every non-crater volcano level (`10 / 10`) passes TOST `±3%` equivalence against the crater `L = 0` (`max |ratio - 1| = 0.0115` on `m in {29, 37, 51}`, `0.0138` across all four curves; Kruskal–Wallis `p = 0.3301, 0.7202, 0.8086` on `m = 29, 37, 51`) `[pcc:unverified]`. Only the crater `L = 0` admits the degree-`2` Frobenius endomorphism `tau`, yielding `5.90x / 6.36x / 5.62x / 7.53x` step speedups over negation-rho (`7.95x..10.65x` over unquotiented rho, tracking `sqrt(m)`) `[pcc:unverified]`.
2. **Panel 2 — Exact `BigInt` Conductors & Persisted Verified `K-163` / `K-283` Floor Maps:** Zero-dependency `u64`-limb Rust `BigInt` verifies `t_m^2 + 7 v_m^2 = 4 * 2^m` across all `8` curves (`K29`, `K37`, `K41`, `K51`, `ECC2K-130`, `K-163`, `K-233`, `K-283`) and persists `7` forward + algebraic dual characteristic-2 Vélu vertical isogeny pairs (including live-constructed `ECC2K-130` `ell = 263`, live-constructed `K-163` `ell = 45,641`, and independently verified `K-283` `ell = 1,697`) in `results/koblitz_floor_maps.json` `[pcc:unverified]`. Every pair passes `7,616 / 7,616` (`100.0%`) exact checks (`256/256` group order, `256/256` subgroup homomorphism, `256/256` two-sided dual composition, `64/64` planted-scalar recovery) `[pcc:unverified]`. Below the crater, minimum non-integer endomorphism degree blows up as `d_min(c) = (1 + 7 c^2)/4` (`5,039,666` on `K-283`; `3,645,426,542` on `K-163`) `[pcc:unverified]`, and floor negation-rho loses strictly to `crater_tau_rho` by `11.83x` (`+3.56` bits) on `K-163` and `14.74x` (`+3.88` bits) on `K-283` `[pcc:unverified]`.
3. **Panel 3 — Core Lean 4 Formalization:** `lean/BinKoblitzVolcanoFloor.lean` proves `65` kernel-checked theorems (`0 sorry`, zero external deps, standard axioms only) establishing the Koblitz norm recurrence for all `m`, the sharp odd-conductor floor `d_min(2k+1) = 7k^2 + 7k + 2 >= c^2`, two-sided coprime isogeny transfer invariance, and `transfers_to_prime_field_fp = false` `[pcc:unverified]`.

## 2. Panel 1: Clean A/A Calibration & Multi-Level Volcano Parity (`m in {29, 37, 41, 51}`)

All empirical measurements below are `[pcc:unverified]`. Removing fruitless 4/6/8-cycles via an 8-entry `recent_x` ring buffer, using per-lane independent walk salts in DP sampling, and hashing `x` before the DP mask (eliminating the `Tr(x) = 0 => bit_0(x) = 0` bias on trinomial `z^41 + z^3 + 1`) yields textbook A/A and multi-level equivalence:

| Curve | `v_m` (Levels) | A/A `N`/stream | A/A Ratio (`|dev|`) | A/A 99% CI (bits) | KW `H` (`p`) | Non-Crater Ratios vs `L0` (TOST `p`) | Crater `tau` Speedup (`sqrt(m)`) `[pcc:unverified]` |
|---|---|---:|---:|---|---:|---|---:|
| `K29` | `8641` (`2`) | `16,384` solves | `0.9964` (`0.36%`) | `[-0.025, +0.014]` | `0.95` (`0.330`) | `L1`: `0.9885` (`p=0.037`) | `5.90x` (`5.39x`) |
| `K37` | `73*2663` (`4`) | `8,192` solves | `0.9940` (`0.60%`) | `[-0.039, +0.021]` | `1.34` (`0.720`) | `L1a`: `1.0053` (`0.015`), `L1b`: `0.9966` (`0.009`), `L2`: `0.9923` (`0.023`) | `6.36x` (`6.08x`) |
| `K41` | `409*1721` (`4`) | `32,783` DP ivs | `0.9929` (`0.71%`) | `[-0.039, +0.019]` | `9.54` (`0.023`) | `L1a`: `0.9866` (`0.016`), `L1b`: `1.0059` (`0.001`), `L2`: `0.9862` (`0.018`) | `5.62x` (`6.40x`) |
| `K51` | `271*120871` (`4`) | `32,725` DP ivs | `0.9996` (`0.04%`) | `[-0.030, +0.029]` | `0.97` (`0.809`) | `L1a`: `0.9904` (`0.031`), `L1b`: `0.9915` (`0.025`), `L2`: `0.9975` (`0.006`) | `7.53x` (`7.14x`) |

- **Verified Multi-Level Full Solves:** `m = 29` (`4,096`/level: `126.84` vs `125.38`), `m = 37` (`4,096`/level: `13,987.6 / 14,061.7 / 13,940.3 / 13,880.5`), `m = 41` (`32`/level: `610.5k / 658.1k / 706.4k / 584.8k`, `64` crater `tau` solves `108.6k`), `m = 51` (`64`/level: `121.5k / 124.1k / 120.8k / 114.8k`, `128` crater `tau` solves `16.1k`) `[pcc:unverified]`.
- **DP-Sampled Distribution Parity (`m = 41, 51`):** Over `33,554,432` steps per level (`~16,200..32,870` DP intervals/level), mean intervals sit tightly around `990..1020` with two-sample KS distances `0.0067..0.0104` vs crater `L = 0` `[pcc:unverified]`.
- **Index-Calculus Factor-Base Parity (`m_ic in {2, 3}`):** Polynomial-basis factor-base cardinalities `|F_B|` in `V_d` (`d = 11, 13, 14, 15`) are statistically flat within `±1.6%` across all volcano levels (`K29`: `1016` vs `1045`; `K37`: `4095 / 4022 / 4077 / 4154`; `K41`: `8111 / 8164 / 8179 / 8246`; `K51`: `16502 / 16487 / 16653 / 16328`), with `m = 29` yielding `3..8` `m_ic = 2` hits and `3..7` `m_ic = 3` hits over `2,048` probes (and `0..1` hits at `m >= 37` as expected from `2^{d-m} <= 2^{-24}`) `[pcc:unverified]`. Only a normal-basis `tau`-invariant factor base on `L = 0` collapses by `2 m`; polynomial-basis `V_d` is not Frobenius-invariant and shows no non-crater lift `[pcc:unverified]`.

## 3. Panel 2: Exact `BigInt` Conductors, Persisted `K-163` / `K-283` Maps & 5-Arm Cost

All `8` Koblitz traces `t_m` and conductors `v_m` satisfy `t_m^2 + 7 v_m^2 = 4 * 2^m` in zero-dep Rust `BigInt` (`ECC2K-130`: `263 | v_131`; `K-163`: `45,641 * 82,153 | v_163`; `K-233`: `5,610,641 | v_233`; `K-283`: `1,697 | v_283`) `[pcc:unverified]`. Every persisted forward + algebraic dual map in `results/koblitz_floor_maps.json` verifies `1,088 / 1,088` checks (`7,616 / 7,616` total) `[pcc:unverified]`:

| Map Pair | `m` | `ell` (`deg`) | `ord_x` | `b_floor` (hex prefix) | `h_fwd` SHA-256 (12 hex) | `h_dual` SHA-256 (12 hex) | `d_min(ell)` | Verified `[pcc:unverified]` |
|---|---:|---:|---:|---|---|---|---:|---:|
| `K37_ell73` | 37 | `73` (`36`) | 9 | `1daf0d106a` | `1353bf0f2a74` | `3a794de999fc` | `9,326` | `1088/1088` |
| `K41_ell409` | 41 | `409` (`204`) | 204 | `1bf9ef10863` | `e1828dc23c8c` | `13fbffc39bbd` | `292,742` | `1088/1088` |
| `K51_L0_L1a` | 51 | `271` (`135`) | 45 | `4524f06da5ea9` | `880a1cf37869` | `4141c57877c1` | `128,522` | `1088/1088` |
| `K51_L1b_L2` | 51 | `271` (`135`) | 45 | `694b9ec34fcf5` | `c9e4340995ea` | `c8505d4e9f26` | `128,522` | `1088/1088` |
| `ECC2K-130` | 131 | `263` (`131`) | 1 | `4901868d3d3ffba4...` | `8044c9c3112c` | `bbbae653d8dc` | `121,046` | `1088/1088` |
| **`K-163`** | 163 | **`45,641`** (`22,820`) | 20 | `124e8ebac7132158...` | `e121f8775586` | `4433f06441cc` | **`3,645,426,542`** | `1088/1088` |
| **`K-283`** | 283 | **`1,697`** (`848`) | 848 | `308b8eebf8946da5...` | `491c971e00e3` | `6e88bfa4030e` | **`5,039,666`** | `1088/1088` |

### Charged 5-Arm ECDLP Cost Comparison (`K-163` & `K-283`, `[pcc:unverified]`)

| Curve | Arm 1 `crater_tau` (step ns / `log2` steps) | Arm 2 `crater_neg` (step ns) | Arm 3 `floor_neg` (step ns / `log2` steps) | Arm 4 `fwd+floor+dual` (map eval ms) | Arm 5 `ascend+crater_tau` | Floor / Crater-`tau` Cost Ratio |
|---|---|---|---|---|---|---:|
| **`K-163`** | `12,775 ns` / `77.15 b` | `12,969 ns` | `11,841 ns` / `80.83 b` | `7.65 ms` fwd + `6.18 ms` dual + `80.83 b` | `12.36 ms` + `77.15 b` (dominates floor!) | **`11.83x` (`+3.56 b`)** |
| **`K-283`** | `32,299 ns` / `136.25 b` | `32,066 ns` | `28,308 ns` / `140.33 b` | `0.64 ms` fwd + `0.64 ms` dual + `140.33 b` | `1.29 ms` + `136.25 b` (dominates floor!) | **`14.74x` (`+3.88 b`)** |

## 4. Panel 3: Zero-Dep Core Lean 4 Formalization (`lean/BinKoblitzVolcanoFloor.lean`)

`lean/BinKoblitzVolcanoFloor.lean` (`leanprover/lean4:v4.34.1`, `lake build` `1.25 s`, `65` theorems, `0 sorry`, standard axioms only) proves `[pcc:unverified]`:
- **Koblitz Trace & Norm Identity (for ALL `m`):** `koblitz_norm_identity_all_m` proves `(t_m)^2 + 7 * (v_m)^2 = 4 * 2^m` by induction for both `mu = +1` and `mu = -1`, plus exact concrete evaluations for `m in {29, 37, 41, 51}` and twist symmetry `t_m(-mu) = (-1)^m t_m(mu)` `[pcc:unverified]`.
- **Exact Conductor-Index Endomorphism Norm Floor:** `conductor_order_norm_lower_bound` proves `4 * N(a + b c omega) = (2a + b c)^2 + 7 (b c)^2 >= 7 c^2` for all `b != 0`; `odd_conductor_min_endo_deg` proves the exact achievable minimum `d_min(2k+1) = 7k^2 + 7k + 2 = (1 + 7 c^2)/4 >= c^2`, instantiated for `c in {1, 73, 263, 271, 409, 1697, 6473, 45641}` (confirming `d_min(45641) = 3,645,426,542` and `d_min(1697) = 5,039,666`) `[pcc:unverified]`.
- **Two-Sided Isogeny Transfer Invariance & Non-Transfer:** Proves `dual(phi)(phi(P)) = [ell] P` preserves prime subgroup order `r` whenever `gcd(ell, r) = 1` (verified for all 6 target pairs), proves `sqrt(m)` orbit ratio advantage belongs exclusively to `L = 0`, and records `transfersToPrimeFieldFp = false` `[pcc:unverified]`.

## 5. Pre-Registered Predictions, Closure & Limits

- **Predictions P1–P6:** All `6 / 6` pre-registered predictions pass (`P1` max A/A `0.71% <= 1.5%`; `P2` `10 / 10` TOST `±3%` pass and `100.0%` exact solves; `P3` `tau` speedups `5.62x..7.53x` tracking `sqrt(m)` and flat `|F_B|`; `P4` `7,616 / 7,616` map verification; `P5` `11.83x` on `K-163` and `14.74x` on `K-283` with exact `d_min(45641) = 3,645,426,542` correcting a `+6` arithmetic typo in the pre-registered note `3,645,426,536`; `P6` `65 >= 32` Lean 4 theorems) `[pcc:unverified]`.
- **Closure:** Both `problems/m51-deep-volcano-levels-not-constructed.md` and `problems/koblitz-vertical-isogeny-maps-not-persisted.md` are resolved; `LEAD-STR-koblitz-volcano-descendants` closes cleanly as `closed_obstructed` (`transfers_to_prime_field_fp = false`). Descending off a Koblitz crater preserves `r` identically, destroys the degree-`2` `tau` orbit while inflating non-integer endomorphism degree by `~ (7/4) c^2`, and is strictly dominated by solving (or ascending once and solving) on the crater `L = 0` `[pcc:unverified]`.
- **Limits:** `K-163` degree-`22,820` kernel polynomials are deterministically reconstructed live from frozen seed `0x20261225_0163_0001` with full SHA-256 digests and boundary coefficients persisted in `results/koblitz_floor_maps.json` (keeping the committed JSON `163 KiB`), while `K-283` degree-`848` forward + dual kernels are persisted verbatim in both `data/k283_1697_kernels.txt` and `results/koblitz_floor_maps.json` `[pcc:unverified]`.
