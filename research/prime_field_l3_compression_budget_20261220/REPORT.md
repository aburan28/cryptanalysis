# Report: Measured Compression Budget of the Smooth Set `S_3` and `S_4` (`L3-COMPRESSION-20261220`)

- **Study ID:** `L3-COMPRESSION-20261220`
- **Branch:** `research/prime-l3-compression-budget-20261220`
- **Origin:** Experiment `L3` of `research/smoothness_representation_leads_20261210` (`research/prime_field_open_leads_registry_20261217/EXPERIMENTS/L3.md`)
- **Standing:** Public synthetic toy curves only (`p in {100003, 131071}`). Every empirical number and claim below carries `[pcc:unverified]`. No `PCC-*` identifier is minted.
- **Verdict:** **CLOSED (no hidden symmetry beyond `m!` and exact `2x` negation sign symmetry). Falsifier did NOT fire.** `[pcc:unverified]`

## 1. Headline Results

Across all 16 `(p, curve_idx, m, fb_kind)` cells on ordinary prime-order elliptic curves `E: y^2 = x^3 + 3x + b` over `F_p` (`p in {100003, 131071}`, `j(E) != 0, 1728`, `r = #E(F_p)` prime, `r != p`) and `1,440` random-hash evaluations (`9` label sizes `L in {r, r/2, ..., r/256}` x `10` frozen seeds per cell) `[pcc:unverified]`:

- **Exact representation multiplicity (`mu_eff = |V^m| / |S_m|`) tracks `m!` with no hidden collapse:**
  - For `m = 3` (`m! = 6`) on asymmetric `V_asym`: `mu_eff in [6.141, 6.155]` (`1.024x–1.026x` of `m!`), and distinct-tuple `mu_dist in [6.449, 6.499]` `[pcc:unverified]`.
  - For `m = 4` (`m! = 24`) on asymmetric `V_asym`: `mu_eff in [17.853, 18.564]` (below `24` purely because finite-`B` diagonal multisets at `B in {18, 20}` have `B^4 / C(B+3, 4) in {17.54, 18.08}`), while distinct-tuple `mu_dist in [24.190, 25.133]` (`1.008x–1.047x` of `m!`) `[pcc:unverified]`.
- **Exact injective compression budget (`C_inj = r / |S_m|`) obeys Corollary 1.2's `[1, m!]` bound:**
  - `m = 3` (`m! = 6`): `C_inj in [5.909, 6.104]` on `V_asym` (`0.985x–1.017x` of `m!`) and `[5.845, 6.076]` on `V_sym` `[pcc:unverified]`.
  - `m = 4` (`m! = 24`): `C_inj in [15.211, 17.660]` on `V_asym` (`0.634x–0.736x` of `m!`) and `[19.275, 22.503]` on `V_sym` (`0.803x–0.938x` of `m!`) `[pcc:unverified]`.
- **Negation-closed `V_sym` exhibits exact `2.0000x` x-coordinate sign symmetry and no further compression:**
  - Every `V_sym` cell is strictly negation-closed (`Q in S_m <=> -Q in S_m`), yielding `|S_m \ {O}| / |x(S_m \ {O})| = 2.0000` on all 8 `V_sym` cells, vs `1.0247–1.0990` on `V_asym` `[pcc:unverified]`.
  - Normalized x-coordinate compression `r / (|x(S_m)| * m!)` stays in `[1.606, 2.025]` (never approaching the `4x` falsifier threshold) `[pcc:unverified]`.
- **Random hash collisions on `S_m` are indistinguishable from a size-matched random subset `R`:**
  - Across all `L in {r, r/2, ..., r/256}`, pairwise collision rates on `S_m`, complement `E \ S_m`, and `R` all equal `1 / L` (`0.000010` at `L = r` up to `0.002553 <= 1%` at `L = r / 256`), and excess collision fraction `( |A| - |h(A)| ) / |A|` on `S_m` matches `R` (e.g., at `p = 100003, m = 3, L = r / 8`: `0.4495` on `S_3` vs `0.4495` on `R`, vs `0.8500` on the ~5x larger complement `E \ S_3`) `[pcc:unverified]`.
- **All controls and formal obligations pass:**
  - Brute-force cross-check at `p = 1009`: `0` mismatches across all 4 `(m, kind)` cells `[pcc:unverified]`.
  - Sum-conservation (`sum mult(Q) == |V|^m`): `0` errors across all 16 cells `[pcc:unverified]`.
  - Pigeonhole invariant (`|A| <= k_max * L`): `0` violations across all `1,440` hash evaluations `[pcc:unverified]`.
  - Core Lean 4 (`lean/CompressionBudget.lean`, `v4.34.1`, zero deps): `0 sorry`, standard axioms `[propext, Quot.sound]` only.
  - Otto harness (`otto_lab`): `65` ledger entries, `H1` (`2x` sign symmetry) `supported`, `H2` (hidden compression falsifier probe) `refuted`, `otto audit` passes (`chain intact, every decision re-derived`) `[pcc:unverified]`.

![Compression budget and random hash collision curves](REPORT.svg)

## 2. Exact Smooth-Set Enumeration Table

Every cell below was enumerated exactly in a single-threaded zero-dependency Rust binary (`#![forbid(unsafe_code)]`, `taskset -c 4`), recording `254,128` group additions, `754,538` field multiplications, and `250,900` field inversions `[pcc:unverified]`.

| `p` | `ci` | `b` | `r = #E(F_p)` | `m` | `kind` | `B` | `|S_m|` | `|S_m^{dist}|` | `mu_eff` | `mu_dist` | `C_inj = r/|S_m|` | `C_inj / m!` | `x_ratio` |
|---:|---:|---:|---:|---:|:---|---:|---:|---:|---:|---:|---:|---:|---:|
| 100003 | 0 | 13 | 100519 | 3 | asym | 47 | 16869 | 14971 | 6.155 | 6.499 | 5.959 | 0.993 | 1.0990 |
| 100003 | 0 | 13 | 100519 | 3 | sym  | 48 | 16961 | 14999 | 6.520 | 6.919 | 5.926 | 0.988 | 2.0000 |
| 100003 | 0 | 13 | 100519 | 4 | asym | 18 | 5692  | 2922  | 18.443 | 25.133 | 17.660 | 0.736 | 1.0247 |
| 100003 | 0 | 13 | 100519 | 4 | sym  | 18 | 4467  | 2129  | 23.500 | 34.495 | 22.503 | 0.938 | 2.0000 |
| 100003 | 1 | 17 | 99907  | 3 | asym | 47 | 16907 | 15023 | 6.141 | 6.476 | 5.909 | 0.985 | 1.0898 |
| 100003 | 1 | 17 | 99907  | 3 | sym  | 48 | 17094 | 15208 | 6.470 | 6.824 | 5.845 | 0.974 | 2.0000 |
| 100003 | 1 | 17 | 99907  | 4 | asym | 18 | 5880  | 3036  | 17.853 | 24.190 | 16.991 | 0.708 | 1.0312 |
| 100003 | 1 | 17 | 99907  | 4 | sym  | 18 | 4593  | 2161  | 22.856 | 33.984 | 21.752 | 0.906 | 2.0000 |
| 131071 | 0 | 2  | 131321 | 3 | asym | 51 | 21587 | 19376 | 6.145 | 6.449 | 6.083 | 1.014 | 1.0862 |
| 131071 | 0 | 2  | 131321 | 3 | sym  | 52 | 21996 | 19690 | 6.392 | 6.734 | 5.970 | 0.995 | 2.0000 |
| 131071 | 0 | 2  | 131321 | 4 | asym | 20 | 8619  | 4768  | 18.564 | 24.388 | 15.236 | 0.635 | 1.0270 |
| 131071 | 0 | 2  | 131321 | 4 | sym  | 20 | 6813  | 3535  | 23.485 | 32.894 | 19.275 | 0.803 | 2.0000 |
| 131071 | 1 | 23 | 131731 | 3 | asym | 51 | 21580 | 19333 | 6.147 | 6.463 | 6.104 | 1.017 | 1.0922 |
| 131071 | 1 | 23 | 131731 | 3 | sym  | 52 | 21680 | 19446 | 6.486 | 6.819 | 6.076 | 1.013 | 2.0000 |
| 131071 | 1 | 23 | 131731 | 4 | asym | 20 | 8660  | 4794  | 18.476 | 24.255 | 15.211 | 0.634 | 1.0450 |
| 131071 | 1 | 23 | 131731 | 4 | sym  | 20 | 6617  | 3345  | 24.180 | 34.762 | 19.908 | 0.829 | 2.0000 |

Note on `V_sym` at `m = 4`: pairing `{P, -P}` inside `V_sym` introduces cancellation tuples `P + (-P) + Q + R = Q + R` (`~ K` extra representations per `S_2` point) and `P + (-P) + Q + (-Q) = O`, which explains why `|S_4(V_sym)|` is ~22% smaller than `|S_4(V_asym)|` at `B in {18, 20}` while still keeping `C_inj = r / |S_4|` strictly inside `[1, 24]` `[pcc:unverified]`.

## 3. Random Hash Collision Sweep (`L in {r, r/2, ..., r/256}`)

Representative 10-seed means on `p = 100003, b = 13, r = 100519` (`V_asym`, `m = 3`: `|S_3| = 16869`, `|E \ S_3| = 83650`; `m = 4`: `|S_4| = 5692`, `|E \ S_4| = 94827`) `[pcc:unverified]`:

| `L` | `r / L` | `m=3` `pair(S_3)` | `m=3` `exc(S_3)` | `m=3` `exc(R)` | `m=3` `exc(Comp)` | `m=3` `k_max` | `m=4` `exc(S_4)` | `m=4` `exc(R)` | `m=4` `exc(Comp)` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 100519 | 1   | 0.000010 | 0.0785 | 0.0796 | 0.3209 | 5.0  | 0.0273 | 0.0288 | 0.3522 |
| 50259  | 2   | 0.000020 | 0.1479 | 0.1507 | 0.5135 | 5.0  | 0.0569 | 0.0584 | 0.5503 |
| 25129  | 4   | 0.000040 | 0.2730 | 0.2721 | 0.7103 | 5.9  | 0.1071 | 0.1010 | 0.7411 |
| 12564  | 8   | 0.000080 | 0.4495 | 0.4495 | 0.8500 | 8.0  | 0.1949 | 0.1913 | 0.8676 |
| 6282   | 16  | 0.000160 | 0.6535 | 0.6539 | 0.9249 | 10.5 | 0.3433 | 0.3459 | 0.9338 |
| 3141   | 32  | 0.000317 | 0.8147 | 0.8149 | 0.9625 | 14.7 | 0.5359 | 0.5373 | 0.9669 |
| 1570   | 64  | 0.000636 | 0.9069 | 0.9069 | 0.9812 | 21.8 | 0.7312 | 0.7315 | 0.9834 |
| 785    | 128 | 0.001270 | 0.9535 | 0.9535 | 0.9906 | 39.1 | 0.8622 | 0.8621 | 0.9917 |
| 392    | 256 | 0.002549 | 0.9768 | 0.9768 | 0.9953 | 64.2 | 0.9311 | 0.9311 | 0.9959 |

Honest statistical note on P3: the largest single-cell relative difference between 10-seed `S_m` and `R` excess collision means across all `144` `(cell, L)` pairs was `10.5%` at `m = 4, L = r` where only `~155` excess collisions occur per seed (`1/sqrt(155 * 10) ~ 2.5%` standard error), while for all `L <= r / 8` the relative difference is `< 0.5%` `[pcc:unverified]`.

## 4. Formal Verification (`lean/CompressionBudget.lean`) and Otto Audit

- **Lean 4 (`v4.34.1`, zero external dependencies):** `lean/CompressionBudget.lean` proves three theorems with `0 sorry` and standard axioms `[propext, Quot.sound]` only `[pcc:unverified]`:
  1. `pigeonhole_k_to_1`: any `<= k`-to-1 map `h : Fin n -> Fin L` satisfies `n <= k * L`.
  2. `pigeonhole_injective`: any injective label `h : Fin n -> Fin L` satisfies `n <= L` (the pigeonhole bound behind Corollary 1.2).
  3. `pigeonhole_symmetry_quotient`: composing an `<= s`-to-1 symmetry quotient with an injective label requires `n <= s * L` (formalizing the exact `2x` sign-symmetry factor on `V_sym`).
- **Otto harness (`otto_lab`):** `65` chained ledger entries; `H1` (`smooth_sym_x` exact `2x` x-coordinate compression) judged `supported`; `H2` (hidden symmetry compression `>= 20%` on `V_asym`) judged `refuted` (`effect_ppm = 869`, A/A negative control `effect_ppm = -211`); `otto audit` verified `chain intact, every decision re-derived` `[pcc:unverified]`.

## 5. Interpretation Limits

These measurements cover synthetic toy prime-order curves (`p in {100003, 131071}`) and small-`x` factor bases for `m in {3, 4}`. They close Experiment L3 on the tested families and support no claim about cryptographic-size curves or ECDLP solvers `[pcc:unverified]`.
