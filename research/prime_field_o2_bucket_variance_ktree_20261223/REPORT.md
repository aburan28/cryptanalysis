# PRIME-O2-BUCKET-VARIANCE-KTREE-20261223: O2 Relative Bucket Variance W & 4-List Wagner k-Tree ECDLP Audit

**Standing & Scope:** All empirical figures below are shared-host measurements on synthetic prime-order Short Weierstrass curves (`12b..20b`) tagged `[pcc:unverified]`. Zero `PCC-*` IDs are minted; no sub-rho public ECDLP attack or deployed-target claim is made.

**Verdict:** **`SMALL-W-CONFIRMED-KTREE-BARRIER-CLOSED`** (`falsifier_triggered = false`, `stage0_windows_passed = true`, `0` direct-vs-NTT mismatches, `1024/1024` checked ECDLP recoveries, `34` Lean 4 theorems with `0 sorry`, clean-tree suite wall time `57.991 s` / `benchrec` `58.139 s` < `60 s` gate) `[pcc:unverified]`.

## 1. Executive Summary & Decision Gate

This study resolves `LEAD-EXO-four-list-ktree-join`, `H-ECDLP-2ade73`, and `IDEA-20260904-f7d47d` across three linked components `[pcc:unverified]`:

- **Stage-0 Calibration Reproduction (`p = 65539, a = 0, b = 11, N = 65287, M = 40`):** Exact whole-group `N^2 = 4,262,392,369`-pair 64-bit NTT hits every frozen `H-ECDLP-2ade73` window: `interval_x` `M * max_d delta_d = 1.00232` (`[1.001, 1.004]`) and `G = 1.08409` (`[1.082, 1.086]`); `residue_x` `M * max_d delta_d = 1.00299` and `G = 1.08398`; `sha256_str_x` `G = 1.08207` (`[1.080, 1.084]`); `planted_dlog_interval_posctrl` `G = 20.01225` (`[20.00, 20.03]`) `[pcc:unverified]`.
- **Part A (`SMALL-W` Closure Across `24` Curves, `13b..20b`, `1,008` Exact Cells):** All three covered public coordinate/character families follow combinatorial decay `W = Theta(M / p)` (`beta_p ~ -1.0`), yielding operating-point `M * W` decay `gamma_MW < -0.21 < 0` and Weil-normalized exponents `a_eff = 3 * gamma_MW + 1/2` strictly below `0.50`: `interval_x` `a_eff = -0.5400` (`95%` CI `[-0.6589, -0.4211]`), `residue_x` `a_eff = -0.4721` (`[-0.6323, -0.3119]`), and `quad_char_signed_y` `a_eff = -0.1358` (`[-0.3542, +0.0826]`) `[pcc:unverified]`. Both positive controls fire orthogonally at `20b` (`M = 102`): `planted_dlog_interval_posctrl` achieves `V_unif = 2500.005` (`2.71e7x` null) while `planted_selective_b0_posctrl` achieves `W = 1.0766` (`11,667x` null, `a_eff = +2.2370`, `LARGE-W`) `[pcc:unverified]`.
- **Part B (End-to-End 4-List Wagner `k`-Tree ECDLP Audit, `14b..20b`, `1024/1024` Checked Solves):** On canonical `L = ceil(2 N^{1/3}), M = round(N^{1/3})` (`48` instances/prime), coordinate-filtered `wagner_4tree_interval_x` pays the unfiltered `M`-retry barrier (`ops30` slope `0.8823`) and loses to `W = 16` `cyclefree_pollard_rho` at every prime (`61.2x` at `14b` rising to **`561.30x`** at `20b`, `6,044,432` vs `10,769` `ops30`, `67.871 ms` vs `0.088 ms`) `[pcc:unverified]`. By contrast, `wagner_4tree_planted_dlog` on the identical tree achieves sub-rho `ops30` slope `0.2144` (`[0.1922, 0.2366] < 0.42`) and uses `0.693x` `cyclefree_pollard_rho` `ops30` at `20b` (`7,467` vs `10,769` `ops30`) `[pcc:unverified]`.
- **Part C (Core Zero-Dep Lean 4 Formalization):** `lean/O2BucketVarianceKTree.lean` (`leanprover/lean4:v4.34.1`) checks `34` theorems with `0 sorry` and standard axioms only (`propext`, `Classical.choice`, `Quot.sound`) `[pcc:unverified]`.

![Operating-point M*W and 4-list Wagner k-tree ECDLP audit](REPORT.svg)

## 2. Stage-0 Frozen Calibration Fixture (`p = 65539, N = 65287, M = 40`)

Whole-group exact 64-bit NTT (`P_ntt = 29 * 2^57 + 1`) and non-identity `(E(F_p)^#)^2` cross-check (`ni_G`) on `E_0/F_{65539}: y^2 = x^3 + 11` (`G_0 = (2, 29831)`) `[pcc:unverified]`:

| Arm (`M = 40`) | `M * delta_0` | `M * max_d delta_d` | `G = M max pi_c` | `G_CS` | `W` | `V_unif` | `ni_G` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `interval_x` | `0.99911` | `1.00232` | `1.08409` | `1.21112` | `1.088e-3` | `0.00110` | `1.08413` |
| `residue_x` | `1.00299` | `1.00299` | `1.08398` | `1.22584` | `1.247e-3` | `0.00126` | `1.08401` |
| `sha256_str_x` | `1.00070` | `1.00103` | `1.08207` | `1.21890` | `1.197e-3` | `0.00120` | `1.08210` |
| `sha_feistel_null` | `1.00025` | `1.00104` | `1.05238` | `1.13061` | `4.188e-4` | `0.00042` | `1.05232` |
| `marginal_shuffle_null` | `1.00005` | `1.00125` | `1.05198` | `1.16386` | `6.714e-4` | `0.00067` | `1.05201` |
| `orbit_shuffle_diag` | `1.00121` | `1.00121` | `1.05306` | `1.16393` | `6.721e-4` | `0.00067` | `1.05309` |
| `planted_dlog_interval_posctrl` | `20.00031` | `20.00031` | `20.01225` | `20.04503` | `1.250e-7` | `361.01169` | `20.01225` |
| `planted_selective_b0_posctrl` | `3.95907` | `3.95907` | `10.97612` | `23.98135` | `6.394e-1` | `18.77747` | `10.97523` |

Exact `M x M x M` Parseval tensor evaluation on Stage-0 `interval_x` yields `G_quasi = 1.07499` and `G_mle = 1.07000`, showing zero hidden Latin-square or unconstrained pairwise gain `[pcc:unverified]`.

## 3. Part A: Exact `13b..20b` Relative Bucket Variance `W` Scaling (`24` Curves)

2D OLS (`ln W = beta_0 + alpha_M ln M + beta_p ln p` across fixed `M in {16, 32, 40, 64}`) and operating-point 1D OLS (`M = round(p^{1/3})`, `a_eff = 3 * gamma_MW + 1/2`), plus `20b` operating-point means (`M = 102`, `M = 32` for `quad_char_signed_y`) `[pcc:unverified]`:

| Filter Arm | `alpha_M` | `beta_p` | `R^2` (2D) | `gamma_W` | `gamma_MW` | `a_eff` (`95%` CI) | `20b` `W` | `20b` `G` | Class |
|---|---:|---:|---:|---:|---:|---|---:|---:|---|
| `interval_x` | `+0.9822` | `-1.0189` | `0.9835` | `-0.6834` | `-0.3467` | `-0.5400` `[-0.659, -0.421]` | `1.501e-4` | `1.0419` | `SMALL-W` |
| `residue_x` | `+0.9973` | `-0.9969` | `0.9779` | `-0.6607` | `-0.3240` | `-0.4721` `[-0.632, -0.312]` | `1.527e-4` | `1.0410` | `SMALL-W` |
| `quad_char_signed_y` | `+1.4115` | `-0.8786` | `0.9399` | `-0.5453` | `-0.2119` | `-0.1358` `[-0.354, +0.083]` | `2.868e-5` | `1.0121` | `SMALL-W` |
| `sha_x_even_diag` | `+1.1419` | `-0.9693` | `0.9769` | `-0.6403` | `-0.3035` | `-0.4106` `[-0.582, -0.240]` | `1.951e-4` | `1.0397` | `EVEN-FLOOR` |
| `sha_feistel_null` | `+1.1314` | `-1.0397` | `0.9774` | `-0.6032` | `-0.2665` | `-0.2995` `[-0.449, -0.150]` | `9.227e-5` | `1.0221` | `(x,y)-NULL` |
| `marginal_shuffle_null` | `+1.0524` | `-1.0242` | `0.9743` | `-0.6593` | `-0.3226` | `-0.4678` `[-0.598, -0.338]` | `9.172e-5` | `1.0269` | `SHUFFLE` |
| `orbit_shuffle_diag` | `+1.0514` | `-1.0274` | `0.9755` | `-0.6633` | `-0.3266` | `-0.4797` `[-0.608, -0.352]` | `9.215e-5` | `1.0271` | `ORBIT-SHUF` |
| `planted_dlog_interval` | `+2.0028` | `-1.9989` | `1.0000` | `-1.3250` | `-0.9883` | `-2.4648` `[-2.482, -2.448]` | `3.000e-9` | `51.0050` | `EQUIV-CTRL` |
| `planted_selective_b0` | `+0.8875` | `-0.0010` | `0.9845` | `+0.2423` | `+0.5790` | `+2.2370` `[+2.189, +2.285]` | `1.077e+0` | `26.4900` | `LARGE-W` |

- **Inversion-Orbit Floor & Quasigroup/Jackknife Anchors:** At `20b` (`M = 102`), `interval_x` (`W = 1.501e-4`) and `residue_x` (`W = 1.527e-4`) sit below the `{P, -P}` negation-orbit SHA floor `sha_x_even_diag` (`1.951e-4 ~ 2(M - 1)/N = 1.927e-4`) and roughly `1.6x` the `(x, y)` null `sha_feistel_null` (`9.227e-5 ~ (M - 1)/N`), showing zero excess variance beyond negation-orbit pairing `[pcc:unverified]`. Held-out empirical Latin-square quasigroup `f_quasi` and unconstrained MLE `f_mle` on `interval_x` yield `G_quasi = 1.2705` and `G_mle = 1.2775` at `20b` (`< 1.50` gate; exact at `13b..16b` shrinks from `1.161` to `1.088`) `[pcc:unverified]`. On `2 * 10^6` sampled pairs (`20`-block delete-1 jackknife, `16b..20b`), jackknife debiasing removes `74.4%..92.2%` of plug-in multinomial upward bias (`91.3%` at `16b`, `92.2%` at `19b`, `86.9%` at `20b`: exact `1.641e-4` vs plug-in `6.292e-3` vs jackknife `9.670e-4 +/- 1.132e-3`) `[pcc:unverified]`.
- **Direct Exactness & Cauchy-Schwarz Gate:** `0` mismatches between 64-bit NTT and naive `O(N^2)` enumeration across `12b` (`N = 4049`, `M in {16, 32, 40}`) and `13b` Rep 0 (`N = 8053`, `M = 16`), and `G <= G_CS` holds in `1008/1008` ladder cells `[pcc:unverified]`.

## 4. Part B: End-to-End 4-List Wagner `k`-Tree ECDLP Benchmark (`14b..20b`)

Mean `ops30 = fp_mul + fp_sqr + 30 * fp_inv`, group additions, rotations/batches, and wall time (`ms`) across `48` instances/prime (`24` Stream A + `24` Stream A' = `192` canonical solves per solver, plus `64` diagnostic `5/12`-exponent solves per solver; `1024/1024` exact `[k]G_0 == Q` recoveries) `[pcc:unverified]`:

| Solver (`48` solves/prime) | `14b` `ops30` (`ms`) | `16b` `ops30` (`ms`) | `18b` `ops30` (`ms`) | `20b` `ops30` (`ms`) | `ops30` Slope (`95%` CI) | `20b` vs Rho |
|---|---:|---:|---:|---:|---|---:|
| `wagner_4tree_interval_x` | `179,386` (`1.24`) | `313,612` (`2.76`) | `1,716,378` (`17.11`) | `6,044,432` (`67.87`) | `0.8823` `[0.740, 1.025]` | **`561.30x`** |
| `bsgs_plain` (batched) | `2,400` (`0.02`) | `4,158` (`0.03`) | `6,430` (`0.05`) | `12,746` (`0.11`) | `0.3929` `[0.365, 0.421]` | `1.184x` |
| `cyclefree_pollard_rho_w16` | `2,930` (`0.03`) | `4,301` (`0.04`) | `5,926` (`0.05`) | `10,769` (`0.09`) | `0.3033` `[0.243, 0.364]` | `1.000x` |
| `wagner_4tree_planted_dlog` | `3,105` (`0.04`) | `3,897` (`0.08`) | `5,472` (`0.14`) | `7,467` (`0.24`) | `0.2144` `[0.192, 0.237]` | **`0.693x`** |

- On the diagnostic `5/12` schedule (`L = ceil(0.75 N^{5/12}), M = round(N^{1/4})`, `16` instances/prime), `wagner_4tree_planted_dlog` yields `ops30` slope `0.3290 +/- 0.0183` while `wagner_4tree_interval_x` still loses to `W = 16` Pollard rho by `32.66x` at `20b` (`ops30` slope `0.5809 +/- 0.0469`) `[pcc:unverified]`.
- Note on small-`N` setup overhead: fixed doubling-ladder setup amortizes across `14b..20b`, pulling finite-size `ops30` slopes below asymptotic `1/2` (`cyclefree_pollard_rho_w16` `0.3033`) and `1/3` (`wagner_4tree_planted_dlog` `0.2144`), while the `561.30x` coordinate retry gap vs `0.693x` planted speedup cleanly isolates the `Work >= (2/G) sqrt(M N)` barrier `[pcc:unverified]`.

## 5. Part C: Zero-Dep Lean 4 Formalization & Governance Audit

- **Lean 4 Proofs (`lean/O2BucketVarianceKTree.lean`, `leanprover/lean4:v4.34.1`):** `34` theorems (`0 sorry`, standard axioms only) covering `exact_centered_variance_identity`, `relative_var_second_moment_identity`, `pythagorean_uniform_gain_decomposition`, `selected_bucket_gain_le_cs_bound`, `prime_order_no_nontrivial_exact_hom` (`Hom(Z/NZ, Z/MZ) = {0}` for `gcd(N, M) = 1`), `theorem_c_exact_combiner_associative` (zero axioms), `wagner_j2_cbrt_second_moment_iff` (`a < 1/2 <-> (a+1)/3 < 1/2`), `weil_normalized_a_eff_equivalence`, `inversion_orbit_floor_doubling`, and `universal_4tree_expected_work_sq_barrier` `[pcc:unverified]`.
- **Reproducibility & Audit Trail:** Clean-tree `benchrec.py` record `20261225T1442Z-prime-o2-bucket-variance-ktree.json` (`commit_dirty = false`, `wall_s = 58.139 s` on wrx90 AMD Threadripper PRO 9975WX, 64 threads, shared host) `[pcc:unverified]`; Otto ledger `otto_lab/ledger.jsonl` (`18` entries, `3` `[corroborated]` hypotheses replayed by `validator-1`, `otto audit --reverify` exit `0`, `otto lint-prose` exit `0`) `[pcc:unverified]`. Zero `unsafe` code (`#![forbid(unsafe_code)]`), zero external Cargo dependencies, `0` clippy warnings (`-D warnings`).
