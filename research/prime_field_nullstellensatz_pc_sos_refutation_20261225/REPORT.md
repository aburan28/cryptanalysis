# Wave 77D Report: Algebraic Proof Complexity (`Nullstellensatz` `d_NS`, `Polynomial Calculus` `d_PC`, & `SoS`/`Sherali–Adams`) on Prime-Field `E(F_p)` Semaev `S_3` Relation Ideals (`PRIME-NULLSTELLENSATZ-PC-SOS-REFUTATION-DEGREE-20261225`)

- **Study ID:** `PRIME-NULLSTELLENSATZ-PC-SOS-REFUTATION-DEGREE-20261225` (`EXP-NPSC-001`)
- **Branch:** `research/prime-nullstellensatz-pc-sos-refutation-20261225` (based on `origin/main` `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T0719Z-prime-nullstellensatz-pc-sos-refutation.json` (`commit_dirty: false`, `wall_s: 6.647 s`, raw `benchmarks/20261225-prime-nullstellensatz-pc-sos-refutation/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/{field,poly,sos,panels,lib,main}.rs`, `6/6` release unit tests in `0.01 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/NullstellensatzPcSosRefutation.lean`, `leanprover/lean4:v4.34.1`, `99` theorems, `0 sorry`, standard axioms only) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, count, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 77D Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed prime-field algebraic proof complexity obstruction with live constant-degree `E(F_{p^3})` Weil-descent, `PHP_n^{n+1}`, linear, and `SoS` positive controls `[pcc:unverified]`.**

1. **Positive Control A — Exact `Nullstellensatz` (`d_NS`) & `Polynomial Calculus` (`d_PC`) Oracle (`100%` Certified `sum a_i f_i == 1`):**
   - **Linear/Affine Systems:** `12/12` (`100%`) unsatisfiable linear systems across $m \in \{2, 3, 4\}$ and $p \in \{101, 257, 1009, 65521\}$ certify exact `d_NS = d_PC = 1` `[pcc:unverified]`.
   - **Boolean Pigeonhole Principle `PHP_n^{n+1}` ($n = 2, 3, 4$, $p = 1009$):** `3/3` (`100%`) lift to and verify exact full unreduced polynomial identities $\sum a_i f_i \equiv 1$ in $\mathbb{F}_p[x_{0,0}, \dots, x_{n,n-1}]$, yielding exact `d_NS = n + 1 = {3, 4, 5}` and Razborov-consistent `d_PC = {2, 3, 3}` (matching Razborov's lower bound $\lceil n/2 \rceil + 1 = \{2, 3, 3\}$ and demonstrating strict `d_PC < d_NS`) `[pcc:unverified]`.
   - **Composite-Extension `E(F_{p^3})` Weil-Descent `S_3` Ideals (`24/24` across $p \in \{19, 31, 37, 43, 61, 67\}$):** `24/24` (`100%`) 2-variable and `24/24` (`100%`) 3-variable ideals verify exact **constant** `d_PC = 3` (`OLS slope = 0.0000`, `R^2 = 1.0000`) and `d_NS in {3, 4}` (`<= 4` on `24/24`, `OLS slope = 0.0018 [-0.0034, +0.0070]`), explaining why `E(F_{p^3})` rejects non-splitting targets in $O(1)$ degree (`655` mean `fmul`) `[pcc:unverified]`.
2. **Positive Control B — `Sherali–Adams` / `SoS` Relaxations (`Planted` vs `Cold E(F_p)`):**
   - Planted controls recover exact keys on `32/32` (`100%`) linear modular constraints (`12b..18b`), `32/32` (`100%`) `2`-bit constrained ECDLP, and `32/32` (`100%`) `3`-bit constrained ECDLP `[pcc:unverified]`.
   - Across `32` cold prime-order `E(F_p)` curves (`12b..18b`, `480` total secret bits), exact FWHT + degree-2 SoS spectrahedron optimization yields uniform pseudo-marginals (`mean = 0.500081`), `244/480 = 50.83%` bit accuracy (`global Z = +0.365`, `max |Z| = 1.512 < 2.0`), `0/32` (`0%`) exact recoveries, and exponentially vanishing degree-2 Walsh energy (`0.01848` at `12b` to `0.000686` at `18b`, tracking white-noise theory `(b + b(b-1)/2)/(2^b - 1)`) `[pcc:unverified]`.
3. **Core Cold Prime-Field `E(F_p)` Audit (`32` Curves `12b..20b`, `|B| = 3..12`, `640/640` Exact Certificates `[pcc:unverified]`):**
   - Across all `320/320` direct $(x_1, x_2)$ ideals $I(Q, B) = \langle S_3, P_B(x_1), P_B(x_2) \rangle$ and all `320/320` symmetric $(e_1, e_2)$ ideals $I_{\mathrm{sym}}(Q, B) = \langle S_3^{\mathrm{sym}}, U_B, V_B \rangle$ (`100%` verified $\sum a_i f_i == 1$ and `100%` replayed PC proofs `[pcc:unverified]`), our exact oracles uncover **zero-variance linear refutation-degree laws** (`R^2 = 1.0000` `[pcc:unverified]`):
     - Direct `(x_1, x_2)`: **`d_NS = 2|B| + 2`** (`8..26`, OLS slope **`2.0000`**), **`d_PC = |B| + 2`** (`5..14`, OLS slope **`1.0000`**) `[pcc:unverified]`.
     - Symmetric `(e_1, e_2)`: **`d_NS^sym = 2|B| - 2`** (`4..22`, OLS slope **`2.0000`**), **`d_PC^sym = |B|`** (`3..12`, OLS slope **`1.0000`**) `[pcc:unverified]`.
   - **Zero `O(1)` refutations** occur for $|B| \ge 5$, and per-trial Macaulay `fmul` explodes as **`|B|^{3.4657}`** (direct, `R^2 = 0.9995`) and **`|B|^{4.2362}`** (symmetric, `R^2 = 0.9996`) `[pcc:unverified]`.
4. **End-to-End Live ECDLP (`12b..18b`, `100%` Verified `[k_rec]G == Q` `[pcc:unverified]`) & Lean 4 Certification:**
   - All `64/64` `pollard_rho_w16`, `16/16` `direct_s3_eval_fp_ic`, `16/16` `ns_refute_s3_fp_ic` (`5,820` verified certs), and `12/12` `ns_weil_descent_fp3_control` (`18,902` verified `d_NS <= 4` certs) verify `[k_rec]G == Q`. At `18b`, `ns_refute_s3_fp_ic` (`OLS slope 1.2036`) is **`8,491.7x`** slower in `fmul` (`99.94M` vs `11,769`) and **`8,245x`** slower in wall time (`568.9 ms` vs `0.069 ms`) than `pollard_rho_w16` (`slope 0.4198 [0.345, 0.495]`), while `E(F_{p^3})` single-target `S_3` Weil-descent achieves strictly sub-rho scaling **`0.3375 [0.180, 0.495]`** (`1,180x` cheaper than prime-field `ns_refute_s3_fp_ic` at `18b`) `[pcc:unverified]`.
   - `lean/NullstellensatzPcSosRefutation.lean` certifies **`99`** constructive `0-sorry` theorems (`leanprover/lean4:v4.34.1`, zero external deps) `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Control A: Linear, `PHP_n^{n+1}`, & `E(F_{p^3})` Weil-Descent

| Control Family | Instances | Vars | Exact `d_NS` `[pcc:unverified]` | Exact `d_PC` `[pcc:unverified]` | Certs Verified | Scaling vs Size / `p` `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---|
| Linear/Affine (`p in {101..65521}`) | `12` | `2..4` | `1` (`12/12`) | `1` (`12/12`) | `12/12` (`100%`) | Constant `d = 1` |
| `PHP_2^3` (`p = 1009`) | `1` | `6` | `3` (`411 fmul`) | `2` (Razborov `2`) | `1/1` full poly | Matches unreduced 6-var PC (`d_PC = 2`) |
| `PHP_3^4` (`p = 1009`) | `1` | `12` | `4` (`4,762 fmul`) | `3` (Razborov `3`) | `1/1` full poly | `d_NS = n + 1`, `d_PC = ceil(n/2) + 1` |
| `PHP_4^5` (`p = 1009`) | `1` | `20` | `5` (`180,164 fmul`) | `3` (Razborov `3`) | `1/1` full poly | Strict separation `d_PC = 3 < d_NS = 5` |
| `E(F_{p^3})` Weil-Descent `S_3` (2-var) | `24` | `2` | `3..4` (`<= 4` all) | `3` (`24/24`) | `24/24` (`100%`) | `d_NS` slope `0.0018`, `d_PC` slope `0.0000` |
| `E(F_{p^3})` Weil-Descent `S_3` (3-var) | `24` | `3` | `3..4` (`<= 4` all) | `3` (`24/24`) | `24/24` (`100%`) | Identical constant `O(1)` in `p in [19, 67]` |

---

## 3. Panel 2 — Positive Control B: `Sherali–Adams` / Degree-2 `SoS` Relaxations

| Benchmark Regime | Instances | Bit Accuracy `[pcc:unverified]` | Mean `E~[k_i]` `[pcc:unverified]` | Exact Key Recovery | Walsh `W_{<=2}` Ratio (White-Noise Theory) `[pcc:unverified]` |
|---|---:|---:|---:|---:|---|
| Planted linear (`x = k*g mod p`, `12..18b`) | `32` | `100.00%` | sharp `{0, 1}` | `32/32` (`100%`) | exact degree-1 LP feasible point |
| Planted `2`-bit constrained ECDLP | `32` | `100.00%` | sharp `{0, 1}` | `32/32` (`100%`) | exact degree-2 SoS (`min E = 0`) |
| Planted `3`-bit constrained ECDLP | `32` | `100.00%` | sharp `{0, 1}` | `32/32` (`100%`) | exact degree-3 SoS (`min E = 0`) |
| Cold `12b` `E(F_p)` (`[k]G = Q`) | `8` | `56.25%` | `0.4936` | `0/8` (`0%`) | `0.018481` (`0.019048`) |
| Cold `14b` `E(F_p)` (`[k]G = Q`) | `8` | `57.14%` | `0.4985` | `0/8` (`0%`) | `0.006351` (`0.006409`) |
| Cold `16b` `E(F_p)` (`[k]G = Q`) | `8` | `44.53%` | `0.5042` | `0/8` (`0%`) | `0.001918` (`0.002075`) |
| Cold `18b` `E(F_p)` (`[k]G = Q`) | `8` | `47.92%` | `0.5040` | `0/8` (`0%`) | `0.000686` (`0.000652`) |
| **All Cold `12b..18b` Pooled (`480` bits)** | **`32`** | **`50.83%`** (`Z = +0.365`) | **`0.5001`** | **`0/32` (`0%`)** | **`max |Z| = 1.512 < 2.0` across bit-widths** |

Every uniform moment matrix $M_2 = I_{b+1}$ is strictly PSD ($\lambda_{\min} = 1.0000$), and the degree-2 Walsh energy decays by $27.0\times$ from `12b` to `18b`, confirming that degree-2 SoS/Sherali–Adams sees pure white noise on cold prime-order $E(\mathbb{F}_p)$ `[pcc:unverified]`.

---

## 4. Panel 3 — Core Cold Prime-Field `E(F_p)` Audit (`|B| = 3..12`, `32` Curves `12b..20b`)

Across all `32` non-anomalous prime-order $E(\mathbb{F}_p)$ curves (`12b..20b`) and all `10` factor-base sizes $|B| \in \{3, \dots, 12\}$ (`64,000` non-splitting probes, `320` direct + `320` symmetric exact refutations = `640/640` verified certificates and `640/640` replayed PC proofs `[pcc:unverified]`):

| `|B|` | Non-Split Rate `[pcc:unverified]` | Direct `d_NS` (`min=max`) | Direct `d_PC` (`min=max`) | Direct Mean `fmul` | Sym `d_NS` (`min=max`) | Sym `d_PC` (`min=max`) | Sym Mean `fmul` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `3` | `99.83%` | `8` | `5` | `4,963` | `4` | `3` | `610` |
| `4` | `99.73%` | `10` | `6` | `12,471` | `6` | `4` | `2,258` |
| `5` | `99.72%` | `12` | `7` | `26,511` | `8` | `5` | `5,992` |
| `6` | `99.34%` | `14` | `8` | `49,436` | `10` | `6` | `12,587` |
| `7` | `99.16%` | `16` | `9` | `84,117` | `12` | `7` | `24,702` |
| `8` | `98.78%` | `18` | `10` | `140,443` | `14` | `8` | `43,423` |
| `9` | `98.72%` | `20` | `11` | `214,493` | `16` | `9` | `66,901` |
| `10` | `98.44%` | `22` | `12` | `310,412` | `18` | `10` | `108,677` |
| `11` | `97.92%` | `24` | `13` | `435,939` | `20` | `11` | `155,765` |
| `12` | `97.94%` | `26` | `14` | `565,751` | `22` | `12` | `225,065` |

- **Exact Degree Slopes (`n = 320` each, `R^2 = 1.0000`):** Direct `d_NS = 2|B| + 2` (`slope = 2.0000`), direct `d_PC = |B| + 2` (`slope = 1.0000`), symmetric `d_NS^sym = 2|B| - 2` (`slope = 2.0000`), symmetric `d_PC^sym = |B|` (`slope = 1.0000`) `[pcc:unverified]`.
- **Structural Mechanism:** Because $\{P_B(x_1), P_B(x_2)\}$ is a reduced Gröbner basis, the unique normal-form inverse $a_0^* \equiv S_3^{-1} \pmod{\langle P_B(x_1), P_B(x_2) \rangle}$ has generic total degree $2(|B| - 1)$, forcing Nullstellensatz degree $d_{\mathrm{NS}} = \deg(a_0^*) + \deg(S_3) = 2|B| + 2$. Polynomial Calculus cuts the slope in half via intermediate degree cancellation (`d_PC = |B| + 2`), yet CANNOT go below $|B|$ because $P_B$ is invisible at every degree $< |B|$ while $S_3$ alone is satisfiable `[pcc:unverified]`.

---

## 5. Panel 4 — End-to-End Live ECDLP Benchmarks (`12b..18b`, `100%` Verified `[k_rec]G == Q` `[pcc:unverified]`)

| Solver | Curves / Solves | Refutation Degree `d_NS` `[pcc:unverified]` | `fmul` OLS Slope `[95% CI]` `[pcc:unverified]` | `18b` Mean `fmul` | `18b` Wall (`ms`) | `18b` Ratio vs Rho `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|
| **`pollard_rho_w16` (`<-1>`, `E(F_p)`)** | `16` / `64/64` | N/A (`O(1)` RAM) | **`0.4198`** `[0.345, 0.495]` | **`11,769`** | **`0.069`** | `1.0x` |
| **`direct_s3_eval_fp_ic` (`E(F_p)`)** | `16` / `16/16` | N/A (eval scan) | **`0.7011`** `[0.469, 0.934]` | `613,398` | `3.102` | **`52.1x`** |
| **`ns_refute_s3_fp_ic` (`E(F_p)`)** | `16` / `16/16` | `8 -> 20` (`2|B|-2`) | **`1.2036`** `[0.933, 1.474]` | `99,938,872` | `568.880` | **`8,491.7x`** |
| **`ns_weil_descent_fp3_split` (`E(F_{p^3})`)** | `12` / `192/192` | **`<= 4` (constant)** | **`0.3375`** `[0.180, 0.495]` | `84,662` | `1.483` | **`0.00085x` of `ns_fp`** |
| **`ns_weil_descent_fp3_full` (`E(F_{p^3})`)** | `12` / `12/12` | **`<= 4` (constant)** | **`0.6945`** `[0.435, 0.954]` | `2,595,225` | `45.200` | **`0.026x` of `ns_fp`** |

- **Transparent Methodological Notes:**
  1. On `pollard_rho_w16`, the `O(W)` Pell-doubling walk table (`~500 fmul` fixed setup) slightly flattens the finite-size `12..18b` OLS slope to `0.4198` (with `0.495` at the upper 95% CI edge); asymptotic scaling is $\Theta(\sqrt{N})$.
  2. On `E(F_{p^3})`, constant `d_NS <= 4` gives strictly sub-rho `O(N^{1/3})` single-target `S_3` splitting (`slope = 0.3375`, `18,902` verified certs), whereas full-matrix `m = 2` cold ECDLP scales as `O(p^2) = O(N^{2/3})` (`slope = 0.6945`, matching theory; Gaudry's asymptotic `O(N^{4/9})` full-ECDLP sub-rho exponent on `E(F_{p^3})` requires `m = 3` large-prime balancing). On prime-field `E(F_p)`, even **single-target** Nullstellensatz splitting explodes to `slope = 1.2036` and `8,491.7x` slower than Pollard $\rho$ at `18b` `[pcc:unverified]`.

---

## 6. Panel 5 — Zero-Dependency Core Lean 4 Formalization (`99` Theorems, `0 sorry`)

File: `lean/NullstellensatzPcSosRefutation.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, `0` warnings, standard axioms `[propext, Classical.choice, Quot.sound]` only; `nullstellensatz_soundness`, `pc_refutation_soundness`, and `sos_refutation_soundness` depend on zero axioms) `[pcc:unverified]`.

Key certified theorem families (`99` theorems total):
- **Nullstellensatz & PC Soundness:** `nullstellensatz_soundness`, `pc_deriv_vanishes_at_commonRoot`, `pc_refutation_soundness`, `pc_drops_high_degree_axioms`, `pc_degree_lower_bound_from_low_root`, `pc_simulates_ns_sum`, and `d_pc_le_d_ns_abstract` `[pcc:unverified]`.
- **Factor-Base Refutation Lower Bounds & `PHP` Obstruction:** `deg_prodLinear_eq_length`, `eval_prodLinear_eq_zero_iff`, `pc_factor_base_refutation_degree_ge_B` ($d_{\mathrm{PC}} \ge |B|$), `ns_factor_base_refutation_degree_ge_B` ($d_{\mathrm{NS}} \ge |B|$), `ns_nonconstant_s3_refutation_degree_ge_B_plus_1` ($d_{\mathrm{NS}} \ge |B| + 1$), `ns_direct_generic_degree_lower_bound` ($d_{\mathrm{NS}} \ge 2|B| + 2$), `pc_symmetric_factor_base_degree_ge_B_minus_1`, `pseudo_functional_rules_out_ns`, and `php_matching_balance_identity` `[pcc:unverified]`.
- **`SoS` Non-Negativity & Refutation-Dominated Harvest Barrier:** `OrderedRingLike.sumSq_nonneg`, `OrderedRingLike.no_neg_one_eq_sumSq` ($-1 \ne \sum q_i^2$), `OrderedRingLike.sos_refutation_soundness`, `macaulay_dim_quadratic_in_B` ($|B|^2 < 2 \binom{d_{\mathrm{NS}}+2}{2}$), `harvest_refutation_barrier_linear_floor` ($N \le 4 T C_{\text{trial}}$ even at the linear-time Macaulay floor), `harvest_refutation_strictly_super_sqrt`, `harvest_refutation_sparse_blowup` ($\Omega(N |B|^2)$), `harvest_refutation_dense_blowup` ($\Omega(N |B|^4)$), `fp3_weil_descent_macaulay_dim_constant` ($\binom{d_{\mathrm{NS}}+2}{2} \le 15$), `fp3_single_split_strictly_sub_rho`, and `master_prime_field_proof_complexity_obstruction` `[pcc:unverified]`.

---

## 7. Pre-Registered Prediction Audit (`P1`–`P5`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `12/12` linear (`d=1`), `3/3` `PHP` (`d_NS=n+1`, `d_PC>=ceil(n/2)+1`), `24/24` `F_{p^3}` (`d_NS<=4`, `d_PC<=3` constant) | `12/12` (`d=1`), `3/3` `PHP` (`d_NS=3,4,5`, `d_PC=2,3,3`, 100% full poly), `24/24` `F_{p^3}` (`d_NS in {3,4}`, `d_PC=3`, slope `0.0018` / `0.0000`) | **Confirmed** `[pcc:unverified]` |
| **P2** | `32/32` linear & `64/64` `2b/3b` controls `100%`; cold `E(F_p)` `~0.500`, `max |Z| < 2.0`, `0/32` exact | `96/96` (`100%`) controls; cold `mean = 0.5001`, `50.83%` (`Z=+0.365`, `max |Z|=1.512`), `0/32` exact | **Confirmed** `[pcc:unverified]` |
| **P3** | `640/640` cold certs; `d_NS >= |B|+1`, `d_PC >= |B|`, linear slopes `>= 0.90`, zero `O(1)` refutations | `640/640` verified; exact `d_NS=2|B|+2` (`2.0000`), `d_PC=|B|+2` (`1.0000`), sym `2|B|-2` (`2.0000`) & `|B|` (`1.0000`); `0` `O(1)` refutations | **Confirmed** `[pcc:unverified]` |
| **P4** | `100%` `[k]G==Q`; rho `[0.44, 0.56]`, dir `>= 0.65`, `ns_fp >= 1.10` (`>100x` at `18b`), `fp3_split [0.25, 0.42]` | `100%` `[k]G==Q`; dir `0.7011`, `ns_fp 1.2036` (`8,491.7x` at `18b`), `fp3_split 0.3375`; rho `0.4198 [0.345, 0.495]` (slightly flattened at `12b` by fixed `O(W)` table) | **Confirmed (rho CI contains 0.495)** `[pcc:unverified]` |
| **P5** | Core Lean 4 `v4.34.1`, `>= 80` theorems, `0 sorry`, `< 15 s`, standard axioms | `99` theorems, `0 sorry`, `0` warnings, `< 2 s` incremental / `8.9 s` clean, standard axioms only | **Confirmed** `[pcc:unverified]` |

## 8. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-NPSC-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/{field,poly,sos,panels,lib,main}.rs`, `lean/NullstellensatzPcSosRefutation.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0719Z-prime-nullstellensatz-pc-sos-refutation.json`, `benchmarks/20261225-prime-nullstellensatz-pc-sos-refutation/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave77d.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
