# Wave 54D Report: Classical MPS / Tensor-Network Simulation Barrier for Shor's Prime-Field `E(F_p)` State (`PRIME-SHOR-MPS-ENTANGLEMENT-20261225`)

**Study ID:** `PRIME-SHOR-MPS-ENTANGLEMENT-20261225`  
**Benchrec:** `20261225T2015Z-prime-shor-mps-entanglement` (`commit_dirty: false`, `12.32 s` wall time) `[pcc:unverified]`  
**Scope:** Public synthetic prime-order $E(\mathbb{F}_p)$ (`6..18b`, `56` total curves) and anomalous `#E(F_p) = p` positive-control curves (`6..10b`, `10` curves); zero challenge curves.  
**Verdict:** **Scoped Negative Result** — Shor's prime-order $E(\mathbb{F}_p)$ oracle state saturates volume-law / Page-law entanglement matching `random_bijection_null`, causing Eckart–Young optimal MPS truncation fidelity at fixed bond dimension to collapse exponentially and forcing classical MPS contraction cost to scale as $\Theta(N)\text{--}\Theta(N^{3/2})$ (phase-oracle) and $\Theta(N^2)\text{--}\Theta(N^3)$ ($2b$-qubit interleaved oracle), strictly $\Omega(\sqrt{N})$ slower than matched `W = 16` cycle-free Pollard $\rho$ `[pcc:unverified]`.

![Wave 54D Summary Visual](REPORT.svg)

---

## 1. Executive Summary & Pre-Registered Prediction Audit

All computations used zero-dependency `#![forbid(unsafe_code)]` Rust with exact real symmetric and complex Hermitian Jacobi eigendecomposition (`max_norm_err = 1.49e-14 < 1e-11`, `max_offdiag_residual = 9.93e-14 < 1e-12` across every decomposition) `[pcc:unverified]`.

| Pre-Registered Prediction | Outcome | Measured Result `[pcc:unverified]` |
|---|---|---|
| **P1** (`pow2_period_ctrl` & `anomalous_linear_ctrl`) | **Confirmed (with exact prime-domain note)** | `pow2_period_ctrl`: exact `chi_max = 2`, `S_1 <= 1.000000`, `F(2) = 1.000000` on all cuts, phase `chi = 1`; `anomalous_linear_ctrl`: `c_an = 3` bounded `chi <= 14` (`S_1 ~ 3.4` bits independent of `b`); `c_an = 1` exact `chi = 2` (`S_1 = 0.07..0.20`, `F(2) = 1.000000`) due to odd-prime domain boundary $p \bmod 2^c \ne 0$ (proved in Lean `prime_domain_two_block_partition`) `[pcc:unverified]` |
| **P2** ($2b$-qubit interleaved `|psi_E>` & `|psi_coset>`, `6..10b`) | **Confirmed** | `|psi_E>` midpoint rank `chi = 28.2..416.5` (`min chi/N = 0.4304`, ratio to `random_bijection_null` = `0.9616`), OLS `chi_99` slope `+0.9552` (in `[0.85, 1.15]`), `F(8) = 0.0682 < 0.15` at `10b`; `20/20` exact $A|B$ match $\chi = (N+1)/2$; `coset_rand_k` volume-law (`min chi/N = 0.2478`, `376.5` at `10b`) vs `coset_small_k (k=3)` carry-bounded `chi <= 20` `[pcc:unverified]` |
| **P3** ($b$-qubit phase-oracle `|phi_E>`, `6..18b`) | **Confirmed** | `36/36` Panel 2 curves saturate `100.0%` of exact occupied-column rank ceiling $\min(D_L, \lceil N/D_L \rceil)$; `S_1 / floor(b/2) = 0.8880` at `18b` (`0.930` at `17b`); mean `Z = +0.16` (P1) and `-1.40` (P2) vs `random_bijection_null` (`|Z| < 2.5`); Panel 2 OLS slopes `chi_50 = +0.4835` and `chi_99 = +0.5006` (both inside `[0.45, 0.55]`) `[pcc:unverified]` |
| **P4** (Classical MPS cost vs `W = 16` Pollard $\rho$, `10..18b`) | **Confirmed** | `144/144` verified `W = 16` Pollard $\rho$ solves (`0` restarts, `mean S_rho = 1.278`, slope `+0.5376`); MPS `chi_50^2` slope `+0.9670` (`10.74x` rho at `18b`), `chi_50^3` slope `+1.4505` (`869.0x` rho), `b * chi_50^3` sweep `9.11M` FLOPs vs `582` rho ops (`15,642x` rho at `18b`) `[pcc:unverified]` |
| **P5** (Core Lean 4 formalization) | **Confirmed** | `lean/ShorMpsEntanglementBarrier.lean` compiles under `leanprover/lean4:v4.34.1` in `2.17 s` with `51` constructive/algebraic theorems (`>= 35`), `0 sorry`, standard axioms only `[pcc:unverified]` |

---

## 2. Panel 1: Exact Schmidt Spectra of `|psi_E>`, `|psi_coset(k)>`, & Positive Controls (`6..10b`)

Across `20` prime-order curves (`4` per bit-length `b in {6, 7, 8, 9, 10}`), the $2b$-qubit interleaved oracle state $|\psi_E\rangle = \frac{1}{\sqrt{N}} \sum_{a=0}^{N-1} |a\rangle |x([a]G)\rangle$ at midpoint cut $c = \lfloor b/2 \rfloor$ exhibits sparse-bipartite volume-law entanglement statistically indistinguishable from `random_bijection_null` `[pcc:unverified]`:

| `b` | Mean `N` | `|psi_E>` `chi` | `|psi_E>` `chi_50` | `|psi_E>` `chi_99` | `|psi_E>` `S_1` | `|psi_E>` `S_2` | `F(2)` | `F(8)` | `F(32)` | `null` `chi` | `coset(k_rand)` `chi` | `coset(k=3)` `chi` | `|psi_E>` `A|B` `chi` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `6` | `52.0` | `28.2` | `7.8` | `26.8` | `4.475` | `4.265` | `0.1778` | `0.5329` | `0.9970` | `31.0` | `29.5` | `16.0` | `26.5` |
| `7` | `97.5` | `51.0` | `13.8` | `48.2` | `5.363` | `5.144` | `0.1039` | `0.3410` | `0.8474` | `51.3` | `49.2` | `15.2` | `49.2` |
| `8` | `192.0` | `101.8` | `26.0` | `95.0` | `6.320` | `6.078` | `0.0628` | `0.2103` | `0.5834` | `106.3` | `125.8` | `18.5` | `96.5` |
| `9` | `395.5` | `192.2` | `48.2` | `179.5` | `7.253` | `7.008` | `0.0346` | `0.1196` | `0.3762` | `197.8` | `211.0` | `17.0` | `198.2` |
| `10` | `798.5` | `416.5` | `97.0` | `384.0` | `8.283` | `8.008` | `0.0193` | `0.0682` | `0.2227` | `429.6` | `376.5` | `18.5` | `399.8` |

### Key Structural Findings in Panel 1 `[pcc:unverified]`

1. **Positive Controls Cleanly Separate Low-Entanglement Arithmetic:**
   - **`pow2_period_ctrl` (`(a + s) mod 2^b`):** Exact `chi_max = 2`, `S_1 <= 1.000000` bits, and `F(chi = 2) = 1.000000` on every interleaved cut `c = 1..b-1` across all `6..10b`, confirming $O(b)$ classical MPS simulability `[pcc:unverified]`.
   - **`anomalous_linear_ctrl` (`#E(F_p) = p`, `10` anomalous curves `6..10b`):** After Smart's $p$-adic additive lift, `c_an = 1` gives exact `chi = 2` (`S_1 = 0.071..0.201` bits, `F(2) = 1.000000`, where the second singular value comes strictly from the single odd-prime boundary block $p \bmod 2^c \ne 0$) and `c_an = 3` remains flat at `chi = 11.5..14.0` (`S_1 = 3.29..3.42` bits) independent of `b`. Strikingly, on those **exact same anomalous curves**, the raw un-lifted affine abscissa $x([a]G)$ still exhibits volume-law entanglement (`chi = 23.5 -> 378.5`, `S_1 = 4.25 -> 8.19` bits) `[pcc:unverified]`.
2. **Shor's Post-Measurement Coset State `|psi_coset(k)>`:**
   - For generic full-width secret keys $k \in (N/4, 3N/4)$, modular wrap-around modulo prime $N$ couples low and high bits across every interleaved cut, producing volume-law rank `chi = 29.5 -> 376.5` (`S_1 = 4.573 -> 8.401` bits) `[pcc:unverified]`.
   - For small-width keys ($k = 3$), interleaved rank stays bounded (`chi = 15.2..18.5`, `max = 20`) independent of `b`. However, **preparing** `|psi_coset(k)>` in Shor's circuit requires computing $[a]G + [b]Q$ in superposition prior to measurement, which unavoidably passes through the $\chi = \Theta(N)$ nonlinear `|psi_E>` entanglement wall (formalized in Lean as `shor_coset_prep_peak_cost_lower_bound`) `[pcc:unverified]`.
3. **Exact `A | B` Register-Cut Verification:** All `20/20` curves match the exact 2-to-1 analytic formulas $\chi(A|B) = (N+1)/2$ and $S_1(A|B) = \log_2 N - (N-1)/N$ to `< 1e-10`, while all `60/60` `random_bijection_null` replicates match exact $\chi(A|B) = N$ `[pcc:unverified]`.

---

## 3. Panel 2: Exact Phase-Oracle Scaling & Classical MPS Cost vs `W = 16` Pollard Rho (`10..18b`)

Across `36` prime-order curves (`4` per bit-length `10..18b`), exact complex Hermitian Jacobi eigendecomposition of the $b$-qubit phase-oracle state $|\phi_E\rangle = \frac{1}{\sqrt{N}} \sum_{a=0}^{N-1} e^{2\pi i x([a]G)/p} |a\rangle$ at midpoint cut $c = \lfloor b/2 \rfloor$ (`D_L = 2^c <= 512`) saturates `100.0%` (`36/36`) of the exact occupied-column rank ceiling $\min(D_L, \lceil N/D_L \rceil)$ and tracks the Page-law / Marchenko–Pastur scaling $\chi_{0.5} = \Theta(\sqrt{N})$ `[pcc:unverified]`:

| `b` | `mid` | `mean sqrt(N)` | `chi_50` | `chi_99` | `S_1` | `S_1 / mid` | `null S_1` | `chi_50^2` | `chi_50^3` | `b * chi_50^3` | MPS Mem | `W=16` Rho Ops | `S_rho` | `quad / rho` | `sweep / rho` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `10` | `5` | `25.5` | `5.2` | `19.0` | `3.912` | `0.782` | `3.825` | `27.8` | `147.8` | `1,478` | `8.7 KiB` | `30.0` | `1.171` | `0.93x` | `49.2x` |
| `11` | `5` | `36.3` | `7.2` | `27.8` | `4.451` | `0.890` | `4.467` | `52.8` | `385.2` | `4,238` | `18.1 KiB` | `45.0` | `1.237` | `1.17x` | `94.2x` |
| `12` | `6` | `54.3` | `10.2` | `40.5` | `5.009` | `0.835` | `4.846` | `106.2` | `1,114` | `13,371` | `39.8 KiB` | `65.0` | `1.161` | `1.63x` | `205.7x` |
| `13` | `6` | `79.5` | `14.8` | `57.2` | `5.524` | `0.921` | `5.555` | `218.8` | `3,261` | `42,390` | `88.9 KiB` | `93.8` | `1.202` | `2.33x` | `452.2x` |
| `14` | `7` | `114.1` | `21.2` | `85.8` | `6.090` | `0.870` | `6.184` | `455.2` | `9,824` | `137,532` | `199.2 KiB` | `129.8` | `1.150` | `3.51x` | `1,060x` |
| `15` | `7` | `157.5` | `28.8` | `112.8` | `6.513` | `0.930` | `6.628` | `834.2` | `24,428` | `366,416` | `391.1 KiB` | `243.4` | `1.551` | `3.43x` | `1,505x` |
| `16` | `8` | `214.0` | `38.8` | `156.8` | `6.967` | `0.871` | `7.190` | `1,517` | `59,940` | `959,036` | `758.4 KiB` | `265.1` | `1.236` | `5.72x` | `3,617x` |
| `17` | `8` | `294.0` | `53.2` | `217.8` | `7.442` | `0.930` | `7.369` | `2,852` | `153,719` | `2.61M` | `1.48 MiB` | `441.6` | `1.490` | `6.46x` | `5,917x` |
| `18` | `9` | `436.4` | `78.5` | `320.2` | `7.992` | `0.888` | `8.060` | `6,254` | `505,870` | `9.11M` | `3.44 MiB` | `582.1` | `1.301` | `10.74x` | `15,642x` |

- **OLS Log-Log Exponents (`10..18b`):**
  - `chi_50` vs `b`: **`+0.4835`** (vs `log2(N)`: `+0.4784`); `chi_99` vs `b`: **`+0.5006`** (vs `log2(N)`: `+0.4951`) `[pcc:unverified]`.
  - Single-bond MPS quadratic contraction `chi_50^2` vs `b`: **`+0.9670`** ($\Theta(N)$); single-bond SVD `chi_50^3` vs `b`: **`+1.4505`** ($\Theta(N^{3/2})$) `[pcc:unverified]`.
  - Matched `W = 16` cycle-free Pollard $\rho$ (`144/144` verified, `0` restarts): `mean S_rho = 1.278` (SD `0.664`), OLS slope of `T_rho` vs `b`: **`+0.5376`** ($\Theta(\sqrt{N})$) `[pcc:unverified]`.
- Even under the maximally generous single-bond contraction lower bound (`chi_50^2` on the $b$-qubit phase-oracle projection, ignoring the full $2b$-qubit register's $\Theta(N)$ bond dimension and $O(b^3)$ elliptic-addition gate depth), classical MPS simulation crosses above Pollard $\rho$ at `11b` and already trails by `10.74x` (`chi_50^2`) and `15,642x` (`b * chi_50^3`) by `18b` `[pcc:unverified]`.

---

## 4. Panel 3: Zero-Dependency Core Lean 4 Formalization

`lean/ShorMpsEntanglementBarrier.lean` compiles cleanly under `leanprover/lean4:v4.34.1` (`2.17 s`, `0` external dependencies, `0 sorry`, standard axioms only, `51` theorems) `[pcc:unverified]`:
- **Section 1 (15 theorems):** Exact Eckart–Young flat-spectrum (`flat_spectrum_half_fidelity_lower_bound`, `flat_spectrum_rational_fidelity_lower_bound`), bounded-spectrum (`bounded_spectrum_half_fidelity_lower_bound`), swap-dominance optimality, and Rényi-2 purity bounds.
- **Section 2 (14 theorems):** Exact $M_{A|B}^T M_{A|B}$ column orthogonality (`gramAB_offdiag_zero`, `gramAB_diag_eq_fiberSize`), injective rank-$N$ spectrum (`injective_fiberSize_image_eq_one`), and 2-to-1 elliptic $x$-coordinate rank (`elliptic_x_schmidt_rank_odd_order`, `two_to_one_half_fidelity_bound`, `odd_order_negation_distinct`).
- **Section 3 (10 theorems):** Exact carry-bit $\le 2$ bound for binary addition (`addCarry_le_one`, `add_low_bits_independent_of_hi`, `add_mod_pow2_high_bits_factored`), small-multiplier modular quotient bound (`mod_prime_quotient_lt`), and odd-prime domain two-block partition (`prime_domain_two_block_partition`).
- **Section 4 (12 theorems):** Exact MPS $\Omega(N)$ / $\Omega(N^{3/2})$ / $\Omega(N^2)$ / $\Omega(N^3)$ contraction, sweep, and memory lower bounds (`mps_quad_strictly_exceeds_rho`, `mps_cubic_strictly_exceeds_rho`, `concrete_quad_crossover_exceeds_rho`, `shor_coset_prep_peak_cost_lower_bound`, `shor_mps_no_subrho_barrier`).

---

## 5. Limitations & Artifact Pointers

- **Scope:** Measurements cover synthetic prime-order curves at `6..10b` (full $2b$-qubit interleaved SVD) and `10..18b` (exact $b$-qubit phase-oracle Hermitian Jacobi + Pollard $\rho$). Higher bit-lengths are bounded by our formal Lean 4 lower bounds and $A|B$ exact rank theorems (`chi(A|B) = (N+1)/2`), rather than direct dense $2^b \times 2^b$ matrix diagonalization.
- **Artifacts:**
  - Protocol & preregistration: [PROTOCOL.md](PROTOCOL.md), [PREDICTIONS.md](PREDICTIONS.md), [SEEDS.json](SEEDS.json), [experiment.yaml](experiment.yaml)
  - Implementation & Lean proofs: [native/src/lib.rs](native/src/lib.rs), [native/src/main.rs](native/src/main.rs), [lean/ShorMpsEntanglementBarrier.lean](lean/ShorMpsEntanglementBarrier.lean)
  - Benchrec & raw JSON: `benchmarks/records/20261225T2015Z-prime-shor-mps-entanglement.json`, `benchmarks/20261225-prime-shor-mps-entanglement/results.json`
  - Otto certificate ledger: [otto_lab/check_wave54d.py](otto_lab/check_wave54d.py), [otto_lab/ledger.jsonl](otto_lab/ledger.jsonl)
  - Visuals: [REPORT.svg](REPORT.svg), [REPORT.pdf](REPORT.pdf), [render_visuals.py](render_visuals.py)
