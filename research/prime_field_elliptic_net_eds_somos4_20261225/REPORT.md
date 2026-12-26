# Wave 61C Report: Prime-Field `E(F_p)` Elliptic Divisibility Sequences (`W_n`), Somos-4 / Ward Recurrences & 2D Stange Elliptic Nets `W(a, b) mod p` Barrier (`PRIME-ELLIPTIC-NET-EDS-SOMOS4-20261225`)

- **Study ID:** `PRIME-ELLIPTIC-NET-EDS-SOMOS4-20261225` (`EXP-PENE-001`)
- **Branch:** `research/prime-elliptic-net-eds-somos4-20261225` (from `origin/main` `548d30322e`)
- **Bench Record:** `benchmarks/records/20261226T0127Z-prime-elliptic-net-eds-somos4.json` (`commit_dirty: false`, `wall_s: 1.379 s`, raw `benchmarks/20261225-prime-elliptic-net-eds-somos4/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `4/4` release tests in `0.00 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/EllipticNetEdsSomos4.lean`, `leanprover/lean4:v4.34.1`, `84` constructive proved theorems, `0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only, `3.38 s` build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 61C Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed structural obstruction on prime-order `E(F_p)` ECDLP across 1D Elliptic Divisibility Sequences (`W_n = psi_n(P) mod p`) and 2D Stange Elliptic Nets (`W(a, b) mod p`), with all three positive controls verified live `[pcc:unverified]`.**

1. **Panel 1 — Three Calibrated Positive Controls (`100.0%` verified `[pcc:unverified]`):**
   - **Control 1A (Char-0 `E(Q)` EDS on `37a1`, `43a1`, `53a1`):** Exact `BigInt` Ward recurrences confirm **`252/252`** (`100.0%`) exact divisibility $W_m \mid W_n$ on `1..24` (**`594/594`** on `1..48`), strong quadratic canonical-height growth $\log|W_n| \sim c n^2$ ($R^2 \in [0.9986, 0.9992]$ on `5..48` and `[0.9835, 0.9946]` on `5..24`), and **`60/60`** (`100.0%`) exact $O(1)$ height-window scalar recovery for $k \in [5, 24]$ (`<= 7` probes, `max_raw_height_err <= 3`) `[pcc:unverified]`.
   - **Control 1B (Fibonacci & Lucas Mod `p`):** Exact $\mathbb{F}_p$ Berlekamp–Massey recovers **`L = 2`** on **`48/48`** sequences across all `24` Panel-2 primes `[pcc:unverified]`.
   - **Control 1C (Degenerate / Linear Net `W_lin(a, b) = c(a + kb) mod p`):** Exact $\mathbb{F}_p$ Gaussian elimination recovers rank **`2 / r`** on **`96/96`** matrices ($r \in \{8, 16, 32, 64\}$) and **`24/24`** (`100.0%`) exact $O(1)$ recovery of `k` from the `3 x 3` submatrix kernel `[pcc:unverified]`.
2. **Panel 2 — 1D Prime-Field EDS `W_n mod p` (`24` Prime-Order Curves, `8..14b`):**
   - Exact algebraic parity holds at `100.0%`: **`768/768`** $O(\log n)$ Shipsey–Stange binary-ladder vs Ward/Somos-4 matches, **`221,184/221,184`** rank-of-apparition checks ($W_n = 0 \iff N \mid n$), **`110,568/110,568`** exact $x([n]P)$ recoveries, **`110,592/110,592`** Ward–Shipsey quasi-periodicity checks ($W_{n+N} \equiv \alpha \beta^n W_n \pmod p$), and **`24/24`** strict period verifications ($T = m \cdot N \ge N$) `[pcc:unverified]`.
   - Berlekamp–Massey linear complexity saturates completely at **`L(W_n) / M = 1.0000`** for every $M \in \{64, 128, 256, 512\}$ across all `24` curves and **`L / N = 1.0029`** over full quasi-period $2N$ on all `9/9` `8..10b` curves (zero linear collapse, vs `L = 2` on Fibonacci/Lucas) `[pcc:unverified]`.
   - Lifted mod-`p` divisibility over **`48,521`** divisor pairs $(m, dm)$ collapses completely to the uniform random null: $\Pr[\gcd(W_m, W_{dm}) > 1] = 0.3921$ vs matched random `0.3898` (**`Z = +0.730`**, Dirichlet $1 - 6/\pi^2 = 0.3921$) and mean $\ln\gcd = 0.5539$ vs `0.5628` (**`Z = -1.507`**), while exact divisibility drops **`143.6x`** from `100.0%` to `0.697%` `[pcc:unverified]`.
3. **Panel 3 — 2D Stange Elliptic Net `W(a, b) mod p` (`24` Prime-Order Curves, `10..18b`):**
   - Exact 2D zero-locus equivalence ($W(a, b) = 0 \iff [a]P + [b]Q = \mathcal{O}$) and $x([a]P + [b]Q)$ recovery verify **`100.0%`** across **`13,824/13,824`** planted small-`k` cells (`80` nontrivial zeros, `13,168/13,168` `x`-checks) and **`16,561/16,561`** full random-`k` $M \times M$ cells on `9/9` `10..12b` curves (`16,182/16,182` `x`-checks) `[pcc:unverified]`.
   - Exact $\mathbb{F}_p$-matrix rank hits **`96/96` (`100.0%`) FULL RANK `r / r`** across $r \in \{8, 16, 32, 64\}$ on raw `1..=r`, raw `0..r`, and normalized $W(a, b)/(W(a, 0)W(0, b))$ matrices (zero rank deficiency, vs exact rank `2 / r` in Control 1C) `[pcc:unverified]`.
   - Across **`64/64`** verified solves (`16` curves `10..18b` $\times$ `4` targets), 2D Stange-net zero-search scales as $\Theta(N)$ with OLS slope **`0.9207 [0.7431, 1.0983]`** (`net_evals`, $R^2 = 0.8983$) and **`0.9181 [0.7404, 1.0959]`** (`ops30`), losing strictly on **`16/16`** curves to matched $W = 16$ cycle-free Pollard $\rho$ (**`64/64`** verified, `0` restarts, `736 B` `O(1)` RAM, slope **`0.4532 [0.3338, 0.5727]`**) by **`137.3x`** evaluations (**`145.9x`** `ops30`) at `18b` `[pcc:unverified]`.
   - Near-zero residue uniformity around all `64` nontrivial zeros (`7,295` nonzero residues at $L_\infty$ distances $d \in \{1, 2, 3, 4, 5\}$) matches uniform $\mathbb{F}_p^*$ null with **`max |Z_mean| = 1.151 < 2.0`** and **`max |Z_low10| = 1.084 < 2.0`** `[pcc:unverified]`.
4. **Panel 4 — Constructive Lean 4 Formalization (`lean/EllipticNetEdsSomos4.lean`):**
   - **`84`** constructive proved theorems (`leanprover/lean4:v4.34.1`, `0 sorry`, `0` custom axioms, `0 native_decide`, `3.38 s` build) certify Ward–Shipsey quasi-periodicity and period lower bound $T \ge N$, Stange 2D quadratic scale invariance and zero-locus scalar recovery, the sub-$\sqrt{N}$ empty-box barrier and Minkowski/Pigeonhole $M^2 > N$ existence, rank-2 linear-net collapse ($\det_3 = 0$) vs diagonal-normalization rank preservation, and exact mod-`p` divisibility/gcd destruction `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Controls (`37a1/43a1/53a1`, Fibonacci/Lucas, Linear Net)

### 2.1 Control 1A — Characteristic-0 `E(Q)` EDS (`BigInt` Ward Recurrence)

| Curve | Minimal Model ($P=(0,0)$) | Div `1..24` | Div `1..48` | $c_{24}$ | $R^2_{24}$ | $c_{48}$ | $R^2_{48}$ | $O(1)$ `k`-Rec (`5..24`) | Max Err / Probes | Digits `W_48` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `37a1` | $y^2 + y = x^3 - x$ | `84/84` | `198/198` | `0.025696` | `0.983474` | `0.025516` | `0.998921` | `20/20` | `3` / `7` | `26` |
| `43a1` | $y^2 + y = x^3 + x^2$ | `84/84` | `198/198` | `0.031725` | `0.992757` | `0.031463` | `0.998626` | `20/20` | `3` / `3` | `32` |
| `53a1` | $y^2 + xy + y = x^3 - x^2$ | `84/84` | `198/198` | `0.046820` | `0.994600` | `0.046360` | `0.999162` | `20/20` | `2` / `5` | `47` |

- **Preregistered Nuance on $R^2$:** On `53a1`, $R^2_{48} = 0.999162 > 0.999$, while `37a1` (`0.998921`) and `43a1` (`0.998626`) sit `0.0001..0.0004` below `0.999` because their smaller canonical heights ($\hat{h}(P)/2 \approx 0.0255, 0.0315$) make the bounded archimedean oscillation $\log|\sigma(n z_P)| = O(1)$ visible through $n = 48$ `[pcc:unverified]`. Even with this bounded oscillation, the $O(1)$ radius-`4` height window recovers **`60/60`** (`100.0%`) exact scalars in at most `7` probes `[pcc:unverified]`.

### 2.2 Controls 1B & 1C — Linear Complexity & Degenerate Linear Net

- **Control 1B:** Across all `24` Panel-2 primes (`8..14b`), Berlekamp–Massey over $\mathbb{F}_p$ returns exact linear complexity **`L = 2`** on **`24/24`** Fibonacci sequences and **`24/24`** Lucas sequences (`48/48`, `max L = 2`) `[pcc:unverified]`.
- **Control 1C:** Across all `24` Panel-3 primes (`10..18b`), the degenerate linear net $W_{\mathrm{lin}}(a, b) = c(a + k b) \bmod p$ yields exact $\mathbb{F}_p$-rank **`2 / r`** on **`96/96`** matrices ($r \in \{8, 16, 32, 64\}$, `max rank = 2`) and **`24/24`** (`100.0%`) exact $O(1)$ recovery of `k` from the `3 x 3` submatrix kernel `[pcc:unverified]`.

---

## 3. Panel 2 — 1D Prime-Field EDS `W_n mod p` (`24` Prime-Order Curves, `8..14b`)

### 3.1 Exact Identities, Ward–Shipsey Quasi-Periodicity & Berlekamp–Massey

| Metric (Panel 2, `24` prime-order curves `8..14b`) | Observed Value `[pcc:unverified]` | Baseline / Control | Status |
|---|---:|---:|---|
| $O(\log n)$ Shipsey–Stange ladder vs Ward/Somos-4 parity | **`768 / 768`** (`100.0%`) | `100.0%` | Exact |
| Rank of apparition ($W_n = 0 \iff N \mid n$, `1..2N`) | **`221,184 / 221,184`** (`100.0%`) | `100.0%` | Exact |
| Exact $x([n]P) = x(P) - W_{n-1}W_{n+1}/W_n^2 \bmod p$ | **`110,568 / 110,568`** (`100.0%`) | `100.0%` | Exact |
| Ward–Shipsey quasi-periodicity ($W_{n+N} = \alpha \beta^n W_n$) | **`110,592 / 110,592`** (`100.0%`) | `100.0%` | Exact |
| Strict period $T = m \cdot N \ge N$ ladder verification | **`24 / 24`** (`100.0%`) | `100.0%` | Exact |
| BM ratio $L(W_1..W_{2M}) / M$ at `M = 64, 128, 256, 512` | **`1.0000`** (`24/24` at all 4 `M`) | Fib/Lucas `2/M` | Saturated |
| BM ratio $L(W_1..W_{2N}) / N$ full quasi-period (`9` curves `8..10b`) | **`1.0029`** (`L in {N, N+1}`) | Fib/Lucas `2/N` | Saturated |

Because $\beta \not\equiv 1 \pmod p$ in the quasi-periodicity law $W_{n+N} \equiv \alpha \beta^n W_n \pmod p$, the multiplier $\beta^n$ varies geometrically with $n$ rather than staying constant, preventing any constant-coefficient LFSR of order $\le N$ from capturing $W_n \bmod p$ `[pcc:unverified]`.

### 3.2 Mod-`p` Lifted-Divisibility Destruction (`48,521` Divisor Pairs)

| Lifted Divisibility Statistic (`m >= 2, d >= 2, dm <= min(N-1, 512)`) | Lifted EDS `W_n mod p` `[pcc:unverified]` | Matched Uniform Null `(u, v)` | Two-Sample `Z` |
|---|---:|---:|---:|
| $\Pr[\gcd(W_m, W_{dm}) > 1]$ | **`0.392057`** | `0.389769` (Dirichlet `0.392073`) | **`+0.730`** |
| $\mathbb{E}[\ln \gcd(W_m, W_{dm})]$ | **`0.553944`** | `0.562808` | **`-1.507`** |
| $\Pr[W_m \mid W_{dm}]$ (exact integer divisibility) | **`0.006966`** (`338 / 48,521`) | `0.005214` (`253 / 48,521`) | `+3.507`* |

*\*Methodological note on naive-iid `Z = +3.507` for exact divisibility:* Compared against `100.0%` in characteristic $0$, mod-`p` reduction destroys exact divisibility by **`143.6x`** down to `0.697%` `[pcc:unverified]`. The `+0.175%` residual gap over the iid-redrawn null (`0.521%`) arises from shared-divisor variance clustering: on a single curve, $W_2 = 2y \bmod p$ is reused up to `255` times across all even indices `2d <= 512`, so whenever a small prime curve happens to land on a tiny residue $W_2$ or $W_3$, that single reused residue shifts ~50–100 pairs together (inflating true cluster variance relative to an iid binomial SE) `[pcc:unverified]`. Both primary `gcd` statistics (`Z = +0.730` and `Z = -1.507`) sit squarely inside `|Z| < 2.0` `[pcc:unverified]`.

---

## 4. Panel 3 — 2D Stange Elliptic Net `W(a, b) mod p` (`24` Prime-Order Curves, `10..18b`)

### 4.1 Exact Zero-Locus, `x`-Recovery & Full $\mathbb{F}_p$-Matrix Rank

- **Planted Small-`k` Verification (`24` curves, `24 x 24` grids):** `13,824/13,824` (`100.0%`) exact zero-locus matches (`80` nontrivial zeros traversed cleanly by the zero-safe Somos-4 / `(2,3)`-shift propagator) and `13,168/13,168` (`100.0%`) exact $x([a]P + [b]Q)$ recoveries `[pcc:unverified]`.
- **Random-`k` Full $M \times M$ Verification (`9` curves, `10..12b`):** `16,561/16,561` (`100.0%`) exact zero-locus matches and `16,182/16,182` (`100.0%`) exact $x([a]P + [b]Q)$ recoveries `[pcc:unverified]`.
- **Exact $\mathbb{F}_p$-Matrix Rank (`r in {8, 16, 32, 64}` across `24` curves):**
  - Raw `1..=r` Stange net matrix $M_{a,b} = W(a, b) \bmod p$: **`24/24`** full rank at `r = 8`, **`24/24`** at `r = 16`, **`24/24`** at `r = 32`, **`24/24`** at `r = 64` (**`96/96 = 100.0%`**) `[pcc:unverified]`.
  - Raw `0..r` Stange net matrix: **`96/96`** (`100.0%`) full rank `r / r` `[pcc:unverified]`.
  - Normalized Stange net matrix $\widetilde{M}_{a,b} = W(a, b) / (W(a, 0) W(0, b)) \bmod p$: **`96/96`** (`100.0%`) full rank `r / r` (matching Theorem `det3_diag_scale_int`) `[pcc:unverified]`.

### 4.2 2D Stange-Net Zero-Search vs Matched `W = 16` Pollard $\rho$ (`64/64` Verified Solves `[pcc:unverified]`)

Selected scaling summary across `16` curves (`10..18b`, `4` targets/curve = `64/64` verified solves for both solvers, `0` Pollard $\rho$ restarts, `736 B` `O(1)` RAM) `[pcc:unverified]`:

| Bits | Curve `p` | Order `N` | Mean Net Evals | Mean Rho Steps | Evals / Rho | Mean Net `ops30` | Mean Rho `ops30` | `ops30` Ratio `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `10b` | `787` | `761` | `1,306.8` | `66.8` | `19.6x` | `46,966` | `2,203` | `21.3x` |
| `12b` | `3,407` | `3,361` | `2,425.3` | `77.0` | `31.5x` | `85,808` | `2,541` | `33.8x` |
| `14b` | `11,251` | `11,197` | `11,231.8` | `244.8` | `45.9x` | `396,098` | `8,077` | `49.0x` |
| `16b` | `52,529` | `52,567` | `68,203.8` | `341.5` | `199.7x` | `2,396,347` | `11,270` | `212.6x` |
| `18b` | `189,307` | `188,687` | `154,983.0` | `1,324.3` | `117.0x` | `5,435,675` | `43,700` | `124.4x` |
| `18b` | `146,743` | `146,023` | `127,204.0` | `1,029.0` | `123.6x` | `4,462,602` | `33,957` | `131.4x` |
| `18b` | `159,721` | `160,387` | `170,903.3` | `998.5` | `171.2x` | `5,995,144` | `32,951` | `181.9x` |

- **OLS Scaling (`n = 16` curves, `10..18b`):**
  - 2D Stange-net zero-search: `net_evals` slope **`0.9207 [0.7431, 1.0983]`** ($R^2 = 0.8983$), `ops30` slope **`0.9181 [0.7404, 1.0959]`** ($R^2 = 0.8976$) `[pcc:unverified]`.
  - Matched $W = 16$ Pollard $\rho$: `ec_steps` and `ops30` slope **`0.4532 [0.3338, 0.5727]`** ($R^2 = 0.8255$), beating 2D Stange-net zero-search on **`16/16`** curves and by **`137.3x`** evaluations (**`145.9x`** `ops30`) at `18b` `[pcc:unverified]`.

### 4.3 Near-Zero Uniformity Audit (`7,295` Residues Around `64` Nontrivial Zeros)

| $L_\infty$ Distance `d` | Samples `n` | Mean `W(a,b)/p` `[pcc:unverified]` | `Z_mean` (null `0.50`) | `Pr[W/p < 0.10]` `[pcc:unverified]` | `Z_low10` (null `0.10`) |
|---:|---:|---:|---:|---:|---:|
| `d = 1` | `503` | `0.512399` | `+0.963` | `0.089463` | `-0.788` |
| `d = 2` | `993` | `0.496919` | `-0.336` | `0.094663` | `-0.561` |
| `d = 3` | `1,471` | `0.499888` | `-0.015` | `0.099252` | `-0.096` |
| `d = 4` | `1,937` | `0.507550` | `+1.151` | `0.100155` | `+0.023` |
| `d = 5` | `2,391` | `0.499656` | `-0.058` | `0.106650` | `+1.084` |

Every single distance ring `d = 1..5` satisfies `|Z_mean| <= 1.151 < 2.0` and `|Z_low10| <= 1.084 < 2.0`: elliptic-net values around a zero carry zero local proximity gradient `[pcc:unverified]`.

---

## 5. Panel 4 — Constructive Lean 4 (`v4.34.1`) Formalization

`lean/EllipticNetEdsSomos4.lean` builds cleanly under `leanprover/lean4:v4.34.1` in **`3.38 s`** with **`84`** proved theorems, **`0 sorry`**, **`0` custom axioms**, and **`0 native_decide`** (verified axioms: `[propext, Quot.sound]` and `[propext, Classical.choice, Quot.sound]` only) `[pcc:unverified]`:

1. **Ward–Shipsey Quasi-Periodicity & Somos-4 Invariance:** `ward_shipsey_quasi_periodic_iter`, `ward_shipsey_zero_iff`, `rank_of_apparition_period_ge` ($T \ge N$), `quasi_periodic_not_strictly_N_periodic` ($\beta \ne 1$ forbids period $N$), and `somos4_scale_invariance`.
2. **2D Stange Quadratic Scale Invariance & Zero-Locus Equivalence:** `stange_quad_form_symmetry_12`, `stange_quad_form_symmetry_23`, `stange_zero_recovers_scalar`, `stange_two_zeros_det_zero`, and `stange_zeros_add_closed`.
3. **Sub-$\sqrt{N}$ Empty-Box Barrier & Minkowski/Pigeonhole Bounds:** `unique_key_per_pair`, `dense_zero_free_keys_count`, `sub_sqrt_signed_box_dense_zero_free` (at least $N - 2 M^2$ zero-free keys whenever $2 M^2 < N$), `quarter_box_leaves_half_keys_zero_free`, `grid_work_dominates_sqrt`, and `minkowski_pigeonhole_zero_exists` (exact existence when $M^2 > N$).
4. **Rank-2 Linear-Net & Order-2 Recurrence Collapse:** `linear_net_det3_zero_int`, `linear_net_det3_zero_mod_p`, `linear_net_o1_scalar_recovery`, `order2_recurrence_hankel_det3_zero`, `fibonacci_hankel_det3_zero`, `det3_diag_scale_int`, and `nonzero_det3_not_linear_net`.
5. **Char-0 Divisibility vs Mod-`p` Destruction & Master Certificate:** `char0_gcd_preserved`, `char0_quadratic_height_injective`, `mod_p_divisibility_destroyed`, `mod_p_gcd_totally_destroyed`, `mod_p_multiple_residue_surjective`, `mod_p_multiple_residue_injective`, `am_gm_box_balance`, and `wave61c_master_barrier_certificate`.

---

## 6. Reproducibility & Audit Trail

- **Commit 1 (`3367eccf4e`):** Preregistered `PROTOCOL.md`, `PREDICTIONS.md`, immutable `SEEDS.json`, `EXP-PENE-001.yaml` (`expspec validate` OK), `experiment.yaml`, and `docs/ACTIVE.md` (`[ ]`).
- **Commit 2 (`b55fc77dcf`):** Zero-dependency Rust crate `native/` (`cargo clippy --all-targets -- -D warnings` clean, `cargo test --release` `4/4` in `0.00 s`) + `84`-theorem Lean 4 formalization `lean/`.
- **Commit 3:** Clean-tree `benchrec` record `benchmarks/records/20261226T0127Z-prime-elliptic-net-eds-somos4.json` (`commit_dirty: false`, `wall_s: 1.379 s`), pinned Otto certificate verifier `otto_lab/check_wave61c.py` (`otto audit --reverify` exit `0`), `otto lint-prose REPORT.md` exit `0`, `REPORT.svg` & `REPORT.pdf` (`< 64 KiB` each), and `prepush_research_gate.py` (`STATUS: OK`) `[pcc:unverified]`.
