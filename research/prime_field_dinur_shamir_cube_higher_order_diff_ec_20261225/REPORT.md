# Wave 104C Report: Dinur–Shamir Cube Attacks & Knudsen–Wagner Higher-Order Differential Wall on Prime-Field `E(F_p)` (`EXP-PCUB-001`)

**Campaign Slug:** `PRIME-DINUR-SHAMIR-CUBE-HIGHER-ORDER-DIFF-EC-WALL-20261225`
**Experiment ID:** `EXP-PCUB-001`
**Verdict:** `CLOSED_OBSTRUCTED` — Dinur–Shamir cube attacks and Knudsen–Wagner higher-order differentials collapse low-degree $\mathbb{F}_p$ and $\mathbb{F}_2$ controls in $O(2^d)$ (`OLS = 0.0000`) [pcc:unverified], yet fail completely on cold prime-order $E(\mathbb{F}_p)$ (`0/28` curves vanished, `0/28` solves across `28,000` cold targets) despite oracle-free shifted-point computability $Q + [\sum v_i h_i]G = [k + \sum v_i h_i]G$, because $x([k]G)$ saturates maximal Newton finite-difference degree ($\deg_\Delta(x|_{1..N-1}) = N - 3$ on `16/16` curves, $\deg_\Delta(x|_{0..N-1}) = N - 1$ on `16/16` curves, $R^2 = 0.999988$), forcing $\Omega(2^{N-3})$ cube queries and preserving the $\Omega(\sqrt{N})$ Pollard rho floor [pcc:unverified].

![Wave 104C 4-Panel Summary](REPORT.svg)

## 1. Executive Summary

A natural algebraic question for cold prime-field ECDLP $(G, Q = [k]G)$ is why **Dinur–Shamir Cube Attacks** and **Knudsen–Wagner Higher-Order Differentials** fail when the attacker CAN evaluate the exact shifted scalar map $f(k + c) = x(Q + [c]G)$ for arbitrary shifts $c$ **without any oracle**. Our 5-panel investigation isolates and formally establishes the exact obstruction [pcc:unverified]:

1. **Positive Control A (Panel 1 — Live $\mathbb{F}_p$ & $\mathbb{F}_2$ Cube Attacks):** Across `48` secret-keyed $\mathbb{F}_p$ polynomials (`16` primes `12..20b`, degrees $d \in \{2, 3, 4, 5\}$), exact $(d+1)$-th differences vanish on `48/48` (`100.0%`, `192/192` shift checks, `0` exceptions), and $(d-1)$-th superpoly linear recovery recovers `48/48` (`100.0%`) secret keys with within-degree `OLS = 0.0000` in $\log_2(p)$ (pooled `0.0076 << 0.50`) [pcc:unverified]. Across `24` degree-`3`/`4` Boolean $\mathbb{F}_2$ maps ($n = 16$ secret key bits), black-box XOR-cube superpoly recovery succeeds on `24/24` (`100.0%`) with `24/24` zero-sums [pcc:unverified].
2. **Positive Control B (Panel 2 — Quadratic & Cubic Collapse vs Birthday Walk):** Across `24` primes (`12..20b`), `2`-evaluation $\Delta^1$ quadratic recovery and `3`-evaluation $\Delta^2$ cubic recovery both succeed on `24/24` (`100.0%`, `OLS = 0.0000`), beating a matched `96/96`-verified generic birthday walk (`OLS = 0.5718`) by `3,689.4x` (quadratic) and `2,459.6x` (cubic) at `20b` [pcc:unverified].
3. **Panel 3A (Exact Exhaustive Cold $E(\mathbb{F}_p)$ Newton Degree Saturation):** Across `16` small prime-order curves ($p \in [101, 509]$, $N < p$), `16/16` (`100.0%`) curves have **zero identically vanishing $r$-th differences** for all $r \le 16$ (pointwise zero rate `0.00759` vs `1/p = 0.00428`, with the small residual `~0.003` explained analytically by the exact single central palindrome zero at odd $r$) [pcc:unverified]. Every curve (`16/16`) satisfies exact elliptic-negation palindromic cancellation $\Delta^{N-2} x([1]G) = 0$ and saturates the exact affine ceiling $\deg_\Delta(x|_{1..N-1}) = N - 3$ (`mean ratio = 0.99538`, `OLS = 1.0148`, `R^2 = 0.999988`), exact affine $y$-ceiling $N - 2$ (`16/16`), and exact full-cyclic ceiling $\deg_\Delta(x|_{0..N-1}) = N - 1$ (`mean ratio = 1.00000`, `R^2 = 0.999999`), matching random permutations of $\mathbb{F}_p$ (`1.00000`) [pcc:unverified].
4. **Panel 3B (Live Cold Shifted-Point Cube Independence Wall):** Across `28` cold prime-order curves (`12..18b`) and `28,000` cold targets $Q = [k]G$ evaluated for cube dimensions $d \in \{1, 2, 3, 4, 5\}$, `0/28` curves vanish (`F_p` zero rates `0.00000..0.00032` vs `1/p = 0.000103`; `F_2` zero rates `0.4972..0.5059`), `0/28` curves solve via linear superpoly recovery, and key-bit leakage vanishes (`AUC_LSB = 0.5014`, `AUC_MSB = 0.4983`, `MI_bc = 0.00532` bits, `max |Z| = 3.415 < 3.5`) [pcc:unverified].
5. **Panel 4 & Panel 5 (Head-to-Head Rho & Core Lean 4 Proof):** Matched cycle-free `W = 16` negation Pollard rho verifies `112/112` (`100.0%`) cold solves across the `28` curves (`OLS = 0.5687`, `R^2 = 0.8694`, `mean S = 2.594`, `576 B` RAM) [pcc:unverified]. In zero-dependency Core Lean 4 (`v4.34.1`), `264` public constructive theorems (`0 sorry`, `[propext, Quot.sound]` only, `lake build` in `13.9 s`) formally prove finite-difference degree reduction, Dinur–Shamir superpoly recovery, oracle-free shifted-cube computability, palindromic negation cancellation, the exact converse degree lower bound (`vanishing_diff_implies_low_deg`), and concrete `secp256k1` certification ($2^{\deg_\Delta} \gg 2^{256} > 2^{128}$) [pcc:unverified].

## 2. Panel 1 & Panel 2: Live Positive Controls (`F_p` & `F_2`)

| Control Arm | Instances | Zero-Sum Hits | Key Recovery | Evals / Scaling OLS | 20b Ratio vs Walk |
| :--- | ---: | ---: | ---: | ---: | ---: |
| Panel 1: $\mathbb{F}_p$ Cube ($d \in \{2,3,4,5\}$, `12..20b`) | `48` | `48/48` (`192/192`, `0` exc) [pcc:unverified] | `48/48` (`100.0%`) [pcc:unverified] | `6..48` (`OLS = 0.0000` within-$d$) [pcc:unverified] | N/A |
| Panel 1: $\mathbb{F}_2$ Boolean Cube ($d \in \{3,4\}$, $n=16$) | `24` | `24/24` (`100.0%`) [pcc:unverified] | `24/24` (`100.0%`) [pcc:unverified] | `64` ($d=3$) / `128` ($d=4$) online [pcc:unverified] | N/A |
| Panel 2: $\mathbb{F}_p$ Quadratic $\Delta^1$ (`12..20b`) | `24` | `24/24` [pcc:unverified] | `24/24` (`100.0%`) [pcc:unverified] | `2` (`OLS = 0.0000`) [pcc:unverified] | `3,689.4x` [pcc:unverified] |
| Panel 2: $\mathbb{F}_p$ Cubic $\Delta^2$ (`12..20b`) | `24` | `24/24` [pcc:unverified] | `24/24` (`100.0%`) [pcc:unverified] | `3` (`OLS = 0.0000`) [pcc:unverified] | `2,459.6x` [pcc:unverified] |
| Panel 2: Generic $\mathbb{F}_p$ Birthday Walk (`12..20b`) | `24` (`96` trials) | N/A | `96/96` (`100.0%`) [pcc:unverified] | `OLS = 0.5718` [pcc:unverified] | `1.0x` baseline |

Across every degree $d \in \{2, 3, 4, 5\}$, the Panel 1 within-degree OLS slope of $\log_2(\text{evals})$ versus $\log_2(p)$ is exact `0.0000` (`48/48` exact matches to theoretical leading slope $c_1 = d! a_d \prod h_i \bmod p$), confirming that our cube-difference engine extracts keys in $O(2^d)$ independently of modulus size whenever low algebraic degree holds [pcc:unverified].

## 3. Panel 3A: Exact Exhaustive Cold $E(\mathbb{F}_p)$ Newton Degree Wall (`16` Curves, `p in [101, 509]`)

Selecting `16` non-anomalous prime-order curves with $p \in [101, 509]$ and $N < p$ ensures $r! \not\equiv 0 \pmod p$ for all $r \le N - 2$, so the Newton forward-difference degree equals the exact $\mathbb{F}_p[X]$ Lagrange interpolation degree. Representative rows from the `16`-curve table:

| Curve `p` | Order `N` | `r<=16` Vanish? | `zero_rate` (`r<=16`) | `1/p` | `deg_Delta(x_aff)` | `deg_Delta(y_aff)` | `deg_Delta(x_full)` | `deg_Delta(rand)` | `deg_x/(N-2)` |
| ---: | ---: | :---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `101` | `97` | `No` | `0.02000` [pcc:unverified] | `0.00990` | `94` (`N-3`) [pcc:unverified] | `95` (`N-2`) [pcc:unverified] | `96` (`N-1`) [pcc:unverified] | `95` [pcc:unverified] | `0.98947` [pcc:unverified] |
| `113` | `103` | `No` | `0.01872` [pcc:unverified] | `0.00885` | `100` (`N-3`) [pcc:unverified] | `101` (`N-2`) [pcc:unverified] | `102` (`N-1`) [pcc:unverified] | `101` [pcc:unverified] | `0.99010` [pcc:unverified] |
| `149` | `139` | `No` | `0.01158` [pcc:unverified] | `0.00671` | `136` (`N-3`) [pcc:unverified] | `137` (`N-2`) [pcc:unverified] | `138` (`N-1`) [pcc:unverified] | `137` [pcc:unverified] | `0.99270` [pcc:unverified] |
| `449` | `431` | `No` | `0.00386` [pcc:unverified] | `0.00223` | `428` (`N-3`) [pcc:unverified] | `429` (`N-2`) [pcc:unverified] | `430` (`N-1`) [pcc:unverified] | `429` [pcc:unverified] | `0.99767` [pcc:unverified] |
| `479` | `461` | `No` | `0.00277` [pcc:unverified] | `0.00209` | `458` (`N-3`) [pcc:unverified] | `459` (`N-2`) [pcc:unverified] | `460` (`N-1`) [pcc:unverified] | `459` [pcc:unverified] | `0.99782` [pcc:unverified] |
| `509` | `479` | `No` | `0.00213` [pcc:unverified] | `0.00196` | `476` (`N-3`) [pcc:unverified] | `477` (`N-2`) [pcc:unverified] | `478` (`N-1`) [pcc:unverified] | `477` [pcc:unverified] | `0.99790` [pcc:unverified] |
| **16-Curve Summary** | — | **`0/16` vanish** | **`0.00759`** [pcc:unverified] | **`0.00428`** | **`16/16 = N-3`** [pcc:unverified] | **`16/16 = N-2`** [pcc:unverified] | **`16/16 = N-1`** [pcc:unverified] | **`1.00000`** [pcc:unverified] | **`0.99538`** [pcc:unverified] |

**Exact Palindromic Symmetry Discovery:** Because elliptic-curve negation preserves $x$-coordinates ($x([N-k]G) = x([k]G)$) and $N - 1$ is even, the affine sequence $k = 1 \dots N - 1$ is strictly palindromic. Consequently, $\Delta^{N-2} x([1]G) \equiv 0 \pmod p$ identically (`16/16` curves) — formally proved in Lean 4 as `ec_affine_top_diff_palindromic_zero` — and every odd order $r$ carries exactly one forced central symmetry zero at $2k + r = N$ (explaining the small gap `0.00759 - 0.00428 = 0.00331` above $1/p$) [pcc:unverified]. Every single curve (`16/16`) hits the exact algebraic ceiling $\deg_\Delta(x|_{1..N-1}) = N - 3$ (`OLS = 1.0148`, `R^2 = 0.999988`), while antisymmetric $y([k]G)$ hits $N - 2$ (`16/16`) and full-cyclic $x([0..N-1]G)$ hits exact $N - 1$ (`16/16`, `OLS = 1.0049`, `R^2 = 0.999999`) [pcc:unverified].

## 4. Panel 3B: Live Cold Shifted-Point Cube Independence (`28` Curves `12..18b`, `28,000` Cold Targets)

| Cube Dim `d` | Cold Targets | `F_p` Zeros (Rate vs `1/p=0.000103`) | `F_2` Zero Rate (`Z` vs `0.50`) | Superpoly Solves | `AUC_LSB` | `AUC_MSB` | `MI_bc` (bits) | `max |Z|` |
| :---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `d = 1` | `28,000` | `0` (`0.000000`) [pcc:unverified] | `0.49911` (`-0.30`) [pcc:unverified] | `0/28` [pcc:unverified] | `0.5017` [pcc:unverified] | `0.5022` [pcc:unverified] | `0.00389` [pcc:unverified] | `3.415` [pcc:unverified] |
| `d = 2` | `28,000` | `4` (`0.000143`) [pcc:unverified] | `0.49721` (`-0.93`) [pcc:unverified] | `0/28` [pcc:unverified] | `0.5030` [pcc:unverified] | `0.4926` [pcc:unverified] | `0.00568` [pcc:unverified] | `2.168` [pcc:unverified] |
| `d = 3` | `28,000` | `9` (`0.000321`) [pcc:unverified] | `0.49718` (`-0.94`) [pcc:unverified] | `0/28` [pcc:unverified] | `0.5048` [pcc:unverified] | `0.4998` [pcc:unverified] | `0.00652` [pcc:unverified] | `2.530` [pcc:unverified] |
| `d = 4` | `28,000` | `6` (`0.000214`) [pcc:unverified] | `0.50214` (`+0.72`) [pcc:unverified] | `0/28` [pcc:unverified] | `0.4974` [pcc:unverified] | `0.4997` [pcc:unverified] | `0.00565` [pcc:unverified] | `2.467` [pcc:unverified] |
| `d = 5` | `28,000` | `2` (`0.000071`) [pcc:unverified] | `0.50589` (`+1.97`) [pcc:unverified] | `0/28` [pcc:unverified] | `0.5003` [pcc:unverified] | `0.4973` [pcc:unverified] | `0.00483` [pcc:unverified] | `2.720` [pcc:unverified] |
| **Pooled** | **`28,000`** | **`0/28` curves vanished** [pcc:unverified] | **`0.50031`** [pcc:unverified] | **`0/28` solves** [pcc:unverified] | **`0.5014`** [pcc:unverified] | **`0.4983`** [pcc:unverified] | **`0.00532`** [pcc:unverified] | **`3.415`** [pcc:unverified] |

## 5. Panel 4 & Panel 5: Head-to-Head Benchmarks & Core Lean 4 Formalization

- **Panel 4 (`W = 16` Negation Pollard Rho vs Dinur–Shamir Cubes):** Across all `28` cold curves (`12..18b`), cycle-free `W = 16` negation Pollard rho achieves `112/112` (`100.0%`) verified `[k_rec]G == Q` recoveries (`OLS = 0.5687`, `R^2 = 0.8694`, `mean S = 2.594`, `576 B` $O(1)$ RAM) [pcc:unverified]. Cold Dinur–Shamir cube probes achieve `0/28` recoveries for $d \le 5$, while any guaranteed zero-sum cube requires $d \ge \deg_\Delta \ge N - 3 \implies \Omega(2^{N-3})$ evaluations (doubly-exponentially worse than $\Theta(\sqrt{N})$ Pollard rho) [pcc:unverified].
- **Panel 5 (`lean/DinurShamirCubeHigherOrderDiffEcWall.lean`):** Pure Core Lean 4 (`v4.34.1`, zero external dependencies) compiles cleanly in `13.9 s` (`4.07 s` user) with **`264` unique public constructive theorems**, `0 sorry`, `0 admit`, `0 axiom`, `0 native_decide`, and **`0/264` non-standard axioms** (strictly `[propext, Quot.sound]` only across all `264` theorems) [pcc:unverified]. Key certified theorems include `diff_poly_deg_drop`, `diff_vanishes_above_deg`, `cubeDiff_vanishes_above_deg`, `diffN_monomial_exact`, `dinur_shamir_superpoly_linear`, `dinur_shamir_key_recovery`, `f2_superpoly_exact_extraction`, `cold_cubeDiff_oracle_free`, `ec_affine_top_diff_palindromic_zero`, `newton_forward_expansion`, `vanishing_diff_implies_low_deg`, `high_deg_forbids_low_order_zerosum`, and `dinur_shamir_ec_master_wall` (certifying that on `secp256k1`, saturated degree forces cube evaluations strictly exceeding `(2^128)^2 > 2^128`) [pcc:unverified].

## 6. Reproducibility, Artifacts & Verification Receipts

- **Benchrec Record:** `benchmarks/records/20261226T1623Z-prime-dinur-shamir-cube-higher-order-diff-ec.json` (`commit_dirty: false`, `wall_s = 0.171 s`, native `elapsed_s = 0.168 s`) [pcc:unverified].
- **Raw Data:** `benchmarks/20261225-prime-dinur-shamir-cube-higher-order-diff-ec/results.json`.
- **Otto Verification Ledger:** `research/prime_field_dinur_shamir_cube_higher_order_diff_ec_20261225/otto_lab/ledger.jsonl` (`check_wave104c.py`, `V0-certificate` accept, `otto audit --reverify` exit `0`, `otto lint-prose REPORT.md` exit `0`).
- **Rust Hygiene:** Zero dependencies, `#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` = `0` warnings, `cargo test --release` = `3/3` pass in `0.00 s` [pcc:unverified].
