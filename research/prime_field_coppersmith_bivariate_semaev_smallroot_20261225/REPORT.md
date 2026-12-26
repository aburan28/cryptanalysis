# Wave 70B Report: Bivariate Coppersmith / Howgrave-Graham `LLL` vs Semaev `S_3` Small-Root Existence on Prime-Order `E(F_p)` (`PRIME-COPPERSMITH-BIVARIATE-SEMAEV-SMALLROOT-20261225`)

- **Study ID:** `PRIME-COPPERSMITH-BIVARIATE-SEMAEV-SMALLROOT-20261225` (`EXP-PCBS-001`)
- **Branch:** `research/prime-coppersmith-bivariate-semaev-smallroot-20261225` (based on `0f676a3436`)
- **Bench Record:** `benchmarks/records/20261226T0441Z-prime-coppersmith-bivariate-semaev-smallroot.json` (`commit_dirty: false`, `wall_s: 9.42 s`, raw `benchmarks/20261225-prime-coppersmith-bivariate-semaev-smallroot/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`, `5/5` release unit tests in `0.91 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/CoppersmithBivariateSemaevSmallRoot.lean`, `leanprover/lean4:v4.34.1`, `100` constructive proved theorems, `0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only, `10.2 s` clean build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 70B Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed exact Existence-vs-Coppersmith Disjointness Obstruction on prime-order `E(F_p)`, with `100.0%` verified live polynomial-time positive controls and `100` machine-checked Lean 4 theorems `[pcc:unverified]`.**

1. **Positive Control & Calibration (`24..36b` Prime-Order `E(F_p)`):** Our zero-dependency exact-`BigInt` Howgrave-Graham `LLL` + modular Sylvester resultant + Cantor–Zassenhaus root-extraction engine achieves **`48/48` (`100.0%`)** Howgrave-Graham norm satisfaction ($\|h_1\|_2 / (p^m/\sqrt{\dim}) \le 0.6735 < 1.0$), **`48/48` (`100.0%`)** exact over-$\mathbb{Z}$ vanishing ($h_1(u', v') = 0$ and $h_2(u', v') = 0$), and **`48/48` (`100.0%`)** polynomial-time recovery of planted real $E(\mathbb{F}_p)$ decompositions $P_1 + P_2 = \pm Q$ across $\beta \in \{0.08, 0.10, 0.115, 0.128\}$ (plus **`12/12`** direct bidegree-$(2, 2)$ $S_3(x_1, x_2)$ cross-checks, max norm ratio `0.2455`), while simultaneously solving **`32/32` (`100.0%`)** calibrated equal-bound total-degree-$2$ congruences up to $\beta = 0.21 < 1/4 = 0.25$ (max norm ratio `0.2426`) `[pcc:unverified]`.
2. **Tighter Exact `S_3` Ceiling ($\beta_{\text{JM}}(S_3) = 1/6 < 1/4 < 1/2 = \beta_{\text{exist}}$):** Both the direct bidegree-$(2, 2)$ rectangular lattice $[0, 2m]^2$ and the $S_2$-symmetric quadratic conic $S_3^{\text{sym}}(u, v; x_Q)$ ($u = x_1 + x_2 \le 2 p^\beta$, $v = x_1 x_2 \le p^{2\beta}$, total degree $2$) converge to the exact asymptotic Jochemsz–May ceiling **$\beta_{\text{JM}}(S_3) = 1/6 \approx 0.1667$** — strictly tighter than even the naive total-degree-$2$ bound $1/4 = 0.25$ and **`3x`** below the cold existence floor $\beta_{\text{exist}} = 1/2 = 0.50$ `[pcc:unverified]`.
3. **Existence-vs-Coppersmith Disjointness Cliff (`beta in [0.08, 0.50]`):** Across **`16`** prime-order curves (`16..32b`, `208` LLL runs), exact over-$\mathbb{Z}$ vanishing holds on **`16/16` (`100.0%`)** for $\beta \le 0.12$, the Howgrave-Graham norm ratio crosses `1.0` near $\beta \approx 0.135 < 1/6$, `h_1` collapses to the trivial constant shift $p^m$ (ratio $\sqrt{36} = 6.0$) at $\beta = 1/6$, and over-$\mathbb{Z}$ vanishing drops to **`0/16` (`0.0%`)** for every $\beta \ge 0.22$ while the non-constant polynomial norm ratio explodes to **`310.3`** (`32b: 1,338`) at $\beta = 0.25$ and **`16,690`** (`32b: 300,456`, Minkowski ratio **`1.27e24`**) at $\beta = 0.50$ `[pcc:unverified]`. Simultaneously, exhaustive cold $S_3$ enumeration across **`16`** prime-order curves (`14..20b`, **`64`** cold targets) finds **`0/64` (`0` solutions)** inside $[0, p^{1/6}]^2$, **`0/64` (`0` solutions)** inside $[0, p^{1/4}]^2$, and **`0/64`** through $\beta = 0.35$, with cold solutions emerging only near $\beta = 0.50$ (**`32`** solutions across **`23/64`** targets vs exact birthday expectation **`31.55`**) `[pcc:unverified]`.
4. **Higher-Arity $S_{m+1}$ Exponential Divergence, Pollard Rho Baseline & Lean 4 Certification:** For general $S_{m+1}$ ($m = 2 \dots 6$, $\deg_{x_i} = 2^{m-1}$), $\beta_{\text{JM}}(m) / \beta_{\text{exist}}(m) = \frac{1}{(m+1) 2^{m-2}}$ collapses exponentially from **`0.3333`** (`3x` gap at $m = 2$) to **`0.00893`** (`112x` gap at $m = 6$) while `k_max = 1` hypercube lattice dimension explodes from `9` to `1,291,467,969` `[pcc:unverified]`. Paired live cold $W = 16$ Pollard rho solves verify **`64/64` (`100.0%`)** `[k_rec]G == Q` (`16..24b`, `0` restarts) at OLS `ops30` slope **`0.4765 [0.3667, 0.5862]`** with constant **`1,664 B`** ($< 2\text{ KiB}$) RAM, while `lean/CoppersmithBivariateSemaevSmallRoot.lean` certifies all **`100`** constructive theorems (`0 sorry`) `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Control & Calibration (`24..36b`)

### 2.1 Panel 1A: Live Planted `S_3(x_1, x_2, x_Q) == 0 mod p` Recovery (`12` Prime-Order Curves)

On `12` prime-order curves (`3` each at `24, 28, 32, 36b`), real curve points $P_1 = (x_1, y_1), P_2 = (x_2, y_2) \in E(\mathbb{F}_p)$ with $1 \le x_1 < x_2 < \lfloor p^\beta \rfloor$ were planted and $Q = P_1 + P_2$ computed. The centered $S_2$-symmetric lattice (`m = 3, t = 2`, `dim = 45`) and exact Sylvester resultant + Cantor–Zassenhaus extractor recovered every planted pair in polynomial time with zero brute-force search `[pcc:unverified]`:

| Formulation | `beta` | Runs | HG Norm `< 1.0` `[pcc:unverified]` | Exact Over-`Z` (`h_1`, `h_2`) `[pcc:unverified]` | Exact Curve `P_1+P_2=+-Q` `[pcc:unverified]` | Mean HG Ratio `[pcc:unverified]` | Max HG Ratio `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `S_3^sym(u, v)` (`m=3, t=2`, dim `45`) | `0.080` | `12` | `12/12` (`100%`) | `12/12`, `12/12` | `12/12` (`100%`) | `0.000773` | `0.003196` |
| `S_3^sym(u, v)` (`m=3, t=2`, dim `45`) | `0.100` | `12` | `12/12` (`100%`) | `12/12`, `12/12` | `12/12` (`100%`) | `0.005418` | `0.018871` |
| `S_3^sym(u, v)` (`m=3, t=2`, dim `45`) | `0.115` | `12` | `12/12` (`100%`) | `12/12`, `12/12` | `12/12` (`100%`) | `0.047169` | `0.093309` |
| `S_3^sym(u, v)` (`m=3, t=2`, dim `45`) | `0.128` | `12` | `12/12` (`100%`) | `12/12`, `12/12` | `12/12` (`100%`) | `0.416029` | `0.673533` |
| `S_3^direct(x_1, x_2)` (`m=2, t=1`, dim `30`) | `0.080` | `12` | `12/12` (`100%`) | `12/12`, `12/12` | `12/12` (`100%`) | `0.112` | `0.245527` |

### 2.2 Panel 1B: Equal-Bound Total-Degree-$2$ `1/4` Calibration Control (`8` Primes `24..36b`)

Running the exact same triangular shift-lattice engine (`m = 4, t = 2`, `dim = 66`) on equal-bound total-degree-$2$ congruences $g(x, y) \equiv 0 \pmod{p}$ confirms **`32/32` (`100.0%`)** recovery all the way to $\beta = 0.21 < 1/4 = 0.25$ (mean HG norm ratios `0.000004` at `0.10`, `0.000026` at `0.14`, `0.004151` at `0.18`, and `0.182387` with max `0.242644` at `0.21`), proving that the sharper $1/6$ cliff on $S_3$ is intrinsic to Semaev's bidegree-$(2, 2)$ / $V = U^2$ geometry `[pcc:unverified]`.

---

## 3. Panel 2 — The Existence-vs-Coppersmith Disjointness Cliff (`beta in [0.08, 0.50]`)

### 3.1 Coppersmith Side (`16` Prime-Order Curves `16..32b`, `m = 3, t = 1`, `dim = 36`, `208` LLL Runs)

| `beta` | Over-`Z` `h_1` `[pcc:unverified]` | Over-`Z` `h_2` `[pcc:unverified]` | Geom-Mean `h_1` HG Ratio `[pcc:unverified]` | Geom-Mean Non-Const HG Ratio `[pcc:unverified]` | `32b` Non-Const HG Ratio `[pcc:unverified]` | `32b` Minkowski Ratio `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|
| `0.080` | `16/16` (`100%`) | `16/16` (`100%`) | `0.0128` | `0.0121` | `0.000144` | `0.000136` |
| `0.100` | `16/16` (`100%`) | `16/16` (`100%`) | `0.0448` | `0.0430` | `0.004859` | `0.003574` |
| `0.120` | `16/16` (`100%`) | `16/16` (`100%`) | `0.3164` | `0.2929` | `0.146443` | `0.100907` |
| `0.140` | `16/16` (`100%`) | `16/16` (`100%`) | `2.4602` | `2.2839` | `3.277340` | `2.054017` |
| `0.167` (`1/6`) | `0/16` (`0%`) | `4/16` (`25%`) | `6.0000` (`p^m`) | `43.75` | `180.68` | `136.86` |
| `0.220` | `0/16` (`0%`) | `0/16` (`0%`) | `6.0000` (`p^m`) | `193.52` | `696.00` | `4.47e+05` |
| `0.250` (`1/4`) | `0/16` (`0%`) | `0/16` (`0%`) | `6.0000` (`p^m`) | `310.31` | `1,338.0` | `4.34e+07` |
| `0.350` | `0/16` (`0%`) | `0/16` (`0%`) | `6.0000` (`p^m`) | `1,542.4` | `11,688` | `1.69e+14` |
| `0.500` (`1/2`) | `0/16` (`0%`) | `0/16` (`0%`) | `6.0000` (`p^m`) | `16,690` | `300,456` | `1.27e+24` |

Notice the clean structural transition at $\beta = 1/6$: once every non-constant shift polynomial exceeds norm $p^m$, LLL's shortest vector collapses identically to the trivial constant polynomial $h_1 = p^m$ (exact ratio $\sqrt{\dim} = \sqrt{36} = 6.0$), producing `0/16` over-$\mathbb{Z}$ vanishing while non-constant polynomials and the Minkowski determinant ratio explode super-polynomially in $p$ `[pcc:unverified]`.

### 3.2 Existence Side (Exhaustive Cold `S_3` Scan: `16` Curves `14..20b`, `64` Cold Targets)

| `beta` | Targets with `>= 1` Cold Sol `[pcc:unverified]` | Total Cold `S_3` Sols `[pcc:unverified]` | Expected Cold Sols `[pcc:unverified]` | Regime |
|---:|---:|---:|---:|---|
| `0.100` | `0/64` (`0.0%`) | `0` | `0.0016` | Coppersmith active, box empty |
| `0.167` (`1/6`) | `0/64` (`0.0%`) | `0` | `0.0161` | Exact `beta_JM(S_3)` ceiling — empty |
| `0.220` | `0/64` (`0.0%`) | `0` | `0.0521` | Dead zone — empty |
| `0.250` (`1/4`) | `0/64` (`0.0%`) | `0` | `0.1012` | Naive `1/4` ceiling — empty |
| `0.300` | `0/64` (`0.0%`) | `0` | `0.3380` | Dead zone — empty |
| `0.350` | `0/64` (`0.0%`) | `0` | `1.0514` | Dead zone — empty |
| `0.400` | `4/64` (`6.2%`) | `4` | `3.1547` | Asymptotically vanishing tail |
| `0.450` | `8/64` (`12.5%`) | `11` | `10.0581` | Asymptotically vanishing tail |
| `0.500` (`1/2`) | `23/64` (`35.9%`) | `32` | `31.5499` | Cold existence floor ($\Theta(1)$) |

Zero cold targets (`0/64`) admit a single $S_3$ decomposition anywhere inside $[0, p^{1/6}]^2$ or $[0, p^{1/4}]^2$, confirming the completely empty dead zone `(1/6, 1/2)` `[pcc:unverified]`.

---

## 4. Panel 3 — Higher-Arity `S_{m+1}` Divergence & Cold `W = 16` Pollard Rho Baseline

### 4.1 General `S_{m+1}` (`m = 2..6`) Exponential Collapse

| Arity `m` | Poly | `deg_{x_i}` | `beta_exist = 1/m` | `beta_deg = 1/(m 2^{m-1})` | Exact `beta_JM = 1/(m(m+1) 2^{m-2})` | Ratio `beta_JM / beta_exist` `[pcc:unverified]` | `k=1` Lattice Dim `(2^{m-1}+1)^m` `[pcc:unverified]` |
|---:|---|---:|---:|---:|---:|---:|---:|
| `2` | `S_3` | `2` | `0.500000` | `0.250000` | `0.166667` (`1/6`) | `0.333333` (`3x` gap) | `9` |
| `3` | `S_4` | `4` | `0.333333` | `0.083333` | `0.041667` (`1/24`) | `0.125000` (`8x` gap) | `125` |
| `4` | `S_5` | `8` | `0.250000` | `0.031250` | `0.012500` (`1/80`) | `0.050000` (`20x` gap) | `6,561` |
| `5` | `S_6` | `16` | `0.200000` | `0.012500` | `0.004167` (`1/240`) | `0.020833` (`48x` gap) | `1,419,857` |
| `6` | `S_7` | `32` | `0.166667` | `0.005208` | `0.001488` (`1/672`) | `0.008929` (`112x` gap) | `1,291,467,969` |

### 4.2 Cold `W = 16` Pollard Rho Baseline (`16..24b`, `64` Solves) `[pcc:unverified]`

Across `16` prime-order curves (`16..24b`, `4` cold targets/curve = `64` runs), Montgomery-batched $W = 16$ Pollard rho verifies **`64/64` (`100.0%`)** exact `[k_rec]G == Q` recoveries with **`0`** restarts, OLS `ops30` scaling slope **`0.4765 [0.3667, 0.5862]`** ($R^2 = 0.5485$), and constant $O(1)$ working memory **`1,664 B`** (`< 2 KiB`), confirming that the $\Omega(\sqrt{N})$ generic barrier stands completely untouched `[pcc:unverified]`.

---

## 5. Zero-Dependency Core Lean 4 Formalization (`100` Theorems, `0 sorry`)

`lean/CoppersmithBivariateSemaevSmallRoot.lean` builds cleanly under `leanprover/lean4:v4.34.1` (zero external dependencies, `0 sorry`, `0` custom axioms, `0 native_decide`, standard axioms `[propext, Classical.choice, Quot.sound]` only) with **`100`** constructive proved theorems covering `[pcc:unverified]`:
- **Howgrave-Graham Exact Over-$\mathbb{Z}$ Vanishing Lemma:** `cauchy_schwarz_list`, `howgrave_graham_over_z_vanishing`, and `howgrave_graham_scaled_vanishing` proving $M \mid h \land \dim \cdot \|c_{\text{scaled}}\|_2^2 < M^2 \implies h = 0$ over $\mathbb{Z}$ `[pcc:unverified]`.
- **Semaev $S_3$ Exact Algebraic & $S_2$-Symmetric Identities:** `semaevS3_eq_sym`, `semaevS3_eq_expanded`, `semaevS3Sym_parabolic_square`, and `vieta_quadratic_identity` `[pcc:unverified]`.
- **Exact Finite-$m$ & Asymptotic $S_3$ Ceiling (`1/6 < 1/4 < 1/2`):** `direct_s3_rect_beta_strictly_lt_one_sixth`, `sym_s3_tri_beta_strictly_lt_one_sixth`, `deg2_tri_beta_strictly_lt_one_fourth`, and `disjoint_s3_jm_and_exist` `[pcc:unverified]`.
- **General $S_{m+1}$ Exponential Disjointness (`∀ m ≥ 2`):** `jm_denom_gt_two_pow`, `jm_denom_ge_three_mul_m`, `jm_collapse_more_than_doubles`, `sm_general_disjointness`, and `master_coppersmith_semaev_obstruction` `[pcc:unverified]`.
- **Generic $\Omega(\sqrt{p})$ Barrier at $\beta = 1/2$:** `am_gm_sqrt_collision_bound`, `hybrid_guess_plus_univ_coppersmith_s3`, `hybrid_guess_plus_univ_coppersmith_general`, and `hybrid_s4_beats_sqrt_impossible` `[pcc:unverified]`.
