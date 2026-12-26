# Wave 92B Report: Ward–Shipsey–Stange Elliptic Divisibility Sequences & 2D Elliptic Nets vs Cold $E(\mathbb{F}_p)$ ECDLP Wall (`EXP-PEDS-001`)

**Study ID:** `PRIME-ELLIPTIC-DIVISIBILITY-NETS-STANGE-WARD-EC-WALL-20261225`
**Verdict:** **QUADRUPLE-COLD-EDS-STANGE-OBSTRUCTION-CONFIRMED** (`[pcc:unverified]`)
**Branch:** `research/prime-elliptic-divisibility-nets-ward-20261225`
**Clean-Tree Benchrec:** `benchmarks/records/20261226T1220Z-prime-elliptic-divisibility-nets-ward.json` (`commit_dirty: false`, `0.215 s` wall time, commit `cebdede625`) `[pcc:unverified]`

![Wave 92B Four-Panel Summary](REPORT.svg)

---

## Executive Summary

Ward–Shipsey–Stange Elliptic Divisibility Sequences (`EDS`) and 2D Stange Elliptic Nets encode scalar multiplication $[k]G$ purely via a quadratic Somos-4 bilinear recurrence with $O(\log k)$ Shipsey double-and-add evaluation, exact rank of apparition $r = N$, and exact $O(\log N)$ Tate-pairing evaluation on pairing-friendly curves. Across `5` pre-registered panels (`24` Ward/Shipsey control curves `12b..20b`, `16` supersingular `k = 2` Stange pairing control curves `12b..20b`, `37a1` over-$\mathbb{Z}$ `BigInt` terms $W_1..W_{25}$, `16` small prime-order curves `8b..11b`, `28` cold prime-order curves `12b..18b` with `28,000` cold targets, `112` live cold `W = 16` `<-1>`-Pollard $\rho$ solves, and `194` zero-dependency core Lean 4 theorems with `0 sorry`), we establish a sharp algebraic boundary `[pcc:unverified]`:

1. **Positive Controls Calibrate at `100.0%` Fidelity (`[pcc:unverified]`):**
   - **Panel 1 (Ward/Shipsey Forward `EDS`):** `480/480` exact Ward bilinear recurrence checks, `240/240` exact affine coordinate identities $x([k]G) = x_1 - W_{k-1} W_{k+1} / W_k^2 \pmod p$, `24/24` exact Shipsey 8-term double-and-add parity (`OLS = 0.0871` vs sequential scan `1.0000`), and `24/24` exact rank-of-apparition $W_N \equiv 0 \pmod p$ (`[pcc:unverified]`).
   - **Panel 2A (`k = 2` Stange Elliptic Net Tate Pairing):** `16/16` exact matches against Miller's algorithm, `16/16` exact bilinearity $e_N(G, \phi([k]G)) = e_N(G, \phi(G))^k$, and `16/16` verified live $T_2(\mathbb{F}_p)$ Gaussian-integer index-calculus recoveries with strictly sub-$\rho$ exponent **`OLS = 0.2380 << 0.35`** (vs matched Pollard $\rho$ `0.5160`) (`[pcc:unverified]`).
   - **Panel 2B (Over-$\mathbb{Z}$ `37a1` Quadratic Height Control):** `65/65` integer Ward checks, `25/25` exact gauge checks $W_k = 2^{k^2 - 1} w_k$, quadratic fit $\log_2|W_k| = 1.036936 k^2 + O(1)$ with **`R^2 = 0.999986`**, and `23/23` (`100.0%`) $O(1)$ index recoveries before mod-$p$ reduction (`mod p` AUC collapses to `0.4936`) (`[pcc:unverified]`).
2. **Quadruple Obstruction Seals Cold Prime-Order $E(\mathbb{F}_p)$ (`[pcc:unverified]`):**
   - **Exact Rank-of-Apparition & Full Linear Complexity (Panel 3A):** `16/16` curves (`8b..11b`) exhibit exact rank $r = N$ (`0/16` intermediate zeros in $1..N-1$), `16/16` exact Ayad–Ward quasi-periodicity $W_{n+N} \equiv a b^n W_n \pmod p$, and exact $\mathbb{F}_p$ Berlekamp–Massey linear complexity **`L = N` identically on `16/16` curves** (`min L/N = 1.0000`, `OLS = 1.0000`, `R^2 = 1.000000`) (`[pcc:unverified]`).
   - **Gauge-Scaling Underdetermination (Panel 3B):** `280/280` Ward invariance checks, `280/280` ratio-scaling checks under $W'_n = c^{n^2 - 1} W_n$, and `280/280` strict invariances at $c = -1$; `R_k = x_1 - x([k]G)` leaves $W_k$ statistically unconstrained (`AUC = 0.5014`, `Z = +0.417`, `MI_bc = 0.000000` bits) (`[pcc:unverified]`).
   - **Unifying $\mathbb{F}_p$ Stange Net Collapse & Zero Leakage (Panel 3C):** Across `28,000` cold targets, the unreduced $\mathbb{F}_p$ Stange net ratio satisfies $\Omega(N+1,1)/\Omega(N+1,0) \equiv b^k (W_k/W_{k+1})^N \pmod p$ on **`28,000/28,000` (`100.0%`)** targets, the reduced $\mathbb{F}_p$ pairing collapses identically to `1` on **`28,000/28,000` (`100.0%`)** targets (since $\gcd(N, p-1) = 1$), and neither $R_k$ nor unreduced $\Omega(N+1,1)/\Omega(N+1,0)$ leaks any bits about $k$ (`max|Z_AUC| = 1.586 < 2.5`, `max MI_bc = 0.000199` bits `<= 0.0002`) (`[pcc:unverified]`).
3. **End-to-End Benchmarks & Formal Lean 4 Certification (`[pcc:unverified]`):**
   - `cold_ec_pollard_rho_w16_neg` verifies `112/112` solves (`OLS = 0.4644`, mean $S = 2.757$, $O(1)$ RAM) while `cold_ec_eds_ratio_probe` (`0/28`) and `cold_ec_stange_fp_net_probe` (`0/28`) achieve zero cold solves (`[pcc:unverified]`).
   - `lean/EllipticDivisibilityNetsWardWall.lean` proves **`194` public constructive theorems** (`0 sorry`, `0 axiom`, `0 native_decide`, `[propext, Quot.sound]` only, `2.60 s` build) (`[pcc:unverified]`).

---

## Panel 1: Exact Ward `EDS` & Shipsey $O(\log k)$ Double-and-Add Control A

Across `24` prime-order curves (`12b..20b`, `[4, 5, 5, 5, 5]` curves per bit-length), normalized `EDS` terms $W_n = \psi_n(G)$ were computed sequentially and via Shipsey's zero-division 8-term double-and-add block $V(k) = (W_{k-3}, \dots, W_{k+4})$ (`48` field multiplications per bit step) `[pcc:unverified]`.

| Bit Length | Curves | Ward Checks | Coord Checks | Shipsey Parity | $W_N \equiv 0$ | Mean Shipsey Muls | Mean Linear Scan Muls |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `4` | `80/80` | `40/40` | `4/4` | `4/4` | `390.0` | `9,322.5` |
| `14b` | `5` | `100/100` | `50/50` | `5/5` | `5/5` | `449.8` | `39,976.8` |
| `16b` | `5` | `100/100` | `50/50` | `5/5` | `5/5` | `511.0` | `145,626.0` |
| `18b` | `5` | `100/100` | `50/50` | `5/5` | `5/5` | `568.6` | `550,939.2` |
| `20b` | `5` | `100/100` | `50/50` | `5/5` | `5/5` | `635.8` | `2,554,774.8` |
| **Total / Fit** | **`24`** | **`480/480`** | **`240/240`** | **`24/24`** | **`24/24`** | **`OLS = 0.0871`** | **`OLS = 1.0000`** |

All counts and OLS slopes in Panel 1 are `[pcc:unverified]`.

---

## Panel 2: Live `k = 2` Stange Elliptic Net Tate Pairing & Over-$\mathbb{Z}$ `37a1` Height Control B

### Panel 2A: Live `k = 2` Supersingular Stange Elliptic Net Control (`16` Curves, `12b..20b`)
On `16` supersingular curves $E: y^2 = x^3 + x$ over $\mathbb{F}_p$ ($p \equiv 3 \pmod 4$, distortion map $\phi(x, y) = (-x, iy)$ over $\mathbb{F}_{p^2}$), the 2D Stange Elliptic Net double-and-add algorithm (8-term row 0 + 4-term row 1) computed $e_N(G, \phi(G))$ and $e_N(G, \phi(Q))$, verified `16/16` against Miller's algorithm and `16/16` exact bilinearity, and fed live Gaussian-integer index calculus in $T_2(\mathbb{F}_p)$ (`16/16` verified solves) `[pcc:unverified]`:

| Bit Length | Curves | Stange = Miller | Bilinearity | Checked Solves | Mean Stange Pairing Muls | Mean $T_2$ IC Trials | Mean Matched $\rho$ Ops |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `4` | `4/4` | `4/4` | `4/4` | `2,172.0` | `507.5` | `77.2` |
| `15b` | `4` | `4/4` | `4/4` | `4/4` | `2,715.0` | `480.8` | `428.0` |
| `18b` | `4` | `4/4` | `4/4` | `4/4` | `3,270.0` | `851.8` | `893.2` |
| `20b` | `4` | `4/4` | `4/4` | `4/4` | `3,668.0` | `2,075.0` | `1,625.8` |
| **Total / Fit** | **`16`** | **`16/16`** | **`16/16`** | **`16/16`** | **$O(\log N)$** | **`OLS = 0.2380`** | **`OLS = 0.5160`** |

The empirical log-log exponent `0.2380 << 0.35 < 0.50` confirms strictly sub-$\rho$ $L_p(1/2)$ scaling once the Stange elliptic net transfers the discrete logarithm into $T_2(\mathbb{F}_p)$ (`[pcc:unverified]`).

### Panel 2B: Over-$\mathbb{Z}$ `37a1` Quadratic Bit-Growth Control
On `37a1` ($Y^2 = X^3 - 16X + 16$, $P = (0, 4)$), exact arbitrary-precision `BigInt` terms $W_1, \dots, W_{25} \in \mathbb{Z}$ and minimal Somos-4 terms $w_1, \dots, w_{25} \in \mathbb{Z}$ verify `[pcc:unverified]`:
- `65/65` (`100.0%`) exact integer Ward recurrence checks `[pcc:unverified]`.
- `25/25` (`100.0%`) exact gauge relation $W_k = 2^{k^2 - 1} w_k$ (`|W_25| = 647` bits = `624`-bit gauge shift + `23`-bit minimal `w_25`) `[pcc:unverified]`.
- Quadratic height regression $\log_2|W_k| = 1.036936 k^2 + O(1)$ achieves **`R^2 = 0.999986`** (minimal $w_k$: $c_{\min} = 0.037224$, $R^2 = 0.986673$) `[pcc:unverified]`.
- Direct magnitude inversion $\hat{k} = \operatorname{round}(\sqrt{(\log_2|W_k| - b)/c})$ recovers **`23/23` (`100.0%`)** exact indices for $k = 3..25$ in $O(1)$ operations, whereas reducing $W_k \bmod 65537$ collapses ordering to uniform noise (`AUC = 0.4936`) `[pcc:unverified]`.

---

## Panel 3: Core Prime-Field Cold $E(\mathbb{F}_p)$ Quadruple Wall

### Panel 3A: Rank-of-Apparition, Ayad–Ward Quasi-Periodicity & Berlekamp–Massey Wall (`8b..11b`)
Across `16` cold prime-order curves (`4` per bit-length `8b..11b`), exhaustive generation of $W_0, \dots, W_{2N+2} \pmod p$ confirms `[pcc:unverified]`:
- Exact rank of apparition $r = N$: `16/16` (`100.0%`), with `0` intermediate zeros across all $1 \le j < N$ (`0/16` small sub-periods) `[pcc:unverified]`.
- Exact Ayad–Ward quasi-periodicity $W_{n+N} \equiv a b^n W_n \pmod p$: `16/16` (`100.0%`) across all $0 \le n < N$ `[pcc:unverified]`.
- Exact $\mathbb{F}_p$ Berlekamp–Massey linear complexity over length $2N$: **`L(W) = N` identically on `16/16` curves** (`min L/N = 1.0000`, `OLS = 1.0000`, `R^2 = 1.000000`), confirming zero low-degree linear recurrence despite the quadratic Somos-4 relation `[pcc:unverified]`.

### Panel 3B & 3C: Gauge Underdetermination, $\mathbb{F}_p$ Self-Pairing Collapse & Zero-Leakage Audit (`28` Cold Curves `12b..18b`, `28,000` Targets)
On `28` cold prime-order curves ($\gcd(N, p-1) = 1$, $N \nmid p + 1$, `1,000` random targets per curve = `28,000` targets) `[pcc:unverified]`:
- **Gauge invariance:** `280/280` Ward invariance checks under $W'_n = c^{n^2 - 1} W_n$, `280/280` ratio shifts $R'_k = c^2 R_k$, and `280/280` strict ratio invariances at $c = -1$ `[pcc:unverified]`.
- **Unifying $\mathbb{F}_p$ Stange net identity:** $\Omega(N+1, 1) / \Omega(N+1, 0) \equiv b^k (W_k / W_{k+1})^N \pmod p$ verified on **`28,000/28,000` (`100.0%`)** cold targets `[pcc:unverified]`.
- **Reduced $\mathbb{F}_p$ pairing collapse:** Because $\gcd(N, p - 1) = 1$, every element of $\mathbb{F}_p^*$ is an $N$-th power; the reduced $\mathbb{F}_p$ pairing collapses identically to `1` on **`28,000/28,000` (`100.0%`)** cold targets `[pcc:unverified]`.

| Cold Observable vs Target (`28,000` samples) | AUC | $Z_{\text{AUC}}$ | `MI_bc` (bits) | Status |
|---|---:|---:|---:|---|
| $R_k = x_1 - x([k]G)$ vs `MSB(k)` | `0.502111` | `+0.612` | `0.000000` | Null `[pcc:unverified]` |
| $R_k = x_1 - x([k]G)$ vs `LSB(k)` | `0.503603` | `+1.044` | `0.000040` | Null `[pcc:unverified]` |
| $R_k = x_1 - x([k]G)$ vs `k mod 3` | — | — | `0.000000` | Null `[pcc:unverified]` |
| $R_k = x_1 - x([k]G)$ vs `W_k` (`MSB` / 8-bin) | `0.501439` | `+0.417` | `0.000000` | Null `[pcc:unverified]` |
| Unreduced Stange $u_k$ vs `MSB(k)` | `0.499029` | `-0.282` | `0.000199` | Null `[pcc:unverified]` |
| Unreduced Stange $u_k$ vs `LSB(k)` | `0.505473` | `+1.586` | `0.000001` | Null `[pcc:unverified]` |
| Unreduced Stange $u_k$ vs `k mod 3` | — | — | `0.000000` | Null `[pcc:unverified]` |

All cold observables sit tightly within the pre-registered null bounds (`AUC in [0.493, 0.507]`, `max|Z_AUC| = 1.586 < 2.5`, `max MI_bc = 0.000199 <= 0.0002` bits) `[pcc:unverified]`.

---

## Panel 4: Head-to-Head End-to-End Benchmarks

| Method / Solver | Regime | Checked Solves | Scaling OLS | Memory / Outcome |
|---|---|---:|---:|---|
| `shipsey_eds_forward_ologn_control` | Forward `[k]G` (`12b..20b`) | `24/24` | `0.0871` | $O(\log N)$ forward control `[pcc:unverified]` |
| `stange_net_k2_tate_subrho_control` | Supersingular `k=2` (`12b..20b`) | `16/16` | `0.2380` | Sub-$\rho$ $T_2(\mathbb{F}_p)$ IC control `[pcc:unverified]` |
| `cold_ec_pollard_rho_w16_neg` | Cold $E(\mathbb{F}_p)$ (`12b..18b`) | `112/112` | `0.4644` | Mean $S = 2.757$, $O(1)$ RAM `[pcc:unverified]` |
| `cold_ec_eds_ratio_probe` | Cold $E(\mathbb{F}_p)$ (`12b..18b`) | `0/28` | — | Blocked by gauge/BM wall `[pcc:unverified]` |
| `cold_ec_stange_fp_net_probe` | Cold $E(\mathbb{F}_p)$ (`12b..18b`) | `0/28` | — | `100.0%` degenerate over $\mathbb{F}_p$ `[pcc:unverified]` |

---

## Panel 5: Zero-Dependency Core Lean 4 Formalization

File: [EllipticDivisibilityNetsWardWall.lean](lean/EllipticDivisibilityNetsWardWall.lean) (`leanprover/lean4:v4.34.1`, zero external dependencies, `2.60 s` build, **`194` public constructive theorems**, `0 sorry`, `0 axiom`, `0 native_decide`, standard core axioms `[propext, Quot.sound]` only) `[pcc:unverified]`:
- **Ward recurrence & antisymmetry:** `ward_swap_antisym`, `ward_w5_formula`, `ward_w6_w2_formula`, `ward_w7_formula`, `somos37a1_w5..w10`.
- **Exact gauge invariance & coordinate-ratio obstruction:** `gauge_ward_invariance_nat`, `coord_ratio_gauge_scaling`, `coord_ratio_neg_one_strict_invariant`, `gauge_37a1_c2_preserves_ward`.
- **Shipsey doubling identities & block closure:** `shipsey_odd_doubling`, `shipsey_even_doubling`, `shipsey_256bit_muls_bound`.
- **2D Stange Elliptic Net parallelogram invariance & net doubling:** `stange_net_three_term_balance_Q1..Q3`, `stange_2d_w_2km1_1`, `stange_2d_w_2k_1`, `stange_2d_w_2kp1_1`, `stange_2d_w_2kp2_1`, `stange_2d_w_2kp3_1`, `stange_net_first_row_is_ward`.
- **Rank-of-apparition & Ayad–Ward quasi-periodicity:** `rank_no_intermediate_zeros`, `qp_two_period_step`, `qp_all_multiples_zero`.
- **Constructive Bézout & $\mathbb{F}_p$ self-pairing degeneracy:** `bezout_nat_general`, `fp_self_pairing_degenerate`, `fp_every_elem_is_nth_power_bezout`, `fp_unreduced_net_collapses`, `k2_final_exp_kills_fp_scalars`.
- **Generic $\Omega(\sqrt{N})$ bound & secp256k1 certifications:** `ggm_sqrt_collision_bound`, `secp256k1_gcd_n_p_sub_1`, `secp256k1_gcd_n_p2_sub_1`, `secp256k1_fp_self_pairing_trivial`, `secp256k1_ggm_2_127_insufficient`, `secp256k1_not_k2`.

---

## Reproducibility & Verification Artifacts

- **Protocol & Pre-registration:** [PROTOCOL.md](PROTOCOL.md), [PREDICTIONS.md](PREDICTIONS.md), [SEEDS.json](SEEDS.json), [EXP-PEDS-001.yaml](EXP-PEDS-001.yaml)
- **Raw Results:** [results.json](../../benchmarks/20261225-prime-elliptic-divisibility-nets-ward/results.json)
- **Clean-Tree Benchrec:** [20261226T1220Z-prime-elliptic-divisibility-nets-ward.json](../../benchmarks/records/20261226T1220Z-prime-elliptic-divisibility-nets-ward.json)
- **Otto Certificate Ledger:** [ledger.jsonl](otto_lab/ledger.jsonl) via [check_wave92b.py](otto_lab/check_wave92b.py)
- **Rust Crate:** `#![forbid(unsafe_code)]`, zero dependencies, `cargo clippy --all-targets -- -D warnings` = `0` warnings, `cargo test --release` = `6/6` passed (`0.00 s`) `[pcc:unverified]`.
