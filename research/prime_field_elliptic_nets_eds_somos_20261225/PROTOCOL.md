# Protocol: Elliptic Divisibility Sequences (`W_k = psi_k(P)`), Ward/Somos-4 Recurrences, Quasi-Periodicity, & Stange's `2D` Elliptic Nets `W(a, b)` on Prime-Field `E(F_p)` (`PRIME-ELLIPTIC-NETS-EDS-SOMOS-RECURRENCE-20261225`)

- **Study ID:** `PRIME-ELLIPTIC-NETS-EDS-SOMOS-RECURRENCE-20261225`
- **Expspec ID:** `EXP-PENS-001`
- **Branch:** `research/prime-elliptic-nets-eds-somos-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `>= 80` theorems, `0 sorry`), synthetic prime-order curves, synthetic `k = 2` supersingular curves, and public rational elliptic curves (`37a1`, `43a1`, `53a1`, $y^2 = x^3 - 2$) only.

## 1. Research Questions

Elliptic Divisibility Sequences (EDS) $W_k = \psi_k(P)$ obey Morgan Ward's bilinear recurrence and the quadratic Somos-4 recurrence, satisfy exact divisibility $m \mid n \implies W_m \mid W_n$ in characteristic $0$, exhibit exact quasi-periodicity $W_{k+N} = u v^k W_k \pmod p$ at the rank of apparition $N$, and generalize to Katherine Stange's `2D` elliptic nets $W(a, b)$, which compute the reduced Tate pairing in $O(\log N)$ operations without Miller line functions. We audit rigorously whether any aspect of `1D` EDS recurrences or `2D` elliptic nets yields an algebraic, linear-complexity, statistical, or algorithmic shortcut for cold prime-order $E(\mathbb{F}_p)$ ECDLP:

- **Q1 (Positive Control A — Exact `W_k`, Ward/Somos-4, Shipsey `O(log k)` Double-and-Add, Quasi-Periodicity, & Char-0 `Z`-Divisibility):** Do our zero-dependency Rust `1D` EDS implementations match exact division polynomials $\psi_k(P)$, Ward/Somos-4 bilinear recurrences, exact rank-of-apparition $N$, exact quasi-periodicity $W_{k+N} = u v^k W_k \pmod p$ across `32` prime-order curves (`12b..20b`), and exact char-0 $\mathbb{Z}$-EDS divisibility $m \mid n \implies W_m \mid W_n$ on rational curves (`37a1`, `43a1`, `53a1`, $y^2 = x^3 - 2$) at `100%` exactness `[pcc:unverified]`?
- **Q2 (Positive Control B — Stange's `2D` Elliptic Net & Net-Only `k = 2` Tate Pairing MOV Solver):** Does our zero-dependency Rust `O(log N)` Stange `2D` elliptic-net block double-and-add (zero Miller line functions) satisfy `100%` exact `2D` bilinear net identities, `100%` exact Tate pairing bilinearity $e_N([a]P, [b]Q) = e_N(P, Q)^{ab}$, and `100%` live MOV discrete-log recovery across `16` supersingular `k = 2` curves (`10b..18b`) `[pcc:unverified]`?
- **Q3 (Core Cold `E(F_p)` Linear Complexity, Hankel Wall, & `2D` Net Zero-Equivalence / Leakage):** Across `32` cold prime-order $E(\mathbb{F}_p)$ curves (`12b..20b`): (i) Do Berlekamp–Massey linear complexity $L_{\text{BM}}(W_1\dots W_n)$ and $L_{\text{BM}}(W_{k+1}/W_k)$ saturate $L_{\text{BM}}/(n/2) \approx 1.000$ with `100%` full-rank Hankel matrices (vs order-`8` LFSR control)? (ii) Does Stange's `2D` net obey `100%` exact zero-equivalence $W(a, b) \equiv 0 \pmod p \iff [a]P + [b]Q = \mathcal{O} \iff a + b k \equiv 0 \pmod N$ across tens of thousands of `(a, b)` pairs while leaking `0.000` bits about `k` (`AUC in [0.49, 0.51]`, `MI_bc ~ 0.0000` bits, `max |Z| < 2.5`) `[pcc:unverified]`?
- **Q4 (End-to-End Live ECDLP Benchmarks `12b..18b`):** On `28` cold prime-order curves (`12b..18b`, `100%` `[k_rec]G == Q`), how do matched cold `<-1>`-Pollard rho (`W = 16`, `O(1)` RAM), `eds_zero_scan_solver` ($\Omega(N)$ sequential $W(-a, 1) = 0$ scan), and `elliptic_net_2d_bsgs` ($O(\sqrt{N})$ ops & $O(\sqrt{N})$ RAM) compare in exact `fmul`, `ops30`, wall-clock ns, peak RAM, and OLS scaling exponents alongside the live `stange_net_k2_mov_control` `[pcc:unverified]`?
- **Q5 (Machine-Checked Lean 4 Formalization):** Can we prove `>= 80` constructive `0-sorry` theorems in zero-dependency core Lean 4 (`v4.34.1`) certifying Ward/Somos-4 identities, exact scale-invariance ($\tilde{W}_n = c^{n^2 - 1} W_n$), Shipsey doubling formulas derived from Ward's recurrence, quasi-periodicity & rank-of-apparition ($W_{k+N} = u v^k W_k \implies (W_{k+N} = 0 \iff W_k = 0)$), Stange `2D` net update identities, and `1`-to-`1` equivalence between non-trivial `2D` net zeros and prime-order ECDLP plus the $\Omega(\sqrt{N})$ generic barrier `[pcc:unverified]`?

## 2. Corpus Design (Deterministic via `SEEDS.json`)

### 2.1 Cold Prime-Order Ordinary `E(F_p)` Corpus (`32` Curves, `12b..20b`)
- Bit-lengths: `4` curves each at `b in {12, 13, 14, 15, 16, 17, 18, 20}` (`32` total).
- Short Weierstrass $E: y^2 = x^3 + A x + B$ over prime $\mathbb{F}_p$ ($2^{b-1} < p < 2^b$, $p > 3$), non-singular ($4A^3 + 27B^2 \not\equiv 0 \pmod p$), $j(E) \notin \{0, 1728\}$, order $N = \#E(\mathbb{F}_p)$ strictly prime and non-anomalous ($N \ne p$), generator $P \in E(\mathbb{F}_p) \setminus \{\mathcal{O}\}$.

### 2.2 Supersingular `k = 2` Control Corpus (`16` Curves, `10b..18b`)
- Bit-lengths of prime subgroup order $N$: `[10, 10, 11, 11, 12, 12, 13, 13, 14, 14, 15, 15, 16, 16, 17, 18]` (`16` curves).
- Curve $E: y^2 = x^3 + x$ over prime $p \equiv 3 \pmod 4$ with $p + 1 = c \cdot N$ ($c \ge 4$ even, $N$ prime, $N \nmid (p-1)$), so $\#E(\mathbb{F}_p) = p + 1$, embedding degree $k = 2$, and distortion map $\phi(x, y) = (-x, i y) \in E(\mathbb{F}_{p^2})$ with $\mathbb{F}_{p^2} = \mathbb{F}_p[i]/(i^2 + 1)$.

### 2.3 Characteristic-0 Rational Curve Control Corpus (`4` Curves)
- Minimal Weierstrass curves `37a1` ($y^2 + y = x^3 - x$, $P=(0,0)$), `43a1` ($y^2 + y = x^3 + x^2$, $P=(0,0)$), `53a1` ($y^2 + xy + y = x^3 - x^2$, $P=(0,0)$), and short Weierstrass $y^2 = x^3 - 2$ ($P=(3,5)$), computed in exact zero-dependency signed `BigInt` through $W_{36}$.

## 3. Experimental Panels & Exact Metrics

### 3.1 Panel 1: Live Positive Control A (`1D` EDS, Ward/Somos-4, Shipsey `O(log k)`, Quasi-Periodicity, & Char-0 Divisibility)
- Implement exact `W_k mod p` via: (1) division polynomials $\psi_k(P)$, (2) Ward/Somos-4 sequential recurrence, and (3) Shipsey's `O(log k)` 8-term block double-and-add (`V(k) = (W_{k-3}, ..., W_{k+4})`, precomputed $W_2^{-1}$, zero dynamic inversions).
- Verify `100%` agreement across `k = 1..256` + `64` random indices in `[1, 3N]` per curve across all `32` curves (`10,240` indices).
- Verify `100%` exact Ward bilinear recurrence across `128` `(m, n)` pairs per curve (`4,096` pairs).
- Verify `100%` exact rank-of-apparition: full exhaustive `0 < k < N` non-vanishing check + `W_N == 0` on all `20` curves at `12b..16b`, and boundary checks (`W_{N-1} != 0, W_N == 0, W_{N+1} != 0, W_{2N} == 0`) on all `32` curves.
- Verify `100%` exact quasi-periodicity $W_{k+N} \equiv u \cdot v^k \cdot W_k \pmod p$ (`v = W_{N+2}/(W_2 W_{N+1})`, `u = W_{N+1}/v`, plus `u^2 == -W_{N+1} W_{N-1}`) for `k = 1..256` across all `32` curves (`8,192` checks).
- On the `4` char-0 rational curves (`W_1 .. W_{36}` in exact `BigInt`), verify `100%` Ward recurrence over $\mathbb{Z}$ and `100%` divisibility $m \mid n \implies W_m \mid W_n$ across all divisor pairs $1 \le m < n \le 36$.

### 3.2 Panel 2: Live Positive Control B (Stange's `2D` Elliptic Net & Net-Only `k = 2` Tate Pairing MOV Solver)
- Implement Stange's exact `O(log N)` `2D` elliptic-net block double-and-add over $\mathbb{F}_{p^2}$ (`A(k)` length `8` + `B(k)` length `3`, precomputed $W(2,0)^{-1}, W(1,-1)^{-1}, W(2,-1)^{-1}$, ZERO Miller line functions).
- Compute reduced net-only Tate pairing $e_N^{\text{net}}(P, Q) = (W(N+1, 1) / W(N+1, 0))^{(p^2 - 1)/N} \in \mu_N \subset \mathbb{F}_{p^2}^*$.
- Verify `100%` exact `2D` bilinear net identities (`64` tuples/curve = `1,024` tuples), `100%` exact bilinearity $e_N^{\text{net}}([a]P, [b]\phi(P)) = e_N^{\text{net}}(P, \phi(P))^{ab}$ (`8` pairs/curve = `128` pairs) + non-degeneracy (`16/16`), and `100%` live MOV discrete-log recovery (`2` targets/curve = `32/32` solves verified `[k_rec]P == Q`) using purely net-only Tate pairings!

### 3.3 Panel 3: Core Cold Prime-Field `E(F_p)` Audit (BM Linear Complexity, Hankel Rank, `2D` Zero-Equivalence & Leakage)
- **Berlekamp–Massey & Hankel:** On all `32` curves, run exact $\mathbb{F}_p$ Berlekamp–Massey on $W_1 \dots W_n$ and $R_k = W_{k+1}/W_k$ for $n \in \{64, 128, 256, 512\}$ (plus order-`8` LFSR control) and exact $\mathbb{F}_p$ Gaussian elimination rank on $m \times m$ Hankel matrices $H_m(W)$ and $H_m(R)$ for $m \in \{16, 32, 64\}$ (`192` cold Hankel matrices + `96` LFSR control matrices).
- **`2D` Net Zero-Equivalence:** Construct exact `2D` nets $W(a, b)$ for `(P, Q = [k]P)` across `|a|, |b| <= 16` on all `32` curves (`34,848` grid points), `|a|, |b| <= 32` on the `4` `12b` curves (`16,900` grid points), plus `16` planted exact zero coordinates $(a, b)$ with $a + b k \equiv 0 \pmod N$ per curve (`512` planted non-trivial zeros via `2D` double-and-add), verifying `100%` exact equivalence $W(a, b) \equiv 0 \pmod p \iff [a]P + [b]Q = \mathcal{O} \iff a + b k \equiv 0 \pmod N$.
- **Coordinate-Only Statistical Leakage Audit:** Across `32` curves $\times$ `64` independent secret targets = `2,048` secret `(P, Q = [k]P)` instances, extract observable `2D` net values `W(1, -1)`, `W(2, 1)`, `W(1, 2)`, `W(2, -1)`, `W(3, 1)` and ratios `W(2, 1)/W(1, 1)`, `W(3, 1)/W(2, 1)`, `W(2, 2)/W(1, 2)` and measure Pearson `corr`, ROC `AUC`, Miller–Madow bias-corrected `MI_bc` (8-bin quantile discretization), and `Z`-scores against binary targets `LSB(k)`, `MSB(k)`, and `k < N/2`, calibrated against a planted-leakage positive control (`AUC = 1.000`, `MI_bc = 1.000` bit).

### 3.4 Panel 4: End-to-End Live ECDLP Benchmarks (`12b..18b`, `100%` `[k_rec]G == Q`)
- Shared counted prime-field arithmetic (`fmul`, `finv`, `ops30 = fmul + 30 * finv`, `wall_ns`, `peak_bytes`).
- Across `28` cold prime-order curves (`12b..18b`), run:
  1. `pollard_rho_neg_w16`: matched cold `<-1>`-equivalence-class Pollard rho (`W = 16`, Brent cycle detection, `4` targets/curve = `112` verified solves, `O(1)` RAM).
  2. `eds_zero_scan_solver`: sequential `2D` net zero scan $W(-a, 1) = 0$ via Somos-4 recurrence (`28/28` verified solves, $\Omega(N)$).
  3. `elliptic_net_2d_bsgs`: pure `1D` EDS baby steps + `2D` net $W(-i, 1)$ giant steps + $x$-coordinate extraction (`28/28` verified solves, $O(\sqrt{N})$ ops & $O(\sqrt{N})$ RAM).
- Alongside `stange_net_k2_mov_control` (`16` curves `10b..18b`, `32/32` verified solves, reporting exact pairing `O(log N)` `fmul` + total MOV `fmul`, `wall_ns`, RAM).
- Fit OLS log-log scaling exponents $\hat{\alpha}$ with `95%` CIs on `fmul`, `ops30`, and `wall_ns`.

### 3.5 Panel 5: Zero-Dependency Core Lean 4 Formalization (`>= 80` Theorems, `0 sorry`)
- File: `lean/PrimeEllipticNetsEdsSomos.lean` (`leanprover/lean4:v4.34.1`, zero external deps, `lake build < 15 s`, `0 sorry`, standard axioms only).
- Proves `>= 80` constructive theorems covering Ward/Somos-4 identities, exact scale-invariance ($\tilde{W}_n = c^{n^2 - 1} W_n$), Shipsey doubling formulas derived from Ward's recurrence, quasi-periodicity & rank-of-apparition ($W_{k+N} = u v^k W_k \implies (W_{k+N} = 0 \iff W_k = 0)$), Stange `2D` net scale invariance & block updates, exact `1`-to-`1` equivalence between non-trivial `2D` net zeros and prime-order ECDLP, and the $\Omega(\sqrt{N})$ generic / AM-GM barrier.

## 4. Invalidating & Censoring Conditions
- Any discrepancy between division polynomials $\psi_k(P)$, Ward/Somos-4 recurrence, and Shipsey `O(log k)` double-and-add invalidates Panel 1.
- Any char-0 divisibility violation, quasi-periodicity violation, or rank-of-apparition mismatch invalidates Panel 1.
- Any `2D` net identity violation, Tate bilinearity failure, or MOV solve failure invalidates Panel 2.
- Any `2D` net zero-equivalence discrepancy or ECDLP solve failing `[k_rec]G == Q` invalidates Panels 3–4.
- Any `sorry`, custom axiom, or `native_decide` invalidates Panel 5.
