# Pure Algebraic Index Calculus Cube-Root Complexity Study on Strictly Ordinary Prime-Field Curves (`j != 0, 1728`)

- **Date (UTC)**: `2026-12-22`
- **Branch**: `research/pure-ic-cuberoot-20261220`
- **Host**: Apple M4 Pro (14 physical cores), safe Rust (`#![forbid(unsafe_code)]`)
- **Rust Implementation**: [`suite/src/cryptanalysis/pure_ic_cuberoot_2lp_ilp.rs`](../../suite/src/cryptanalysis/pure_ic_cuberoot_2lp_ilp.rs)
- **Benchmark Harness**: [`suite/examples/pure_ic_cuberoot_2lp_bench.rs`](../../suite/examples/pure_ic_cuberoot_2lp_bench.rs)
- **Raw Data**: [`results.json`](results.json)
- **Visual Scaling Chart**: [`scaling_chart.svg`](scaling_chart.svg)
- **Claim Standing**: `[pcc:unverified]` (producer-side single-host Rust measurement; no external independent replay yet).

## 1. Question, Strict Constraints, and Evidence Taxonomy

Can pure algebraic index calculus on strictly ordinary non-special prime-field elliptic curves ($E/\mathbb{F}_p$, $j \not\equiv 0, 1728 \pmod p$) break the cold $O(p^{3/4})$ single-passive-root 2-LP floor or approach the $\tilde{O}(p^{1/3})$ cube-root threshold via:
1. **H1 (8-Way ILP Montgomery-Domain-Locus 2-LP + 14-Core Rayon Parallelism)**: Extending zero-extra-mul parallel-stream batch inversion from 4-way (`12(L-1)+9 = 3(4L-1)`) to 8-way (`24(L-1)+21 = 3(8L-1)`), defining the algebraic factor base $B$ and large-prime locus $L_{\text{mont}} = \{P : (x(P)\cdot R \bmod p) \in [X_{B,\text{mont}}, X_{B,\text{mont}} + W)\}$ directly in Montgomery domain to eliminate both `from_mont` reductions on non-hits inside the inner two-sign $S_3$ loop (cutting hot-loop muls/pair from 6 to 4), batching all 8 stream-advance `+G` inversions into a single Montgomery inversion, and scaling across 14 Rayon threads up to 39-bit prime-order curves ($n = 549.76\text{B}$, an **8.38 Million ×** prime-subgroup span) `[pcc:unverified]`.
2. **H2 (Multi-Target Shared-Reservoir Amortized 2-LP)**: Sharing one lazy implicit reservoir $L$ and solved algebraic factor base $B$ across $N \in \{1, 4, 16, 64\}$ natural arbitrary targets $Q_1, \dots, Q_N$ `[pcc:unverified]`.
3. **H3 (`L(4O)` Vieta-Pencil `s_1`-Inversion `r = 2` Passive Roots & Coppersmith `S_m` Barrier)**: Testing whether inverting the parabola pencil identity $x_1 + x_2 = (u - \mu_0)^2 - x(R + P_b)$ to produce 2 simultaneous passive roots in $L$ breaks the single-passive-root floor, and verifying the Coppersmith/Jochemsz–May small-root threshold on symmetrized $S_3(e_1, e_2; x_R) \equiv 0 \pmod p$ `[pcc:unverified]`.

**Mandatory Rules Programmatically Enforced**:
- Every curve passes `OrdinaryCurveFp::certify`: prime $p$, $\Delta \neq 0$, $j \not\equiv 0, 1728 \pmod p$, non-2/3-isogeny to $\{0, 1728\}$, all-degree Tate–Cornacchia non-$\mathbb{F}_p$-isogeny ($4p - t^2 \notin \square \cup 3\square$), non-supersingular ($t \not\equiv 0 \pmod p$), non-anomalous ($\#E \neq p$), prime subgroup order $n$, and MOV $k_{\text{emb}} > 500$.
- Strict sub-square-root algebraic locus gate: $|B| + |L| < 0.45\sqrt{n}$.
- 100% pure algebraic index calculus (zero BSGS, Pollard $\rho$, kangaroo, DP walks, or MITM); 100% scalar-blind `[x_rec]G == Q` verification (0 failures across every solve).

## 2. Experiment 1 — Paired Cold Solve Ladder (16..39 Bits, 8.38 Million × Span, Constant `|B| = 8`)

![Scaling Chart](scaling_chart.svg)

| Curve | Bits | Prime `p` | Order `n` | 4W-1T Muls (`s`) | 8W-MontLocus-1T Muls (`s`) | 8W-MontLocus-14T Muls (`s`, `B/s`) | Active `L` (RAM Saved) | 14T vs Rho Ref |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `nist_a3_L16` | 16 | `65,521` | `65,563` | `1.168e5` (`0.0006s`) | `8.568e4` (`0.0004s`) | `5.222e5` (`0.0069s`, `0.08B/s`) | `104` | `203.4×` |
| `nist_a3_L18` | 18 | `262,139` | `262,583` | `5.220e5` (`0.0027s`) | `3.579e5` (`0.0012s`) | `7.357e5` (`0.0101s`, `0.07B/s`) | `136` | `143.2×` |
| `nist_a3_L20` | 20 | `1,048,573` | `1,046,807` | `2.307e6` (`0.0288s`) | `5.830e5` (`0.0067s`) | `1.042e6` (`0.0056s`, `0.19B/s`) | `145` | `101.6×` |
| `nist_a3_L22` | 22 | `4,194,301` | `4,193,963` | `7.664e6` (`0.1070s`) | `3.251e6` (`0.0473s`) | `1.984e6` (`0.0230s`, `0.09B/s`) | `167` | `96.6×` |
| `nist_a3_L24` | 24 | `16,776,367` | `16,773,461` | `3.919e7` (`0.6110s`) | `7.428e6` (`0.0519s`) | `5.613e6` (`0.0381s`, `0.15B/s`) | `233` (`-86.1%`) | `136.7×` |
| `nist_a3_M31` | 31 | `2,147,483,647` | `2,147,487,637` | `5.698e9` (`90.974s`) | **`1.293e9` (`9.568s`)** | **`2.739e8` (`0.460s`, `0.60B/s`)** | `913` (`-95.2%`) | `589.5×` |
| `nist_a3_L36` | 36 | `68,719,476,731` | `68,719,022,539` | — | — | **`2.180e9` (`1.949s`, `1.12B/s`)** | `1,339` (`-98.8%`) | `829.6×` |
| `nist_a3_L39` | 39 | `549,755,813,723` | `549,755,036,827` | — | — | **`2.018e10` (`14.984s`, `1.35B/s`)** | `4,393` (`-98.6%`) | `2,715.0×` |

- **Honest Exponent Audit**:
  - `0-LP S_3` (16..22b): $\hat{\alpha} = 1.1149$ ($R^2 = 0.9830$).
  - `4W-1T` (16..31b): $\hat{\alpha} = 1.0352$ ($R^2 = 0.9995$); `8W-MontLocus-1T` (16..31b): $\hat{\alpha} = 0.9167$ ($R^2 = 0.9894$).
  - `8W-MontLocus-14T`: All-points OLS (`16..39b`) reads `0.6813` only because 14-thread chunk overshoot inflates the tiny 16–20b points; in the clean asymptotic **24..39-bit** regime (32,768× span), the measured slope is **$\hat{\alpha}_{24\to 39} = 0.787$**, consistent with the theoretical $3/4 = 0.75$ single-passive-root 2-LP floor `[pcc:unverified]`.
- **Verdict on H1 (Major Constant-Factor & Multi-Core Win, No Exponent Break)**: At 31-bit Mersenne-31, Montgomery-domain locus + 8-Way ILP delivers **9.51×** single-threaded wall speedup over 4W-1T (`9.57s` vs `90.97s`) and **197.8×** wall speedup with 14-core Rayon (`0.460s`), solving 36-bit (`n = 68.72B`) in `1.949s` and 39-bit (`n = 549.76B`) in `14.984s` at **1.35 Billion $\mathbb{F}_p$-muls/sec** in safe Rust while saving **98.6%** of reservoir RAM `[pcc:unverified]`. Distance remaining to matched Pollard $\rho$ grows from `137×` (24b) to `2,715×` (39b), and the cold $\tilde{O}(n^{1/3})$ threshold remains unbroken.

## 3. Experiment 2 — Multi-Target Shared-Reservoir Amortized 2-LP Scaling

| Curve | Targets `N` | Active `L` Slots | Amortized Muls / Target | Effective Exp `log_n(muls)` | Speedup vs `N=1` | Verified | Wall (`s`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `nist_a3_L20` | 1 | 132 | `2.043e6` | `1.0482` | `1.00×` | `1/1` | `0.011` |
| `nist_a3_L20` | 4 | 127 | `5.559e5` | `0.9543` | `3.67×` | `4/4` | `0.010` |
| `nist_a3_L20` | 16 | 150 | `2.863e5` | `0.9065` | `7.14×` | `16/16` | `0.020` |
| `nist_a3_L20` | 64 | 163 | `1.813e5` | `0.8735` | **`11.27×`** | `64/64` | `0.051` |
| `nist_a3_L22` | 1 | 258 | `7.397e6` | `1.0372` | `1.00×` | `1/1` | `0.035` |
| `nist_a3_L22` | 4 | 268 | `2.445e6` | `0.9646` | `3.03×` | `4/4` | `0.046` |
| `nist_a3_L22` | 16 | 214 | `1.675e6` | `0.9398` | `4.42×` | `16/16` | `0.111` |
| `nist_a3_L22` | 64 | 350 | `5.817e5` | `0.8705` | **`12.72×`** | `64/64` | `0.192` |

- **Verdict on H2 (Verified Multi-Target Amortization)**: Sharing one solved algebraic factor base $B$ and lazy reservoir $L$ across $N = 64$ natural arbitrary targets reduces per-target pure-IC cost by **11.27×–12.72×** (170/170 verified `[x_rec]G == Q`), matching the theoretical $O(n^{3/4} / N^{1/2})$ multi-target law (approaching $O(n^{7/12})$ at $N = n^{1/3}$), while still remaining strictly above $\tilde{O}(n^{1/3})$ `[pcc:unverified]`.

## 4. Experiment 3 — `L(4O)` Vieta-Pencil `s_1`-Inversion (`r=2` Passive Roots) & Coppersmith `S_m` Barrier

| Curve | `s_1` Trials | QR Passes | Valid 2-LP Edges | Verified On-Curve (`P1+P2+R+Pb=O`) | Muls / 2-LP Edge |
|---|---:|---:|---:|---:|---:|
| `nist_a3_L16` | `4,180` | `2,070` | `3` | `3/3` (100%) | `1.707e5` |
| `nist_a3_L18` | `8,400` | `4,155` | `3` | `3/3` (100%) | `3.798e5` |
| `nist_a3_L20` | `16,760` | `8,356` | `2` | `2/2` (100%) | `1.260e6` |
| `nist_a3_L22` | `33,580` | `16,778` | `1` | `1/1` (100%) | `5.537e6` |

- **Verdict on H3 (Scoped Negative / Obstruction Confirmed)**:
  1. The algebraic identity $x_1 + x_2 = (u - \mu_0)^2 - x(R + P_b)$ for the 1-parameter $L(4O)$ parabola pencil is **100% exact** (9/9 hits verified on-curve), but loses the $|B|$-fold birthday amortization of $S_3$ 2-LP: each 2-LP edge costs $\Theta(p / |L|)$ with heavy Legendre/sqrt overhead, so full percolation scales as $\Theta(p)$ rather than $p^{3/4}$ (dominated by $S_3$ 2-LP) `[pcc:unverified]`.
  2. For interval-locus modular small-root reduction on symmetrized Semaev $S_3(e_1, e_2; x_R) \equiv 0 \pmod p$, the Jochemsz–May small-root threshold is $\beta_{\max} = 1/3 < \beta_{\text{exist}} = 1/2$ (`obstructed = true`); for general $m \ge 2$, $e_m = \prod_{i=1}^m x_i \sim p^{m\beta} = p$ at the existence threshold $m\beta = 1$.

## 5. Claim Limits & Open Blockers
- **No cube-root cold ECDLP break is claimed.** Every cold pure-IC arm remains strictly above Pollard $\rho$ ($\sqrt{n}$) and $\tilde{O}(n^{1/3})$ on strictly ordinary prime-field curves.
- **Push/PR Blocker**: Local `origin/main` (`aburan28/cryptanalysis`) is 2,382 commits behind `upstream/main` (`isogeny-labs/cryptanalysis`), causing `.githooks/pre-push` (default `--base origin/main`) to reject pushes on pre-existing upstream claim `PCC-20261213-8836e4`, whereas `python3 tools/prepush_research_gate.py --base upstream/main` passes with `STATUS: OK`.
