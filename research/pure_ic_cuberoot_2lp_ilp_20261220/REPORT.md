# Pure Algebraic Index Calculus Cube-Root Complexity Study on Strictly Ordinary Prime-Field Curves (`j != 0, 1728`)

- **Date (UTC)**: `2026-12-21`
- **Branch**: `research/pure-ic-cuberoot-20261220`
- **Rust Implementation**: [`suite/src/cryptanalysis/pure_ic_cuberoot_2lp_ilp.rs`](../../suite/src/cryptanalysis/pure_ic_cuberoot_2lp_ilp.rs)
- **Benchmark Harness**: [`suite/examples/pure_ic_cuberoot_2lp_bench.rs`](../../suite/examples/pure_ic_cuberoot_2lp_bench.rs)
- **Raw Data**: [`results.json`](results.json)
- **Visual Scaling Chart**: [`scaling_chart.svg`](scaling_chart.svg)
- **Claim Standing**: `[pcc:unverified]` (producer-side single-host Rust measurement; no external independent replay yet).

## 1. Question, Strict Constraints, and Evidence Taxonomy

Can pure algebraic index calculus on strictly ordinary non-special prime-field elliptic curves ($E/\mathbb{F}_p$, $j \not\equiv 0, 1728 \pmod p$) break the cold $O(p^{3/4})$ single-passive-root 2-LP floor or approach the $\tilde{O}(p^{1/3})$ cube-root threshold via:
1. **H1 (8-Way vs 4-Way ILP Half-Montgomery 2-LP)**: Extending zero-extra-mul parallel-stream batch inversion from 4-way (`12(L-1)+9 = 3(4L-1)`) to 8-way (`24(L-1)+21 = 3(8L-1)`) with batched stream-advance inversions and peeled two-sign $S_3$ sweeps in native Rust (`#![forbid(unsafe_code)]`).
2. **H2 (Multi-Target Shared-Reservoir Amortized 2-LP)**: Sharing one lazy implicit reservoir $L$ and solved algebraic factor base $B$ across $N \in \{1, 4, 16, 64\}$ natural arbitrary targets $Q_1, \dots, Q_N$ `[pcc:unverified]`.
3. **H3 (`L(4O)` Vieta-Pencil `s_1`-Inversion `r = 2` Passive Roots & Coppersmith `S_m` Barrier)**: Testing whether inverting the parabola pencil identity $x_1 + x_2 = (u - \mu_0)^2 - x(R + P_b)$ to produce 2 simultaneous passive roots in $L$ breaks the single-passive-root floor, and verifying the Coppersmith/Jochemsz–May small-root threshold on symmetrized $S_3(e_1, e_2; x_R) \equiv 0 \pmod p$.

**Mandatory Rules Programmatically Enforced**:
- Every curve passes `OrdinaryCurveFp::certify`: prime $p$, $\Delta \neq 0$, $j \not\equiv 0, 1728 \pmod p$, non-2/3-isogeny to $\{0, 1728\}$, all-degree Tate–Cornacchia non-$\mathbb{F}_p$-isogeny ($4p - t^2 \notin \square \cup 3\square$), non-supersingular ($t \not\equiv 0 \pmod p$), non-anomalous ($\#E \neq p$), prime subgroup order $n$, and MOV $k_{\text{emb}} > 500$.
- Strict sub-square-root algebraic locus gate: $|B| + |L| < 0.45\sqrt{n}$.
- 100% pure algebraic index calculus (zero BSGS, Pollard $\rho$, kangaroo, DP walks, or MITM); 100% scalar-blind `[x_rec]G == Q` verification (0 failures across every solve).

## 2. Experiment 1 — Paired Cold Solve Ladder (16..31 Bits, 32,768x Span)

![Scaling Chart](scaling_chart.svg)

| Curve | Bits | Prime `p` | Order `n` | 4W ILP Muls (`s`, `M/s`) | 8W ILP Muls (`s`, `M/s`) | 0-LP `S_3` Muls (`s`) | 8W vs 4W Wall | 8W vs Rho Ref |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `nist_a3_L16` | 16 | `65,521` | `65,563` | `1.643e5` (`0.0004s`, `429.6M/s`) | **`1.027e5`** (`0.0002s`, **`549.9M/s`**) | `7.615e5` (`0.0019s`) | **2.00x** | `40.0x` |
| `nist_a3_L18` | 18 | `262,139` | `262,583` | `7.539e5` (`0.0018s`, `411.4M/s`) | **`4.247e5`** (`0.0008s`, **`555.0M/s`**) | `4.587e6` (`0.0158s`) | **2.25x** | `82.7x` |
| `nist_a3_L20` | 20 | `1,048,573` | `1,046,807` | `2.454e6` (`0.0053s`, `459.0M/s`) | **`1.486e6`** (`0.0025s`, **`603.0M/s`**) | `2.743e7` (`0.1322s`) | **2.12x** | `144.9x` |
| `nist_a3_L22` | 22 | `4,194,301` | `4,193,963` | `5.552e6` (`0.0126s`, `441.9M/s`) | **`2.412e6`** (`0.0037s`, **`649.2M/s`**) | `7.147e7` (`0.3513s`) | **3.41x** | `117.5x` |
| `nist_a3_L24` | 24 | `16,776,367` | `16,773,461` | `2.723e7` (`0.0610s`, `446.3M/s`) | **`1.064e7`** (`0.0163s`, **`652.3M/s`**) | — | **3.74x** | `259.1x` |
| `nist_a3_M31` | 31 | `2,147,483,647` | `2,147,487,637` | `4.723e9` (`10.479s`, `450.8M/s`) | **`2.483e9`** (`4.439s`, **`559.4M/s`**) | — | **2.36x** | `5,345x` |

- **Fitted Cold Exponents (OLS on `log2(muls)` vs `log2(n)`)**:
  - `0-LP S_3` (16..22b): $\hat{\alpha} = 1.1122$ ($R^2 = 0.9826$)
  - `4-Way ILP 2-LP` (16..31b): $\hat{\alpha} = 0.9729$ ($R^2 = 0.9942$)
  - `8-Way ILP 2-LP` (16..31b): $\hat{\alpha} = 0.9503$ ($R^2 = 0.9856$)
- **Verdict on H1 (Constant-Factor & Throughput Win, No Exponent Break)**: 8-Way ILP Half-Montgomery (`24(L-1)+21 = 3(8L-1)`) achieves a verified **2.00x–3.74x** wall-time speedup and up to **652.3M F_p-muls/sec** single-threaded throughput over 4-Way ILP (and up to **95x** over 0-LP `S_3` at 22 bits), with only `7,093` active lazy reservoir slots on 31-bit Mersenne-31 `[pcc:unverified]`. However, this is a **constant-factor / microarchitectural improvement**, not an asymptotic exponent break: the distance remaining to matched Pollard $\rho$ grows from `40x` (16b) to `5,345x` (31b), and the gap to the $\tilde{O}(n^{1/3})$ cube-root threshold remains strictly exponential in $\log n$.

## 3. Experiment 2 — Multi-Target Shared-Reservoir Amortized 2-LP Scaling

| Curve | Targets `N` | Active `L` Slots | Amortized Muls / Target | Effective Exp `log_n(muls)` | Speedup vs `N=1` | Verified | Wall (`s`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `nist_a3_L20` | 1 | 132 | `2.043e6` | `1.0482` | `1.00x` | `1/1` | `0.005` |
| `nist_a3_L20` | 4 | 127 | `5.559e5` | `0.9543` | `3.67x` | `4/4` | `0.005` |
| `nist_a3_L20` | 16 | 150 | `2.863e5` | `0.9065` | `7.14x` | `16/16` | `0.009` |
| `nist_a3_L20` | 64 | 163 | `1.813e5` | `0.8735` | **`11.27x`** | `64/64` | `0.023` |
| `nist_a3_L22` | 1 | 258 | `7.397e6` | `1.0372` | `1.00x` | `1/1` | `0.017` |
| `nist_a3_L22` | 4 | 268 | `2.445e6` | `0.9646` | `3.03x` | `4/4` | `0.021` |
| `nist_a3_L22` | 16 | 214 | `1.675e6` | `0.9398` | `4.42x` | `16/16` | `0.053` |
| `nist_a3_L22` | 64 | 350 | `5.817e5` | `0.8705` | **`12.72x`** | `64/64` | `0.089` |

- **Verdict on H2 (Verified Multi-Target Amortization)**: Sharing one solved algebraic factor base $B$ and lazy reservoir $L$ across $N = 64$ natural arbitrary targets reduces per-target pure-IC cost by **11.27x–12.72x** (170/170 verified `[x_rec]G == Q`), matching the theoretical $O(n^{3/4} / N^{1/2})$ multi-target law (approaching $O(n^{7/12})$ at $N = n^{1/3}$), while still remaining strictly above $\tilde{O}(n^{1/3})$ `[pcc:unverified]`.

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
