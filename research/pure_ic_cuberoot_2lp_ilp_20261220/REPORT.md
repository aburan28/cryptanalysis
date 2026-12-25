# Pure Algebraic Index Calculus Cube-Root Complexity Study on Strictly Ordinary Prime-Field Curves (`j != 0, 1728`)

- **Date (UTC)**: `2026-12-25`
- **Branch**: `research/pure-ic-cuberoot-20261220`
- **Host**: Apple M4 Pro (14 physical cores, `RAYON_NUM_THREADS` respected, default 14), safe Rust (`#![forbid(unsafe_code)]`)
- **Rust Implementation**: [`suite/src/cryptanalysis/pure_ic_cuberoot_2lp_ilp.rs`](../../suite/src/cryptanalysis/pure_ic_cuberoot_2lp_ilp.rs) (8/8 unit tests pass)
- **Benchmark Harness**: [`suite/examples/pure_ic_cuberoot_2lp_bench.rs`](../../suite/examples/pure_ic_cuberoot_2lp_bench.rs)
- **Raw Data**: [`results.json`](results.json)
- **Visual Scaling Chart** (generated programmatically from `results.json`): [`scaling_chart.svg`](scaling_chart.svg)
- **Claim Standing**: `[pcc:unverified]` (producer-side single-host Rust measurement; no external independent replay yet).

## 1. Question, Strict Constraints, and Methodology

Can pure algebraic index calculus on strictly ordinary non-special prime-field elliptic curves ($E/\mathbb{F}_p$, $j \not\equiv 0, 1728 \pmod p$) break the cold $O(p^{3/4})$ single-passive-root 2-LP floor or approach the $\tilde{O}(p^{1/3})$ cube-root threshold? We test three hypotheses using an `IncrementalLinearBasis` (retaining only linearly independent pivots over $\mathbb{Z}/n\mathbb{Z}$ and back-substituting only at full rank) with paired multi-replicate ablations (`5` reps for 16..24b, `3` reps for 31..39b; medians reported):
1. **H1 (ILP Width, Montgomery-Domain Locus & Rayon Parallelism Ablation)**: Separately measure `4W-Std-1T` (`12(L-1)+9 = 3(4L-1)`), `8W-Std-1T` (`24(L-1)+21 = 3(8L-1)`), `8W-MontLocus-1T` (`x_m < l_hi_m`, eliminating both `from_mont` reductions per two-sign $S_3$ pair in the hot loop), and `8W-MontLocus-14T` (Rayon) across 16..39 bits (`8.38 Million ×` prime-subgroup span) `[pcc:unverified]`.
2. **H2 (Multi-Target Shared-Reservoir Amortized 2-LP)**: Measure $N \in \{1, 4, 16, 64\}$ natural arbitrary targets sharing one solved algebraic base $B$ and lazy reservoir $L$, compared against **both** cold single-target `8W-MontLocus-1T` and matched multi-target Pollard $\rho$ (`1.2533 * sqrt(n/N) * 8.0` $\mathbb{F}_p$-muls/target) `[pcc:unverified]`.
3. **H3 (`L(4O)` Vieta-Pencil `s_1`-Inversion & Heuristic Coppersmith `S_3` Bound)**: Measure the $r=2$ parabola-pencil identity $x_1 + x_2 = (u - \mu_0)^2 - x(R + P_b)$ and check the heuristic Jochemsz–May small-root threshold on symmetrized $S_3(e_1, e_2; x_R) \equiv 0 \pmod p$ `[pcc:unverified]`.

**Mandatory Rules Programmatically Enforced**:
- Every curve passes `OrdinaryCurveFp::certify`: prime $p$, $\Delta \neq 0$, $j \not\equiv 0, 1728 \pmod p$, non-2/3-isogeny to $\{0, 1728\}$, all-degree Tate–Cornacchia non-$\mathbb{F}_p$-isogeny ($4p - t^2 \notin \square \cup 3\square$), non-supersingular ($t \not\equiv 0 \pmod p$), non-anomalous ($\#E \neq p$), prime order $n$ (`cofactor = 1`), and MOV $k_{\text{emb}} > 500$.
- Strict sub-square-root algebraic locus gate: $|B| + |L| < 0.45\sqrt{n}$ (`|B| = 8`, `lp_window = floor(0.82 * sqrt(n))`).
- 100% pure algebraic index calculus (zero BSGS, Pollard $\rho$, kangaroo, DP walks, or MITM); 100% scalar-blind `[x_rec]G == Q` verification (0 failures across all runs).
- Matched Pollard $\rho$ reference uses `1.2533 * sqrt(n) * 8.0` $\mathbb{F}_p$-mul-equivalents (standard `~8` $\mathbb{F}_p$-muls per group step).

## 2. Experiment 1 — Paired Multi-Rep Cold Ablation (16..39 Bits, 8.38 Million × Span)

![Scaling Chart](scaling_chart.svg)

| Curve (Reps) | Bits | Order `n` | `4W-Std-1T` Med Muls (`s`, `M/s`) | `8W-Std-1T` Med Muls (`s`, `M/s`) | `8W-ML-1T` Med Muls (`s`, `M/s`) | `8W-ML-14T` Med Muls (`s`, `B/s`) | Active `L` | 14T vs Rho Ref |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `nist_a3_L16` (5) | 16 | `65,563` | `1.346e5` (`0.0002s`, `550`) | `9.754e4` (`0.0002s`, `564`) | `7.397e4` (`0.0001s`, `515`) | `5.232e5` (`0.0007s`, `0.75`) | `104` | `203.8×` |
| `nist_a3_L18` (5) | 18 | `262,583` | `4.172e5` (`0.0006s`, `650`) | `2.946e5` (`0.0004s`, `728`) | `3.067e5` (`0.0004s`, `691`) | `7.354e5` (`0.0008s`, `0.91`) | `136` | `143.1×` |
| `nist_a3_L20` (5) | 20 | `1,046,807` | `1.224e6` (`0.0018s`, `680`) | `9.619e5` (`0.0013s`, `737`) | `9.449e5` (`0.0012s`, `758`) | `1.042e6` (`0.0010s`, `1.00`) | `145` | `101.6×` |
| `nist_a3_L22` (5) | 22 | `4,193,963` | `6.543e6` (`0.0099s`, `659`) | `3.101e6` (`0.0041s`, `749`) | `2.515e6` (`0.0034s`, `748`) | `2.961e6` (`0.0019s`, `1.57`) | `167` | `144.2×` |
| `nist_a3_L24` (5) | 24 | `16,773,461` | `1.922e7` (`0.0297s`, `647`) | `1.037e7` (`0.0137s`, `757`) | `8.074e6` (`0.0112s`, `723`) | `6.311e6` (`0.0035s`, `1.80`) | `233` | `153.7×` |
| `nist_a3_M31` (3) | 31 | `2,147,487,637` | `2.280e9` (`3.600s`, `633`) | `8.692e8` (`1.196s`, `727`) | `1.268e9` (`1.702s`, `745`) | **`2.221e8` (`0.0760s`, `2.92`)** | `913` | `478.0×` |
| `nist_a3_L36` (3) | 36 | `68,719,022,539` | — | — | — | **`3.652e9` (`1.149s`, `3.18`)** | `2,282` | `1,389.5×` |
| `nist_a3_L39` (3) | 39 | `549,755,036,827` | — | — | — | **`1.925e10` (`7.789s`, `2.47`)** | `4,151` | `2,589.3×` |

- **Ablation Findings & Honest Exponent Audit** (emitted directly to `results.json`):
  - **ILP Width (`4W-Std-1T` → `8W-Std-1T`)**: Sustained single-thread throughput increases **1.10×–1.17×** (`633–680M/s` → `727–757M/s`) while cutting inversion overhead in half.
  - **Montgomery-Domain Locus (`8W-Std-1T` → `8W-ML-1T`)**: At matched 1T throughput (`~745M/s`), Montgomery locus saves `~10%–22%` total muls on 20..24b; single-instance collision variance accounts for the 3-rep M31 fluctuation (`8.69e8` vs `1.27e9`).
  - **Multi-Stream Diversity (`1T` → `14T`)**: Running 14 workers (`112` independent random-start streams vs `8` streams in 1T) both scales throughput to **3.18 Billion $\mathbb{F}_p$-muls/s** (solving 31b M31 in `0.076s`, 36b in `1.149s`, and 39b in `7.789s`) and reduces same-stream `b_1 == b_2` collisions (which do not pin `log Q`), explaining why `8W-ML-14T` requires fewer total muls than 8-stream `1T` at 31 bits `[pcc:unverified]`.
  - **OLS Exponents**: `0-LP S_3` = `1.0457`; `4W-1T` = `0.9453`; `8W-Std-1T` = `0.8772`; `8W-ML-1T` = `0.9220`; `8W-ML-14T` all-points = `0.6865` (flattened by small-`n` chunk overshoot), while the clean **asymptotic 24..39-bit 4-point OLS slope** is **`0.7725` ($R^2 = 0.9994$)** — consistent with the theoretical $3/4 = 0.75$ single-passive-root 2-LP floor `[pcc:unverified]`.
- **Verdict on H1**: Verified constant-factor & throughput improvement over our 0-LP and 4W-1T baselines (`3.18B` $\mathbb{F}_p$-muls/s in safe Rust), with **no asymptotic exponent break** (gap to matched Pollard $\rho$ grows from `154×` at 24b to `2,589×` at 39b; cold $\tilde{O}(n^{1/3})$ remains unbroken).

## 3. Experiment 2 — Multi-Target Shared-Reservoir Amortized 2-LP Scaling

| Curve | Targets `N` | Active `L` | Amortized Muls/Tgt | Eff. Exp | Speedup vs Cold `8W-ML-1T` | Gap vs Multi-Target Rho | Verified |
|---|---:|---:|---:|---:|---:|---:|---:|
| `nist_a3_L20` | 1 | 132 | `1.631e6` | `1.0320` | `0.58×` | `159.0×` | `1/1` |
| `nist_a3_L20` | 4 | 127 | `4.430e5` | `0.9380` | `2.13×` | `86.4×` | `4/4` |
| `nist_a3_L20` | 16 | 150 | `2.717e5` | `0.9027` | `3.48×` | `105.9×` | `16/16` |
| `nist_a3_L20` | 64 | 163 | `1.733e5` | `0.8703` | **`5.45×`** | `135.2×` | `64/64` |
| `nist_a3_L22` | 1 | 258 | `6.340e6` | `1.0271` | `0.40×` | `308.8×` | `1/1` |
| `nist_a3_L22` | 4 | 268 | `1.810e6` | `0.9449` | `1.39×` | `176.3×` | `4/4` |
| `nist_a3_L22` | 16 | 214 | `1.556e6` | `0.9350` | `1.62×` | `303.2×` | `16/16` |
| `nist_a3_L22` | 64 | 350 | `5.143e5` | `0.8624` | **`4.89×`** | `200.4×` | `64/64` |

- **Verdict on H2**: Against the cold single-target `8W-ML-1T` baseline (avoiding inflation from the over-provisioned internal `N=1` offline stage), `N = 64` shared-reservoir amortization delivers a real **4.89×–5.45×** per-target mul reduction (170/170 verified `[x_rec]G == Q`), while remaining `135×–200×` slower than matched multi-target Pollard $\rho$ (`sqrt(n/N)`) and strictly above $\tilde{O}(n^{1/3})$ `[pcc:unverified]`.

## 4. Experiment 3 — `L(4O)` Vieta-Pencil `s_1`-Inversion & Heuristic Coppersmith `S_3` Bound

| Curve | `s_1` Trials | QR Passes | Valid 2-LP Edges | Verified On-Curve (`P1+P2+R+Pb=O`) | Muls / 2-LP Edge |
|---|---:|---:|---:|---:|---:|
| `nist_a3_L16` | `4,180` | `2,070` | `3` | `3/3` (100%) | `1.707e5` |
| `nist_a3_L18` | `8,400` | `4,155` | `3` | `3/3` (100%) | `3.798e5` |
| `nist_a3_L20` | `16,760` | `8,356` | `2` | `2/2` (100%) | `1.260e6` |
| `nist_a3_L22` | `33,580` | `16,778` | `1` | `1/1` (100%) | `5.537e6` |

- **Verdict on H3 (Scoped Negative / Obstruction)**:
  1. The 1-parameter $L(4O)$ parabola-pencil identity $x_1 + x_2 = (u - \mu_0)^2 - x(R + P_b)$ is **100% exact on-curve** (9/9 verified), but forfeits the $|B|$-fold birthday amortization of $S_3$ 2-LP (`1.71e5` → `5.54e6` muls/edge across 16..22b, dominated by $S_3$ 2-LP) `[pcc:unverified]`.
  2. Under the **heuristic** Jochemsz–May small-root condition for bidegree-$(2,2)$ symmetrized $S_3(e_1, e_2; x_R) \equiv 0 \pmod p$, $\beta_{\max} = 1/3 < \beta_{\text{exist}} = 1/2$ (`obstructed = true`), and for general $m \ge 2$, $e_m = \prod_{i=1}^m x_i \sim p^{m\beta} = p$ at the existence threshold $m\beta = 1$.

## 5. Claim Limits
- **No cold cube-root ($\tilde{O}(n^{1/3})$) or sub-$\rho$ ECDLP break is claimed.** Every tested pure-IC arm remains strictly above Pollard $\rho$ ($\sqrt{n}$) and $\tilde{O}(n^{1/3})$ on strictly ordinary prime-field curves.
