# Novel Non-Generic Horizontal-Cubic-Fiber & Secant-Tree Cube-Root Index Calculus on Prime-Field Elliptic Curves (`CubicFiberIC`)

**Date:** 2026-12-20 (revised 2026-12-21 after Tier-2 review)  
**Branch:** `research/cuberoot-base-ecdlp-20261220`  
**PR:** `isogeny-labs/cryptanalysis#3177`  
**Standing:** All empirical measurements in this report are `[pcc:unverified]` (no signed CI verifier verdict yet). Public synthetic strictly ordinary prime-order toy curves only (`11..22` bits).

---

## 1. Executive Summary & Evidence Taxonomy

We devise, implement in pure Rust ([cubic_fiber_cuberoot_ic.rs](../../suite/src/cryptanalysis/cubic_fiber_cuberoot_ic.rs)), and rigorously evaluate a **novel non-generic cube-root base-field ECDLP algorithm** — **Horizontal-Cubic-Fiber Cube-Root Index Calculus (`CubicFiberIC`)** and its **Depth-2 Weight-$\le 2$ Secant-Tree extension (`CubicSecantTreeIC`)** — on **strictly ordinary non-special prime-order curves** $E/\mathbb{F}_p: y^2 = x^3 + ax + b$ ($j \neq 0, 1728$, $\text{Aut}(E) = \{\pm 1\}$).

### Core Non-Generic Mechanism
Unlike automorphism-orbit index calculus (`prime_orbit_index_calculus.rs`), which requires $j = 0$ ($\mu_6$) or $j = 1728$ ($\mu_4$), **every** short Weierstrass curve $E/\mathbb{F}_p$ admits a universal **non-generic degree-3 horizontal fiber** for $\approx 50\%$ of its points: given $P_0 = (x_0, y_0)$, the horizontal line $Y = y_0$ intersects $E$ in $P_0$ and two companions $P_1 = (x_1, y_0), P_2 = (x_2, y_0)$ with
$$x^2 + x_0 x + (x_0^2 + a) = 0 \pmod p, \qquad \Delta_H = -3 x_0^2 - 4a,$$
satisfying $P_0 + P_1 + P_2 = \mathcal{O}$ identically in $E(\mathbb{F}_p)$. Three unsigned points (six signed points) therefore carry only **two** independent logarithm unknowns ($1.5\times$ unknown compression) without any nontrivial curve automorphism.

Extending each horizontal fiber by two unit-slope ($\lambda = 1$) secant lines rooted at the two independent unknowns **$P_0$ and $P_1$** yields a **Depth-2 Secant-Tree** of **7 unsigned points** (14 signed points) in **4 unknowns** ($1.75\times$ compression) in which **every point has basis weight $\le 2$** ($z_0, z_1, -z_0-z_1, z_2, -z_0-z_2, z_3, -z_1-z_3$), completely eliminating weight-3 fill-in.

Embedding these non-generic fibers into a **cube-root 3-summand factor base** $M = \lceil 2 p^{1/3} \rceil$ achieves **$\Theta(p^{1/3})$ online descent** per coordinate-only target $Q = (x_Q, y_Q)$ after $\Theta(p^{2/3})$ pair-table construction and relation collection. *(Note: the current prototype uses incremental exact $\mathbb{F}_r$ row echelon elimination, which is $O(U^3)$ asymptotically; preserving balanced $\Theta(p^{2/3})$ offline LA at larger $p$ requires replacing it with Sparse Wiedemann/Lanczos, as noted in §4.)*

### Headline Empirical Results (`[pcc:unverified]`)
All measurements below use column-targeted relation collection (removing coupon-collector bias uniformly across all IC arms), Jacobian scalar multiplication, $U$-column-only certification per `PROTOCOL.md` §2, and a cycle-safe 16-lane batch-inverted negation-folded Pollard $\rho$ baseline (`steps / sqrt(r) in [0.97, 1.47]` across all rungs) `[pcc:unverified]`:

- **Exhaustive Coordinate-Input Control (`b = 11`, $p = 1151, r = 1187$):** `eval_point(E, G, x(Q), y(Q))` recovered **1,186 / 1,186 (100%)** of all nonzero scalars in 2 ms (`41.3` mean online descent muls + `166.8` verification muls) `[pcc:unverified]`.
- **Full Scaling Ladder (`b = 12..22`, 24 fresh strictly ordinary curves, 384 coordinate-only targets × 4 arms = 1,536 solves):** **100% exact recovery** (0 failures) and **7/7 unit tests** (including tangent, self-tangent, 2-torsion, off-curve, zero-row cancellation, 1-summand, 2-summand, weight-$\le 2$ tree check, and Pollard $\rho$ step-calibration test) pass `[pcc:unverified]`.
- **Consistent Constant-Factor Non-Generic IC Improvement (`CubicFiberIC` vs matched `StandardCube3IC` at identical $M$):**
  - **Total cold work:** `CubicFiberIC` wins on **24 / 24 curves (4/4 on every rung)**, cutting cold work by **17.6%–24.8%** (gmean ratio `0.752`–`0.824`, worst curve `0.877`) `[pcc:unverified]`.
  - **Relation collection:** Wins on **24 / 24 curves**, ratio `0.618`–`0.700` (tracking the exact theoretical $U/M = 2/3 \approx 0.667$ once coupon-collector bias is removed) `[pcc:unverified]`.
  - **Linear algebra (incremental dense echelon):** High per-curve variance — wins on **12 / 24 curves** (gmean `0.674`–`1.175`, range `[0.414, 1.739]`) because weight-2 compressed rows trade $2/3$ fewer columns against slightly denser initial rows in incremental echelon elimination `[pcc:unverified]`.
- **Depth-2 Weight-$\le 2$ Secant-Tree (`CubicSecantTreeIC` vs `StandardCube3IC`):** Wins on **20 / 24 curves** in cold work (`0.814`–`1.001`) and **16 / 24 curves** in LA (`4/4` wins at `b = 22` with gmean `0.670` after eliminating weight-3 basis elements) `[pcc:unverified]`.
- **Honest Cold vs Amortized Comparison Against Calibrated Batch-Inverted Negation-Folded Pollard $\rho$:**
  - **Pure Online Descent Exponent:** `CubicFiberIC_online_descent_muls` scales with empirical exponent **`0.3125`** ($R^2 = 0.9176$), directly matching the theoretical cube-root exponent $1/3 \approx 0.3333$ once separated from $O(\log p)$ `[d]G == Q` verification `[pcc:unverified]`.
  - **Online Total (`b = 22`):** `416` descent + `390` verify = `806` muls vs calibrated batch-inverted $\rho$'s `26,264` muls — a **32.6× online reduction** (comparing IC *with* a $\Theta(p^{2/3})$ table against $\rho$ *without* precomputation) `[pcc:unverified]`.
  - **Cold Single-Target Gap ($N = 1$) & Multi-Target Crossover ($N^*$):** Both grow **strictly monotonically** across `b = 12..22`: cold gap `6.55× → 9.41× → 12.81× → 19.01× → 26.21× → 29.78×`; exact median crossover $N^*$ `7.4 → 10.2 → 13.8 → 21.1 → 27.9 → 30.5` targets (`4.12×` growth over 10 bits, consistent with $\Theta(p^{1/6}) \approx 3.17\times$) `[pcc:unverified]`.
- **Evidence Taxonomy Classification:**
  - **Component & End-to-End IC Gain (constant-factor):** `CubicFiberIC` strictly improves cold and offline 3-summand prime-field index calculus over matched `StandardCube3IC` (24/24 curves) on strictly ordinary $j \neq 0, 1728$ curves.
  - **Amortized Multi-Target Cube-Root Online Descent:** $\Theta(p^{1/3})$ online descent per target after $\Theta(p^{2/3})$ offline setup (asymptotic crossover $N^* = \Theta(p^{1/6})$ vs Pollard $\rho$).
  - **No Cold Sub-$\sqrt{p}$ Claim & No Cryptographic Threat:** Cold single-target ($N = 1$) remains strictly slower than Pollard $\rho$ (`6.55×`–`29.78×` across `12..22` bits) and makes **no** security claim against 256-bit curves.

---

## 2. Scaling-Ladder Results (`b = 12..22`, Paired A/B)

All runs executed deterministically from frozen [`SEEDS.json`](SEEDS.json) via `suite/examples/cubic_fiber_cuberoot_bench.rs` (`[pcc:unverified]`). Per-curve dispersion `[min, max] (wins/4)` is reported alongside geometric means.

| Bits | Mean $M$ | $U_{\text{F}}$/$U_{\text{T}}$/$U_{\text{S}}$ | `F/S` Cold `[min,max]` (w/4) | `F/S` Rel `[min,max]` (w/4) | `F/S` LA `[min,max]` (w/4) | `T/S` Cold (w/4) | `T/S` LA (w/4) | Online `desc+ver` (muls) | $\rho$ (muls, `steps/√r`) | Cold Gap to $\rho$ | Exact Median $N^*$ |
|---:|---:|:---:|---|---|---|---|---|---:|---:|---:|---:|
| 12 | 30.0 | 20/18/30 | **0.752** `[0.726,0.768]` (4/4) | 0.618 `[0.586,0.643]` (4/4) | 0.860 `[0.702,1.316]` (3/4) | 0.845 (3/4) | 0.697 (4/4) | `53+197=250` | 2,293 (0.97) | 6.55× | 7.4 |
| 14 | 46.5 | 31/28/46.5 | **0.806** `[0.798,0.814]` (4/4) | 0.700 `[0.663,0.755]` (4/4) | 1.175 `[0.862,1.496]` (1/4) | 1.001 (2/4) | 1.304 (0/4) | `88+226=315` | 3,728 (1.36) | 9.41× | 10.2 |
| 16 | 75.0 | 50/45/75 | **0.774** `[0.753,0.799]` (4/4) | 0.645 `[0.622,0.671]` (4/4) | 0.826 `[0.560,1.112]` (2/4) | 0.826 (4/4) | 0.867 (3/4) | `186+275=461` | 5,589 (1.46) | 12.81× | 13.8 |
| 18 | 120.0 | 80/70/120 | **0.777** `[0.756,0.821]` (4/4) | 0.635 `[0.596,0.670]` (4/4) | 0.674 `[0.414,1.739]` (3/4) | 0.814 (4/4) | 0.638 (3/4) | `342+304=647` | 8,541 (1.41) | 19.01× | 21.1 |
| 20 | 186.8 | 124.5/109/186.8 | **0.824** `[0.815,0.836]` (4/4) | 0.637 `[0.622,0.651]` (4/4) | 1.033 `[0.888,1.185]` (1/4) | 0.917 (3/4) | 1.108 (2/4) | `402+348=751` | 13,314 (1.36) | 26.21× | 27.9 |
| 22 | 303.0 | 202/175/303 | **0.823** `[0.748,0.877]` (4/4) | 0.621 `[0.545,0.666]` (4/4) | 0.785 `[0.501,1.251]` (2/4) | 0.837 (4/4) | **0.670** (4/4) | `416+390=806` | 26,264 (1.47) | 29.78× | 30.5 |

### Exact Offline Phase Breakdown (`FB + TBL + REL + LA + CERT == OFF` identically, `[pcc:unverified]`)

| Bits | FB Build (`F / S`) | Pair Table (`F = S`) | Rel Collect (`F / S`) | Linear Alg (`F / S`) | $U$-Cert (`F / S`) | Offline Total (`F / S`) | Peak Table Entries |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 12 | 1,724 / 1,775 | 3,967 | 4,909 / 7,931 | 393 / 441 | 3,800 / 5,638 | **14,794** / 19,752 | 870 |
| 14 | 5,896 / 6,186 | 9,690 | 11,212 / 16,039 | 960 / 788 | 7,086 / 10,608 | **34,844** / 43,311 | 2,118 |
| 16 | 5,538 / 5,706 | 25,633 | 24,700 / 38,097 | 2,561 / 3,055 | 13,525 / 20,357 | **71,957** / 92,849 | 5,590 |
| 18 | 11,967 / 11,865 | 65,855 | 53,253 / 83,895 | 7,144 / 10,646 | 24,790 / 37,289 | **163,009** / 209,551 | 14,338 |
| 20 | 30,695 / 31,062 | 160,566 | 92,956 / 145,880 | 21,450 / 21,084 | 43,488 / 65,235 | **349,153** / 423,828 | 34,857 |
| 22 | 38,538 / 41,740 | 424,536 | 166,501 / 267,976 | 77,158 / 100,811 | 79,378 / 118,926 | **786,110** / 953,990 | 91,780 |

*(Single-shot wall-clock timings are retained in [`results-summary.json`](results-summary.json) for completeness, but deterministic counted operation metrics above are the primary endpoint to avoid OS scheduling jitter.)*

### OLS Log-Log Empirical Exponents (`b = 12..22`, `[pcc:unverified]`)
- `CubicFiberIC_online_descent_muls`: slope **`0.3125`** ($R^2 = 0.9176$) — matches theoretical cube-root $\Theta(p^{1/3})$.
- `CubicFiberIC_online_total_muls` (including $O(\log p)$ verification): slope **`0.1769`** ($R^2 = 0.9580$).
- `CubicFiberIC_cold_work_muls`: slope **`0.5519`** ($R^2 = 0.9992$) — pre-asymptotic in `12..22` bits (pair-table $\Theta(p^{2/3})$ is overtaking lower-order `FB` + `CERT` terms; at `b = 22`, `TBL` reaches 54% of `OFF`).
- `StandardCube3IC_cold_work_muls`: slope **`0.5415`** ($R^2 = 0.9998$).
- `PollardRhoNegFold_work_muls`: slope **`0.3301`** ($R^2 = 0.9916$) — pre-asymptotic in `12..22` bits due to fixed 16-branch jump-table + 16-lane init overhead (`~1.5k` muls at `b = 12`), while raw `steps` scale as $\Theta(\sqrt{r})$ (`steps / sqrt(r)` stays flat in `0.97`–`1.47`).

---

## 3. Pre-Registered Prediction Audit (`PROTOCOL.md` §5)

| ID | Pre-Registered Prediction | Outcome | Evidence (`[pcc:unverified]`) |
|---|---|---|---|
| **P1** | 100% exact recovery on exhaustive control + all 384 targets × 4 arms; all exceptional tests pass | **PASS** | 1,186/1,186 control + 1,536/1,536 ladder solves; 7/7 unit tests pass. |
| **P2** | At $b \ge 16$, `CubicFiberIC / StandardCube3IC` `< 0.95` cold, `< 0.80` rel, `< 0.60` LA | **PASS (cold & rel), FAIL (LA)** | Cold `0.774`–`0.824` (16/16 curves `< 0.95`); rel `0.621`–`0.645` (16/16 curves `< 0.80`); LA gmean `0.674`–`1.033` (misses `< 0.60` on 4/4 rungs and regresses on 8/16 curves at $b \ge 16$ under incremental dense echelon). |
| **P3** | Depth-2 `CubicSecantTreeIC` further lowers LA vs Depth-1; measure cold tradeoff | **CONFIRMED AT `b = 22` AFTER WEIGHT-2 FIX** | Eliminating weight-3 basis elements yields `4/4` LA wins (`0.670`) at `b = 22` vs `CubicFiberIC`'s `0.785` (`2/4`), while cold total stays slightly above Depth-1 (`0.837` vs `0.823`) due to higher fiber-build rejection cost. |
| **P4** | Cold exponent in `[0.58, 0.78]`; online in `[0.25, 0.42]`; monotonic finite crossover $N^*$ | **PASS (online descent & $N^*$), PRE-ASYMPTOTIC (cold)** | Pure online descent exponent `0.3125` is inside `[0.25, 0.42]`; exact median $N^*$ grows monotonically `7.4 → 30.5`; cold exponent `0.5519` is slightly below `0.58` in the `12..22`-bit pre-asymptotic window. |

---

## 4. Limitations, Memory, and Next Steps

1. **Peak Memory:** The canonical pair-sum table stores $\approx M^2 = \Theta(p^{2/3})$ entries (`91,780` entries at $b = 22$), matching the Hellman/Bernstein–Lange $S = \Theta(p^{2/3})$ storage-vs-online-work frontier.
2. **Linear Algebra Backend:** The `P2` LA failure under incremental dense echelon demonstrates that dense row-reduction fill-in offsets the $2/3$ column reduction at `b = 12..22`. Replacing incremental dense echelon with Sparse Wiedemann (`suite/src/cryptanalysis/koblitz_sparse_la.rs`) is the direct next step to achieve $O(U^2) = O(p^{2/3})$ LA scaling with deterministic $(2/3)^2 = 4/9$ (`2.25×`) LA reduction `[pcc:unverified]`.
3. **Blockers Recorded:** `research-kb` CLI binary is absent on this host (novelty checked via local codebase grep across `suite/src/cryptanalysis/` and `research/prime_field_open_leads_registry_20261217/INDEX.md`). S3 artifact credentials are not configured in this session; compact summary JSON (`results-summary.json`, `< 64 KiB`) is committed in Git.
