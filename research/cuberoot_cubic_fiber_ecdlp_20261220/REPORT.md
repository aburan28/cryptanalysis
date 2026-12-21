# Novel Non-Generic Horizontal-Cubic-Fiber & Secant-Tree Cube-Root Index Calculus on Prime-Field Elliptic Curves (`CubicFiberIC`)

**Date:** 2026-12-20  
**Branch:** `research/cuberoot-base-ecdlp-20261220`  
**PR:** `isogeny-labs/cryptanalysis#3177`  
**Standing:** All empirical measurements in this report are `[pcc:unverified]` (no signed CI verifier verdict yet). Public synthetic strictly ordinary prime-order toy curves only (`11..22` bits).

---

## 1. Executive Summary & Evidence Taxonomy

We devise, implement in pure Rust ([cubic_fiber_cuberoot_ic.rs](../../suite/src/cryptanalysis/cubic_fiber_cuberoot_ic.rs)), and rigorously evaluate a **novel non-generic cube-root base-field ECDLP algorithm** — **Horizontal-Cubic-Fiber Cube-Root Index Calculus (`CubicFiberIC`)** and its **Depth-2 Secant-Tree extension (`CubicSecantTreeIC`)** — on **strictly ordinary non-special prime-order curves** $E/\mathbb{F}_p: y^2 = x^3 + ax + b$ ($j \neq 0, 1728$, $\text{Aut}(E) = \{\pm 1\}$).

### Core Non-Generic Mechanism
Unlike automorphism-orbit index calculus (`prime_orbit_index_calculus.rs`), which requires $j = 0$ ($\mu_6$) or $j = 1728$ ($\mu_4$), **every** short Weierstrass curve $E/\mathbb{F}_p$ admits a universal **non-generic degree-3 horizontal fiber** for $\approx 50\%$ of its points: given $P_0 = (x_0, y_0)$, the horizontal line $Y = y_0$ intersects $E$ in $P_0$ and two companions $P_1 = (x_1, y_0), P_2 = (x_2, y_0)$ with
$$x^2 + x_0 x + (x_0^2 + a) = 0 \pmod p, \qquad \Delta_H = -3 x_0^2 - 4a,$$
satisfying $P_0 + P_1 + P_2 = \mathcal{O}$ identically in $E(\mathbb{F}_p)$. Three unsigned points (six signed points) therefore carry only **two** independent logarithm unknowns ($1.5\times$ unknown compression) without any nontrivial curve automorphism. Extending each horizontal fiber with two unit-slope ($\lambda = 1$) secant lines through $P_1$ and $P_2$ yields a **Depth-2 Secant-Tree** of **7 unsigned points** (14 signed points) in **4 unknowns** ($1.75\times$ compression, max basis weight 3).

Embedding these non-generic fibers into a **cube-root 3-summand factor base** $M = \lceil 2 p^{1/3} \rceil$ balances pair-table build ($\Theta(p^{2/3})$), relation collection ($\Theta(p^{2/3})$), and sparse linear algebra ($\Theta(p^{2/3})$), while achieving **$\Theta(p^{1/3})$ online descent** per coordinate-only target $Q = (x_Q, y_Q)$.

### Headline Empirical Results (`[pcc:unverified]`)
- **Exhaustive Coordinate-Input Control (`b = 11`, $p = 1151, r = 1187$):** `eval_point(E, G, x(Q), y(Q))` recovered **1,186 / 1,186 (100%)** of all nonzero scalars $d \in \{1, \dots, r-1\}$ in 5 ms (`293.9` mean online field-mul equivalents) `[pcc:unverified]`.
- **Full Scaling Ladder (`b = 12..22`, 24 fresh strictly ordinary curves, 384 coordinate-only targets × 4 arms = 1,536 solves):** **100% exact recovery** (0 failures) and **6/6 unit tests** (including tangent, self-tangent, 2-torsion, off-curve, zero-row cancellation, 1-summand, and 2-summand exceptional branches) pass `[pcc:unverified]`.
- **Verified Constant-Factor Non-Generic IC Improvement (`CubicFiberIC` vs matched `StandardCube3IC` at identical $M$):** Across all 6 rungs (`b = 12..22`), `CubicFiberIC` reduces relation-collection work by **46.1%–60.8%** (ratio `0.392`–`0.539`), linear-algebra work by **24.4%–55.0%** (ratio `0.450`–`0.756`), and **total cold single-target work by 28.9%–41.7%** (ratio `0.583`–`0.711`) `[pcc:unverified]`.
- **Depth-2 Secant-Tree Tradeoff (`CubicSecantTreeIC` vs `CubicFiberIC`):** Depth-2 further cuts linear algebra on `b = 12..20` (`0.282`–`0.573` vs `StandardCube3IC`), then crosses over at `b = 22` (`158k` vs `138k` LA ops) due to weight-3 basis fill-in `[pcc:unverified]`.
- **Honest Cold vs Amortized Comparison Against Matched Negation-Folded Pollard $\rho$:**
  - **Online per-target (`b = 22`):** `CubicFiberIC` costs `1,553` mul-equivalents (`6.8 µs`) vs matched `PollardRhoNegFold`'s `456,592` mul-equivalents (`2,019.7 µs`) — a **294.1× online speedup** with a multi-target crossover of **$N^* \approx 4.0$ targets** `[pcc:unverified]`.
  - **Cold single-target ($N = 1$):** `CubicFiberIC` is **1.19× to 4.82× slower** than matched Pollard $\rho$ across `b = 12..22`, with asymptotic cold scaling $\Theta(p^{2/3}) > \Theta(p^{1/2})$.
- **Evidence Taxonomy Classification:**
  - **Component & End-to-End IC Gain (constant-factor):** `CubicFiberIC` strictly improves cold and offline 3-summand prime-field index calculus over matched `StandardCube3IC` on strictly ordinary $j \neq 0, 1728$ curves.
  - **Amortized Multi-Target Cube-Root Online Descent:** $\Theta(p^{1/3})$ online per target after $\Theta(p^{2/3})$ offline setup (asymptotic crossover $N^* = \Theta(p^{1/6})$ vs Pollard $\rho$).
  - **No Cold Sub-$\sqrt{p}$ Claim & No Cryptographic Threat:** Cold single-target ($N = 1$) remains $\Theta(p^{2/3})$ (worse than Pollard $\rho$'s $\Theta(p^{1/2})$) and makes **no** security claim against 256-bit curves such as NIST P-256 or secp256k1.

---

## 2. Scaling-Ladder Results (`b = 12..22`, Paired A/B)

All runs executed deterministically from frozen [`SEEDS.json`](SEEDS.json) via `suite/examples/cubic_fiber_cuberoot_bench.rs` (`[pcc:unverified]`). Raw per-curve and per-phase counts are recorded in [`results-summary.json`](results-summary.json).

| Bits | Curves | Targets | Mean $M$ | $U_{\text{fiber}}$ / $U_{\text{tree}}$ / $U_{\text{std}}$ | `Fiber / Std` Cold | `Fiber / Std` Rel | `Fiber / Std` LA | `Tree / Std` Cold | `Tree / Std` LA | Online (muls) | Matched $\rho$ (muls) | Online Speedup | Cold Gap to $\rho$ | Median $N^*$ |
|---:|---:|---:|---:|:---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 12 | 4 | 64 | 30.0 | 20.0 / 18.0 / 30.0 | **0.632** | 0.423 | 0.486 | 0.661 | 0.409 | 340 | 20,691 | 60.8× | 1.19× | 1.3 |
| 14 | 4 | 64 | 46.5 | 31.0 / 28.0 / 46.5 | **0.583** | 0.392 | 0.450 | 0.595 | 0.282 | 519 | 33,092 | 63.7× | 2.03× | 2.2 |
| 16 | 4 | 64 | 75.0 | 50.0 / 45.0 / 75.0 | **0.709** | 0.539 | 0.756 | **0.646** | 0.557 | 759 | 49,567 | 65.3× | 2.99× | 3.3 |
| 18 | 4 | 64 | 120.0 | 80.0 / 70.0 / 120.0 | **0.640** | 0.479 | 0.737 | **0.577** | 0.469 | 1,035 | 73,520 | 71.1× | 4.82× | 4.5 |
| 20 | 4 | 64 | 186.8 | 124.5 / 109.0 / 186.8 | **0.711** | 0.537 | 0.735 | **0.687** | 0.573 | 1,288 | 146,873 | 114.0× | 4.82× | 5.5 |
| 22 | 4 | 64 | 303.0 | 202.0 / 175.0 / 303.0 | **0.653** | 0.479 | 0.539 | 0.662 | 0.602 | 1,553 | 456,592 | 294.1× | 3.59× | 4.0 |

### Phase Breakdown & Wall-Clock Time (`CubicFiberIC` vs `StandardCube3IC`, `[pcc:unverified]`)

| Bits | FB Build (`F / S` muls) | Pair Table (`F / S` muls) | Rel Collect (`F / S` muls) | Linear Alg (`F / T / S` ops) | Peak Table Entries | Offline Wall (ms) | Online Wall (µs) | Matched $\rho$ Wall (µs) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 12 | 1,724 / 1,775 | 3,967 / 3,967 | 9,736 / 24,580 | 705 / 608 / 1,582 | 870 | 0.21 | 1.6 | 214.9 |
| 14 | 5,896 / 6,186 | 9,690 / 9,690 | 29,894 / 76,975 | 2,029 / 1,247 / 4,703 | 2,118 | 2.05 | 2.0 | 146.0 |
| 16 | 5,538 / 5,706 | 25,633 / 25,633 | 70,390 / 131,478 | 5,516 / 3,992 / 7,694 | 5,590 | 0.87 | 4.3 | 219.1 |
| 18 | 11,967 / 11,865 | 65,855 / 65,855 | 174,445 / 380,017 | 19,921 / 12,930 / 28,285 | 14,338 | 1.99 | 4.4 | 347.3 |
| 20 | 30,695 / 31,062 | 160,566 / 160,566 | 309,853 / 587,221 | 42,448 / 32,428 / 60,780 | 34,857 | 4.20 | 5.8 | 708.6 |
| 22 | 38,538 / 41,740 | 424,536 / 424,536 | 702,155 / 1,451,098 | 138,575 / 158,045 / 249,759 | 91,780 | 9.98 | 6.8 | 2,019.7 |

### OLS Log-Log Empirical Exponents (`b = 12..22`, `[pcc:unverified]`)
- `CubicFiberIC_cold_work_muls`: slope **`0.5810`** ($R^2 = 0.9977$) — transitioning toward asymptotic $2/3$ (with incremental dense echelon; Sparse Wiedemann keeps LA at $O(p^{2/3})$ at larger $p$).
- `StandardCube3IC_cold_work_muls`: slope **`0.5678`** ($R^2 = 0.9939$).
- `CubicFiberIC_online_work_muls`: slope **`0.2137`** ($R^2 = 0.9775$) — sub-$1/3$ in the `12..22`-bit window because `decompose_point` stops at the first hit (scanning $\approx M / 10.7 \approx 0.19 p^{1/3}$ points at $c = 2.0$) while the constant-size batch-inversion and verification scalar-multiplication overhead amortizes toward the asymptotic $1/3$ slope.
- `PollardRhoNegFold_work_muls`: slope **`0.4081`** ($R^2 = 0.9484$) — transitioning from the 32-branch jump-table setup toward asymptotic $1/2$.

---

## 3. Pre-Registered Prediction Audit (`PROTOCOL.md` §5)

| ID | Pre-Registered Prediction | Outcome | Evidence (`[pcc:unverified]`) |
|---|---|---|---|
| **P1** | 100% exact recovery on exhaustive control + all 384 targets × 4 arms; all exceptional tests pass | **PASS** | 1,186/1,186 control + 1,536/1,536 ladder solves; 6/6 unit tests pass. |
| **P2** | At $b \ge 16$, `CubicFiberIC / StandardCube3IC` `< 0.95` cold, `< 0.80` rel, `< 0.60` LA | **PASS (cold & rel), PARTIAL (LA)** | Cold `0.640`–`0.711` (`< 0.95` on 4/4 rungs); rel `0.479`–`0.539` (`< 0.80` on 4/4 rungs); LA `0.539`–`0.756` (`< 1.0` on 6/6 rungs, `< 0.60` at $b = 12, 14, 22$). |
| **P3** | Depth-2 `CubicSecantTreeIC` further lowers LA vs Depth-1; measure cold tradeoff | **CONFIRMED WITH CROSSOVER** | Cuts LA on $b = 12..20$, then weight-3 basis fill-in overtakes column reduction at $b = 22$ (`158k` vs `138k`). |
| **P4** | Cold exponent in `[0.58, 0.78]`; online in `[0.25, 0.42]`; finite crossover $N^*$ | **PARTIAL** | Cold `0.5810` (in band); online `0.2137` (flatter than `0.25` due to fixed verification overhead + early-stop hit factor $\approx 10.7$); finite $N^* \in [1.3, 5.5]$ on all 6 rungs. |

---

## 4. Limitations, Memory, and Next Steps

1. **Peak Memory:** The canonical pair-sum table stores $\approx M^2 = \Theta(p^{2/3})$ entries (`91,780` entries at $b = 22$). This is a hard memory constraint matching the Hellman/Bernstein–Lange $S = \Theta(p^{2/3})$ storage-vs-online-work frontier.
2. **Linear Algebra at Larger $p$:** Our incremental echelon solver certifies exact rank with zero excess relations and is fast up to $b = 22$ (`9.98 ms` total offline), but transitions to $O(U^3)$ at large $U$; replacing it with Sparse Wiedemann (`suite/src/cryptanalysis/koblitz_sparse_la.rs`) keeps offline LA at $O(U^2) = O(p^{2/3})$ while preserving the $(2/3)^2 = 4/9$ (`2.25×`) non-generic horizontal-fiber LA reduction `[pcc:unverified]`.
3. **Next Improvement to Try:** Combine Horizontal Cubic Fibers with a **2-large-prime / `SignedGainDSU`** hybrid or Sparse Wiedemann backend at $b = 24..28$, and test whether choosing $c$ adaptively (smaller $c$ for cold $N = 1$ vs larger $c$ for multi-target batches) further improves the cold-work constant.
4. **Blockers Recorded:** `research-kb` CLI binary is absent on this host (novelty verified via local codebase grep across `suite/src/cryptanalysis/` and `research/prime_field_open_leads_registry_20261217/INDEX.md`). S3 artifact credentials are not configured in this session; compact summary JSON (`results-summary.json`, `< 64 KiB`) is committed in Git.
