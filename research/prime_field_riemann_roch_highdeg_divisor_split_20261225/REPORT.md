# Wave 69B Report: High-Degree Riemann–Roch $L(d \cdot O)$ Divisor Splitting on Prime-Order $E(\mathbb{F}_p)$

- **Study ID:** `EXP-PRRH-001` (`PRIME-RIEMANN-ROCH-HIGHDEG-DIVISOR-SPLIT-20261225`, Wave 69B)
- **Verdict:** **`CLOSED_OBSTRUCTED`** (`falsifier_triggered: false`, `transfers_to_prime_field_fp: false`) `[pcc:unverified]`
- **Branch:** `research/prime-riemann-roch-highdeg-divisor-split-20261225`
- **Benchrec Record:** `benchmarks/records/20261226T0508Z-prime-rr-highdeg-divisor-split.json` (`commit_dirty: false`, `wall_s = 7.063 s`) `[pcc:unverified]`
- **Formal Verification:** `lean/RiemannRochHighdegDivisorSplit.lean` — `111` constructive proved theorems, `0 sorry`, axioms `[propext, Quot.sound]` only, `lake build = 1.65 s` `[pcc:unverified]`
- **Visuals:** [REPORT.svg](REPORT.svg), [REPORT.pdf](REPORT.pdf)

---

## Executive Summary

We tested whether **non-Semaev relation discovery via explicit high-degree Riemann–Roch spaces $L(d \cdot O)$ ($d \in \{3, 4, 5, 6, 8, 12\}$)** on prime-order elliptic curves $E(\mathbb{F}_p): y^2 = x^3 + A x + B$ — imposing $d - r$ factor-base vanishing conditions (including high-multiplicity osculating tangencies $\operatorname{ord}_P(f) \ge m$) by exact $O(d^3)$ Gaussian elimination over $\mathbb{F}_p$ and testing residual degree-$r$ splitting ($r \in \{1, 2, 3, 4\}$) — yields any smoothness enrichment, independent $\bmod N$ relation rank, or sub-rho ($< O(\sqrt{N})$) ECDLP speedup `[pcc:unverified]`.

Across all three empirical panels and `111` machine-checked Lean 4 theorems, the answer is a decisive **NO (`CLOSED_OBSTRUCTED`)** `[pcc:unverified]`:

1. **Panel 1 (Exact Engine & Positive Controls):** Our zero-dependency Rust engine achieves `7,220 / 7,220` (`100.0%`) exact zero-remainder norm division, $f(Q_j) = 0$, and Abel–Jacobi conservation $\sum m_i P_i + \sum Q_j = O$ across all $d \in \{3, 4, 5, 6, 8, 12\}$ (including `3,600 / 3,600` osculating jets $\operatorname{ord}_P(f) \ge 2, 3, 4$) `[pcc:unverified]`. On planted structured-splitting positive controls, the identical extractor immediately detects `9,600 / 9,600` (`100.0%`, `19.0x..53.0x` over null, `min Z = +207.85 sigma`) closure on `4` elliptic-subgroup curves (`12..15b`) and `9,600 / 9,600` (`100.0%`, `18.0x..42.0x` over null, `min Z = +201.99 sigma`) closure on `4` genus-$0$ Pell conics (`12..15b`) `[pcc:unverified]`.
2. **Panel 2 (Cold Prime-Order Splitting & Rank Equivalence, `16` curves `10..16b`):**
   - For $r = 1$ across `96,000` trials ($d \in \{3, 4, 5, 6, 8, 12\}$), smoothness stays flat at `0.9149x..1.0017x` of $|B|/N$ (zero enrichment), while mean $\mathbb{F}_p$ `ops30` per $L(d \cdot O)$ solve inflates strictly monotonically from `156.94` ($d = 3$) to `1,700.76` ($d = 12$, `10.84x` penalty) and relation weight grows from `3` to `12` (`4.0x`) `[pcc:unverified]`.
   - For $r \in \{2, 3, 4\}$ across all `30` cells (`574,565` primitive trials covering `random_pencil`, `osculating_jet`, and `special_coeff_zero` $a_1 = 0$), every single cell matches exact finite-field null $p_{\text{exact}} \approx (|B|/N)^r / r!$ with `max |Z| = 2.403` and zero enrichment `[pcc:unverified]`. Imposing vanishing top-pole coefficient on `(d=6, r=2)` drops degree `6 -> <= 5` on `6,400 / 6,400` (`100.0%`) trials and reproduces exact $r = 1$ null (`ratio = 1.0608`, `Z = +1.621`) `[pcc:unverified]`.
   - On `8 / 8` rank-audit curves (`10..12b`), `4,899 / 4,899` (`100.0%`) relations decompose telescopically into $d - 2$ chord-and-tangent $d = 3$ triples and yield `total_extra_rank = 0` over full-rank $R_3$ (`rank([R_3; R_d]) == rank(R_3) == fb_m - 1` for all $d \in \{4, 6, 8\}$) `[pcc:unverified]`.
3. **Panel 3 (Live Verified End-to-End ECDLP, `24` curves `10..15b`, `168 / 168` verified `[k_rec]G == Q`) `[pcc:unverified]`:**
   - Strict monotone ordering `rr_d3_r1 < rr_d4_r1 < rr_d6_r1 < rr_d8_r1` holds at `6 / 6` rungs in **both** `ops30` and wall time `[pcc:unverified]`.
   - `rr_d6_r2` loses catastrophically to `rr_d3_r1` (`12.73x` worse in `ops30`, OLS slope `1.3560 [1.3090, 1.4030]` matching theoretical $\Omega(N^{4/3})$) and loses by `3,908.74x` (`65.87M` vs `16.85k` `ops30`, `207.96 ms` vs `0.062 ms`) to cold $W = 16$ Pollard rho at `15b` `[pcc:unverified]`.
   - Every Riemann–Roch solver scales strictly above $\Omega(N^{2/3})$ (`r = 1` direct OLS slopes `0.9420..0.9770`, `rr_d3_r1` `307.03x` worse than Pollard rho at `15b`, `rr_d8_r1` `876.74x` worse) while $W = 16$ Pollard rho stays A/A neutral (`1.018x` at `15b`) `[pcc:unverified]`.

---

## Panel 1: Exact $L(d \cdot O)$ Conservation & Structured-Splitting Positive Controls

Across `6` prime-order curves (`12..16b`), all `6` canonical basis sizes match $\dim L(d \cdot O) = d$ exactly (`3, 4, 5, 6, 8, 12`), with `100.0%` exact zero-remainder division, $f(Q_j) = 0$, and Abel–Jacobi sum conservation across distinct-point and osculating-jet divisors `[pcc:unverified]`:

| Degree $d$ | Basis $\dim L(d \cdot O)$ | Distinct Checked / AJ OK | Osculating ($\operatorname{ord}_P \ge 2..4$) Checked / AJ OK | Exact Rate `[pcc:unverified]` |
|---:|---:|---:|---:|---:|
| `3` | `3` | `881 / 881` | `600 / 600` | `100.0%` |
| `4` | `4` | `672 / 672` | `600 / 600` | `100.0%` |
| `5` | `5` | `520 / 520` | `600 / 600` | `100.0%` |
| `6` | `6` | `529 / 529` | `600 / 600` | `100.0%` |
| `8` | `8` | `513 / 513` | `600 / 600` | `100.0%` |
| `12` | `12` | `505 / 505` | `600 / 600` | `100.0%` |
| **Total** | — | **`3,620 / 3,620`** | **`3,600 / 3,600`** | **`7,220 / 7,220` (`100.0%`)** |

### Planted Subgroup Positive Controls (Elliptic $E_{\text{sub}}$ & Genus-$0$ Pell Conic)

When the factor base $B$ equals a planted odd-order subgroup $H \setminus \{O\}$ of cofactor $h \in [18, 53]$, imposing $d - 1$ vanishing conditions in $H$ forces $Q_d \in H$ with `100.0%` rate across all $d \in \{3, 4, 5, 6, 8, 12\}$ `[pcc:unverified]`:

| Control Family | Curves (`12..15b`) | Cofactor Range $h$ | In-Subgroup Hits / Trials | Observed Rate | Min Enrichment vs $|B|/N$ | Min Binomial $Z$ `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|
| Planted Elliptic Subgroup $E_{\text{sub}}(\mathbb{F}_p)$ | `4` | `19..53` | `9,600 / 9,600` | `1.000000` | `19.00x` | `+207.85 sigma` |
| Genus-$0$ Pell Conic $u^2 - D v^2 = 1$ | `4` | `18..42` | `9,600 / 9,600` | `1.000000` | `18.00x` | `+201.99 sigma` |

---

## Panel 2: High-Degree $d$ & Residual-Degree $r$ Audit on `16` Cold Prime-Order $E(\mathbb{F}_p)$ Curves (`10..16b`)

### 2A. Residual-Degree $r = 1$ Sweep ($d \in \{3, 4, 5, 6, 8, 12\}$, $|B|/N \approx 0.10$)

Raising $d$ produces zero smoothness gain while inflating both per-solve linear-algebra cost ($O(d^3)$) and relation density ($d$) `[pcc:unverified]`:

| Degree $d$ | Trials | Smooth Hits | Observed Rate | Null $|B|/N$ | Ratio | Binomial $Z$ | Mean $\mathbb{F}_p$ `ops30` / Solve | Relation Weight `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `3` | `16,000` | `1,464` | `0.091500` | `0.100016` | `0.9149` | `-3.59` | `156.94` | `3` |
| `4` | `16,000` | `1,603` | `0.100187` | `0.100016` | `1.0017` | `+0.07` | `250.81` | `4` |
| `5` | `16,000` | `1,571` | `0.098187` | `0.100016` | `0.9817` | `-0.77` | `363.78` | `5` |
| `6` | `16,000` | `1,563` | `0.097687` | `0.100016` | `0.9767` | `-0.98` | `460.69` | `6` |
| `8` | `16,000` | `1,560` | `0.097500` | `0.100016` | `0.9748` | `-1.06` | `756.22` | `8` |
| `12` | `16,000` | `1,593` | `0.099562` | `0.100016` | `0.9955` | `-0.19` | `1,700.76` | `12` |

*(Note: the slight negative fluctuation `0.9149` at `d = 3` reflects finite-subset triangle overdispersion when sampling `1,000` pairs with replacement from fixed `10b` low-$x$ bases of size `~60`, where each triangle covers `3` unordered pairs; crucially, no degree shows any positive enrichment `[pcc:unverified]`.)*

### 2B. Multi-Residual $r \in \{2, 3, 4\}$ Linear-Pencil & Special-Splitting Sweep

Across all `30` valid `(d, r, mode)` cells ($d \in \{4, 6, 8, 12\}$, $r \in \{2, 3, 4\}$, $d - r \ge 2$; `random_pencil`, `osculating_jet`, and `special_coeff_zero` imposing $a_1 = 0$ on primitive functions $\gcd(A, B) = 1$), **every cell matches exact finite-field null $p_{\text{exact}} = \binom{|B|+r-1}{r} / \bigl(N \cdot (p^r-1)/(p-1)\bigr) \approx (|B|/N)^r / r!$** with `max |Z| = 2.403` and `0 / 30` enriched cells `[pcc:unverified]`:

| Residual $r$ | Calibrated $|B|/N$ | Null $p_{\text{exact}}$ | Mode | Cells | Pooled Observed Rate | Ratio Range vs Null | Max $|Z|$ `[pcc:unverified]` |
|---:|---:|---:|---|---:|---:|---:|---:|
| `2` | `0.25` | `0.03140` | `random_pencil` | `4` | `0.02953` | `0.903..0.964` | `2.40` |
| `2` | `0.25` | `0.03140` | `osculating_jet` | `4` | `0.03102` | `0.961..1.019` | `0.89` |
| `2` | `0.25` | `0.03140` | `special_coeff_zero` | `4` | `0.03082` | `0.946..1.013` | `1.22` |
| `3` | `0.45` | `0.01532` | `random_pencil` | `3` | `0.01560` | `0.945..1.074` | `1.48` |
| `3` | `0.45` | `0.01532` | `osculating_jet` | `3` | `0.01421` | `0.882..1.003` | `1.86` |
| `3` | `0.45` | `0.01532` | `special_coeff_zero` | `3` | `0.01571` | `0.957..1.125` | `1.97` |
| `4` | `0.60` | `0.00547` | `random_pencil` | `3` | `0.00532` | `0.830..1.075` | `2.25` |
| `4` | `0.60` | `0.00547` | `osculating_jet` | `3` | `0.00526` | `0.904..1.041` | `0.90` |
| `4` | `0.60` | `0.00547` | `special_coeff_zero` | `3` | `0.00545` | `0.848..1.190` | `1.78` |

- **Top-Pole Vanishing Control (`d = 6, r = 2` with $x^3$ coefficient $= 0$):** Drops norm degree $6 \to \le 5$ on `6,400 / 6,400` (`100.0%`) trials, collapsing residual degree $2 \to 1$ with `679 / 6,400` hits (`ratio = 1.0608` vs $r = 1$ null $|B|/N$, `Z = +1.621`) — merely recovering the $(5, 1)$ problem with zero enrichment `[pcc:unverified]`.
- **Algebraic Degeneracy Diagnostic (`a_0 = 0` vertical-line trap):** During pre-commit development we observed that zeroing the constant term $a_0 = 0$ on a low-$x$ factor base containing $(0, y_0)$ forces $f(0, y_0) = b_0 y_0 = 0 \implies b_0 = 0 \implies x \mid f(x, y)$, factoring out the trivial vertical line $(0, y_0) + (0, -y_0) = O$ (`gcd(A, B) != 1`) and dropping `(d, 2)` to a degenerate `(d - 2, 1)` relation. Filtering non-primitive functions (`gcd(A, B) = 1`) and imposing $a_1 = 0$ cleanly eliminates this trivial cancellation and restores exact null `max |Z| = 1.97` `[pcc:unverified]`.

### 2C. Telescopic Decomposition & Exact $\bmod N$ Relation-Rank Audit

On `8 / 8` curves (`4` at `10b`, `4` at `12b`, factor-base sizes `50..120`), `4,899 / 4,899` (`100.0%`) smooth $L(d \cdot O)$ relations decompose telescopically into $d - 2$ chord-and-tangent $d = 3$ relations, and `rank([R_3; R_d]) == rank(R_3) == fb_m - 1` identically across all $d \in \{4, 6, 8\}$ (`total_extra_rank = 0`) `[pcc:unverified]`.

---

## Panel 3: Live End-to-End ECDLP Solvers vs Cold $W = 16$ Pollard Rho (`10..15b`)

Across `24` cold prime-order curves (`4` per rung, `10..15b`), all `168 / 168` (`100.0%`) live solves verify `[k_rec]G == Q` via exact sparse symmetric Wiedemann $\bmod N$ (or $W = 16$ Montgomery-batched cycle-free Pollard rho) `[pcc:unverified]`:

| Rung | Cold Rho `W=16` (`ops30`) | Rho A/A Ratio | `rr_d3_r1` (`ops30`, vs Rho) | `rr_d4_r1` (`ops30`, vs Rho) | `rr_d6_r1` (`ops30`, vs Rho) | `rr_d8_r1` (`ops30`, vs Rho) | `rr_d6_r2` (`ops30`, vs Rho) `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `10b` | `5,200` | `1.20x` | `172,487` (`33.2x`) | `240,439` (`46.2x`) | `379,198` (`72.9x`) | `544,283` (`104.7x`) | `563,414` (`108.3x`) |
| `11b` | `11,746` | `0.84x` | `350,387` (`29.8x`) | `460,179` (`39.2x`) | `712,061` (`60.6x`) | `1,129,003` (`96.1x`) | `1,761,197` (`149.9x`) |
| `12b` | `11,665` | `0.93x` | `656,608` (`56.3x`) | `889,963` (`76.3x`) | `1,496,997` (`128.3x`) | `2,222,852` (`190.6x`) | `3,637,850` (`311.9x`) |
| `13b` | `15,714` | `0.91x` | `1,329,690` (`84.6x`) | `1,567,054` (`99.7x`) | `2,615,929` (`166.5x`) | `3,851,554` (`245.1x`) | `8,403,043` (`534.7x`) |
| `14b` | `14,648` | `1.00x` | `2,020,117` (`137.9x`) | `2,633,708` (`179.8x`) | `4,300,714` (`293.6x`) | `6,333,325` (`432.4x`) | `19,712,270` (`1,345.8x`) |
| `15b` | `16,853` | `1.02x` | `5,174,171` (`307.0x`) | `6,067,226` (`360.0x`) | `10,146,612` (`602.1x`) | `14,775,295` (`876.7x`) | `65,871,964` (`3,908.7x`) |

### OLS Log-Log Scaling Slopes (`10..15b`)

| Solver Arm | OLS Slope $\alpha$ | 95% CI | $R^2$ | `15b` Mean Wall Time | `30b` Extrap `ops30` `[pcc:unverified]` |
|---|---:|---|---:|---:|---:|
| `pollard_rho_w16` | `0.3201` | `[0.1528, 0.4874]` | `0.4161` | `0.062 ms` | `5.95e+05` |
| `pollard_rho_w16_aa` | `0.2807` | `[0.1671, 0.3943]` | `0.5430` | `0.056 ms` | `3.64e+05` |
| `rr_d3_r1` | `0.9770` | `[0.9252, 1.0287]` | `0.9858` | `27.17 ms` | `1.63e+11` |
| `rr_d4_r1` | `0.9420` | `[0.9229, 0.9610]` | `0.9979` | `34.26 ms` | `1.37e+11` |
| `rr_d6_r1` | `0.9573` | `[0.9374, 0.9771]` | `0.9978` | `57.27 ms` | `2.71e+11` |
| `rr_d8_r1` | `0.9519` | `[0.9369, 0.9669]` | `0.9987` | `81.06 ms` | `3.75e+11` |
| `rr_d6_r2` | `1.3560` | `[1.3090, 1.4030]` | `0.9939` | `207.96 ms` | `1.16e+14` |

Every single rung satisfies strict monotone degradation `rr_d3_r1 < rr_d4_r1 < rr_d6_r1 < rr_d8_r1` in both `ops30` and wall time, `rr_d6_r2` matches its exact theoretical $\Omega(N^{4/3})$ floor (`1.3560` vs `1.3333`), and direct $r = 1$ collection scales as $\Theta(N)$ (`0.94..0.98`) strictly above even the idealized oracle-assisted $\Omega(N^{2/3})$ AM-GM floor and exponentially worse than $O(N^{1/2})$ Pollard rho `[pcc:unverified]`.

---

## Formal Lean 4 Certification (`lean/RiemannRochHighdegDivisorSplit.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`) compiles cleanly in `1.65 s` with **`111` constructive proved theorems**, **`0 sorry`**, and standard axioms `[propext, Quot.sound]` only `[pcc:unverified]`:
- **Dimension & Norm Degree:** `rrDim_eq_self` ($\dim L(d \cdot O) = d$ for all $d \ge 2$), `weierstrass_gap_one`, `poleOrder_surjective_ge2`, `poleOrder_injective_canonical`, `norm_deg_even_exact`, `norm_deg_odd_exact`, `kernel_dim_ge_r`, `projSize_mul_pred` `[pcc:unverified]`.
- **Abel–Jacobi & Lattice Equivalence:** `AbGrp.r1_residual_unique`, `AbGrp.telescope_length` (`d - 2` triples), `AbGrp.telescope_all_valid`, `AbGrp.sumTriples_telescope`, `AbGrp.highdeg_in_d3_relation_lattice` (any discrete-log vector annihilating all $d = 3$ relations annihilates every $d \ge 3$ relation), and `AbGrp.planted_subgroup_forced_closure` (100% subgroup positive control) `[pcc:unverified]`.
- **Smoothness Degradation & Exact Cost Floors:** `residual_smoothness_degrades`, `residual_smoothness_strict_r_ge_2`, `residual_step_strict`, `am_gm_cube_exact`, `am_gm_two_thirds_floor` (`4(d B^3 + N)^3 >= 27 d B^3 N^2`), `am_gm_r2_four_thirds_floor` (`(d B^3 + 2 N^2)^3 >= 27 d B^3 N^4`), `direct_rr_cost_ge_linear`, `direct_rr_cost_ge_two_thirds`, `r2_worse_than_r1_worse_than_rho`, `la_cost_strict_mono_d`, `elim_cost_strict_mono_d`, `total_r1_cost_minimized_at_d3`, and `master_riemann_roch_obstruction` `[pcc:unverified]`.

---

## Provenance & Reproducibility

- **Preregistration Commit (Commit 1):** `9da77cc4aae3ccf26db329366bb1781d090b0ad9` (`expspec validate EXP-PRRH-001.yaml` OK)
- **Implementation + Lean 4 Commit (Commit 2):** `d0e35dfb063914348e53ee01ac0c4068a9b50280` (`cargo clippy --all-targets -- -D warnings` 0 warnings, `cargo test --release` 5/5 in `0.04 s`, `lake build` in `1.65 s`)
- **Clean-Tree Benchrec:** `benchmarks/records/20261226T0508Z-prime-rr-highdeg-divisor-split.json` (`commit_dirty: false`, `wall_s: 7.063`) `[pcc:unverified]`
- **Otto Audit:** `otto_lab/ledger.jsonl` (`otto audit --reverify` exit `0`, `status: accept`, `score: 1000`; `otto lint-prose REPORT.md` exit `0`) `[pcc:unverified]`
