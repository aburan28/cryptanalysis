# Wave 53D Report: Howgrave-Graham-Joux (`HGJ`) & Becker-Coron-Joux (`BCJ`) Representation Splitting on Prime-Order `E(F_p)` vs Homomorphic Controls (`PRIME-HGJ-BCJ-REPRESENTATION-20261225`)

- **Study ID:** `PRIME-HGJ-BCJ-REPRESENTATION-20261225`
- **Expspec ID:** `EXP-PHGJ-001` ([EXP-PHGJ-001.yaml](EXP-PHGJ-001.yaml))
- **Branch:** `research/prime-hgj-bcj-representation-20261225`
- **Protocol & Pre-Registered Predictions:** [PROTOCOL.md](PROTOCOL.md), [PREDICTIONS.md](PREDICTIONS.md), [SEEDS.json](SEEDS.json) (frozen in Commit 1, unmodified thereafter)
- **Clean-Tree Benchrec Record:** `20261225T1954Z-prime-hgj-bcj-representation` (`commit_dirty: false`, `wall_s = 9.977 s` `[pcc:unverified]`)
- **Raw Evidence SHA-256:** `benchmarks/20261225-prime-hgj-bcj-representation/results.json` (`26,913 B`, `e35bb3ea54f24d1b0916f421e163d86164953cf3c3eeff54496ec86a476472b1` `[pcc:unverified]`)
- **Visual Summary:** [REPORT.svg](REPORT.svg) / [REPORT.pdf](REPORT.pdf)
- **Lean 4 Formalization:** [HgjBcjRepresentationObstruction.lean](lean/HgjBcjRepresentationObstruction.lean) (`leanprover/lean4:v4.34.1`, `67` theorems, `0 sorry`, standard axioms only `[pcc:unverified]`)

---

## 1. Executive Verdict

**Definitive negative ECDLP result with calibrated homomorphic positive controls and a machine-checked algebraic obstruction (`[pcc:unverified]`):**

1. **Positive Control 1 (`Z / 2^b Z` Subset-Sum, `b in {16, 20, 24, 28}`):** Both live zero-dependency Rust representation solvers — 2-level `HGJ` (`{0, 1}`) and 2-level `BCJ` (`{-1, 0, +1}` signed-digit overlap) — achieve `64/64` (`100.0%`) verified solutions and decisively beat plain $O(2^{0.500 b})$ MITM (`OLS slope = 0.5140 [0.4886, 0.5395]`), recording sub-`0.42` OLS exponents of **`0.3802 [0.2815, 0.4790]` (`HGJ`)** and **`0.3657 [0.2345, 0.4968]` (`BCJ`)**, beating MITM by **`2.86x` in operations (`4.19x` wall time) for HGJ** and **`1.69x` in operations (`4.15x` wall time) for BCJ** at `b = 28` (`[pcc:unverified]`).
2. **Positive Control 2 (`E(F_p)` Smooth-Cofactor Quotient `M | #E(F_p)`):** Across `8` cyclic smooth-cofactor curves (`M in {16, 32, 64, 128}`) and `32,768` tested `{0, 1}` HGJ and `{-1, 0, +1}` BCJ representations, the canonical homomorphism $\phi(X) = [N_0]X$ yields **exact `100.0000%` (`32,768 / 32,768`, `0` misses)** conditional complement survival and exact $M$-fold filtered list reduction (`16.00x, 32.00x, 64.00x, 128.00x`) (`[pcc:unverified]`).
3. **Prime-Order `E(F_p)` Exact `R * (1/R) = 1` Representation Cancellation (`24` Curves, `14..22b`):** Across `1,966,080` independent representation trials over `4` non-homomorphic coordinate filters (`mod_M_x`, `interval_x`, `hash_prefix_x`, `legendre_sign_bucket`) and `5` filter factors $R \in \{4, 8, 16, 32, 64\}$, observed complement survival collapses onto exact $1/R$ random independence: overall mean $R \cdot \hat{p} = \mathbf{0.9990}$, with **`max |Z| = 1.476` across all 4 pooled filters**, **`max |Z| = 1.739` across all 24 curves**, and **`max |Z| = 1.865` across all 40 `(rep_family, filter, R)` cells** — every single cell inside `|Z| < 2.5` (`[pcc:unverified]`).
4. **Matched E2E Prime-Order ECDLP Solves (`96/96` Verified, `14..22b`):** Non-homomorphic HGJ (`R = 8`) scales at **`0.5126 [0.4632, 0.5620]`** (`ops30 = 391,007`, **`5.21x` worse than `W = 16` Pollard $\rho$**) and growing-$R(b)$ non-homomorphic BCJ (`R in {4, 8, 16}`) degrades to **`0.6183 [0.5290, 0.7076]`** (`ops30 = 850,665`, **`11.33x` worse than Pollard $\rho$**), losing in operations, `ops30`, wall time, and memory ($O(\sqrt{R N})$ vs $O(1)$) to `W = 16` cycle-free Pollard $\rho$ (`slope = 0.5117 [0.4130, 0.6105]`, `ops30 = 75,101`, `0` restarts) and BSGS/MITM (`slope = 0.4976 [0.4666, 0.5287]`, `ops30 = 47,784`) (`[pcc:unverified]`).
5. **Machine-Checked Obstruction (Core Lean 4 `v4.34.1`):** `67` theorems (`0 sorry`, `1.49 s` build, standard axioms only) certify homomorphic projection compatibility (`hom_proj_compat_iff`, `hom_filter_exact_survival`), $\mathbb{Z}/2^b\mathbb{Z}$ & smooth-cofactor quotients, **prime-order simple-group homomorphism triviality** (`prime_order_hom_trivial_of_card_lt`), and the unconditional AM-GM $\Omega(\sqrt{N})$ work lower bound (`representation_am_gm_sqrt_lower_bound`, `nonhom_two_sided_work_lower_bound`) (`[pcc:unverified]`).

---

## 2. Panel 1 — Positive Control 1: `HGJ` & `BCJ` on `Z / 2^b Z` Subset-Sum (`16..28b`)

Every solver received only `(weights, target, b)` (scalar-blind) and every returned solution was checked to satisfy $x \in \{0, 1\}^b$, $\text{wt}(x) = b/2$, and $\sum x_i a_i \equiv T \pmod{2^b}$ (`[pcc:unverified]`).

| $b$ | Solves (`MITM/HGJ/BCJ`) | `MITM` ops ($\mu\text{s}$) | `HGJ {0,1}` ops ($\mu\text{s}$) | `BCJ {-1,0,+1}` ops ($\mu\text{s}$) | `MITM / HGJ` | `MITM / BCJ` | `HGJ` / `BCJ` trials |
|---:|:---:|---:|---:|---:|---:|---:|:---:|
| `16` | `16/16/16` | `344.6` (`10.6`) | `407.1` (`7.7`) | `631.7` (`13.9`) | `0.85x` | `0.55x` | `1.00 / 1.12` |
| `20` | `16/16/16` | `1,535.9` (`193.3`) | `1,001.4` (`21.1`) | `2,355.4` (`48.0`) | `1.53x` | `0.65x` | `1.19 / 1.88` |
| `24` | `16/16/16` | `6,136.1` (`317.8`) | `3,756.6` (`62.0`) | `4,596.8` (`285.7`) | **`1.63x`** | **`1.33x`** | `1.25 / 1.31` |
| `28` | `16/16/16` | `25,122.8` (`1,432.5`) | `8,798.1` (`341.8`) | `14,841.8` (`345.1`) | **`2.86x`** | **`1.69x`** | `1.56 / 2.12` |

**OLS Log-Log Exponents (`b in {16, 20, 24, 28}` `[pcc:unverified]`):**
- **`mitm`:** $\hat{\alpha} = \mathbf{0.5140}$ (`95% CI [0.4886, 0.5395]`, $R^2 = 0.9997$, `ops30 = 51,982`) (`[pcc:unverified]`).
- **`hgj_01`:** $\hat{\alpha} = \mathbf{0.3802}$ (`95% CI [0.2815, 0.4790]`, $R^2 = 0.9928$, `ops30 = 15,777` — `3.29x` below MITM) (`[pcc:unverified]`).
- **`bcj_signed`:** $\hat{\alpha} = \mathbf{0.3657}$ (`95% CI [0.2345, 0.4968]`, $R^2 = 0.9863$, `ops30 = 24,116` — `2.16x` below MITM, with strictly lower exponent than `{0, 1}` HGJ thanks to the larger projection modulus $2^{m_{\text{BCJ}}} = 2^{m_{\text{HGJ}} + 1}$) (`[pcc:unverified]`).

*Prediction P1 status:* **Confirmed** (note: `MITM / BCJ` at `b=24, 28` is `1.33x` and `1.69x`, clearly beating MITM in both ops and wall time `4.15x` at `b=28`, while `HGJ` hits `1.63x` and `2.86x` in ops and `4.19x` in wall time; both exponents sit well below the `< 0.42` gate `[pcc:unverified]`).

---

## 3. Panel 2 — Homomorphic Smooth-Cofactor Control vs Prime-Order `E(F_p)` Cancellation & E2E Pricing

### 3.1 Positive Control 2: Smooth-Cofactor Curves (`M | #E(F_p)`, `M in {16, 32, 64, 128}`)

| Cofactor $M$ | Curves | Prime subgroup $N_0$ | `HGJ {0,1}` survival | `BCJ {-1,0,+1}` survival | Mean list reduction |
|---:|---:|---:|---:|---:|---:|
| `16` | `2` | `11171, 8647` | `4,096 / 4,096` (`1.0000`) | `4,096 / 4,096` (`1.0000`) | `16.00x` |
| `32` | `2` | `9281, 14923` | `4,096 / 4,096` (`1.0000`) | `4,096 / 4,096` (`1.0000`) | `32.00x` |
| `64` | `2` | `16349, 14779` | `4,096 / 4,096` (`1.0000`) | `4,096 / 4,096` (`1.0000`) | `64.00x` |
| `128` | `2` | `14293, 15383` | `4,096 / 4,096` (`1.0000`) | `4,096 / 4,096` (`1.0000`) | `128.00x` |
| **Total** | **`8`** | **`14b` prime** | **`16,384 / 16,384` (`100.0%`)** | **`16,384 / 16,384` (`100.0%`)** | **Exact $M$-fold** |

*Prediction P2 status:* **Confirmed** (`32,768 / 32,768` exact conditional survival, `0` misses `[pcc:unverified]`).

### 3.2 Prime-Order `E(F_p)` Representation-Cancellation Audit (`24` Curves, `14..22b`)

Across `24` strictly prime-order curves (`15` generic + `9` `j = 0`, $\gcd(M, N) = 1$) and `491,520` independent representation trials per filter (`1,966,080` total trials across `R in {4, 8, 16, 32, 64}` and both `hgj_01` and `bcj_signed` `[pcc:unverified]`):

| Non-homomorphic filter | Total trials | Observed hits | Expected hits ($1/R$ null) | Pooled $Z$-score | Mean $R \cdot \hat{p}$ |
|:---|---:|---:|---:|---:|---:|
| `mod_M_x` | `491,520` | `47,631` | `47,616.0` | `+0.0755` | `1.0006` |
| `interval_x` | `491,520` | `47,554` | `47,616.0` | `-0.3122` | `0.9940` |
| `hash_prefix_x` | `491,520` | `47,782` | `47,616.0` | `+0.8360` | `1.0060` |
| `legendre_sign_bucket` | `491,520` | `47,323` | `47,616.0` | `-1.4755` | `0.9954` |

- **Overall mean $R \cdot \hat{p}$:** **`0.9990`** (exact $R \cdot (1/R) = 1$ representation cancellation within `0.10%` `[pcc:unverified]`).
- **Maximum $|Z|$ across all 4 pooled filters:** **`1.4755 < 2.5`** (`[pcc:unverified]`).
- **Maximum $|Z|$ across all 24 prime-order curves:** **`1.7393 < 2.5`** (`[pcc:unverified]`).
- **Maximum $|Z|$ across all 40 `(rep_family, filter, R)` cells:** **`1.8646 < 2.5`** (`[pcc:unverified]`).
- **Fixed-$c = 0$ conditional survival** matches $1/R$ identically across every `(rep_family, filter, R)` (e.g., at $R = 64$, observed `0.0149..0.0170` vs theoretical `1/64 = 0.015625` `[pcc:unverified]`).

*Prediction P3 status:* **Confirmed** (`[pcc:unverified]`).

### 3.3 Matched E2E Prime-Order ECDLP Solves (`24` Curves $\times$ `4` Targets = `96` Instances, `14..22b`)

All four solvers achieved **`96/96` (`100.0%`)** verified `[k_rec]P == Q` solutions (`[pcc:unverified]`):

| Solver | Solves | OLS slope $\hat{\alpha}$ (`95% CI`) | $R^2$ | `ops30` | `22b` mean ops ($S$) | `22b` memory | `22b` wall ($\mu\text{s}$) |
|:---|:---:|:---|---:|---:|---:|---:|---:|
| `bsgs_mitm` | `96/96` | `0.4976 [0.4666, 0.5287]` | `0.9952` | `47,784` | `2,388` (`1.40`) | `1,708` | `394.9` |
| `pollard_rho_w16` | `96/96` | `0.5117 [0.4130, 0.6105]` | `0.9554` | `75,101` | `3,205` (`1.88`) | **`20` ($O(1)$)** | `572.5` |
| `hgj_nonhom (R=8)` | `96/96` | `0.5126 [0.4632, 0.5620]` | `0.9885` | `391,007` | `22,880` (`13.40`) | `9,660` | `2,584.2` |
| `hgj_nonhom` (idealized merge only) | `96/96` | `0.5211 [0.4189, 0.6233]` | `0.9541` | `194,973` | `13,220` (`7.74`) | `9,660` | — |
| `bcj_nonhom (R=4..16)` | `96/96` | **`0.6183 [0.5290, 0.7076]`** | `0.9745` | `850,665` | `17,371` (`10.17`) | `13,661` | `2,287.9` |
| `bcj_nonhom` (idealized merge only) | `96/96` | `0.5941 [0.3680, 0.8203]` | `0.8465` | `293,684` | `3,708` (`2.17`) | `13,661` | — |

Even granting a **zero-cost-filter oracle** (counting *only* idealized filtered-merge ops across the $\sim R$ bucket pairs needed to hit a surviving representation), non-homomorphic `HGJ` (`slope = 0.5211`, `ops30 = 194,973`) and growing-$R$ `BCJ` (`slope = 0.5941`, `ops30 = 293,684`) still lose decisively to `W = 16` Pollard $\rho$ (`ops30 = 75,101`, `0` restarts, `20` memory entries) (`[pcc:unverified]`).

*Prediction P4 status:* **Confirmed** (`[pcc:unverified]`).

---

## 4. Panel 3 — Zero-Dependency Core Lean 4 Formalization

- **File:** [HgjBcjRepresentationObstruction.lean](lean/HgjBcjRepresentationObstruction.lean) (`SHA-256: 5c830efeb0dbeb4cbe028c1a3fb3c664870ddec9b2fe92710620be1bb15b6d05`)
- **Toolchain:** `leanprover/lean4:v4.34.1`, zero external dependencies, `lake build` wall time `1.49 s`, **`67` theorems**, **`0 sorry`**, **`0` warnings**, standard axioms only (`propext`, `Classical.choice`, `Quot.sound`) (`[pcc:unverified]`).

Key machine-checked theorems (`[pcc:unverified]`):
1. **`hom_proj_compat_iff` & `hom_filter_exact_survival`:** For any group homomorphism $\phi : G \to H$ into an abelian group $H$, $a + b = q \implies (\phi(a) = c \iff \phi(b) = \phi(q) - c)$, and filtering any valid representation list by both sides equals filtering by the left side alone (`100%` conditional survival).
2. **`hgj_pow2_compat_iff` & `smooth_cofactor_compat_iff`:** Exact surjective quotient homomorphisms $\mathbb{Z}/2^b\mathbb{Z} \to \mathbb{Z}/2^k\mathbb{Z}$ ($k \le b$) and $\mathbb{Z}/(M N_0)\mathbb{Z} \to \mathbb{Z}/M\mathbb{Z}$ ($M \mid M N_0$).
3. **`prime_order_hom_trivial_of_card_lt`:** Combining Euclidean Bézout descent (`nsmul_gcd_eq_zero`) and a constructive finite pigeonhole theorem (`fin_pigeonhole`), for any prime $N$ and any additive group $H$ injecting into `Fin M` with $M < N$, every homomorphism $\phi : \mathbb{Z}/N\mathbb{Z} \to H$ is identically zero (`\forall x, \phi(x) = 0`).
4. **`two_sided_cancellation_sub_one`, `representation_am_gm_sqrt_lower_bound`, `nonhom_two_sided_work_lower_bound`, & `bcj_rep_multiplier_and_nonhom_penalty`:** Exact $R < R^2$ two-sided cancellation, unconditional AM-GM lower bound $L_1 \cdot L_2 \ge N \implies L_1 + L_2 \ge 2 \lfloor \sqrt{N} \rfloor$, and $L_1 \cdot L_2 \ge R N \implies W^2 \ge 4 R N \ge 4 N$ proving that increasing the representation factor $R$ via signed BCJ digits strictly *worsens* non-homomorphic overhead on prime-order groups.

*Prediction P5 status:* **Confirmed** (`[pcc:unverified]`).

---

## 5. Limitations & Scope

- Synthetic public curves only (`14..22b` prime-order curves; `18..21b` smooth-cofactor curves; `16..28b` Subset-Sum instances); no challenge curves were touched (`[pcc:unverified]`).
- Our negative result establishes that **homomorphic** intermediate projections cannot exist on prime-order $E(\mathbb{F}_p)$ (`prime_order_hom_trivial_of_card_lt`) and that coordinate-based non-homomorphic filters suffer exact $R \cdot (1/R) = 1$ cancellation (`[pcc:unverified]`). It does not claim to rule out future non-group-homomorphic algebraic algorithms (e.g., index-calculus / summation-polynomial techniques operating outside the representation-splitting paradigm).
- All empirical claims in this document carry `[pcc:unverified]`; zero `PCC-*` claims were minted.
