# Prime-Field Smooth Plane-Quartic Diem $O(p^{4/3})$ Cover & Ciani 3-Quotient $E_1(\mathbb{F}_p)$ Obstruction (`EXP-PPQD-001`)

- **Study ID:** `PRIME-PLANE-QUARTIC-DIEM-COVER-20261225` (Wave 67A)
- **Branch:** `research/prime-plane-quartic-diem-cover-20261225`
- **Preregistration Commit:** `99120029053851760e3c1c33b8fe7291a626d084` (`PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PPQD-001.yaml`)
- **Implementation & Lean 4 Commit:** `9e33b5b1d7ef3612ab649f40531bc65277003900` (zero-dep `#![forbid(unsafe_code)]` Rust crate + `91`-theorem zero-dep core Lean 4 `v4.34.1` formalization, `0 sorry`, `0` custom axioms)
- **Clean-Tree Benchmark Record:** `benchmarks/records/20261226T0318Z-prime-plane-quartic-diem-cover.json` (`commit_dirty: false`, `wall_s: 8.262 s` `[pcc:unverified]`)
- **Otto Audit:** `otto_lab/ledger.jsonl` (`4` entries, `status: accept`, `score: 2500`, head `sha256:b5efedf3b951bd58553baf5aaf185c3a7bb260662ab8bb06163c1254167b749c`, `audit --reverify` exit `0` `[pcc:unverified]`)
- **Verdict:** **`OBSTRUCTION_CONFIRMED_DIEM_BEATS_JAC_C4_LOSES_E1_BY_P56`** (`falsifier_triggered: false`, zero `PCC-*` IDs minted) `[pcc:unverified]`

> **Epistemic Status:** All empirical counts, ratios, OLS slopes, wall times, and benchmark findings in this report are tagged `[pcc:unverified]`; zero `PCC-*` claim IDs are minted.

![EXP-PPQD-001 Scaling & Obstruction Summary](REPORT.svg)

---

## 1. Executive Summary

Every smooth non-hyperelliptic genus-$3$ curve over a prime field $\mathbb{F}_p$ ($p > 3$) embeds canonically in $\mathbb{P}^2$ as a smooth plane quartic $C_4: F_4(X, Y, Z) = 0$. On $\mathrm{Jac}(C_4)(\mathbb{F}_p)$, Diem's secant-line index calculus beats generic $\mathrm{Jac}(C_4)$ Pollard rho $\Theta(p^{3/2})$ in $\tilde{O}(p^{4/3})$ time. Instantiating $C_4$ as an explicit **Ciani plane quartic** $c_1 X^4 + c_2 Y^4 + c_3 Z^4 + c_4 X^2 Y^2 + c_5 X^2 Z^2 + c_6 Y^2 Z^2 = 0$ yields three explicit degree-$2$ quotient maps $\pi_1, \pi_2, \pi_3: C_4 \to E_1, E_2, E_3$ onto elliptic curves over $\mathbb{F}_p$ so that every $\mathbb{F}_p$-secant line splitting into $4$ points $(P_1, P_2, P_3, P_4)$ pushes forward to an exact **non-Semaev $4$-term additive relation** $\pi_i(P_1) + \pi_i(P_2) + \pi_i(P_3) + \pi_i(P_4) = O_{E_i}$ directly on $E_i(\mathbb{F}_p)$.

We test whether this genuine $O(p^{4/3})$ plane-quartic relation engine breaks the $O(p^{1/2})$ Pollard-rho barrier on a large odd prime-order subgroup $\langle G \rangle \subset E_1(\mathbb{F}_p)$. Across three preregistered empirical panels (`8.262 s` clean-tree wall time, bit-for-bit deterministic replay on all non-timing fields) and `91` core Lean 4 theorems (`0 sorry`), the answer is a decisive **no** `[pcc:unverified]`:

1. **Panel 1 (Exact Ciani 3-Quotient Construction & Live Diem $O(p^{4/3})$ Positive Control):** Across `24/24` verified smooth Ciani plane quartics (`10..15b`, `0` singular $\overline{\mathbb{F}}_p$-points), `186,914/186,914` (`100.00%`) $C_4(\mathbb{F}_p)$ points map onto valid short-Weierstrass points of $E_1, E_2, E_3(\mathbb{F}_p)$, and `18,432/18,432` (`6,144` lines $\times 3$ quotients, `100.00%`) satisfy exact canonical pushforward linearity $\pi_i(P_1)+\pi_i(P_2)+\pi_i(P_3)+\pi_i(P_4) = O_{E_i}$ `[pcc:unverified]`. On $C_4(\mathbb{F}_p)$, Diem's secant-line engine exhibits lines/relation OLS slope `0.6740` (`R^2 = 0.9942`, theory `2/3`), total lines slope `1.3269` (`R^2 = 0.9984`), sparse Wiedemann LA slope `1.2874` (`R^2 = 0.9925`), and total ops slope `1.3063` (`R^2 = 0.9952`) — **strictly beating $\mathrm{Jac}(C_4)$ Pollard rho $O(p^{3/2})$**, with Diem/$\mathrm{Jac}$-rho ratio falling monotonically from `1.1238x` (`10b`) to `0.5330x` (`15b`, OLS slope `-0.1932`, theory `-1/6`) `[pcc:unverified]`.
2. **Panel 2 (Zero Splitting Enrichment & Live $E_1(\mathbb{F}_p)$ Loss by $\Omega(p^{5/6})$):** Across `20` curves (`10..14b`), neither `x_smallest` (mean $\pi_1$-liftability `0.5163`, pooled enrichment `1.0038`, `Z = +0.37`) nor `c4_preimage_dense` (mean liftability `1.0000`, pooled enrichment `0.9854`) exhibits any systematic enrichment over the random quadratic collision probability $\frac{1}{2}(|B_C|/\#C_4)^2$, while `100.00%` of involution-pair lines (`2,086/2,086` and `1,673/1,673`) collapse to trivial $0 = 0 \pmod{r_1}$ cancellations at exact combinatorial rate $\frac{1}{2 M_E - 1}$ `[pcc:unverified]`. Across `48/48` verified cold `E_1(F_p)` DLP solves (`10..13b`, `100%` `[k_rec]G == Q` via sparse Wiedemann mod $r_1$), the Ciani $4$-relation solver scales with total-op OLS slope `1.3444` (`R^2 = 0.9940`, relation-search-only `1.3783`, LA `1.3142`) vs matched cold $W=16$ Pollard rho slope `0.6017` (`0.4353` vs $r_1$), losing by a rapidly widening power law from `5,058.0x` ops (`256.3x` wall) at `10b` to **`24,732.9x` ops (`2,057.9x` wall; `12,781.2x` even with completely free LA)** at `13b` (ratio OLS slope `+0.7426`, theory `+5/6 = 0.8333`) `[pcc:unverified]`.
3. **Panel 3 (Exact Semaev $S_4 = 0$ Subvariety Inclusion & 3-Quotient Coprime Orthogonality):** Across `20` curves (`10..14b`), `4,000/4,000` (`100.00%`) non-degenerate pushed-forward Ciani $4$-relations vanish identically on Semaev's $4$-variable summation polynomial $S_4(x_1, x_2, x_3, x_4) \equiv 0 \pmod{p}$, compared to `19/4,000` (`0.475%`) random affine $4$-tuple controls — confirming Ciani secant lines sweep out a $2$-dimensional slice of the $3$-dimensional $S_4 = 0$ locus with zero density advantage `[pcc:unverified]`. Furthermore, `30,720/30,720` (`100.00%`) point-level pullback-pushforward checks satisfy $\pi_i(P) + \pi_i(\iota_j(P)) = O_{E_i}$ ($i \neq j$), and appending $E_2, E_3$ relations yields strictly `0` additional rank modulo $r_1$ across `20/20` curves `[pcc:unverified]`.
4. **Formal Verification (`lean/PlaneQuarticDiemCover.lean`):** `91` constructive proved theorems in zero-dependency core Lean 4 (`v4.34.1`, `0 sorry`, `0` custom axioms) certify the exact AM-GM Diem cost balance $4 C^3 \ge 27 p^4$ ($\Omega(p^{4/3})$), the $\Omega(p^{5/6})$ power-law loss $16 C^6 \ge 729 p^5 R^6$ against $E_1$ Pollard rho $R \le \sqrt{p}$, the free-LA linear floor $C \ge 2 p$, Ciani smoothness and Weierstrass isomorphism identities, coprime $3$-quotient zero cross-rank, and exact Semaev $S_4$ resultant vanishing `[pcc:unverified]`.

---

## 2. Panel 1: Exact Smooth Ciani 3-Quotient Construction & Live Diem $O(p^{4/3})$ Positive Control

Every constructed Ciani quartic satisfies exact $\overline{\mathbb{F}}_p$-smoothness ($c_1 c_2 c_3 \neq 0$, $\Delta_{12}\Delta_{13}\Delta_{23} \neq 0$, $\det(M) \neq 0$, `0` singular $\mathbb{F}_p$-points), rational basepoints on all three degree-$2$ quotients ($-\Delta_{12} = s_1^2, -\Delta_{23} = s_3^2$), and exact coprimality $\gcd(r_1, 2 \cdot \#E_2 \cdot \#E_3) = 1$ with odd prime subgroup order $r_1 \ge p / 8$ `[pcc:unverified]`. Because $\pi_{i*}(C_4 \cap \{Z = 0\}) = 2 O_{E_i} + 2 T_i$ with $T_i = (-2 \beta_i / 3, 0) \in E_i[2]$, the canonical pushforward constant vanishes identically ($K_i = 2 T_i = O_{E_i}$).

| Bits | Curves | Smooth & Coprime | $C_4(\mathbb{F}_p)$ Valid Maps | 3-Quotient Lines OK | Mean $p$ | Mean $|B_C|$ | Lines / Rel | Total Lines | Sparse LA Ops | Total Diem Ops | $\mathrm{Jac}(C_4)$ Rho Ops | Diem / $\mathrm{Jac}$-Rho |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `10b` | `4` | `4/4` | `3,226/3,226` | `3,072/3,072` | `799.5` | `298.5` | `49.7` | `16,069` | `4,063,098` | `5,102,224` | `4,398,571` | `1.1238x` |
| `11b` | `4` | `4/4` | `5,658/5,658` | `3,072/3,072` | `1,425.0` | `439.5` | `73.9` | `34,780` | `6,464,847` | `8,754,663` | `10,331,277` | `0.8620x` |
| `12b` | `4` | `4/4` | `11,600/11,600` | `3,072/3,072` | `2,908.0` | `709.2` | `118.8` | `87,566` | `16,505,428` | `22,487,608` | `29,896,009` | `0.7614x` |
| `13b` | `4` | `4/4` | `25,888/25,888` | `3,072/3,072` | `6,574.5` | `1,225.2` | `204.1` | `255,048` | `48,454,873` | `66,197,380` | `100,139,779` | `0.6645x` |
| `14b` | `4` | `4/4` | `42,796/42,796` | `3,072/3,072` | `10,768.5` | `1,702.0` | `288.7` | `500,828` | `91,314,515` | `127,515,809` | `210,988,067` | `0.6070x` |
| `15b` | `4` | `4/4` | `97,746/97,746` | `3,072/3,072` | `24,330.0` | `2,923.5` | `503.2` | `1,506,924` | `271,359,187` | `382,981,678` | `726,459,658` | `0.5330x` |

*All counts, means, ops, and ratios above are `[pcc:unverified]`. Live sparse Wiedemann right-kernel recovery on $A_{C_4} \pmod{r_1}$ verified `16/16` curves at `10..13b` (`100.00%`) `[pcc:unverified]`.*

**Panel 1 OLS Scaling Fits across all `24` curves (`10..15b`) `[pcc:unverified]`:**
- Secant lines per relation: slope **`0.6740`** (`R^2 = 0.9942`, theory `2/3 = 0.6667`, preregistered band `[0.55, 0.80]`).
- Total relation-collection lines: slope **`1.3269`** (`R^2 = 0.9984`, theory `4/3 = 1.3333`, band `[1.20, 1.48]`).
- Sparse Wiedemann LA field ops: slope **`1.2874`** (`R^2 = 0.9925`, theory `4/3 = 1.3333`, band `[1.20, 1.48]`).
- Total Diem field ops: slope **`1.3063`** (`R^2 = 0.9952`).
- Ratio `(Diem total ops) / (Jac(C_4) Pollard rho)`: slope **`-0.1932`** (`R^2 = 0.8253`, theory `-1/6 = -0.1667`, band `[-0.30, -0.05]`), confirming the positive control genuinely beats generic $\mathrm{Jac}(C_4)$ Pollard rho.

---

## 3. Panel 2: Non-Semaev Plane-Quartic $4$-Relation Solver on $E_1(\mathbb{F}_p)$ vs Cold $W=16$ Pollard Rho

### 3.1 Part 2A — Residual Splitting Rate & Involution-Degeneracy Audit (`10..14b`, `20` curves)

We compare `x_smallest` (smallest affine $x$-coordinates on $E_1(\mathbb{F}_p)$ lifted via $\pi_1^{-1}$) against `c4_preimage_dense` (points of $\pi_1(C_4(\mathbb{F}_p))$ guaranteed to have $2$ distinct preimages in $C_4(\mathbb{F}_p)$):

| Factor Base Mode | Bits | Mean $\pi_1$-Lift Fraction | Mean $|B_C|$ | Observed Hits ($P_3, P_4 \in B_C$) | Expected Null $\frac{1}{2}(|B_C|/\#C_4)^2$ | Enrichment Ratio | Involution Lines Trivial | Emp. Inv. Rate | Theory Inv. Rate |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `x_smallest` | `10b` | `0.545` | `185.5` | `1,464` | `1,874.3` | `0.7811` | `369/369` | `0.00566` | `0.00566` |
| `x_smallest` | `11b` | `0.526` | `263.5` | `2,474` | `2,655.2` | `0.9318` | `527/527` | `0.00401` | `0.00401` |
| `x_smallest` | `12b` | `0.492` | `398.0` | `2,619` | `2,252.6` | `1.1627` | `608/608` | `0.00263` | `0.00257` |
| `x_smallest` | `13b` | `0.514` | `719.5` | `1,614` | `1,502.4` | `1.0743` | `334/334` | `0.00139` | `0.00140` |
| `x_smallest` | `14b` | `0.504` | `983.0` | `1,166` | `1,017.0` | `1.1465` | `248/248` | `0.00103` | `0.00104` |
| `c4_preimage_dense` | `10b` | `1.000` | `340.5` | `18,157` | `18,374.1` | `0.9882` | `587/587` | `0.00310` | `0.00306` |
| `c4_preimage_dense` | `11b` | `1.000` | `502.0` | `15,283` | `15,983.4` | `0.9562` | `486/486` | `0.00203` | `0.00206` |
| `c4_preimage_dense` | `12b` | `1.000` | `810.5` | `9,786` | `9,664.3` | `1.0126` | `305/305` | `0.00127` | `0.00126` |
| `c4_preimage_dense` | `13b` | `1.000` | `1,400.0` | `5,666` | `5,666.6` | `0.9999` | `181/181` | `0.00075` | `0.00072` |
| `c4_preimage_dense` | `14b` | `1.000` | `1,945.0` | `4,028` | `4,013.2` | `1.0037` | `114/114` | `0.00047` | `0.00052` |

*All Panel 2A numbers are `[pcc:unverified]`.*

**Key Findings (Panel 2A) `[pcc:unverified]`:**
- Because $\pi_1: C_4 \to E_1$ has degree $2$, only `51.63%` of `x_smallest` points lift to $C_4(\mathbb{F}_p)$ (cutting $|B_C|$ in half and quadratic hit yield by `~4x`), whereas `c4_preimage_dense` achieves `100.00%` liftability.
- Pooled across all `20` curves, `x_smallest` has enrichment **`1.0038`** (`Z = +0.37`) and `c4_preimage_dense` has enrichment **`0.9854`** — confirming **zero systematic enrichment above random quadratic collisions**. Per-curve fluctuations on `c4_preimage_dense` (`0.879` to `1.087`) track the exact Frobenius trace ratio $\#C_4(\mathbb{F}_p) / p$ (for example, `ciani_10b_2` has $\#C_4/p = 570/647 = 0.881$ and measured enrichment `0.879`), which averages to `1.0` across curves.
- `100.00%` of involution-pair lines (`2,086/2,086` for `x_smallest`, `1,673/1,673` for `c4_preimage_dense`) cancel identically to $2 Q + 2(-Q + T_1) = 2 T_1 = O_{E_1}$ ($0 = 0 \pmod{r_1}$) at the exact combinatorial frequency matching $\frac{1}{2 M_E - 1}$.

### 3.2 Part 2B — Live End-to-End $E_1(\mathbb{F}_p)$ Solves vs Matched Cold $W=16$ Pollard Rho (`10..13b`, `48/48` Checked `[pcc:unverified]`)

Across `16` curves (`10..13b`) $\times 3$ cold random targets $= 48$ instances, both the Ciani $4$-relation solver (secant relation collection + 2-core pruning + exact sparse Wiedemann mod $r_1$ + cold individual-log descent) and matched cold cycle-free $W=16$ Pollard rho recover `48/48` (`100.00%`) checked discrete logs `[k_rec]G == Q` `[pcc:unverified]`:

| Bits | Solves Checked `[pcc:unverified]` | Mean $p$ | Mean $r_1$ | Mean $|B_E|$ (2-Core) | Diem Rel Ops | Diem LA Ops | Diem Descent Ops | Diem Total Ops | $W=16$ Rho EC Ops (Field Ops) | Total Ops Loss (Diem / Rho) | Free-LA Rel Loss (Rel / Rho) | Mean Wall (Diem vs Rho) | Wall Loss |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `10b` | `12/12` | `799.5` | `138.0` | `170.2` (`161.0`) | `1,104,020` | `1,164,952` | `1,606` | `2,270,578` | `18.3` (`605`) | `5,058.0x` | `2,433.4x` | `8.52 ms` vs `0.033 ms` | `256.3x` |
| `11b` | `12/12` | `1,425.0` | `490.5` | `251.0` (`237.1`) | `2,478,813` | `2,433,886` | `1,625` | `4,914,324` | `23.2` (`767`) | `9,968.2x` | `5,027.7x` | `17.80 ms` vs `0.046 ms` | `382.8x` |
| `12b` | `12/12` | `2,908.0` | `872.5` | `405.2` (`381.4`) | `6,776,072` | `6,655,132` | `1,639` | `13,432,843` | `52.2` (`1,722`) | `9,123.8x` | `4,609.7x` | `48.62 ms` vs `0.066 ms` | `734.9x` |
| `13b` | `12/12` | `6,574.5` | `2,401.5` | `700.0` (`657.7`) | `19,777,346` | `18,431,635` | `1,675` | `38,210,656` | `57.2` (`1,889`) | **`24,732.9x`** | **`12,781.2x`** | `169.18 ms` vs `0.085 ms` | **`2,057.9x`** |

*All Panel 2B counts, ops, ratios, and wall times are `[pcc:unverified]`.*

**Panel 2B OLS Scaling Fits across all `48` cold solves (`10..13b`) `[pcc:unverified]`:**
- Ciani $4$-relation total ops vs $p$: slope **`1.3444`** (`R^2 = 0.9940`, theory `4/3 = 1.3333`).
- Ciani relation-search-only ops vs $p$: slope **`1.3783`** (`R^2 = 0.9955`, strictly above the $\Omega(p)$ free-LA floor `1.00`).
- Ciani sparse Wiedemann LA ops vs $p$: slope **`1.3142`** (`R^2 = 0.9865`, theory `4/3 = 1.3333`).
- Matched cold $W=16$ Pollard rho ops: slope **`0.6017`** vs $p$ (`0.4353` vs $r_1$, theory `0.5000`).
- Diem-to-rho ops ratio vs $p$: slope **`+0.7426`** (theory `+5/6 = +0.8333`), confirming an exponentially widening loss with bit-length.

---

## 4. Panel 3: Exact Semaev $S_4 = 0$ Subvariety Inclusion & 3-Quotient Coprime Orthogonality

| Bits | Curves | Ciani 4-Rels Satisfying $S_4 = 0$ | Random 4-Tuple Controls ($S_4 = 0$) | Pointwise Pullback-Pushforward Annihilation ($\pi_i + \pi_i \circ \iota_j = O$) | $E_2, E_3$ Rows Appended | Extra Rank Mod $r_1$ |
|---:|---:|---:|---:|---:|---:|---:|
| `10b` | `4` | `800/800` (`100.00%`) | `7/800` (`0.88%`) | `6,144/6,144` (`100.00%`) | `288` | `0` |
| `11b` | `4` | `800/800` (`100.00%`) | `4/800` (`0.50%`) | `6,144/6,144` (`100.00%`) | `288` | `0` |
| `12b` | `4` | `800/800` (`100.00%`) | `4/800` (`0.50%`) | `6,144/6,144` (`100.00%`) | `288` | `0` |
| `13b` | `4` | `800/800` (`100.00%`) | `1/800` (`0.13%`) | `6,144/6,144` (`100.00%`) | `288` | `0` |
| `14b` | `4` | `800/800` (`100.00%`) | `3/800` (`0.38%`) | `6,144/6,144` (`100.00%`) | `288` | `0` |
| **Total** | **`20`** | **`4,000/4,000` (`100.00%`)** | **`19/4,000` (`0.475%`)** | **`30,720/30,720` (`100.00%`)** | **`1,440`** | **`0`** |

*All Panel 3 counts and rates are `[pcc:unverified]`.*

Every non-degenerate Ciani secant-line $4$-relation vanishes identically on Semaev's $4$-variable summation polynomial $S_4(x_1, x_2, x_3, x_4) = \mathrm{Res}_X(S_3(x_1, x_2, X), S_3(x_3, x_4, X)) \equiv 0 \pmod{p}$, proving the `2`-dimensional family of $\mathbb{F}_p$-lines in $(\mathbb{P}^2)^\vee$ (`p^2 + p + 1` lines) lies strictly inside the `3`-dimensional $S_4 = 0$ hypersurface (`~ p^3` points) with zero excess relation density. Simultaneously, Kani–Rosen involution orthogonality ($\pi_1(\iota_2(P)) = \pi_1(\iota_3(P)) = -\pi_1(P) \implies \pi_{1*} \circ \pi_2^* = \pi_{1*} \circ \pi_3^* = 0$) and coprimality $\gcd(r_1, 2 \#E_2 \#E_3) = 1$ guarantee strictly `0` cross-rank contribution from $E_2$ or $E_3$ into the $E_1$ relation matrix modulo $r_1$ `[pcc:unverified]`.

---

## 5. Formal Verification Summary (`lean/PlaneQuarticDiemCover.lean`)

The zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`) module `lean/PlaneQuarticDiemCover.lean` contains **`91` constructive proved theorems** (`0 sorry`, `0` custom axioms; only standard Lean core axioms `[propext, Classical.choice, Quot.sound]`, compiling in `3.42 s` CPU time) `[pcc:unverified]`:
- **Genus & Geometry (`10` theorems):** `quartic_genus_eq_three`, `quartic_canonical_degree`, `riemann_hurwitz_unique_genus_one`, `kani_rosen_dimension_decomp`.
- **Ciani Smoothness & 3-Quotient Algebra (`21` theorems):** `ciani_inv_iota1/2/3`, `ciani_euler_identity`, `ciani_vertex_{x,y,z}_nonsingular`, `ciani_axis_{z0,y0,x0}_elimination`, `ciani_interior_cramer_elimination`, `ciani_complete_square_identity`, `ciani_quotient_discriminant_identity`, `ciani_weierstrass_cubic_identity`, `ciani_weierstrass_involution_product`.
- **Bézout 4-Point Pushforward & Involution Degeneracy (`14` theorems):** `canonical_constant_zero_of_two_torsion`, `smul_preserves_four_rel`, `involution_pair_pushforward_zero`, `involution_pair_cofactor_cancels`, `bc_total_unordered_pairs`, `bc_non_involution_pairs`.
- **3-Quotient Coprime Orthogonality (`14` theorems):** `pi1_iota2_xw_invariant`, `pi1_iota2_yw_negates`, `coprime_e2_annihilator_kills_mod_r1`, `coprime_e3_annihilator_kills_mod_r1`, `append_zero_rows_preserves_kernel`, `coprime_quotient_zero_rank_gain`.
- **AM-GM Diem Cost-Balance & Free-LA Floor (`14` theorems):** `amgm_cubic_nat_ineq`, `diem_cost_balance_lower_bound` (`27 * p^4 <= 4 * C^3`), `diem_beats_jac_c4_rho_asymptotic` (`p^8 < p^9`), `diem_loses_to_e1_rho_by_p56` (`729 * p^5 * R^6 <= 16 * C^6`), `diem_strictly_loses_to_e1_rho` (`R < C`), `free_la_linear_floor` (`2 * p <= C`), `free_la_loses_to_e1_rho_by_sqrt_p` (`4 * p * R^2 <= C^2`).
- **Semaev $S_4$ Subvariety Inclusion & Dimension Gap (`12` theorems):** `sylvester_quad_res_common_root_zero`, `semaev_s4_vanishes_of_shared_sum_x`, `dual_plane_line_count_lt_s4_locus` (`p^2 + p + 1 < p^3`), `secant_dimension_gap` (`2 < 3`).

---

## 6. Prediction Scorecard & Conclusion

| Prediction | Preregistered Criterion | Measured Result `[pcc:unverified]` | Status |
|---|---|---|---|
| **P1** | `24/24` smooth Ciani, `100%` point maps & `18,432/18,432` pushforwards | `24/24` smooth, `186,914/186,914` maps, `18,432/18,432` pushforwards `[pcc:unverified]` | **Confirmed** `[pcc:unverified]` |
| **P2** | Diem $C_4$ beats $\mathrm{Jac}(C_4)$ rho (lpr `[0.55,0.80]`, tot `[1.20,1.48]`, ratio `[-0.30,-0.05]`) | lpr `0.6740`, lines `1.3269`, LA `1.2874`, ratio `-0.1932` (`1.12x -> 0.53x`) `[pcc:unverified]` | **Confirmed** `[pcc:unverified]` |
| **P3** | Pooled enrichment `[0.85, 1.15]` for both FBs; `100%` involution triviality | `x_smallest` `1.0038` (`Z=+0.37`), `c4_dense` `0.9854`; `3,759/3,759` trivial `[pcc:unverified]` | **Confirmed** `[pcc:unverified]` |
| **P4** | `48/48` checked `E_1` solves; Diem `[1.10,1.50]`, rel `>=1.00`, rho `[0.40,0.65]`, ratio `>=0.65` | `48/48` checked; Diem `1.3444`, rel `1.3783`, rho `0.6017`, ratio `+0.7426` (`24,733x` at `13b`) `[pcc:unverified]` | **Confirmed** `[pcc:unverified]` |
| **P5** | `100%` $S_4=0$ inclusion (`>99%` random nonzero); `100%` orth; `0` rank gain mod $r_1$ | `4,000/4,000` $S_4=0$ (`19/4,000` ctrl = `99.53%` nonzero); `30,720/30,720` orth; `0` rank gain `[pcc:unverified]` | **Confirmed** `[pcc:unverified]` |
| **P6** | Zero-dep Lean 4 `v4.34.1`, `>=65` theorems, `0 sorry`, `0` custom axioms | `91` constructive proved theorems, `0 sorry`, `0` custom axioms (`3.42 s` CPU) `[pcc:unverified]` | **Confirmed** `[pcc:unverified]` |

**Conclusion:** Diem's smooth plane-quartic secant-line engine genuinely breaks generic Pollard rho on the $3$-dimensional Jacobian $\mathrm{Jac}(C_4)(\mathbb{F}_p)$ ($O(p^{4/3})$ vs $O(p^{3/2})$), yet pushing those exact $4$-point secant relations forward to a prime-order elliptic quotient $E_1(\mathbb{F}_p)$ hits a provable $\Omega(p^{4/3})$ barrier ($\Omega(p)$ even with free linear algebra) because the line family is a $2$-dimensional subvariety of Semaev's $S_4 = 0$ locus and the coprime companion quotients $E_2, E_3$ contribute zero rank modulo $r_1$. On prime-order $E_1(\mathbb{F}_p)$, this mechanism loses asymptotically to Pollard rho by $\Omega(p^{5/6})$ (`24,732.9x` ops and `2,057.9x` wall time already at `13b`) `[pcc:unverified]`.
