# Prime-Field ECDLP Index-Calculus Relation Solving: Quotient-Horner Split-Graph Elimination and Prym/Gluing Falsifiers

**Study ID:** `PRIME-FIELD-QQ-HORNER-GCD-AND-PRYM-20261212` · **PR:** `#2736` · **Branch:** `research/prime-field-qq-secant-prym-20261212` · **Date:** `2026-12-12` `[pcc:unverified]`

**Scope & Verification Status:** All experiments execute strictly on public toy and historical fixture curves ($p \le 1009$) `[pcc:unverified]`. Every empirical measurement, count, and ratio in this report is an unverified local assertion tagged `[pcc:unverified]` pending independent CI verification on `main` `[pcc:unverified]`.

---

## 1. Executive Summary

Prime-field elliptic-curve index calculus faces two distinct relation-stage questions: (1) whether auxiliary **Prym varieties or $(n,n)$-glued higher-genus covers** $C \to E$ can supply cheaper or higher-rank relations over a prime field $\mathbb{F}_p$, and (2) how to eliminate the **multivariate Gröbner-basis (`F4 + FGLM`) relation-solving bottleneck** that consumes $92\%\text{--}96.5\%$ of field operations in split-graph point decomposition `[pcc:unverified]`.

1. **Cross-Repo Prym & Gluing Assessment (Negative / Falsified Over Prime $\mathbb{F}_p$):** Across `cryptanalysis`, `crypto`, `crypto-autoresearcher`, `velu`, `ecdb`, `Isogeny-Labs-Math`, and `workspace`, every prime-field Prym or gluing route fails by one of two algebraic mechanisms `[pcc:unverified]`:
   - *Ambient Jacobian transfer:* Over prime $\mathbb{F}_p$ (no subfield Weil descent), Tate's isogeny theorem forces $\#\operatorname{Jac}(C)(\mathbb{F}_p) = \#E(\mathbb{F}_p) \cdot \#\operatorname{Prym}(C/E)(\mathbb{F}_p) \approx p^g$ (`127x–163x` measured at $g=2, p \in \{131,137,157\}$), making full-Jacobian or étale-Prym index calculus $\tilde{O}(p^{2-2/g}) \ge \tilde{O}(p) \gg O(p^{1/2})$ Pollard $\rho$ `[pcc:unverified]`.
   - *Relative pushforward & parasitic Prym annihilation:* By the deck-norm identity $\pi_{1*}(\operatorname{div}(h)) = \operatorname{div}(N_{C/E}(h))$, every pushed-forward relation from a bielliptic $g=2$ cover $C_t$, its quadratic twist $C_t^{(\eta)}$, a multi-shift stack $C_{t_1} \cup C_{t_2}$, or a $g=3$ plane quartic $C_4$ lies **strictly inside $E(\mathbb{F}_p)$'s ordinary principal-divisor relation space** (`0` new $\mathbb{F}_r$-rank) `[pcc:unverified]`. Worse, requiring $D$ to be principal on $C_t$ imposes the **parasitic Prym-annihilation constraint** $\pi_{2*}(D) = \mathcal{O}_{E_2}$, suppressing natural relation supply among $E$-zero 6-subsets by **`144.2x` to `653.0x`** ($\sim \#E_2(\mathbb{F}_p)$) `[pcc:unverified]`.
2. **Direct Split-Graph Relation Solving (Algorithmic Advance on the Relation-Solving Stage):**
   - **Arity $m = 2$ (`qq-horner-gcd` and inversion-free `qq-horner-pseudogcd`):** Replaces four 3-variable F4+FGLM runs per target with **one shared quadratic-quotient Horner division** $h(T) \equiv A_h(m)T + B_h(m) \pmod{T^2 - u(m)T + v(m)}$ ($\deg_m \le 2d-2$) followed by univariate (pseudo-)GCDs in $\mathbb{F}_p[m]$ `[pcc:unverified]`. Across all **`972`** historical target groups, all **`26/26`** cold `fp127-d5` extraction-cap systems, and **`2,748`** fresh target groups (`d = 3..6`), both solvers achieve **0** undetermined systems, **0** witness/rank/log discrepancies, **`5.40x` to `14.08x` solve+witness `charged_field_ops` speedup** over `degree-preserving-four-branch-sharing` (`5.94x` to `28.57x` over `same-base-dense`), and strict ordering invariance across native-work weights $w \in \{0, 0.1, 1.0\}$ `[pcc:unverified]`.
   - **Arity $m = 3$ (`cq-horner-m3`):** Anchoring parabolas at $-R = (r, -s)$ via $uY = -su + (X-r)(X+w)$ yields an exact monic cubic quotient $Q_{u,w}(X)$ satisfying $Q_{u,w}(T) \mid (h(T)^2 - f(T))$ and a pure-monomial leading coefficient $\operatorname{lc}_w(E_2) = (-1)^{d-2}(d-1)\varepsilon h_d u \ne 0$ `[pcc:unverified]`. Eliminating $w$ via **Collins Subresultant PRS + `upoly_pseudogcd`** achieves **100% triple bijection** against exhaustive $\binom{2d}{3}$ group-law ground truth across **`442`** targets, beats 2-variable F4+FGLM by **`2.27x`–`2.76x`**, and expands split-graph relation supply by **`1.56x`** ($d=3$) and **`1.86x`** ($d=4$) `[pcc:unverified]`.
   - **End-to-End Coordinate-Only ECDLP (`eval_point(E, G, Q)`):** Recovers **`138/138`** nonzero scalars on `fresh-p131-d3` and **`16/16`** targets on `probe-p1009-d5`, reducing end-to-end IC `charged_field_ops` by **`4.86x`–`5.51x`** over F4 IC while remaining **`5.68x`–`6.35x` above** matched balanced-ternary Teske negation Pollard $\rho$ in group-step $S$ due to arity-2 $\Theta(d^2/p)$ walk-trial sparsity `[pcc:unverified]`.

---

## 2. Cross-Repository Sources Checked & Lead Assessment

Queried `/srv/research-kb/data/catalog.sqlite` via `kbserve.py` and audited primary artifacts across sibling repositories prior to code or protocol execution `[pcc:unverified]`:

| KB Source ID / Repo Path | Lead / Mechanism | Disposition & Relevance |
| --- | --- | --- |
| `source:f9f01a817cfa22a0c5c46b2691b9bcc6` (`crypto-autoresearcher:LEAD-ICP-prym-witness-relation-diversity.yaml`) | Bielliptic $g=2$ Prym witness diversity on $C_t: y^2 = f(u^2+t)$ | **Closed / Falsified:** `RUN-ECDLP-967315` (`DEC-20261027-918bc2`) found `97 -> 13` and `67 -> 9` witness multiplicity collapse `[pcc:unverified]`. |
| `source:c90985b8e16798808a7322043dd0c10b` (`crypto-autoresearcher:IDEA-20261027-0bbc32.yaml`) | Stacking translated / twisted quadratic covers $C_{t_1} \cup C_{t_2}$ over one $E$-base | **Tested & Falsified (Track B+):** Complementary twists restore `100%` target lift rate, and two-shift stacks reach `70%–77%`, but deck-norm pushforward adds `0` $\mathbb{F}_r$-rank outside $E$'s log space `[pcc:unverified]`. |
| `source:2a14bb2345bf3f0c0f1631051d10ab65` (`crypto-autoresearcher:IDEA-20260902-a0ed78.yaml`) | Reduction Lemma & Chebotarev Size Law for covers $\phi: C \to E$ | **Proved & Confirmed:** $\phi_*(\operatorname{div}(h)) = \operatorname{div}(N_{C/E}(h))$; cover relations never escape $E$'s principal divisors `[pcc:unverified]`. |
| `source:c41f9901ba78d281d79ba794c02eede5` (`crypto-autoresearcher:IDEA-20260905-0e0982.yaml`) & `source:8053600b66edcb83f308ab0f5ee108e2` | Frey–Kani `(2,2)` self-gluing $J(C) \sim E \times E$ dual projection | **Tested & Falsified (Track B):** $\pi_{1*}$ and $\pi_{2*}$ induce identical matrices on disjoint base unknowns (`delta_rank_per_unknown = 0.000`), while joint preimages thin to $(B/p)^2$ `[pcc:unverified]`. |
| `source:53301a85dd7730cfd82045552a5579c1` (`LEAD-TRF-same-field-genus-g-embedding.yaml`), `papers/genus3-cover-obstruction/`, `workspace:C1C2-covers-gluing.md`, `crypto:L07_prym_ic_desk_count/` | Same-field genus-$g$ / `(3,3)` / `(2,2,2,2)` Jacobian & étale Prym transfers; `velu` Kani 4D theta & `ecdb` `cover_prym.rs` | **Closed Obstruction:** Ambient order $p^g$ forces $g \ge 3$ IC cost $\ge \tilde{O}(p^{4/3}) \gg p^{1/2}$; `2,294/2,295` `(2,2,2,2)` kernels hit the `|J| != 0` Schottky wall `[pcc:unverified]`. |
| `source:abae5c25dda31ef721a7d9e56490c7c3` (`LEAD-ICP-split-graph-secant-presentation.yaml`), `suite/src/cryptanalysis/prime_split_graph.rs` | Split-graph secant presentation (`degree-preserving-four-branch-sharing`) | **Advanced Here (Tracks A, A+, C, D):** Eliminated 3-var F4+FGLM at $m=2$ (`5.4x–14.1x` solve+witness speedup) and 2-var/5-var F4 at $m=3$ (`2.27x–2.76x`) `[pcc:unverified]`. |
| `lfd-summation-systems`, `xedni-prime-ic`, `suite/research/s4_grid_*` | Semaev $S_4$ fiber/grid Gröbner elimination and rational Xedni lifting | **Orthogonal Context:** Confirms dense Semaev $S_m$ degree $2^{m-2}$ blowup motivates split-graph quotient-Horner parameterization `[pcc:unverified]`. |

---

## 3. Mathematical Results & Kernel-Checked Lean 4 Proof Map

All 21 algebraic equivalence, tangent-completeness, pseudo-division, cubic-quotient $m=3$, deck-norm, dual-projection, and parasitic Prym-annihilation theorems are formalized in `research/prime_field_qq_prym_relations_20261212/lean/PrimeQqPrymRelations.lean` and verified with Lean `4.35.0-rc4` (`0` `sorry`, `0` custom axioms; `PrimeQqPrymRelations.lean` SHA-256 `d8183dd04804147ded3c450bf92180b93252be9ae5cd7b3850564c216ad5e08e`) `[pcc:unverified]`.

### 3.1 Quadratic-Quotient Horner-GCD ($m = 2$)

For $E: Y^2 = X^3 + AX + B$ over $\mathbb{F}_p$ ($p > 3$), a target $R = (r, s) \in E(\mathbb{F}_p)$, and secant line $Y = m(X - r) - s$ through $-R = (r, -s)$, eliminating $Y$ leaves $(X - r)(X^2 - u(m)X + v(m)) = 0$ where $u(m) = m^2 - r$, $v(m) = rm^2 + 2sm + r^2 + A$, and $\Delta(m) = u(m)^2 - 4v(m)$ `[pcc:unverified]`. Dividing the split-graph polynomial $h(T)$ ($\deg h = d$) **once** by $Q_m(T) = T^2 - u(m)T + v(m)$ in $\mathbb{F}_p[m][T]$ produces shared remainders $A_h(m), B_h(m)$ of degree $\le 2d - 2$ `[pcc:unverified]`:
- **Same-sign branches $(\varepsilon, \varepsilon)$:** $C_\varepsilon(m) = \varepsilon A_h(m) - m$, $D_\varepsilon(m) = \varepsilon B_h(m) + mr + s$ `[pcc:unverified]`. Distinct roots satisfy $\gcd(C_\varepsilon, D_\varepsilon)(m) = 0$; tangent doubling roots ($x = z = u(m)/2$) satisfy $\gcd(\Delta, C_\varepsilon u + 2 D_\varepsilon)(m) = 0$ `[pcc:unverified]`.
- **Opposite-sign pair $(+,-)/(-,+)$:** Handled jointly by $G_{123}(m) = \gcd(A_h R_1 - m R_2, R_1^2 - m^2 \Delta, R_2^2 - A_h^2 \Delta)$ where $R_1 = A_h u + 2 B_h$ and $R_2 = m^3 - 3rm - 2s$ `[pcc:unverified]`.
- **Inversion-free `qq-horner-pseudogcd`:** Replaces monic per-step Euclidean `invmod` calls with pseudo-remainders (plus a fused 2-step linear-quotient fast path in $3n$ multiplications vs $4n$), constant early-exit, and lazy $2^{-1} \bmod p$ `[pcc:unverified]`.

### 3.2 Higher-Arity Cubic-Quotient Horner ($m = 3$, `cq-horner-m3`)

Anchoring a parabola at $-R = (r, -s)$ via $uY = P_{u,w}(X) := -su + (X - r)(X + w)$ ($u \in \mathbb{F}_p^\times, w \in \mathbb{F}_p$) divides $(uY)^2 - u^2 f(X)$ identically by $(X - r)$ into the **monic cubic** `[pcc:unverified]`:
$$Q_{u,w}(X) = X^3 + (2w - r - u^2)X^2 + (w^2 - 2rw - 2su - ru^2)X + (-rw^2 - 2suw - (r^2 + A)u^2).$$
Reducing $h(T) \equiv R_2 T^2 + R_1 T + R_0 \pmod{Q_{u,w}(T)}$ once in $(\mathbb{F}_p[u])[w]$ ($d - 2$ Horner steps) gives $E_2 = \varepsilon u R_2 - 1$, $E_1 = \varepsilon u R_1 - (w - r)$, $E_0 = \varepsilon u R_0 + rw + su$ `[pcc:unverified]`. Two structural theorems eliminate F4 completely `[pcc:unverified]`:
1. **Pure-Monomial Non-Vanishing Leading Coefficient:** Since the highest-$w$-weight part of $Q_{u,w}(T)$ is $T(T+w)^2$, $\operatorname{lc}_{w^{d-2}}(R_2) = (-1)^{d-2}(d-1) h_d \in \mathbb{F}_p^\times$, so $\operatorname{lc}_w(E_2) = (-1)^{d-2}(d-1)\varepsilon h_d u$ never vanishes at any solution ($E_2(0, w) = -1 \ne 0$) for $d < p - 1$; specialization commutes unconditionally with $\operatorname{Res}_w(E_j, E_2)(u)$ via Collins Subresultant PRS `[pcc:unverified]`.
2. **Split-Graph Higher-Arity Divisibility:** $E_2 = E_1 = E_0 = 0 \implies u \varepsilon h(T) \equiv P_{u,w}(T) \pmod{Q_{u,w}(T)} \implies u^2(h(T)^2 - f(T)) \equiv 0 \pmod{Q_{u,w}(T)} \implies Q_{u,w}(T) \mid (h(T)^2 - f(T))$, guaranteeing 100% $\mathbb{F}_p$-rational splitting into factor-base abscissae without membership polynomials `[pcc:unverified]`.

### 3.3 Lean 4 Proof Map

| Lean Declaration (`PrimeQqPrymRelations.lean`) | Mathematical Statement Formalized | Axioms |
| --- | --- | --- |
| `quadratic_quotient_roots`, `qq_horner_remainder_eval`, `qq_horner_step_identity` | Exact Horner step and remainder evaluation at roots of $Q_m(T)$ | `{propext, Classical.choice, Quot.sound}` |
| `same_sign_distinct_iff`, `same_sign_tangent_iff`, `discriminant_delta_iff` | Necessary & sufficient GCD criteria for distinct and tangent $x=z$ witnesses | `{propext, Classical.choice, Quot.sound}` |
| `opposite_sign_linear_iff`, `opposite_sign_gcd_necessity`, `opposite_sign_recover_m_nonzero`, `opposite_sign_recover_m_zero_ah_nonzero`, `opposite_sign_swap_symmetry` | Complete characterization of joint $(+,-)/(-,+)$ secant witnesses including $m=0$, $A_h(0) \ne 0$, and swap symmetry | `{propext, Classical.choice, Quot.sound}` |
| `pseudo_div_common_root_iff` | Common-root invariance under non-zero scalar pseudo-remainder steps | `{propext, Classical.choice, Quot.sound}` |
| `cubic_parabola_target_quotient_identity`, `cubic_quotient_horner_step_identity`, `three_distinct_roots_quadratic_zero_iff`, `cubic_d3_linear_w_elimination` | $m=3$ monic cubic quotient $Q_{u,w}(X)$, cubic Horner step, 3-root vanishing iff $E_2=E_1=E_0=0$, and $d=3$ linear $w$ elimination | `{propext, Classical.choice, Quot.sound}` |
| `bielliptic_g2_deck_norm_identity`, `twisted_bielliptic_g2_deck_norm_identity`, `bielliptic_g3_line_pushforward_identity` | Deck-norm collapse of untwisted/twisted $g=2$ covers and $g=3$ quartic lines into principal divisors on $E$ | `{propext, Classical.choice, Quot.sound}` |
| `dual_projection_kernel_invariance`, `prym_gluing_parasitic_constraint_iff` | Disjoint-base kernel invariance on `(2,2)` gluing and parasitic $\pi_{\text{Prym}}(d) = 0$ constraint | `{}` / `{propext}` |

---

## 4. Track A & Track A+: Split-Graph Secant Relation Solving ($m = 2$)

All `972` historical target groups, all `26/26` cold `fp127-d5` extraction-cap systems (`6,578.7` mean ops `qq-horner-gcd`, `6,128.3` mean ops `qq-horner-pseudogcd`), and all `2,748` fresh target groups (`d = 3..6`) completed with **0 undetermined solves**, **exact SHA-256 relation-set equality**, **exact mod-$r$ rank and recovered-log parity**, and **0 replay drift** `[pcc:unverified]`:

| Cell (`candidate` base) | $p$ | $d$ | Cols / Rank | Unique Rels | `deg-pres` F4 Ops | `qq-horner` Ops (Tot / S+W) | `qq-pseudo` Ops (Tot / S+W) | `qq-pseudo` vs `dense` (Tot / S+W) | Cand/Ctrl `low-x` (S+W) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `toy-p17-d2` (hist) | 17 | 2 | 4 / 4 | 56 | 79,020 | 19,604 (`4.03x` / `4.17x`) | 15,309 (`5.16x` / `5.40x`) | `5.94x` / `6.21x` | `0.630x` |
| `fp83-d3` (hist) | 83 | 3 | 6 / 6 | 132 | 723,351 | 112,259 (`6.44x` / `6.72x`) | 85,439 (`8.47x` / `8.97x`) | `11.09x` / `11.77x` | `0.464x` |
| `fp101-d4` (hist) | 101 | 4 | 8 / 8 | 240 | 1,952,318 | 237,856 (`8.21x` / `9.16x`) | 198,672 (`9.83x` / `11.25x`) | `15.67x` / `18.04x` | `0.410x` |
| `fp127-d5` (hist) | 127 | 5 | 10 / 10 | 380 | 4,800,344 | 629,260 (`7.63x` / `10.60x`) | 557,379 (`8.61x` / `12.70x`) | `15.73x` / `23.64x` | `0.378x` |
| `fresh-p131-d3` | 131 | 3 | 6 / 6 | 132 | 1,298,180 | 212,830 (`6.10x` / `7.32x`) | 163,682 (`7.93x` / `10.25x`) | `8.99x` / `11.65x` | `0.455x` |
| `fresh-p149-d3` | 149 | 3 | 6 / 6 | 132 | 1,535,665 | 232,079 (`6.62x` / `7.04x`) | 161,320 (`9.52x` / `10.48x`) | `9.96x` / `10.96x` | `0.461x` |
| `fresh-p137-d4` | 137 | 4 | 8 / 8 | 240 | 2,753,276 | 311,684 (`8.83x` / `9.40x`) | 248,224 (`11.09x` / `12.03x`) | `15.18x` / `16.49x` | `0.407x` |
| `fresh-p157-d5` | 157 | 5 | 10 / 10 | 380 | 5,221,254 | 718,568 (`7.27x` / `10.60x`) | 641,026 (`8.15x` / `12.70x`) | `14.27x` / `22.72x` | `0.380x` |
| `fresh-p163-d6` | 163 | 6 | 12 / 12 | 552 | 11,805,319 | 4,510,755 (`2.62x` / `12.58x`) | 4,449,828 (`2.65x` / `13.92x`) | `4.92x` / `31.63x` | `0.351x` |
| `fresh-p173-d6` | 173 | 6 | 12 / 12 | 552 | 9,576,400 | 939,569 (`10.19x` / `12.34x`) | 845,440 (`11.33x` / `14.08x`) | `22.36x` / `28.06x` | `0.357x` |

**Evaluation of Pre-Registered Predictions P1–P3:**
- **P1 (Exact algebraic equivalence):** **Confirmed** across `100%` of historical, capped, and fresh runs `[pcc:unverified]`.
- **P2 (Speedup & `w ∈ {0, 0.1, 1}` native-work invariance):** Solve+witness speedup scales monotonically from `7.04x` ($d=3$) to `12.58x` ($d=6$) under `qq-horner-gcd` (`10.25x` to `14.08x` under `qq-horner-pseudogcd`), and native-work ordering $C(w)$ holds with **0 reversals** across all `29/29` cell-geometries `[pcc:unverified]`. *Honest partial falsification of P2.1's cold-setup-inclusive clause on 1 of 9 $d \ge 3$ cells:* On `fresh-p163-d6`, random split-graph base selection consumed `930` Lagrange interpolation attempts (`~3.7M` setup ops vs `29` attempts on `fresh-p173-d6`), holding setup-inclusive speedup to `2.62x` (`ratio = 0.382x > 0.25x`) even though solve+witness speedup was `12.58x` (`13.92x` with `pseudogcd`) `[pcc:unverified]`. Eliminating F4 exposes random $\Theta((2d)!/2^d)$ split-graph search as the new cold-setup bottleneck at $d \ge 6$ `[pcc:unverified]`.
- **P3 (Genuine `H2` split-graph degree advantage without point-list enumeration):** **Confirmed:** `candidate / control` solve+witness cost drops monotonically from `0.455x` ($d=3$) to `0.346x` ($d=6$), and even on nongraph `low-x`/`hash-x` controls `qq-horner-pseudogcd` beats `same-base-dense` by `4.02x–9.96x` `[pcc:unverified]`.

---

## 5. Track B & Track B+: Prym Variety & Gluing Empirical Falsifiers

| Cell | Tate Inflation $\#J / \#E$ | Direct `qq` Ops / Indep Rel | $g=2$ Prym $C_t$ Lift % | $g=2$ Prym Ops / Indep Rel | Twist Pair $C_t \cup C_t^{(\eta)}$ Lift % | 2-Shift Stack Rank / Gain | $g=3$ Quartic $C_4$ Rank | Dual Proj $\Delta(\text{Rank/Var})$ | Parasitic Supply Suppression |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `fresh-p131-d3` | `153.0x` (`21,267/139`) | `32,500.0` (rank `6/6`) | `57.97%` (`80/138`) | `91,535.7` (`2.82x` worse) | `100.0%` (`138/138`) | `6/6` (`+0` outside $E$) | `0/6` (starved) | `0.000` (`13` vs `26/2`) | **`228.3x`** (`1,370 -> 6`) |
| `fresh-p137-d4` | `127.0x` (`17,653/139`) | `34,265.0` (rank `8/8`) | `46.38%` (`64/138`) | `164,472.1` (`4.80x` worse) | `100.0%` (`138/138`) | `8/8` (`+0` outside $E$) | `7/8` (incomplete) | `0.000` (`44` vs `88/2`) | **`144.2x`** (`1,442 -> 10`) |
| `fresh-p157-d5` | `163.0x` (`24,287/149`) | `65,479.4` (rank `10/10`) | `51.35%` (`76/148`) | `346,279.8` (`5.29x` worse) | `100.0%` (`148/148`) | `10/10` (`+0` outside $E$) | `10/10` (`45.9%` lift) | `0.000` (`32` vs `64/2`) | **`653.0x`** (`1,306 -> 2`) |

**Key Findings (P4 Evaluation):**
1. **Zero Rank Escape Across All Single, Twisted, and Stacked Covers:** Across `1,847` untwisted and `1,796` twisted verified deck-norm identities, `100%` of pushed-forward relations conserve discrete logs on $E(\mathbb{F}_p)$ (`rank_gain = 0`), costing `2.82x–5.29x` more field ops per independent relation than direct `qq-horner-gcd` (while $g=3$ quartic lines starve completely to `0/6` rank at $d=3$ and `7/8` at $d=4$; finite multiplicity collapse on $C_t$ was `1.56x`, `1.25x`, `1.35x`) `[pcc:unverified]`.
2. **Parasitic Prym-Annihilation Mechanism Quantified:** Auditing all `192,192` signed distinct-$u$ 6-subsets over 14 cover abscissae per cell shows that while `1,370`, `1,442`, and `1,306` subsets sum to $\mathcal{O}_E$ on $E(\mathbb{F}_p)$ (matching $1/\#E(\mathbb{F}_p)$), **only `6`, `10`, and `2`** are actual $L(3H)$ principal divisors on $C_t$ (`144.2x` to `653.0x` suppression), directly confirming `prym_gluing_parasitic_constraint_iff`: cover principal divisors waste smoothness budget annihilating the Prym partner $E_2(\mathbb{F}_p)$ `[pcc:unverified]`.

---

## 6. Track C: Coordinate-Only End-to-End ECDLP (`eval_point(E, G, Q)`) vs Matched Pollard $\rho$

`eval_point(E, G, Q)` (`validation/eval_point.py` wrapping `ca-icx qq-prym-relations solve-target`) receives **only** public curve parameters and affine coordinates $G, Q$ `[pcc:unverified]`. Two earlier reference-walk iterations (`20261213T0744Z-...-r1` fixed 3-partition walk and `20261213T0756Z-...-r2` `{1,2,3}` small-step table) hit multi-step negation bounces and are retained as `invalid` benchmark records; `r3` uses a 12-op balanced-ternary linearly independent Teske table (`[1,3,9,27]G`, `[1,3,9,27]Q`) verified across all `138/138` (`p=131`) and `996/996` (`p=1009`) nonzero scalars `[pcc:unverified]`:

| Panel & Workload | Arm | Recoveries | Mean Trials | Mean Group $S = \text{GAE}/\sqrt{r}$ | Mean `charged_field_ops` | IC Field-Op Speedup vs `deg-pres` F4 | Gap vs Matched $\rho$ (Group $S$ / Field Ops) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `fresh-p131-d3` ($r=139$, exhaustive $1..138$) | `ic-qq-horner-pseudogcd` | `138 / 138` | `11.52` | `27.30` | **`23,994.5`** | **`4.97x`** (`5.51x` vs dense) | `6.35x` / `24.73x` |
| `fresh-p131-d3` ($r=139$, exhaustive $1..138$) | `ic-qq-horner-gcd` | `138 / 138` | `11.52` | `27.30` | `28,068.1` | `4.25x` (`4.71x` vs dense) | `6.35x` / `28.92x` |
| `fresh-p131-d3` ($r=139$, exhaustive $1..138$) | `ic-degree-preserving-f4` | `138 / 138` | `11.52` | `27.30` | `119,220.4` | `1.00x` | `6.35x` / `122.85x` |
| `fresh-p131-d3` ($r=139$, exhaustive $1..138$) | `ic-same-base-dense-f4` | `138 / 138` | `11.52` | `27.30` | `132,161.3` | `0.90x` | `6.35x` / `136.19x` |
| `fresh-p131-d3` ($r=139$, exhaustive $1..138$) | `matched-negation-pollard-rho` | `138 / 138` | `12.99` | **`4.30`** | **`970.4`** | — (ref) | `1.00x` / `1.00x` |
| `probe-p1009-d5` ($r=997$, 16 seeded targets) | `ic-qq-horner-pseudogcd` | `16 / 16` | `36.38` | `15.64` | **`283,441.1`** | **`4.86x`** (`4.49x` vs dense) | `5.68x` / `116.15x` |
| `probe-p1009-d5` ($r=997$, 16 seeded targets) | `ic-qq-horner-gcd` | `16 / 16` | `36.38` | `15.64` | `314,716.8` | `4.38x` (`4.04x` vs dense) | `5.68x` / `128.96x` |
| `probe-p1009-d5` ($r=997$, 16 seeded targets) | `ic-degree-preserving-f4` | `16 / 16` | `36.38` | `15.64` | `1,377,942.6` | `1.00x` | `5.68x` / `564.64x` |
| `probe-p1009-d5` ($r=997$, 16 seeded targets) | `ic-same-base-dense-f4` | `16 / 16` | `36.38` | `15.64` | `1,272,897.8` | `1.08x` | `5.68x` / `521.60x` |
| `probe-p1009-d5` ($r=997$, 16 seeded targets) | `matched-negation-pollard-rho` | `16 / 16` | `34.38` | **`2.75`** | **`2,440.4`** | — (ref) | `1.00x` / `1.00x` |

---

## 7. Track D: Higher-Arity $m = 3$ Cubic-Quotient Horner (`cq-horner-m3`)

| Cell | Targets | Ground-Truth Bijection | `m=2` Unique Rels | `m=3` Same-Sign Rels | Combined Rels (Yield Gain) | `cq-horner-m3` Ops | `2-var F4` Ops (Speedup) | `cq-horner` Ops / Rel | $w \in \{0, 0.1, 1\}$ Win |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `fresh-p131-d3` | 138 | `true` (`40/40` triples) | 72 (rank `6/6`) | 40 (rank `6/6`) | **112 (`1.56x`)** | 98,977 | 243,054 (**`2.46x`**) | `2,474.4` | `true` |
| `fresh-p149-d3` | 166 | `true` (`40/40` triples) | 72 (rank `6/6`) | 40 (rank `6/6`) | **112 (`1.56x`)** | 103,453 | 285,694 (**`2.76x`**) | `2,586.3` | `true` |
| `fresh-p137-d4` | 138 | `true` (`110/110` triples) | 128 (rank `8/8`) | 110 (rank `8/8`) | **238 (`1.86x`)** | 544,015 | 1,237,119 (**`2.27x`**) | `4,945.6` | `true` |

---

## 8. Environment Manifest, Canonical Graph Audit & Next Discriminating Step

- **Host & Isolation Tier:** Host `wrx90`, `AMD Ryzen Threadripper PRO 9975WX 32-Cores` (64 logical CPUs, `Linux-7.0.0-48-generic-x86_64-with-glibc2.43`; `NVIDIA RTX PRO 4500 Blackwell` and `RTX PRO 6000 Blackwell Max-Q` present but unused — CPU-only `RAYON_NUM_THREADS=1` deterministic exact field-operation-count diagnostic, `L0` non-isolated wall-time tier; no wall-time speedup is claimed) `[pcc:unverified]`.
- **Canonical Graphs Checked:** Checked `benchmarks/progress/progress.svg`, `benchmarks/progress/progress.pdf`, and `benchmarks/progress/PROGRESS.md` (regenerated via `python3 tools/benchrec.py report` to incorporate `20261213T0807Z-prime-qq-horner-gcd-prym-relations-r3.json` in series `ic:prime-split-graph-secant-lane1`); `research/prime_field_pdp_relations_20261210/LEAD_MAP.svg` remains current as a frozen 2026-12-10 prior-art snapshot `[pcc:unverified]`.
- **Next Discriminating Experiment:** (1) Replace random Lagrange trial search for degree-$d$ split-graph polynomials ($\Theta((2d)!/2^d)$ Chebotarev bottleneck exposed on `fresh-p163-d6`) with algebraic $2$-torsion/division-polynomial or Semaev-fiber split-curve construction; (2) add mixed-sign $(+,+,-)$ and $(-,-,+)$ branches to `cq-horner-m3` inside the online DLP walk so arity-3 hit probability reaches full $\binom{2d}{3}/p$ density `[pcc:unverified]`.
