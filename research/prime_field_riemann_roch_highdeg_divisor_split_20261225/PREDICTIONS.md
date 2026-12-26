# Preregistered Predictions & Falsifiers (`EXP-PRRH-001`)

- **Study ID:** `EXP-PRRH-001` (`PRIME-RIEMANN-ROCH-HIGHDEG-DIVISOR-SPLIT-20261225`, Wave 69B)
- **Frozen Date:** `2026-12-25`
- **Status:** Frozen prior to implementation and measurement. All numeric predictions carry `[pcc:unverified]`.

## Predictions

1. **P1 (Panel 1 Exact Conservation & Positive Controls):**
   - Exact $L(d \cdot O)$ construction, jet-derivative osculation, norm division, Cantor–Zassenhaus factoring, and sign lifting achieve `100.0%` exact zero remainder, `100.0%` $f(Q_j) = 0$, and `100.0%` Abel–Jacobi conservation $\sum m_i P_i + \sum Q_j = O$ across all $d \in \{3, 4, 5, 6, 8, 12\}$ and $r \in \{1, 2, 3, 4\}$ (`>= 7,000` verified divisors) `[pcc:unverified]`.
   - Both the planted elliptic subgroup control (`4` curves) and the genus-$0$ Pell conic subgroup control (`4` curves) achieve `100.0%` closure into $H$ across all $d \in \{3, 4, 5, 6, 8, 12\}$, separating from random $|B|/N$ by `>= 16x` and `Z > 50 sigma` `[pcc:unverified]`.

2. **P2 (Panel 2A — $r = 1$ Degree Sweep Invariance & $O(d^3)$ Cost Inflation):**
   - Across `16` cold prime-order curves (`10..16b`) and all $d \in \{3, 4, 5, 6, 8, 12\}$, the observed $r = 1$ splitting rate matches $|B|/N$ (`ratio in [0.95, 1.05]`, `max |Z| < 2.5`, pooled `|Z| < 2.0`), while mean $\mathbb{F}_p$ `ops30` per $L(d \cdot O)$ solve grows strictly monotonically from $d = 3$ to $d = 12$ (consistent with $O(d^3)$ Gaussian elimination) `[pcc:unverified]`.

3. **P3 (Panel 2B — $r \in \{2, 3, 4\}$ Linear-Pencil & Special-Splitting Null Lock):**
   - Across all `10` valid $(d, r)$ cells ($d \in \{4, 6, 8, 12\}, r \in \{2, 3, 4\}, d - r \ge 2$) and all three sampling modes (`random_pencil`, `osculating_jet`, `special_coeff_zero`), observed smooth-splitting rates match exact finite-field null $p_{\text{exact}}$ (asymptotic $(|B|/N)^r / r!$) with pooled ratio in `[0.90, 1.10]` and `max |Z| < 3.0` (`0` cells enriched above null); vanishing top-pole coefficient drops residual degree $r \to r - 1$ matching $(d - 1, r - 1)$ with zero enrichment `[pcc:unverified]`.

4. **P4 (Panel 2C — Telescopic Lattice Equivalence):**
   - On `8/8` (`100.0%`) rank-audit curves, `100.0%` of $L(d \cdot O)$ relations decompose telescopically into $d - 2$ chord-and-tangent $d = 3$ relations and satisfy $\operatorname{rank}([R_3; R_d]) = \operatorname{rank}(R_3) = |B_{\text{half}}| - 1$ (`0` extra rank across $d \in \{4, 6, 8\}$) `[pcc:unverified]`.

5. **P5 (Panel 3 — Live End-to-End ECDLP Ordering & $\Omega(N^{2/3})$ vs $O(N^{1/2})$ Floor):**
   - `100.0%` of live ECDLP solves (`24` curves $\times$ `7` solver arms $= 168/168$ solves) pass exact `[k_rec]G == Q` verification `[pcc:unverified]`.
   - At every rung (`10..15b`), mean `ops30` and wall time satisfy strict monotone degradation with degree: `rr_d3_r1 < rr_d4_r1 < rr_d6_r1 < rr_d8_r1`, and `rr_d6_r2` loses catastrophically to `rr_d3_r1` (by `> 10x` in `ops30` by `15b`) `[pcc:unverified]`.
   - OLS log-log `ops30` slopes satisfy: `pollard_rho_w16` $\alpha \in [0.44, 0.56]$ (with neutral A/A ratio in `[0.85, 1.15]`), all `rr_d*_r1` $\alpha \ge 0.62$ (matching $\Omega(N^{2/3})$), and `rr_d6_r2` $\alpha \ge 1.05$ (matching $\Omega(N^{4/3})$), with `pollard_rho_w16` beating all Riemann–Roch solvers at `15b` by a widening margin `[pcc:unverified]`.

6. **P6 (Formal Lean 4 Verification):**
   - `lean/RiemannRochHighdegDivisorSplit.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 65` constructive proved theorems, `0 sorry`, zero dependencies, and standard axioms only `[pcc:unverified]`.

## Falsifiers (Would Overturn the Obstruction Thesis)

- **F1 (Smoothness Enrichment):** Any cold prime-order $(d, r)$ cell or structured sampling mode (`osculating_jet`, `special_coeff_zero`) achieves a reproducible splitting rate $> 1.25\times$ the exact null with $Z > 4.0$ across independent seeds `[pcc:unverified]`.
- **F2 (Higher-Degree Relation Advantage):** Any higher degree $d \in \{4, 6, 8\}$ beats $d = 3$ in total `ops30` or yields strictly higher $\mathbb{F}_N$-rank than $R_3$ on a full-rank factor base `[pcc:unverified]`.
- **F3 (Sub-Rho Crossover):** Any Riemann–Roch solver achieves an OLS `ops30` scaling slope $< 0.55$ across `10..15b` or beats cold $W = 16$ Pollard rho at `15b` `[pcc:unverified]`.

## Invalidation Criteria

- Any Abel–Jacobi conservation failure (`< 100.0%`) in Panel 1.
- Either planted subgroup positive control failing to exceed `10x` random splitting / `Z > 50 sigma`.
- Any unverified ECDLP recovery (`[k_rec]G != Q`) in Panel 3.
- Any `sorry` or custom axiom in `lean/RiemannRochHighdegDivisorSplit.lean`.
