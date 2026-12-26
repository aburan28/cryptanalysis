# Protocol: Learned Cost-Model Factor-Base Selection Audit on Binary Koblitz `E_a(F_{2^n})` and Prime-Field `E(F_p)` (`BIN-PRIME-LEARNED-FB-SELECTION-AUDIT-20261225`)

- **Study ID:** `BIN-PRIME-LEARNED-FB-SELECTION-AUDIT-20261225` (`EXP-BPLF-001`)
- **Lead Resolved:** `LEAD-ICB-learned-cost-model-factor-base-selection`
- **Owner:** `antigravity-wave61a`
- **Date:** `2026-12-25`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding is tagged `[pcc:unverified]`; zero `PCC-*` claims are minted.

---

## 1. Research Question & Scope

Can a gated log-linear / ridge cost model (`ic-ridge`) trained on subspace or factor-base structural features (plus optional pilot-yield probes) select factor bases that materially outperform random selection, simple hand-rules, exact pair-table lookup (`pt`), or matched Pollard $\rho$ ($\langle -1, \tau \rangle$ Koblitz $\rho$ on binary curves; $W = 16$ cycle-free $\rho$ on prime-field curves)? Specifically, we test and close `LEAD-ICB-learned-cost-model-factor-base-selection` across four independent panels `[pcc:unverified]`:

1. **Panel 1 — Positive Control (Composite Even Degrees `n in {12, 14, 16}`):** Plant the true subfield $\mathbb{F}_{2^k} \subset \mathbb{F}_{2^{2k}}$ ($k = n/2 \in \{6, 7, 8\}$) into a pool of $M = 32$ candidate $k$-dimensional subspaces on Koblitz curves $E_0(\mathbb{F}_{2^{2k}})$. Verify that our exact gated ridge/log-linear pipeline (`ic-ridge`) detects the structural/yield collapse ($\dim(V \cdot V) = k$ vs $\approx 2k$, $\dim(V \cap V^2) = k$ vs $\approx 0..2$, and real self-relation cost drop $> 10\times$) with **`100.0%` (`30/30` seeds)** top-1 accuracy `[pcc:unverified]`.
2. **Panel 2 — Prime-Degree Binary & Koblitz `E_a(F_{2^n})` (`n in {13, 17, 19, 23}`, Strict Out-of-Curve & Out-of-Seed Holdout):** Across `16` curves (`4` curves per degree: `2` training ordinary binary curves + `2` held-out curves including the near-prime-order Koblitz curve $E_a$ and `1` held-out ordinary binary curve) and `3` subspace dimensions $k \in \{5, 6, 7\}$ (`48` cells $\times$ `M = 64` candidate subspaces = `3,072` subspaces):
   - Compute exact structural features: $\dim(V \cdot V)/n$, $\dim(V \cap V^2)/k$, $\dim(V + V^2)/\min(n, 2k)$, $\mathrm{Tr}$-zero fraction, and factor-base cardinality $|B(V)| = |V \cap x(E_a(\mathbb{F}_{2^n}))|$.
   - Measure exact ground-truth per-relation cost under BOTH (a) algebraic/subspace $m = 2, 3$ decomposition ($S_3(x_1, x_2, x_R) = 0$ over $V$) and (b) exact pair-table lookup (`pt`), separating **raw cost** (which fluctuates trivially with $|B(V)|$) from **cardinality-normalized yield** $\tilde{y}_2(V) = p_2(V) / (|B(V)|^2 / N_x)$ and $\tilde{y}_3(V) = p_3(V) / (\frac{2}{3}|B(V)|^3 / N_x)$.
   - Evaluate `ic-ridge` (full, structural-only, gated) strictly out-of-sample on held-out curves and held-out pools against: (i) random pool mean, (ii) hand-rule selection (minimal $\dim(V \cdot V)$ / maximal $|B(V)|$), (iii) A/A label-permutation null and split-half calibration, and (iv) live end-to-end verified ECDLP solves comparing `ic-ridge` algebraic $S_3$, `ic-ridge` `pt`, random `pt`, and matched $\langle -1, \tau \rangle$ Koblitz Pollard $\rho$ (`100%` verified `[k_rec]G == Q`) `[pcc:unverified]`.
3. **Panel 3 — Prime-Field `E(F_p)` Analog (`24` Prime-Order Curves `12..18b`, `M = 64` Matched-Size Bases per Curve):** Across `24` prime-order $E(\mathbb{F}_p)$ curves (`6` each at `12, 14, 16, 18b`, strictly split `12` train / `12` holdout), generate pools of $M = 64$ exact matched-cardinality factor bases ($|B| = \lfloor 0.5\sqrt{p}\rfloor$, `16` each of `x_interval`, `ap_flat`, `residue_set`, and `random_subset`), extract structural features (`interval_span`, `x_variance`, `additive_doubling`, `legendre_balance`, plus pilot yield), fit `ic-ridge` on train curves only, evaluate strictly out-of-sample on the `12` held-out curves against A/A nulls, and execute **`96/96`** live verified ECDLP solves (`24` curves $\times$ `4` arms: `ic_ridge_m2`, `random_fb_m2`, `hand_rule_m2`, `pollard_rho_w16`) `[pcc:unverified]`.
4. **Panel 4 — Constructive Core Lean 4 (`v4.34.1`) Formal Verification (`>= 55` Theorems, `0 sorry`):** Prove in zero-dependency core Lean 4 (standard axioms only):
   - The **Finite-Pool Selection Ceiling** (order-statistic lower bound and constructive $\lim_{|B|\to\infty} (\min\text{cost}/\text{mean cost}) = 1$ under $O(1/\sqrt{|B|})$ fluctuation),
   - The **Selection-Overhead Charging Theorem** ($M \cdot T_{\text{eval}} \ge (1 - \rho_{\text{gain}}) C_{\text{base}} \implies$ net loss),
   - **Exact Prime-Degree Rigidity** ($\dim(V \cdot V) \ge k + 1$ for all $1 < k < n$ when $n$ is prime, and $\dim(V \cap V^2) \le k - 1$ for all $1 < k < \mathrm{ord}_n(2)$, certified for $n \in \{13, 17, 19, 23\}$ and $k \in \{5, 6, 7\}$),
   - **$\Omega(\sqrt{N / |\mathrm{Aut}|})$ Invariance** under arbitrary finite-pool factor-base selection `[pcc:unverified]`.

---

## 2. Exact Mathematical & Algorithmic Specification

### 2.1 Binary Fields & Curves (Panels 1 & 2)
- Field $\mathbb{F}_{2^n} = \mathbb{F}_2[z]/(f_n(z))$ represented in `u32` with exact irreducible polynomials verified via Rabin's irreducibility test in unit tests:
  - Composite (Panel 1): $f_{12}(z) = z^{12} + z^6 + z^4 + z + 1$, $f_{14}(z) = z^{14} + z^5 + z^3 + z + 1$, $f_{16}(z) = z^{16} + z^5 + z^3 + z + 1$.
  - Prime (Panel 2): $f_{13}(z) = z^{13} + z^4 + z^3 + z + 1$, $f_{17}(z) = z^{17} + z^3 + 1$, $f_{19}(z) = z^{19} + z^5 + z^2 + z + 1$, $f_{23}(z) = z^{23} + z^5 + 1$.
- Curve equation: $E_{a,b} : y^2 + x y = x^3 + a x^2 + b$ ($b \ne 0$). Koblitz curves have $b = 1, a \in \{0, 1\}$, Frobenius $\tau(x, y) = (x^2, y^2)$, and prime-order subgroup $\langle G \rangle$ of odd prime order $r = \#E_a / h$ ($h \in \{2, 4\}$).
- True subfield $\mathbb{F}_{2^k} \subset \mathbb{F}_{2^{2k}}$ is computed algebraically as $\ker_{\mathbb{F}_2}(x \mapsto x^{2^k} + x)$ and verified closed under multiplication and Frobenius squaring.
- Subspace features for a $k$-dimensional $\mathbb{F}_2$-subspace $V = \mathrm{span}\{v_0, \dots, v_{k-1}\}$:
  - $\dim(V \cdot V) = \mathrm{rank}_{\mathbb{F}_2}\{v_i v_j : 0 \le i \le j < k\}$,
  - $\dim(V + V^2) = \mathrm{rank}_{\mathbb{F}_2}\{v_0, \dots, v_{k-1}, v_0^2, \dots, v_{k-1}^2\}$,
  - $\dim(V \cap V^2) = 2k - \dim(V + V^2)$ (since squaring is an $\mathbb{F}_2$-automorphism, $\dim(V^2) = k$),
  - $\mathrm{Tr}$-zero fraction $= |\{x \in V : \mathrm{Tr}_{\mathbb{F}_{2^n}/\mathbb{F}_2}(x) = 0\}| / 2^k$,
  - $|B(V)| = |\{x \in V \setminus \{0\} : \mathrm{Tr}(x + a + b/x^2) = 0\}|$.

### 2.2 Ground-Truth Cost & Decomposition Engines
- **Panel 1 (Composite Subfield Positive Control):** Exact pairwise self-relation rate $p_{\text{self}}(V) = \Pr_{P_1 \ne \pm P_2 \in B(V)}[x(P_1 + P_2) \in V]$, giving ground-truth per-relation cost $C_{\text{self}}(V) = 1 / p_{\text{self}}(V)$ (exact $1.0$ on $\mathbb{F}_{2^k}$, $\approx 2^k \in \{64, 128, 256\}$ on random $k$-subspaces).
- **Panel 2 (Prime-Degree Binary Curves):**
  - Exact pair-table $T_2(V) = \{x(\pm P_i \pm P_j) : P_i, P_j \in B(V)\}$ computed via exact binary Montgomery-batched EC addition; exact $m = 2$ decomposition probability $p_2(V) = |T_2(V)| / N_x$ where $N_x = (\#E - 2)/2$; ground-truth $m = 2$ per-relation cost:
    - Pair-table (`pt`): $C_{\text{pt},2}(V) = 1 / p_2(V)$ lookups/relation (plus setup $B(V)^2$ adds charged in E2E).
    - Algebraic $S_3$: solving $S_3(x_1, x_2, x_R) = (x_1 x_2)^2 + x_R^2(x_1 + x_2)^2 + x_R x_1 x_2 + b = 0$ over $x_1 \in V$ costs $|V| = 2^k$ quadratic field tests per target $R$, giving $C_{\text{alg},2}(V) = 2^k / p_2(V)$ field tests/relation.
    - Cardinality-normalized $m = 2$ yield: $\tilde{y}_2(V) = p_2(V) / (|B(V)|^2 / N_x)$ (pure structural yield free of $|B(V)|$ size fluctuation!).
  - Exact $m = 3$ evaluation on `64` fresh targets per pool using $T_2(V)$: hit rate $p_3(V)$ and cardinality-normalized yield $\tilde{y}_3(V) = p_3(V) / (\frac{2}{3}|B(V)|^3 / N_x)$ (with algebraic $m = 3$ cost scaling by $2^k$ over `pt`).
  - Live verified E2E ECDLP solves on the `4` near-prime-order Koblitz curves (`n in {13, 17, 19, 23}`, `4` fresh targets/curve): `ic_ridge_alg_s3`, `ic_ridge_pt`, `random_pt`, and matched $\langle -1, \tau \rangle$ Koblitz Pollard $\rho$ (with exact signed Union-Find cycle-closure linear algebra mod $r$ and `[k_rec]G == Q` verification on `100%` of solves!).
- **Panel 3 (Prime-Field `E(F_p)` Analog):**
  - `24` prime-order curves $y^2 = x^3 + a x + b$ over $\mathbb{F}_p$ (`6` curves each at `12, 14, 16, 18b`; `3` train + `3` holdout per bit-length).
  - Matched factor-base size $B_0 = \lfloor 0.5\sqrt{p} \rfloor$ across all $M = 64$ candidates (`16` `x_interval`, `16` `ap_flat`, `16` `residue_set`, `16` `random_subset`).
  - Exact pair-table $T_2(B)$ via Montgomery-batched prime-field EC additions, giving exact $m = 2$ yield $p_2(B) = |T_2(B)| / ((N-1)/2)$ and cost $C_2(B) = 1 / p_2(B)$.
  - `96/96` live verified E2E solves (`24` curves $\times$ `4` arms: `ic_ridge_m2`, `random_fb_m2`, `hand_rule_m2`, `pollard_rho_w16` with $W = 16$ cycle-free Brent walks), every solve checked `[k_rec]G == Q`.

### 2.3 Exact Gated Ridge / Log-Linear Model & Zero-Leakage Protocol
- Target: $y = \ln(\text{cost})$ (or $\ln(1/\tilde{y})$ for cardinality-normalized yield).
- Feature standardization $(\mu_j, \sigma_j)$ is fit **strictly on training pools/curves** and frozen before touching any holdout curve/pool.
- Ridge regularization $\lambda \in \{10^{-3}, 10^{-2}, 10^{-1}, 1, 10, 100\}$ is selected via inner cross-validation **strictly inside the training set**.
- Gating rule: `ic-ridge-gated` activates learned selection iff inner-CV $R^2_{\text{CV}} > 0.05$; otherwise it declines selection (falls back to random baseline). Both gated and ungated selections are logged.
- A/A calibration: (i) `5` independent training-label permutation nulls (`aa_perm_null`) verifying null distribution of OOS $R^2$, Spearman $\rho_S$, and top-1/mean ratio; (ii) split-half calibration (`aa_split_half`) verifying $|A_1/A_2 - 1| \le 0.03$.

---

## 3. Invalidation & Stopping Criteria

1. Any irreducible polynomial fails Rabin's irreducibility test, or any subfield element fails $x^{2^k} = x$.
2. Any curve point fails the curve equation, any Koblitz $\tau(G) \ne [\lambda_\tau]G$, or any E2E ECDLP solve fails `[k_rec]G == Q`.
3. Panel 1 positive control fails `< 100%` (`< 30/30`) subfield selection or `< 10x` real cost drop.
4. Any `sorry`, custom `axiom`, or `native_decide` appears in `lean/LearnedFbSelectionAudit.lean`.
5. Any modification to `SEEDS.json` after Commit 1 or `commit_dirty: true` in the final `benchrec` record.
