# Pre-Registered Quantitative Predictions — `BANDED-2CORE-COLG-PIVOT-20261221`

Frozen in Commit 1 prior to implementation and measurement `[pcc:unverified]`.

## Part A Predictions (`LEAD-ICE-two-core-colg-pivot-extraction`)

1. **P1 — Exact Blind Scalar Parity (`100%` Recovery Without Coupon-Collector Singletons):**
   Across all `10` cells ($|\mathcal{B}| \in \{256, 512, 1024, 2048, 4096\} \times m \in \{2, 3\}$ `[pcc:unverified]`, `20` seeds/cell = `200` blind $[x_{\text{secret}}]G = Q$ streams `[pcc:unverified]`), `streaming_2core_colg_pivot` (both Markowitz-RREF and Sparse Wiedemann on $A_{\text{2core}}$) and `full_saturation_coupon_collector` (`rank == |B| + 1`) will achieve `200 / 200` (`100%` `[pcc:unverified]`) exact curve-verified $[x_{\text{rec}}]G = Q$ recovery with $x_{\text{rec}} = x_{\text{secret}}$.
2. **P2 — Percolation vs Coupon-Collector Trial Reduction Growing with $|\mathcal{B}|$:**
   - Under `full_saturation_coupon_collector` (`rank == |B| + 1`), every factor-base vertex must be hit at least once, requiring $\mathbb{E}[M_{\text{full}}] \approx \frac{1}{m} |\mathcal{B}| H_{|\mathcal{B}|}$ accepted relations (growing superlinearly as $|\mathcal{B}| \ln |\mathcal{B}|$).
   - Under `streaming_2core_colg_pivot`, stopping occurs at the random graph/hypergraph dependency threshold ($\approx 0.45 |\mathcal{B}| \dots 0.60 |\mathcal{B}|$ accepted relations for $m = 2$, and the $3$-hypergraph $2$-core rank percolation threshold $\approx 0.92 |\mathcal{B}| \dots 1.05 |\mathcal{B}|$ for $m = 3$ `[pcc:unverified]`).
   - Consequently, the cold trial reduction ratio $\text{trials}_{\text{full}} / \text{trials}_{\text{2core}}$ will exceed `1.8x` `[pcc:unverified]` at $|\mathcal{B}| = 256$, clear the `1.5x` `[pcc:unverified]` falsifier threshold in every $|\mathcal{B}| \ge 1024$ cell (reaching $\ge 2.4\times$ `[pcc:unverified]` for $m = 3$ and $\ge 5.0\times$ `[pcc:unverified]` for $m = 2$ at $|\mathcal{B}| \ge 1024$), and exceed `3.0x` `[pcc:unverified]` for $m = 3$ and `3.5x` `[pcc:unverified]` pooled geometric mean at $|\mathcal{B}| = 4096$.
3. **P3 — Active $2$-Core Matrix Compression & Sparse $\mathbb{F}_r$ Linear-Algebra Speedup:**
   At $M_{\text{2core}}$, degree-$\le 1$ leaf peeling will compress the active factor-base columns to $|\mathcal{B}_{\text{2core}}| / |\mathcal{B}| < 0.25$ `[pcc:unverified]` for $m = 2$ and $|\mathcal{B}_{\text{2core}}| / |\mathcal{B}| \in [0.65, 0.82]$ `[pcc:unverified]` for $m = 3$, cutting $\mathbb{F}_r$ linear-algebra operations by $> 10\times$ `[pcc:unverified]` at $|\mathcal{B}| = 4096$ relative to full-rank echelon saturation.

## Part B Predictions (`LEAD-ICE-banded-relation-graph` / `G33-010`)

4. **P4 — `windowed_banded_filter` Width-Acceptance Penalty Dominates $O(|\mathcal{B}| w^2)$ Banded Solve:**
   Restricting $m = 2$ relations to interval bandwidth $w \in \{8, 16, 32\}$ `[pcc:unverified]` keeps pivot row width $\le w$ with zero fill-in outside $[c, c + w)$ ($O(|\mathcal{B}| w^2)$ $\mathbb{F}_r$ ops), verified by `planted_banded_oracle` (`100%` exact recovery). However, in cold solving, per-trial acceptance drops by $\frac{w - 1}{|\mathcal{B}| - 1} \le \frac{w}{|\mathcal{B}|}$, causing `windowed_banded_filter` to cost **more** cold trials than `unconstrained_2core_ic` whenever $w \ll |\mathcal{B}|$ and $> 20\times$ `[pcc:unverified]` more total $\mathbb{F}_p + \mathbb{F}_r$ operations than matched `pollard_rho` across all $(p, |\mathcal{B}|, w)$ cells.
5. **P5 — `known_rhs_handle_menu` Isolates the Target-Handle Closure Wall ($\ge \sqrt{\#E}$):**
   While precommitting $P_{j+2} = P_j + P_{j+1}$ eliminates $> 99\%$ `[pcc:unverified]` of factor-base relation collection and reduces factor-base elimination to $O(|\mathcal{B}|)$ $\mathbb{F}_r$ operations, closing the blind target $Q$ into $\mathcal{B}$ via cold $m = 2$ chord extraction still requires $\approx r / (2|\mathcal{B}|)$ curve trials ($|\mathcal{B}| + r / (2|\mathcal{B}|) \ge \sqrt{2r}$), remaining strictly above matched `pollard_rho` ($> 3.0\times$ rho `[pcc:unverified]`) across every $(p, |\mathcal{B}|)$ cell.
