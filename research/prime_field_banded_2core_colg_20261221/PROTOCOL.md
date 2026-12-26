# Frozen Experimental Protocol — `BANDED-2CORE-COLG-PIVOT-20261221`

- **Experiment ID:** `BANDED-2CORE-COLG-PIVOT-20261221`
- **Branch:** `research/prime-banded-2core-colg-20261221`
- **Directory:** `research/prime_field_banded_2core_colg_20261221/`
- **Leads Unified:** `LEAD-ICE-two-core-colg-pivot-extraction` (Part A) and `LEAD-ICE-banded-relation-graph` / `G33-010` (Part B)
- **Status at Commit 1:** Frozen prior to writing any Rust or Lean implementation code or executing any measurement runs `[pcc:unverified]`.

## 1. Scientific Questions

1. **Part A (`LEAD-ICE-two-core-colg-pivot-extraction` — Medium-Scale Streaming `2`-Core + `col_G`-Pivot Extraction):**
   In homogeneous Pure Index Calculus over $\mathbb{Z}/r\mathbb{Z}$ ($r = \#E(\mathbb{F}_p)$ prime) with column ordering $[0, \dots, |\mathcal{B}|-1, \text{col}_G, \text{col}_Q]$ ($\text{col}_G = |\mathcal{B}|$, $\text{col}_Q = |\mathcal{B}| + 1$), as soon as $\text{col}_G$ acquires a leading echelon pivot while $\text{col}_Q$ remains free, all factor-base entries $0 \dots |\mathcal{B}|-1$ in that pivot row vanish identically, certifying $1 + c_Q x_{\text{secret}} \equiv 0 \pmod r$ without waiting for unseen degree-$0$ or degree-$1$ coupon-collector singletons outside the active $2$-core. Across $|\mathcal{B}| \in \{256, 512, 1024, 2048, 4096\}$ `[pcc:unverified]` and factor-base arities $m \in \{2, 3\}$ `[pcc:unverified]` on certified strictly-ordinary prime-order elliptic curves $E(\mathbb{F}_p)$ (`20` seeded blind $[x_{\text{secret}}]G = Q$ streams per cell, `200` streams total `[pcc:unverified]`), by what exact factor does streaming $2$-core peeling + union-find $G$–$Q$ component detection + sparse Markowitz-RREF / Kaltofen–Saunders Sparse Wiedemann `col_G`-pivot stopping reduce cold relation-collection trials, active matrix dimensions, and $\mathbb{F}_r$ linear-algebra operations relative to `rank == |B| + 1` full-saturation coupon-collector stopping on the identical seeded relation streams?
2. **Part B (`LEAD-ICE-banded-relation-graph` / `G33-010` — Cold Width-Bounded & Known-RHS Recurrence Graphs vs Pollard Rho):**
   `G33-010` notes that $|\mathcal{B}| - 2$ linearly independent width-$2/3$ banded factor-base rows allow $O(|\mathcal{B}|)$ treewidth-$2$ elimination instead of $O(|\mathcal{B}|^2)$ sparse Wiedemann, *provided* valid curve-point right-hand sides decomposing into banded factor-base windows can be supplied cold. On certified prime-order curves $E(\mathbb{F}_p)$ across $p \in \{65537, 262147, 1048583\}$ `[pcc:unverified]` and $|\mathcal{B}| \in \{64, 128, 256\}$ `[pcc:unverified]` (`8` seeded blind $[x_{\text{secret}}]G = Q$ challenges per cell, `72` instances per solver arm `[pcc:unverified]`), can either:
   - `(1) windowed_banded_filter` (accepting only relations whose factor-base indices fall inside an interval band $[j, j + w)$ for $w \in \{8, 16, 32\}$ `[pcc:unverified]`, solved via $O(|\mathcal{B}| w^2)$ banded Gaussian elimination with `col_G`-pivot stopping), or
   - `(2) known_rhs_handle_menu` (precommitting a deterministic doubling-addition group recurrence $P_0 = [s_0]G, P_1 = [s_1]G, P_{j+2} = P_j + P_{j+1}$ giving $O(|\mathcal{B}|)$ triangular banded factor-base rows, plus cold target-handle extraction linking blind $Q + [a]G$ into $\mathcal{B}$),
   beat matched `(3) unconstrained_2core_ic` or distinguished-point negation-map `pollard_rho` when full cold $\mathbb{F}_p$ setup + relation/handle collection + $\mathbb{F}_r$ linear algebra are charged end-to-end?

## 2. Curve Certification & Blind Challenge Generation

- **Certified Strictly-Ordinary Non-Special Curve Rule:** For every prime $p$, $E_p / \mathbb{F}_p : y^2 = x^3 - 3x + b$ is deterministically selected at the smallest $b \in \{1, \dots, p-1\}$ satisfying all guards of `OrdinaryCurve::new_certified`:
  1. $p > 5$ prime and $r = \#E_p(\mathbb{F}_p)$ odd prime (verified by exact $O(p)$ Legendre point count),
  2. Non-singular discriminant $\Delta \not\equiv 0 \pmod p$ and excluded $j$-invariants $j(E_p) \notin \{0, 1728\} \pmod p$,
  3. Non-supersingular ($t_E = p + 1 - r \not\equiv 0 \pmod p$) and non-anomalous ($r \neq p$),
  4. Tate non-isogeny to $j \in \{0, 1728\}$ ($4p - t_E^2$ is neither a square nor $3$ times a square),
  5. High MOV embedding degree ($p^k \not\equiv 1 \pmod r$ for $1 \le k \le \min(r-1, 24)$ `[pcc:unverified]`),
  6. Canonical generator $G = (x_G, y_G) \in E_p(\mathbb{F}_p)$ at the smallest $x_G \in [0, p)$ on the curve with $0 < y_G \le (p-1)/2$.
- **Part A Curve Ladder (Constant Smoothness Density $p / |\mathcal{B}| \approx 16$ `[pcc:unverified]`):**
  - $|\mathcal{B}| = 256 \implies p = 4099$ `[pcc:unverified]`
  - $|\mathcal{B}| = 512 \implies p = 8209$ `[pcc:unverified]`
  - $|\mathcal{B}| = 1024 \implies p = 16411$ `[pcc:unverified]`
  - $|\mathcal{B}| = 2048 \implies p = 32771$ `[pcc:unverified]`
  - $|\mathcal{B}| = 4096 \implies p = 65537$ `[pcc:unverified]`
- **Part B Curve Ladder:**
  - $p \in \{65537, 262147, 1048583\}$ `[pcc:unverified]` paired with $|\mathcal{B}| \in \{64, 128, 256\}$ `[pcc:unverified]`.
- **Blind Challenge Generation:** From each frozen 64-bit seed in `SEEDS.json` (expanded via SplitMix64), draw $x_{\text{secret}} \in [2, r - 2]$ uniformly and pass only $(E_p, G, Q = [x_{\text{secret}}]G)$ to every solver arm (`eval_point(E, G, Q)` blind interface; $x_{\text{secret}}$ is withheld from all solvers and checked strictly post-hoc alongside $[x_{\text{rec}}]G == Q$).

## 3. Relation Streams, Solver Arms & Operation Accounting

- **Counted Arithmetic Units:** Every $\mathbb{F}_p$ and $\mathbb{F}_r$ addition/subtraction (`fadd`), multiplication (`fmul`), squaring (`fsqr`), and extended-Euclidean inversion (`finv`) is counted deterministically. Weighted field-multiplication equivalents are $\text{FPM} = \text{fmul} + \text{fsqr} + 10 \cdot \text{finv}$ (`fp_fpm`, `fr_fpm`, `total_fpm = fp_fpm + fr_fpm`), alongside unweighted `total_field_ops`.
- **Cold Pure-IC Chord Relation Stream (`m in {2, 3}`, Zero `O(|B|^2)` Pair Tables):**
  - Factor base $\mathcal{B} = \{P_0, \dots, P_{|\mathcal{B}|-1}\}$ consists of the first $|\mathcal{B}|$ canonical curve points $(x_i, y_i)$ ($0 < y_i \le (p-1)/2$) in ascending $x_i$, indexed by an $O(p)$ direct x-coordinate lookup array ($O(|\mathcal{B}|)$ factor-base storage, zero BSGS pair tables).
  - Precompute a 16-step pseudorandom walk table $W_t = [du_t]G + [dv_t]Q$ ($t \in [0, 15]$ `[pcc:unverified]`, charged to `fp_fpm`). Step $R = [u]G + [v]Q$ immediately after every accepted relation and every `4` `[pcc:unverified]` rejected trials so no two accepted relations share the same walk point.
  - **Arity $m = 2$ trial:** Draw $i_1 \in [0, |\mathcal{B}|)$ and $s_1 \in \{+1, -1\}$ uniformly, compute the secant x-coordinate $x_2 = x(R + s_1 P_{i_1})$ (using batch-64 Montgomery denominator inversion charged honestly to `fp_fpm`), and accept iff $x_2 \in X(\mathcal{B})$ at index $i_2 \neq i_1$, yielding exact curve relation $R + s_1 P_{i_1} - s_2 P_{i_2} = \mathcal{O}_E$ of exact factor-base weight `2` `[pcc:unverified]`.
  - **Arity $m = 3$ trial:** Draw distinct $i_1, i_2 \in [0, |\mathcal{B}|)$ and $s_1, s_2 \in \{+1, -1\}$ (amortizing $R' = R + s_1 P_{i_1}$ across `8` `[pcc:unverified]` choices of $(i_2, s_2)$), compute $x_3 = x(R' + s_2 P_{i_2})$, and accept iff $x_3 \in X(\mathcal{B})$ at $i_3 \notin \{i_1, i_2\}$, yielding exact curve relation $R + s_1 P_{i_1} + s_2 P_{i_2} - s_3 P_{i_3} = \mathcal{O}_E$ of exact factor-base weight `3` `[pcc:unverified]`.
- **Part A Stopping Rules (Identical Seeded Relation Streams):**
  1. `streaming_2core_colg_pivot`: Streaming degree-peeling $2$-core filter (iteratively peeling factor-base columns of degree $\le 1$ and their incident rows) + union-find $G$–$Q$ component tracker + incremental `col_G`-pivot detector. At stopping row $M_{\text{2core}}$, extract and verify $x_{\text{rec}}$ independently via **both** Markowitz-ordered sparse RREF (`fr_ops_markowitz_2core`) and Kaltofen–Saunders Sparse Wiedemann with Berlekamp–Massey over $\mathbb{F}_r$ (`fr_ops_wiedemann_2core`) on the active $2$-core submatrix $A_{\text{2core}}$.
  2. `full_saturation_coupon_collector`: Continues on the exact same seeded stream until incremental echelon rank reaches `rank == |B| + 1` (all $|\mathcal{B}|$ factor-base columns plus $\text{col}_G$ pivoted).
- **Part B Arms ($m = 2$, $p \in \{65537, 262147, 1048583\}$, $|\mathcal{B}| \in \{64, 128, 256\}$):**
  1. `windowed_banded_filter` ($w \in \{8, 16, 32\}$ `[pcc:unverified]`): Cold chord trials accepting only relations with $1 \le |i_1 - i_2| < w$ (interval bandwidth $< w$), solved incrementally by $O(|\mathcal{B}| w^2)$ width-preserving banded Gaussian elimination stopping as soon as $\text{col}_G$ acquires a pivot.
  2. `known_rhs_handle_menu`: Factor base defined by deterministic seed-recurrence $P_0 = [1]G$, $P_1 = [2]G$, $P_{j+2} = P_j + P_{j+1}$ ($j = 0 \dots |\mathcal{B}|-3$, $|\mathcal{B}|$ setup EC additions giving $|\mathcal{B}|$ width-$3$ triangular rows), closed by cold $m = 2$ chord target-handle extraction from $Q + [a]G$ into $\mathcal{B}$ + $O(|\mathcal{B}|)$ banded forward substitution.
  3. `unconstrained_2core_ic`: Matched unconstrained $m = 2$ Pure-IC with `streaming_2core_colg_pivot` stopping.
  4. `pollard_rho`: Distinguished-point negation-map $16$-partition $r$-adding walk on $(E_p, G, Q)$ (`y_can = min(y, p - y)` canonical negation equivalence, distinguished bit mask scaled to $\approx \frac{1}{8}\sqrt{r}$).

## 4. Controls & Pre-Registered Falsifier

- **Positive Control (`planted_banded_oracle`):** Supplies valid width-$w$ banded relations on $(E_p, G, Q)$ directly at unit trial cost ($1$ trial/row) plus $1$ target-handle row into the $O(|\mathcal{B}| w^2)$ banded solver; must recover `100%` exact scalars in $O(|\mathcal{B}| w^2)$ $\mathbb{F}_r$ ops, verifying the banded algebra engine.
- **Negative / A/A Replicate Control (`aa_replicate_control`):**
  1. Re-running identical seeds must produce byte-identical trial counts, matrix dimensions, and operation counts (`0` replay mismatches).
  2. Disjoint A/A seed block (`20` disjoint seeds in `SEEDS.json`) on `full_saturation_coupon_collector` at $|\mathcal{B}| = 1024, m = 3$ `[pcc:unverified]` must stay within $\pm 10\%$ (`100,000 ppm` `[pcc:unverified]`) aggregate trial drift.
- **Pre-Registered Joint Falsifier:**
  The unified hypothesis is **falsified** if **either**:
  1. `streaming_2core_colg_pivot` fails to achieve $\ge 1.5\times$ `[pcc:unverified]` fewer mean cold relation-collection trials than `full_saturation_coupon_collector` (`rank == |B| + 1`) in any cell with $|\mathcal{B}| \ge 1024$ `[pcc:unverified]`, or produces any false scalar (`< 200 / 200` exact $[x_{\text{rec}}]G = Q$), **OR**
  2. Any cold banded-relation construction (`windowed_banded_filter` for $w \in \{8, 16, 32\}$ or `known_rhs_handle_menu` with full cold setup + target-handle extraction charged) achieves mean total $\mathbb{F}_p + \mathbb{F}_r$ operations (`total_fpm` or `total_field_ops`) strictly below matched `pollard_rho` ($< 1.0\times$ rho `[pcc:unverified]`) in any $(p, |\mathcal{B}|)$ cell.
