# Predictions: XEDNI-E8-SHIODA-SURFACE-20261223

All predictions are frozen in Commit 1 prior to implementing the benchmark suite or collecting measurements.

- **P1 (Falsifier NOT triggered — asymptotic $k = 9$ non-isotrivial lift exponent $\alpha_9 \approx 1.00 \gg 0.50$ and cold ECDLP cost $\Theta(p) \gg \Theta(\sqrt{p})$):**
  Across the post-saturation prime ladder $p \in \{257, 509, 1009, 2003, 4093\}$ ($n > 232$), random independent $k = 9$ tuples on $E(\mathbb{F}_p)$ will NOT admit non-isotrivial rational elliptic surface lifts with $\alpha_9 < 0.50$. Instead:
  - Expected non-isotrivial 9th-section solutions per random $9$-tuple on a split exceptional-frame surface will match the exact $E_8$ non-frame root law $E[\mathrm{sols}] \approx 232 / (n - 1) = \Theta(p^{-1})$ (fitted log-log OLS exponent $\alpha_{9,\mathrm{sol}} \in [0.90, 1.10]$ across $p \in \{257..4093\}$), while hit probability $P_{\mathrm{hit}}(k = 9) \approx 1 - (1 - 1/(n-1))^{232}$ transitions from finite-size pigeonhole saturation at $p \in \{19, 31, 61, 101\}$ ($n < 232$) to $\alpha_{9,\mathrm{hit}} \in [0.75, 1.05] > 0.50$ across $p \in \{257, 509, 1009, 2003, 4093\}$ (and $\ge 0.90$ across $p \in \{1009, 2003, 4093\}$).
  - End-to-end cold blind ECDLP search `xedni_e8_surface_blind_dlp` will scale linearly $\Theta(p^{1.0})$ in charged $\mathbb{F}_p$ multiplications (`total_fpm`), strictly losing to `cyclefree_pollard_rho` ($\Theta(p^{0.5})$) across every $p \in \{509, 1009, 2003, 4093\}$ by a widening ratio growing from $> 3\times$ at $p = 509$ to $> 10\times$ at $p = 4093$.

- **P2 (Exact Jacobian rank census & hidden 2-dimensional Möbius gauge group $G_{\mathrm{gauge}} \cong \operatorname{Aff}_1(\mathbb{F}_p)$):**
   Across all `4` primes $p \in \{101, 257, 509, 1009\}$ and all $k \in \{6, 7, 8, 9, 10\}$:
  1. At the **isotrivial twist locus** $\mathcal{I}(\alpha)$ ($\alpha \in \{0, 1, 7\}$), all $3k$ reduced equations vanish identically with $j(t) = j(E)$, and the $3k \times (2k + 10)$ Jacobian rank collapses identically to **`rank = 4`** (`nullity = 2k + 6`), because only $(da_4, db_4, db_5, db_6)$ appear linearly at $\mathcal{I}(\alpha)$.
  2. At every **smooth $12\text{-}I_1$ non-isotrivial solution**, the free 2D Möbius gauge orbit $t \mapsto \frac{\lambda t}{1 + \mu t}$ forces a 2-dimensional kernel, giving exact Jacobian ranks **`[18, 21, 24, 26, 28]`** (`nullity = [4, 3, 2, 2, 2]`) for $k = [6, 7, 8, 9, 10]$; fixing the 2D gauge ($2k + 8$ columns) gives exact ranks **`[18, 21, 24, 26, 28]`** (`nullity = [2, 1, 0, 0, 0]`), proving $k = 8$ is square ($24 = 24$) and $k = 9$ is overdetermined ($26 < 27$).
  3. At **generic ambient off-solution points**, the Jacobian achieves full matrix rank $\min(3k, 2k + 10) = \mathbf{[18, 21, 24, 27, 30]}$.

- **P3 ($k = 7, 8$ non-isotrivial solvability vs zero ECDLP relation yield on generic $k = 8$):**
  - At $k = 7$, generic $7$-tuples admit $\Theta(p)$ non-isotrivial Möbius orbits (`alpha_7 ~ 0.00`).
  - At $k = 8$, generic $8$-tuples admit $O(1)$ (`1` exceptional-frame orbit whenever $Q_1..Q_9$ are in general position, hit probability $1 - O(1/p) \ge 85\%$ at $p \ge 101$, $\alpha_8 \approx 0.00$), **but** `100%` of smooth $12\text{-}I_1$ $k = 8$ lifts have $8 \times 8$ Shioda $E_8$ Gram matrix $I_8 + J_8$ of **full rank `8` and determinant `9 != 0`**, producing **zero** non-trivial integer linear relations among $P_1, \dots, P_8$.

- **P4 (`100%` JKSSS bounded-height compatibility obstruction & `100%` planted $E_8$ kernel recovery):**
  - **JKSSS law:** `100%` of non-isotrivial $k = 9$ lifts across all primes satisfy $\operatorname{rank}(\langle s_i, s_j \rangle_{E_8}) \le 8$ (`det = 0`) and correspond to an already-holding bounded-integer $E_8$ root relation $3 P_9 + \sum_{j=1}^8 (3 m_j - d) P_j = \mathcal{O}_E$ (`0 / 640` lifts on `jksss_obstruction_ctrl`).
  - **Positive control:** `100%` (`576 / 576`) of `planted_e8_dep_9tuple` surfaces satisfy $\operatorname{rank}(G_{9\times 9}) = 8$, $\det(G_{9\times 9}) = 0$, and recover the exact integer kernel $\sum_{i=1}^9 c_i s_i(t) = \mathcal{O}_{\mathcal{E}} \implies \sum_{i=1}^9 c_i P_i = \mathcal{O}_E$.
