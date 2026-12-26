# Pre-Registered Predictions (`PRIME-KANGAROO-GPR-CHEON-INTERVAL-20261225`)

All thresholds and expected ranges below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Panel 1 — Live Cheon `d | (N-1)` Sub-Rho Positive Control):** Across all `21` prime-order curves (`16..28b`) and `84/84` (`100.0%`) verified `[k_rec]G == Q` solves, exact 2-stage Cheon BSGS achieves genuine sub-rho scaling with `cheon_steps` OLS exponent $\alpha_{\text{steps}} \in [0.30, 0.40]$ and `cheon_ec_ops` OLS exponent $\alpha_{\text{ops}} \in [0.33, 0.44]$ — strictly below matched cold `W = 16` Pollard rho ($\alpha_{\text{rho}} \in [0.46, 0.55]$) — beating cold Pollard rho by `2x..30x` in Cheon steps (and `> 2x` in raw EC ops at `24..28b`) as $N$ scales `16 -> 28b` (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any failed `[k_rec]G == Q` solve, or Cheon `steps` OLS slope $\ge 0.45$, or failure to beat cold rho by `>= 2x` at `28b` `[pcc:unverified]`.

- **P2 (Panel 2 — Bounded-Interval Constant Hierarchy & `O(1)`-RAM Separation):** Across all `768/768` (`100.0%`) verified `[k_rec]G == Q` solves (`8` prime-order `24..32b` curves $\times$ `4` widths $W \in \{2^{12}, 2^{16}, 2^{20}, 2^{24}\}$ $\times$ `6` targets $\times$ `4` solvers), the pooled normalized step constant $S / \sqrt{W}$ obeys the strict textbook hierarchy:
  $$\text{bsgs\_centered\_negation } (\approx 1.00) < \text{gpr\_equivalence\_kangaroo } (\in [1.28, 1.55]) < \text{four\_kangaroo } (\in [1.62, 1.86]) < \text{pollard\_2kangaroo } (\in [1.90, 2.25])$$
  while all three kangaroo solvers maintain `O(1)` DP-table memory (`< 8 KiB` peak across $W = 2^{12}..2^{24}$) versus `O(sqrt(W))` RAM for BSGS (`[pcc:unverified]`).
  - *Falsification of hierarchy:* If `gpr_equivalence_kangaroo` fails to beat `four_kangaroo`, or `four_kangaroo` fails to beat `pollard_2kangaroo`, on pooled $S / \sqrt{W}$ or at $W = 2^{24}$ `[pcc:unverified]`.

- **P3 (Panel 2 — Universal $\Omega(\sqrt{W})$ Scaling Lock):** Across $W \in \{2^{12}, 2^{16}, 2^{20}, 2^{24}\}$, ALL FOUR cold bounded-interval solvers (`bsgs_centered_negation`, `gpr_equivalence_kangaroo`, `four_kangaroo`, `pollard_2kangaroo`) lock tightly onto OLS scaling exponent $\alpha_W \in [0.47, 0.53]$ (centered on `0.500`), confirming zero sub-$\sqrt{W}$ escape (`[pcc:unverified]`).
  - *Falsification of barrier / positive lead:* Any cold bounded-interval solver achieving OLS scaling exponent $\alpha_W < 0.45$ across $W = 2^{12}..2^{24}$ with `100%` verified solves `[pcc:unverified]`.

- **P4 (Panel 3 — Short-Exponent Indistinguishability Barrier):** Across `24` prime-order `16..24b` curves (`16,384` strictly distinct $W = N^{0.50}$ points and exhaustive distinct $W = N^{0.25}$ points vs matched full-range points), all `6` coordinate statistics (mean/variance of $x(Q)/p$, LSB/MSB parity, Legendre symbol $(x(Q)|p)$, 16-bin histogram $\chi^2$, two-sample KS distance, and $m = 2$ small-$x$ smoothness hit rate) show **`100%` indistinguishability** with `max |pooled Z| < 2.5` (targeting `< 2.0`) on `W = N^{0.50}` and `max |pooled Z| < 2.5` on `W = N^{0.25}`, while the linear-map positive control triggers at `|Z| > 100 sigma` (`[pcc:unverified]`).
  - *Falsification of null / positive lead:* Any coordinate statistic exceeding `|pooled Z| >= 3.5` on genuine prime-order $E(\mathbb{F}_p)$ short-exponent points `[pcc:unverified]`.

- **P5 (Panel 4 — Constructive Lean 4 Formalization):** `lean/KangarooGprCheonInterval.lean` builds cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 55` constructive proved theorems, `0 sorry`, zero external dependencies, and standard axioms only (`[pcc:unverified]`).
