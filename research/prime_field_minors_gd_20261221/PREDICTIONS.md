# Pre-Registered Predictions (`MINORS-GUESS-AND-DETERMINE-20261221`)

Frozen before any measurement on branch `research/prime-minors-guess-determine-20261221` `[pcc:unverified]`.

- **P1 (exact Riemann-Roch zero-minor equivalence):** On all 4 prime-order curves and both $n \in \{3, 4\}$, `planted_low_rank_control` fires on $100\%$ of planted collinear/quartic zero-sum tuples ($0$ false negatives) and $0\%$ of non-zero-sum tuples ($0$ false positives), and every relation accepted by either minor arm satisfies $\sum_{i=1}^n P_i = O$ in $E(\mathbb{F}_p)$ `[pcc:unverified]`.
- **P2 (Pollard rho baseline scaling):** `cyclefree_pollard_rho` recovers $20/20$ targets on all 4 rungs with $0$ fruitless 2-cycles and an OLS scaling exponent $\hat{\alpha}_{\text{rho}} \in [0.40, 0.65]$ in $\log_2(\text{charged ops})$ vs $\log_2(r)$ `[pcc:unverified]`.
- **P3 (minor-arm scaling exponents):** Both `minors_cofactor_scan` and `minors_guess_determine_direct` have lower $95\%$ CI scaling exponents $\ge 0.85$ (point estimates near $1.00$ for target-hit search over $\binom{|B|}{n-1} \approx r$ tuples) for both $n = 3$ and $n = 4$ `[pcc:unverified]`.
- **P4 (incremental cofactor constant factor only):** `minors_guess_determine_direct` reduces per-tuple constant work relative to `minors_cofactor_scan` (ratio $< 1.0$) via $(n-1)$-minor cofactor reuse, while keeping an indistinguishable scaling exponent (gap $\le 0.10$) `[pcc:unverified]`.
- **P5 (rho dominates at $\ge 18$ bits & A/A control):** At both $18$ and $20$ bits, `cyclefree_pollard_rho` requires strictly fewer total charged $\mathbb{F}_p$ operations than both minor arms (for both $n = 3$ and $n = 4$ and under both inversion-cost models), and the A/A replicate agrees within $0.15$ in $\log_2$ median op ratio `[pcc:unverified]`.

## Falsifier

Either `minors_cofactor_scan` or `minors_guess_determine_direct` achieves an upper $95\%$ CI scaling exponent $< 0.50$ OR beats `cyclefree_pollard_rho` in total charged $\mathbb{F}_p$ operations on prime-order $E(\mathbb{F}_p)$ at $\ge 18$ bits.
