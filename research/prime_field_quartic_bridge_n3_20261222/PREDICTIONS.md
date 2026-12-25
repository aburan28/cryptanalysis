# PREDICTIONS: QUARTIC-ISOGENY-BRIDGE-N3-20261222

- **Experiment ID:** `QUARTIC-ISOGENY-BRIDGE-N3-20261222`
- **Frozen Date:** `2026-12-22`
- **Status:** Pre-registered before running implementation/measurements. Every quantitative prediction is tagged `[pcc:unverified]`.

## Hypotheses & Quantitative Predictions

- **H0 (Obstruction — automorphism-trivial dominance):** Smooth plane quartics matching $L(C) = T^6 - t_E T^3 + q^3$ (and especially odd-$t_E$ non-hyperelliptic quartics) are generically automorphism-trivial (`|Aut_{F_q}(C)| = 1`, `|Inv_{F_{q^3}}(C)| = 0`), because the locus of smooth plane quartics with $|\mathrm{Aut}| \ge 2$ has codimension $\ge 2$ in the 6-dimensional moduli space $\mathcal{M}_3$ `[pcc:unverified]`.
  - **P1:** At `q = 5` and `q = 7`, the fraction of audited matched odd-$t_E$ smooth plane quartics with `|Aut_{F_q}(C)| >= 2` or `|Inv_{F_{q^3}}(C)| >= 1` is **`< 20%`** (expected `< 5%` at `q = 7`) `[pcc:unverified]`.
  - **P2:** Ciani $V_4$ smooth plane quartics factor $\mathrm{Jac}(C) \sim E_1 \times E_2 \times E_3$ over $\mathbb{F}_q$; their $L$-polynomials rarely hit the simple ordinary non-subfield $P_E(T^3)$ slice (since $t_1 + t_2 + t_3 = 0$ and $t_1^2 + t_2^2 + t_3^2 = 6q$ restricts the trace to $t_E = t_1 t_2 t_3$), and cannot provide a generic cover for arbitrary odd-$t_E$ targets `[pcc:unverified]`.
  - **P3:** For every matched curve in the slice, $\#\mathrm{Jac}(C)(\mathbb{F}_q) = q^3 + 1 - t_E = \#E(\mathbb{F}_{q^3})$ and $\gcd(\#\mathrm{Jac}(C)(\mathbb{F}_q), \#E(\mathbb{F}_{q^3})) = q^3 + 1 - t_E$ identically `[pcc:unverified]`.
  - **P4 (Positive Control):** Every planted smooth Ciani $V_4$ quartic at $q \in \{3, 5, 7\}$ achieves `|Aut_{F_q}(C)| >= 4`, `|Inv_{F_q}(C)| >= 3`, and exact $L(C) = L(E_1) L(E_2) L(E_3)$ `[pcc:unverified]`.

- **H1 (Falsifier — hidden automorphism/cover enrichment):** At least one $q \in \{3, 5, 7\}$ shows `>= 20%` of audited matched odd-$t_E$ smooth plane quartics carrying an $\mathbb{F}_q$-automorphism or $\mathbb{F}_{q^3}$-rational involution (`|Aut_{F_q}(C)| >= 2` or `|Inv_{F_{q^3}}(C)| >= 1`), OR a Ciani $V_4$ / $C_3$ cover beats `cyclefree_pollard_rho` on cold $\mathbb{F}_q$ DLP ops `[pcc:unverified]`.
