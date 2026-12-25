# ISOGENY-WALK-RHO-20261222 — Frozen Protocol

## Research Question
Earlier automorphism-rho studies (`#3171`, `#3358`, `#3362`, `#3364`, `#3367`, `#3368`) established exact $\sqrt{|\mathrm{Aut}(E)|}$ step reductions on special curves ($j=0$: $\mu_6$, $j=1728$: $\mu_4$). Generic ordinary curves have $|\mathrm{Aut}(E)| = 2$ ($\{\pm 1\}$).

For an ordinary $j \notin \{0, 1728\}$ elliptic curve $E(\mathbb{F}_p)$ with small rational $\ell$-torsion ($\ell \in \{2, 3\}$, cofactor $\ell \mid \#E(\mathbb{F}_p)$) and prime-order subgroup $E(\mathbb{F}_p)[r]$ of order $r$, transporting $(G, Q) \mapsto (\varphi(G), \varphi(Q))$ via a Vélu $\ell$-isogeny $\varphi: E \to E' = E/\langle T \rangle$ preserves the discrete logarithm $x$ satisfying $Q = [x]G$.

Does running **simultaneous/alternating $E + E'$ walks** with cross-curve $\varphi$-mapping into a shared distinguished-point table (or transporting once to $E'$) produce any extra collision-class equivalence or constant-factor step/wall-clock reduction beyond single-curve `cyclefree_pollard_rho` ($W=16$, negation equivalence), once full Vélu map cost is charged?

## Arms
All three arms share the same $W=16$ deterministic $r$-adding walk step table, negation equivalence ($P \sim -P$), distinguished-point (DP) table mechanics, and cycle-escape rule:

1. **`rho_neg_single`** (baseline): Single-curve $W=16$ negation-equivalent Pollard rho on $E$.
2. **`rho_velu_transport_only`**: Transport $(G, Q) \mapsto (\varphi(G), \varphi(Q))$ once via Vélu $\ell$-isogeny to $E' = E/\langle T \rangle$, then run `rho_neg_single` on $E'$. Tests whether the isogenous curve $E'$ differs from $E$.
3. **`rho_iso_dual_walk`**: Alternating dual-curve walk on $E$ and $E'$ with cross-curve Vélu mapping $\varphi(P)$ into a shared DP table keyed on the canonicalized $x$-coordinate on $E'$. Full Vélu evaluation ops (`velu_evals`, `field_muls`) and wall-clock `ns/solve` are charged for the initial transport and for every $\varphi$ evaluation performed on the $E$ walk.

## Curve Family & Bit Sizes
- Ordinary curves $E: y^2 = x^3 + ax + b$ over prime fields $\mathbb{F}_p$ with:
  - $j(E) \notin \{0, 1728\}$ ($a \neq 0$, $b \neq 0$, $\Delta \neq 0$),
  - ordinary Frobenius trace $t = p + 1 - \#E(\mathbb{F}_p) \not\equiv 0 \pmod p$,
  - group order $\#E(\mathbb{F}_p) = \ell \cdot r$ with $\ell \in \{2, 3\}$ and prime $r$,
  - rational $\ell$-torsion point $T \in E(\mathbb{F}_p)$ of exact order $\ell$,
  - generator $G \in E(\mathbb{F}_p)[r]$ of exact prime order $r$.
- Subgroup order bit lengths: $b \in \{16, 18, 20, 22\}$ bits, tested for both $\ell = 2$ and $\ell = 3$ (8 curves total).
- Distinguished-point bit widths scale with subgroup size: `dp_bits = 4` (16-bit), `5` (18-bit), `6` (20-bit), `7` (22-bit).

## Streams & Sample Size
- Two independent deterministic blind streams: **Stream A** and **Stream A'**.
- $n = 200$ blind solves per `(curve, stream, arm)` cell (at least 400 solves per curve/arm pooled across Stream A and Stream A', and 800 solves per bit-size/arm pooled across $\ell = 2, 3$ and both streams).
- Total solves: $8 \text{ curves} \times 2 \text{ streams} \times 3 \text{ arms} \times 200 = 9{,}600$ verified solves.
- Correctness gate: **`100%` `[x]G == Q`** on every single solve across all arms, curves, and streams.

## Primary Metrics & Statistics
- `steps`: total rho walk steps until collision recovery (excluding/including nothing hidden; walk steps counted strictly identically across arms).
- `velu_evals`: number of Vélu $\ell$-isogeny point evaluations $\varphi(P)$ performed per solve.
- `field_muls`: approximate $\mathbb{F}_p$ multiplications charged per solve (including all curve ops and Vélu evaluations).
- `wall_ns`: wall-clock nanoseconds per solve (`std::time::Instant`).
- Ratios vs `rho_neg_single` (matched by curve/stream/instance) with 95% confidence intervals computed via log-ratio normal approximation (and cross-checked by paired ratio mean).

## Explicit Numeric Falsifier (Frozen)
The null hypothesis (that small-degree Vélu $\ell$-isogeny transport/dual-walk provides **no** speedup beyond single-curve negation-equivalent rho) is **falsified** if and only if:

> **`rho_iso_dual_walk` or `rho_velu_transport_only` achieves `< 0.90x` pooled `steps` AND `< 0.95x` pooled wall-clock `ns/solve` vs `rho_neg_single` at `20–22` bits (upper 95% CI `< 0.99`) with `100%` `[x]G == Q`.**

If neither arm meets this threshold, the falsifier is **not triggered** (null retained: negative result).

## Provenance & Claim Discipline
- No `PCC-*` IDs will be minted.
- All empirical counts, ratios, exponents, and findings in markdown reports and PR text carry `[pcc:unverified]`.
- These three frozen files (`PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`) will not be modified after Commit 1.
