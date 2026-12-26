# Pre-Registered Protocol: Shoup (1997) GGM vs Non-Generic Coordinate-Steered Adaptive Strategies on Prime-Order `E(F_p)` (`PRIME-SHOUP-GGM-ADAPTIVE-NON-GENERIC-AUDIT-20261225`)

- **Study ID:** `PRIME-SHOUP-GGM-ADAPTIVE-NON-GENERIC-AUDIT-20261225`
- **Spec ID:** `EXP-PSGN-001`
- **Wave:** Wave 72B
- **Branch:** `research/prime-shoup-ggm-adaptive-nongeneric-20261225`
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; deterministic `splitmix64-v1` streams)
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

## 1. Scientific Question

Shoup (1997) and Nechaev (1994) proved that any *generic* algorithm given only opaque group handles $\sigma : \mathbb{Z}/N\mathbb{Z} \to \{0,1\}^b$ solves the prime-order discrete logarithm problem with probability at most $q(q - 1)/(2N)$ in $q$ group queries, forcing $\Omega(\sqrt{N})$ queries for constant success probability. Real prime-field elliptic curves $E(\mathbb{F}_p)$ are strictly **non-generic** because an adversary sees concrete finite-field coordinates $(x(P), y(P)) \in \mathbb{F}_p^2$ rather than random bitstrings.

This preregistered study tests whether concrete $E(\mathbb{F}_p)$ coordinates violate Shoup's $q(q-1)/(2N)$ collision law under **non-generic coordinate-steered adaptive strategies** that actively steer group additions using coordinate properties unavailable in Shoup's GGM, contrasted against (a) a true zero-dependency bijective Shoup opaque-handle oracle and (b) three structure-preserving non-generic positive controls that genuinely shatter Shoup's bound.

## 2. Three-Panel Experimental Design

### Panel 1 — Positive Controls: Exact Shoup Opaque-Handle Oracle Calibration vs Structure-Preserving Non-Generic Escapes (`14..24b`)

1. **Control 1A (Exact Shoup Opaque-Handle Oracle Calibration):**
   - Implement a true zero-dependency Shoup GGM oracle via a cycle-walking 6-round keyed Feistel PRP $\sigma : \mathbb{Z}/N\mathbb{Z} \to \mathbb{Z}/N\mathbb{Z}$ (exact mathematical bijection, verified in unit tests).
   - Across prime orders $N$ of bit-lengths $b \in \{14, 16, 18, 20, 22, 24\}$ and query budgets $q = \lfloor c \sqrt{N} \rfloor$ for $c \in \{0.25, 0.50, 1.00, 1.50, 2.00\}$ (`1,000` independent trials per `(b, c)` point = `30,000` total trials), run generic linear-form queries `(a_i, b_i) -> sigma(a_i + b_i k mod N)` with distinct slopes `b_i`, verify exact key recovery on every collision, and verify `100.0%` statistical compliance with Shoup's ceiling $\min(1, q(q-1)/(2N))$ (one-sided excess `Z < 2.0` and Clopper-Pearson 95% lower bound `<= q(q-1)/(2N)`) plus tight match to the birthday law $1 - \exp(-q(q-1)/(2N))$ (`[pcc:unverified]`).

2. **Control 1B (Non-Generic Escapes Shattering Shoup's Bound & Real-vs-Opaque Parity):**
   - **1B-1 Additive $(\mathbb{F}_p, +)$ Escape (`14..24b`):** `100` trials per bit-size (`600` total) recovering $k = Q \cdot g^{-1} \bmod p$ in **$q = 1$** query (`100.0%` exact recovery), shattering Shoup's bound ($0$ at $q=1$; $1/N$ for $q=2$ inputs, shatter factor $N > 10^6\times$ at `20..24b` and $> 10^7\times$ at `24b`) (`[pcc:unverified]`).
   - **1B-2 Multiplicative $\mathbb{F}_p^*$ Safe-Prime Subgroup Index Calculus (`16..24b`):** `10` targets per bit-size (`50` total) on prime-order subgroup $r = (p-1)/2 \subset \mathbb{F}_p^*$ using non-generic small-prime integer smoothness relations and exact Gaussian elimination mod $r$ (`100.0%` verified $g^{k_{\text{rec}}} \equiv Q \pmod p$), demonstrating non-generic sub-$\sqrt{r}$ query scaling and shattering $q(q-1)/(2r)$ at `22..24b` (`[pcc:unverified]`).
   - **1B-3 Static $d$-Power Auxiliary-Input Oracle $(G, [k]G, [k^d]G)$ on $E(\mathbb{F}_p)$ (`16..24b`, Brown–Gallant / Cheon):** `2` prime-order curves per bit-size with $d \mid (N-1)$, $d \approx N^{1/3}$, `5` targets per curve (`50` total). Run live two-phase Cheon BSGS in $O(\sqrt{N/d} + \sqrt{d}) = O(N^{1/3})$ oracle queries (`100.0%` verified $[k_{\text{rec}}]G = Q$), verifying OLS query slope near `0.333` and a widening power-law shatter factor against Shoup's $q(q-1)/(2N)$ across `16..24b` (`[pcc:unverified]`).
   - **1B-4 Real $E(\mathbb{F}_p)$ vs Shoup Opaque-Handle Parity (`14..20b`):** `2` cold prime-order curves per bit-size (`8` curves), `100` paired trials/curve (`800` real vs `800` Shoup) under identical plain `W = 16` Pollard $\rho$ and `50` paired trials/curve (`400` real vs `400` Shoup) under identical `BSGS`, verifying `ratio in [0.95, 1.05]` and `max |Z| < 2.0` (`[pcc:unverified]`).

### Panel 2 — Live Audit of `6` Non-Generic Coordinate-Steered Adaptive Strategies on Cold Prime-Order `E(F_p)` (`14..20b`)

Across `12` cold prime-order $E(\mathbb{F}_p)$ curves (`3` per bit-size for $b \in \{14, 16, 18, 20\}$, non-anomalous $N \neq p$, $j \notin \{0, 1728\}$) and `20` random targets per curve (`240` targets total), benchmark `2` generic baselines and `6` genuinely non-generic coordinate-steered strategies (`100.0%` verified $[k_{\text{rec}}]G = Q$, counting EVERY curve addition honestly):

- **Baselines:**
  - `generic_rho_neg_w16`: pure generic `W = 16` $\langle -1 \rangle$-quotient Pollard $\rho$ (expected $T_{\text{coll}}/\sqrt{N} \approx 0.93$).
  - `generic_rho_plain_w16`: pure generic `W = 16` full-point Pollard $\rho$ (expected $T_{\text{coll}}/\sqrt{N} \approx 1.30$).
- **Six Non-Generic Coordinate-Steered Strategies (impossible in Shoup's GGM):**
  1. `greedy_min_x_walk`: evaluate $r = 4$ candidates $P + S_j$, advance to $\arg\min_j x(P + S_j) \bmod p$.
  2. `lsb_zero_forcing_walk`: evaluate $r = 4$ candidates $P + S_j$, advance to $\arg\max_j \mathrm{ctz}(x(P + S_j))$.
  3. `hamming_min_x_walk`: evaluate $r = 4$ candidates $P + S_j$, advance to $\arg\min_j \mathrm{popcount}(x(P + S_j))$.
  4. `qr_legendre_steered_walk`: inspect exact Legendre symbol $(x(P) \mid p)$ and $x(P) \bmod 16$ to steer a 32-class full-point walk (`1` EC addition + Legendre evaluation per step).
  5. `x_diff_beam_walk`: width-4 beam search expanding $r = 2$ candidates per state, retaining top-4 states minimizing cyclic $|x(P) - x(Q)|$ while caching every evaluated point for birthday collisions (also logging trivial diamond collisions $b_1 \equiv b_2$).
  6. `smooth_x_biased_walk`: evaluate $r = 4$ candidates $P + S_j$, advance to $\arg\max_j (v_2 + v_3 + v_5 + v_7)(x(P + S_j))$.

### Panel 3 — Adaptive $q$-Query Win-Probability Envelope vs Shoup Bound (`12..18b`) & Exact Linear-Form Collision Counting

Across $b \in \{12, 14, 16, 18\}$ (`5` cold prime-order curves $\times$ `200` targets = `1,000` cold targets per bit-size = `4,000` targets total), run `generic_rho_plain_w16` and all `6` non-generic coordinate-steered strategies up to $q_{\max} = \lfloor 1.50 \sqrt{N} \rfloor$ curve-addition queries, measuring exact empirical $\Pr[\text{win in } \le q]$ at $q = \lfloor c \sqrt{N} \rfloor$ for $c \in \{0.25, 0.50, 1.00, 1.50\}$, counting exact nontrivial linear-form collisions (`b_i != b_j`, verified $[k_{\text{rec}}]G = Q$) and trivial collisions (`b_i == b_j`), and verifying that EVERY strategy obeys Shoup's ceiling $\Pr[\text{win in } \le q] \le q(q-1)/(2N)$ within binomial sampling noise (`max Z_excess < 2.0`).

## 3. Machine-Checked Formalization (Zero-Dep Core Lean 4 `v4.34.1`)

`lean/ShoupGgmAdaptiveNonGeneric.lean` (zero external dependencies, `>= 65` constructive theorems, `0 sorry`, `0` custom axioms, `0` `native_decide`, `lake build < 15 s`) formalizes:
1. `unique_linear_collision_root`: distinct linear forms $(a_1, b_1), (a_2, b_2)$ with $b_1 \not\equiv b_2 \pmod N$ (prime $N$) collide on at most $1$ key $k \in \mathbb{Z}/N\mathbb{Z}$.
2. `shoup_union_collision_card_le` & adaptive transcript equivalence: across $q$ adaptive linear queries, colliding keys have cardinality $\le q(q-1)/2$.
3. `shoup_1997_sqrt_lower_bound`: $2 \cdot \#\text{Wins} \le q(q-1)$, forcing $q > \lfloor \sqrt{N} \rfloor$ for $\ge 1/2$ win probability.
4. Multi-candidate greedy steering query inflation & quadratic trajectory pair loss (`r`-candidate selection costs `r * t` queries for `t` steps; trivial beam diamond collisions yield `0` key information).
5. Additive $(\mathbb{F}_p, +)$ `q = 1` escape and degree-$d$ polynomial root / Cheon $O(N^{1/3})$ escape beating Shoup's $\Omega(N^{1/2})$ lower bound.

## 4. Invalidation & Quality Gates
- Rust crate: zero external crates, `#![forbid(unsafe_code)]`, `cargo clippy --all-targets -- -D warnings` (`0` warnings), `cargo test --release` `< 2 s`.
- Clean-tree `benchrec.py` run: `commit_dirty: false`, `wall_s < 20 s`.
- Otto audit: `otto audit --reverify` (`exit 0`, `status: accept`) and `otto lint-prose REPORT.md` (`exit 0`).
- Visuals: `REPORT.svg` and `REPORT.pdf`, both `< 64 KiB`.
- Prepush gate: `python3 tools/prepush_research_gate.py --base origin/main` (`STATUS: OK`).
