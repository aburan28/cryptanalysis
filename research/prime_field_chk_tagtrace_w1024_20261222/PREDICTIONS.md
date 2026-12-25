# Predictions: CHK-TAGTRACE-W1024-SWEEP-20261222

Frozen prior to implementation and measurement (`2026-12-22`). All predictions bind against `PROTOCOL.md`.

## P1 — Primary Falsifier Verdict & 256-Bit `W in {8..1024}` Cost Sweep

- **Prediction (`confidence: 0.99`):** **`FALSIFIER-CHK-EC-TAGTRACE-SPEEDUP = FALSE` (NOT triggered).** Across all five batch widths $W \in \{8, 32, 128, 512, 1024\}$ and both replication streams (`Stream A`, `Stream A'`):
  - `plain_batched_affine` amortizes the 256-bit Fermat inversion (`~230–260` `Fe::mul` equivalents) down to $(5 - 3/W)M + 1S + (1/W)I \approx 6.0\text{--}6.3$ mul-equivalents per step at $W \in \{512, 1024\}$, with its `16`-point step table (`1 KiB`) permanently hot in L1d cache (and `plain_batched_affine_aa` within `0.985x–1.015x`).
  - `chk_msb_tag_trace` ($b = 12$, `4096`-entry CHK table) achieves **`0.0000%` unambiguous skip rate** on 256-bit `secp256k1`, executing `1.0000` EC additions per useful step plus per-walker `4096`-entry table lookup and branch overhead, yielding **`1.01x–1.08x` (`>= 1.00x`)** 256-bit `ns` per useful step across $W \in \{8, 32, 128, 512, 1024\}$.
  - `macro_r2_table_walk` ($r^2 = 256$, `16 KiB` table) and `macro_r3_table_walk` ($r^3 = 4096$, `256 KiB` table > L1d) execute `1` visited collision-eligible state per EC addition while suffering progressively larger random-gather cache penalties (`~1.01x–1.06x` for `macro_r2` and `~1.06x–1.25x` for `macro_r3` in raw 256-bit `ns / visited_state`), and **no** arm reaches `< 0.95x` net birthday-adjusted `ns / useful_step` at any $W \in \{8, 32, 128, 512, 1024\}$.

## P2 — $\mathbb{F}_p^*$ Multiplicative CHK Positive Control vs $E(\mathbb{F}_p)$ Collapse

- **Prediction (`confidence: 0.995`):**
  1. **$\mathbb{F}_p^*$ Positive Control (`> 70%` skip rate & real speedup):** In 256-bit $\mathbb{F}_p^*$ with $r = 16$ small CHK multipliers $M_j = 3 + 2j \in [3, 33]$ ($\overline{M} = 18$), the sound interval-carry predictor achieves **`~72%` skip rate at $b = 10$, `~92.5%` at $b = 12$ (`>> 70%`), `~98.1%` at $b = 14$, and `~99.5%` at $b = 16$**, cutting 256-bit `Fe::mul` per useful step from `1.000` to `~0.538` at $b = 12$ (`~0.54x–0.65x` wall `ns / useful_step`) with **`0` trajectory or DP divergences** over `262,144` steps per stream. On `20, 22, 24`-bit safe-prime $\mathbb{F}_p^*$ blind DLP (`192 / 192` verified $g^{x_{\text{rec}}} \equiv h \pmod p$), sieved mixed multipliers $M_j = g^{\alpha_j} h^{\beta_j} \bmod p \le 128$ at $b = 14$ achieve **`> 85%` empirical skip rate** and **`~0.55x–0.65x`** full modular multiplications per solve.
  2. **$E(\mathbb{F}_p)$ Omniscient Oracle Collapse (`0.0000%`):** Even when granted an omniscient precomputation over **all $n - 1$ points** of each `20, 22, 24`-bit curve $E(\mathbb{F}_p)^*$ (both $x$-only and $(x, \operatorname{sign}(y))$ prefixes), `unambiguous_skip_rate` at $b = 12$ (`4096` buckets) collapses to **`0.0000%` (`0` unambiguous buckets)** on every curve.

## P3 — End-to-End `20, 22, 24`-Bit Blind ECDLP Recovery & Skipped-Intermediate Density

- **Prediction (`confidence: 0.99`):**
  - All **`7,680 / 7,680` (`100.0%`)** blind ECDLP instances recover exact verified discrete logarithms `[x_rec]G == Q` via deterministic DP replay.
  - Skipping intermediate points in `macro_r2_table_walk` (`k = 2`) and `macro_r3_table_walk` (`k = 3`) reduces collision density per nominal scalar step to **`0.5000` (`1/2`)** and **`0.3333` (`1/3`)** respectively, inflating `nominal_steps / solve` to **`~1.95x–2.02x`** and **`~2.92x–3.03x`** of `plain_batched_affine` so walk `EC_adds / solve` stays **`~0.97x–1.02x`** (`~1.00x`).
  - Including cold mixed-$(G, Q)$ table construction (`256` points for `macro_r2`, `4096` points for `macro_r3`, `4096` CHK buckets + `256` points for `chk_msb_tag_trace` vs `16` points for `plain_batched_affine`), cold blind ECDLP wall `ns / solve` across `22–24` bits is **`> 1.00x`** (`>= 0.95x` everywhere) across all $W \in \{8, 32, 128, 512, 1024\}$, closing `tag tracing for elliptic-curve rho` in `LEAD-RHO-cheaper-step-primitives` as **`closed_obstructed (cost_model)`**.

## P4 — Lean 4 Formal Obstructions (`lean/ChkTagtraceW1024.lean`)

- **Prediction (`confidence: 1.00`):** Core zero-dependency Lean 4 (`v4.34.1`, `0 sorry`, standard axioms only) formally proves:
  1. A `k`-step macro jump skipping unrecorded intermediates visits and tests only $T$ states ($\binom{T}{2}$ collision pairs, independent of $k$, vs $\binom{k T}{2}$ when intermediates are recorded, with explicit odd-phase missed-crossing theorem and exact $(2T)(2T-1) = 4 T(T-1) + 2T$ identity);
  2. Soundness of CHK integer-multiplication interval containment and `mod p` non-wrapping tag/non-DP certificates in $\mathbb{F}_p^*$ vs unit-step modular-inverse half-field jump (`inv(1) - inv(2) ≡ (p+1)/2 mod p`) and $2$-to-$1$ $y$-sign chord-abscissa splitting ($x(P_+ + S) \neq x(P_- + S)$) on $E(\mathbb{F}_p)$;
  3. Batched affine Montgomery operation dominance (`(5W - 3)M + W S + I` vs `8W M + 3W S` inversion-free mixed Jacobian steps, and zero-skip CHK overhead monotonicity).
