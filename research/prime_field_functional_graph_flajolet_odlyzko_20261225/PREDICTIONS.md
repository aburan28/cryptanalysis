# Pre-Registered Predictions (`PRIME-FUNCTIONAL-GRAPH-FLAJOLET-ODLYZKO-20261225`)

All quantitative thresholds and expected intervals below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Control 1A — Lattès Doubling `[2]P` Exact Bijection):** Across all `24/24` (`100.0%`) prime-order curves (`10..14b`), the complete $N$-vertex functional graph of $P \mapsto [2]P$ exhibits exactly `0` leaves (`0.000%`), `100.0%` cyclic vertices, $\mathbb{E}[\lambda] = 0.000$, $\text{indeg}(v) = 1$ for every vertex ($\text{Var}(\text{indeg}) = 0.000$), `0` non-trivial rho-merges, and exact component count $1 + (N - 1)/\text{ord}_N(2)$ (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any curve with a leaf, non-zero tail, or $\text{indeg}(v) \ne 1$ `[pcc:unverified]`.

- **P2 (Control 1B — $\mathbb{F}_p^*$ Squaring Tree Exact Algebraic Deviation):** Across all `16/16` (`100.0%`) primes (`10..14b`, $2^e \mid (p-1)$, $e \ge 3$), the exact $(p-1)$-vertex graph of $x \mapsto x^2 \bmod p$ exhibits `max_tail == e`, $\mathbb{E}[\lambda] = e - 1 + 2^{-e}$, $|\text{Cyc}| = (p-1)/2^e$, $\Pr[\text{indeg} = 0] = 0.500000$, $\Pr[\text{indeg} = 2] = 0.500000$, `0` vertices with $\text{indeg} = 1$, and `0` vertices with $\text{indeg} \ge 3$ (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any deviation from exact integer identities on any of the `16` primes `[pcc:unverified]`.

- **P3 (Control 1C — Uniform Random Mapping Flajolet–Odlyzko Calibration):** Across `768` full uniform random mappings (`32` per curve across `24` orders `10..14b`), mean normalized ratios fall in `[0.95, 1.05]` for $\mathbb{E}[\lambda]/\sqrt{\pi N/8}$, $\mathbb{E}[\mu]/\sqrt{\pi N/8}$, $\mathbb{E}[\lambda+\mu]/\sqrt{\pi N/2}$, and $|\text{Cyc}|/\sqrt{\pi N/2}$; leaf fraction falls in `[0.365, 0.371]` (matching $e^{-1} = 0.3679$); in-degree variance falls in `[0.99, 1.01]`; and giant-component fraction falls in `[0.73, 0.78]` (matching `0.7578`) (`[pcc:unverified]`).

- **P4 (Panel 2 — Exact Convergence of `r`-Adding Walks `r = 2..64`):** Across `24` curves (`384` full graphs per `r`, `2,304` total):
  - Every graph obeys exact bounded in-degree $\text{indeg}(v) \le r$ (`0` violations across all `2,304` graphs) `[pcc:unverified]`.
  - Mean leaf fraction matches $(1 - 1/r)^r$ within `+-0.004` at every $r \in \{2, 4, 8, 16, 32, 64\}$ (`0.2500, 0.3164, 0.3436, 0.3561, 0.3621, 0.3650 -> 0.3679`) and mean in-degree variance matches $1 - 1/r$ within `+-0.008` `[pcc:unverified]`.
  - Mean $\mathbb{E}[\lambda + \mu] / \sqrt{\pi N / 2}$ shows strong Teske inflation at $r = 2$ (`> 1.35x`, theoretical $\sqrt{2} = 1.414$) and $r = 4$ (`[1.10, 1.24]`, theoretical $\sqrt{4/3} = 1.155$), collapsing monotonically to `[0.97, 1.06]` at $r = 32$ and $r = 64$ `[pcc:unverified]`.

- **P5 (Panel 3 — Partition-Skewing & Classic 3-Set Inflation vs $\langle -1 \rangle$ Quotient):**
  - Across `24` curves (`64` full graphs per `(curve, rule)` = `1,536` graphs/rule): `uniform_r32` achieves mean $\mathbb{E}[\rho]/\sqrt{\pi N/2} \in [0.98, 1.06]$ and strictly beats `classic_3set` (`[1.20, 1.34]`), `heavy_skew_r32` (`p_0 = 0.50`, `[1.12, 1.24]`), and `extreme_skew_r32` (`p_0 = 0.80`, `[1.58, 1.78]`) on `24/24` curves in in-degree variance and leaf fraction, and on `>= 22/24` (expected `24/24`) curves in `mean_rho` `[pcc:unverified]`.
  - `neg_quotient_r32` (`escape_full`, state space $N' = (N+1)/2$) achieves $\mathbb{E}[\rho]/\sqrt{\pi N/2} \in [0.68, 0.76]$ (exact $\approx 1/\sqrt{2} = 0.7071$, `~1.41x` speedup over `uniform_r32`) while its quotient-normalized ratio $\mathbb{E}[\rho]/\sqrt{\pi N'/2}$ remains in `[0.97, 1.07]` `[pcc:unverified]`.
  - Across `64/64` live verified `[k_rec]G == Q` cold ECDLP solves per rule (`320/320` total on `16` fresh `12..18b` curves), all `5` rules scale with OLS `steps` exponent in `[0.44, 0.56]` ($\Omega(\sqrt{N})$ invariant), no unquotiented rule beats `uniform_r32`, and `neg_quotient_r32` improves by `~1.30x–1.50x` (`\le \sqrt{2}` theory) `[pcc:unverified]`.
  - *Falsification of optimality:* If any unquotiented walk rule achieved mean $\mathbb{E}[\rho]/\sqrt{\pi N/2} < 0.94$ across the `24` curves or OLS cold-solve exponent `< 0.42` `[pcc:unverified]`.

- **P6 (Panel 4 — Constructive Lean 4 Formalization):** `lean/FlajoletOdlyzkoGraph.lean` builds cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 55` proved theorems, `0 sorry`, zero external dependencies, and standard axioms only (`[propext, Quot.sound]` / `Classical.choice` at most) `[pcc:unverified]`.
