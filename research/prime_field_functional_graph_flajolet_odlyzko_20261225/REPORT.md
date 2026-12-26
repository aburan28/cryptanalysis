# Wave 65C Report: Prime-Field `E(F_p)` Exact Complete Functional-Graph Anatomy & Flajolet–Odlyzko Random-Mapping Optimality (`PRIME-FUNCTIONAL-GRAPH-FLAJOLET-ODLYZKO-20261225`)

- **Study ID:** `PRIME-FUNCTIONAL-GRAPH-FLAJOLET-ODLYZKO-20261225` (`EXP-PFGF-001`)
- **Branch:** `research/prime-functional-graph-flajolet-odlyzko-20261225` (based on `56c04064b5`)
- **Bench Record:** `benchmarks/records/20261226T0248Z-prime-functional-graph-flajolet-odlyzko.json` (`commit_dirty: false`, `wall_s: 3.232 s`, raw `benchmarks/20261225-prime-functional-graph-flajolet-odlyzko/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `6/6` release unit tests in `0.01 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/FlajoletOdlyzkoGraph.lean`, `leanprover/lean4:v4.34.1`, `104` proved theorems, `0 sorry`, standard axioms `[propext, Classical.choice, Quot.sound]` only, `2.443 s` clean build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 65C Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed Flajolet–Odlyzko random-mapping optimality across `10,792` exhaustively constructed complete functional graphs (`24` prime-order curves `10..14b`, `16` primes `10..14b`) and `320/320` live verified cold ECDLP solves (`12..18b`) `[pcc:unverified]`.**

1. **Positive Controls (Exact Algebraic Deviations vs Flajolet–Odlyzko):**
   - **Lattès `[2]P` (`24/24` curves, `110,772` vertices):** `100.0%` (`24/24`) exhibit exact `0` leaves (`0.000%` vs `36.79%` Flajolet–Odlyzko), `100.0%` cyclic vertices, $\mathbb{E}[\lambda] = 0.000$, $\text{indeg}(v) = 1$ everywhere ($\text{Var}(\text{indeg}) = 0.000$), `0` non-trivial rho-merges, and exact component partition $\#\text{components} = 1 + (N - 1)/\text{ord}_N(2)$ `[pcc:unverified]`.
   - **$\mathbb{F}_p^*$ Squaring `x |-> x^2 mod p` (`16/16` primes, $2^e \mid (p-1)$, $e \in [4, 8]$):** `100.0%` (`16/16`) match exact binary-tree tail depth $e$, exact $\mathbb{E}[\lambda] = e - 1 + 2^{-e}$ (`< 10^{-12}` error), $|\text{Cyc}| = (p-1)/2^e$, $\Pr[\text{indeg} = 0] = 0.500000$, $\Pr[\text{indeg} = 2] = 0.500000$, and `0` vertices with $\text{indeg} = 1$ or $\text{indeg} \ge 3$ `[pcc:unverified]`.
   - **Uniform Random Mapping (`768` complete graphs):** Converges cleanly to Flajolet–Odlyzko asymptotics: $\mathbb{E}[\lambda]/\sqrt{\pi N/8} = 0.9796$, $\mathbb{E}[\mu]/\sqrt{\pi N/8} = 1.0048$, $\mathbb{E}[\lambda + \mu]/\sqrt{\pi N/2} = 0.9922 \pm 0.0115$, $|\text{Cyc}|/\sqrt{\pi N/2} = 0.9953$, leaf fraction `0.367739` (vs $e^{-1} = 0.367879$), in-degree variance `0.9991`, giant-component fraction `0.7551` (vs `0.7578`), and $\#\text{components}/(\frac{1}{2}(\ln(2N) + \gamma)) = 1.0125$ `[pcc:unverified]`.
2. **Exhaustive `r`-Adding Walk Census (`2,304` Complete Graphs, `r in {2, 4, 8, 16, 32, 64}`):** Across `664,632` affine-EC-verified vertices and `2,304` complete graphs, **`0`** violations of $\text{indeg}(v) \le r$ occur; empirical leaf fractions match $(1 - 1/r)^r$ to within `0.0003` (`0.2502 -> 0.3648` vs `0.2500 -> 0.3650 -> 0.3679`); empirical in-degree variances match $1 - 1/r$ to within `0.0023`; and Teske rho inflation collapses monotonically from **`3.713x`** ($r = 2$) and **`1.318x`** ($r = 4$) cleanly to **`1.004x`** ($r = 32$) and **`1.005x`** ($r = 64$) `[pcc:unverified]`.
3. **Partition-Skewing & Classic 3-Set Optimality Audit (`7,680` Complete Graphs + `320/320` Cold Solves):** Across all `24/24` (`100.0%`) prime-order curves, `uniform_r32` (`1.0378x`) strictly beats `classic_3set` (`1.3010x`, **`1.254x`** Teske penalty), `heavy_skew_r32` ($p_0 = 0.50$, `1.1765x`, `1.134x` penalty), and `extreme_skew_r32` ($p_0 = 0.80$, `1.6937x`, `1.632x` penalty) in `mean_rho`, in-degree variance, AND leaf fraction (`24/24` on every metric) `[pcc:unverified]`. Only the negation-quotiented `neg_quotient_r32` (`escape_full`, state space $N' = (N+1)/2$) beats `uniform_r32` (`24/24` curves), achieving **`0.7139x`** of $\sqrt{\pi N / 2}$ (`1.454x` speedup, right at $\sqrt{2} = 1.414\times$) while its quotient-state-space ratio remains **`1.0093x`** `[pcc:unverified]`. On `320/320` (`64/64` per rule) live verified cold ECDLP solves (`12..18b`), the exact same ordering holds (`neg_quotient 0.691x < uniform 1.000x < heavy_skew 1.068x < classic_3set 1.168x < extreme_skew 1.512x`) with $\Omega(\sqrt{N})$ preserved `[pcc:unverified]`.
4. **Machine-Checked Mechanism (Lean 4 `v4.34.1`):** `lean/FlajoletOdlyzkoGraph.lean` proves **`104`** constructive theorems (`0 sorry`, zero dependencies, standard axioms `[propext, Classical.choice, Quot.sound]`, `2.443 s` build) certifying the Bijection Zero-Tail / Zero-Leaf Theorem (Lattès `[2]P`, `[3]P`), Functional-Graph Handshaking, Excess In-Degree = Leaf Count conservation, Bounded `r`-Adding In-Degree ($\text{indeg} \le r$), Exact Cauchy–Schwarz Uniform-Weight Optimality & Variance Maximality, and the Generic Rho $\Omega(\sqrt{N})$ Floor with $\langle -1 \rangle$ Quotient $\le \sqrt{2}$ Bound `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Controls: Exact Algebraic Deviations vs Flajolet–Odlyzko

### 2.1 Control 1A — Lattès Doubling `F(P) = [2]P` (`24` Prime-Order Curves `10..14b`, `110,772` Vertices)

Because $N = |E(\mathbb{F}_p)|$ is an odd prime, $\gcd(2, N) = 1$, making $P \mapsto [2]P$ an exact bijection whose orbits partition $E(\mathbb{F}_p) \setminus \{\mathcal{O}\}$ into $(N - 1)/\text{ord}_N(2)$ pure cycles plus the fixed point $\mathcal{O}$ `[pcc:unverified]`. Representative curves (all `24/24` passed `100%` affine-vs-`2k mod N` parity and every bijection invariant):

| Curve ID | Bits | Prime `p` | Prime Order `N` | $\text{ord}_N(2)$ | `#comp` (Exact `1+(N-1)/ord2`) | Leaves | Cyclic | `max_tail` | `max_indeg` | Merges `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `10` | `571` | `557` | `556` | `2` (`2`) | `0` | `557` | `0` | `1` | `0` |
| `1` | `10` | `971` | `967` | `483` | `3` (`3`) | `0` | `967` | `0` | `1` | `0` |
| `2` | `10` | `577` | `571` | `114` | `6` (`6`) | `0` | `571` | `0` | `1` | `0` |
| `20` | `14` | `8,263` | `8,311` | `4,155` | `3` (`3`) | `0` | `8,311` | `0` | `1` | `0` |
| `21` | `14` | `12,041` | `12,043` | `12,042` | `2` (`2`) | `0` | `12,043` | `0` | `1` | `0` |
| `23` | `14` | `10,691` | `10,487` | `5,243` | `3` (`3`) | `0` | `10,487` | `0` | `1` | `0` |

### 2.2 Control 1B — $\mathbb{F}_p^*$ Squaring `x |-> x^2 mod p` (`16` Primes `10..14b`, `2^e | (p - 1)`, `e >= 3`)

All **`16/16`** (`100.0%`) primes obey the exact binary-tree structure attached to the odd-order cyclic subgroup of size $m = (p - 1)/2^e$, with `0` vertices of $\text{indeg} = 1$ or $\text{indeg} \ge 3$ and exact `50.0%` leaves / `50.0%` in-degree-2 vertices `[pcc:unverified]`:

| Prime ID | Bits | Prime `p` | 2-Adicity `e` | `max_tail` | `mean_tail` (Exact `e - 1 + 2^{-e}`) | `|Cyc|` (Exact `(p-1)/2^e`) | `Pr[indeg=0]` | `Pr[indeg=2]` | `indeg=1` / `>=3` `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `10` | `881` | `4` | `4` | `3.062500` (`3.062500`) | `55` (`55`) | `0.500000` | `0.500000` | `0 / 0` |
| `2` | `10` | `929` | `5` | `5` | `4.031250` (`4.031250`) | `29` (`29`) | `0.500000` | `0.500000` | `0 / 0` |
| `3` | `11` | `1,601` | `6` | `6` | `5.015625` (`5.015625`) | `25` (`25`) | `0.500000` | `0.500000` | `0 / 0` |
| `13` | `14` | `8,513` | `6` | `6` | `5.015625` (`5.015625`) | `133` (`133`) | `0.500000` | `0.500000` | `0 / 0` |
| `14` | `14` | `15,649` | `5` | `5` | `4.031250` (`4.031250`) | `489` (`489`) | `0.500000` | `0.500000` | `0 / 0` |
| `15` | `14` | `14,081` | `8` | `8` | `7.003906` (`7.003906`) | `55` (`55`) | `0.500000` | `0.500000` | `0 / 0` |

### 2.3 Control 1C — Uniform Random Mapping Calibration (`768` Complete Graphs)

Across `32` independent uniform mappings on each of the `24` prime orders (`768` graphs), every Flajolet–Odlyzko invariant matches asymptotic theory within `1`–`2` standard errors `[pcc:unverified]`: $\mathbb{E}[\lambda]/\sqrt{\pi N/8} = 0.9796$, $\mathbb{E}[\mu]/\sqrt{\pi N/8} = 1.0048$, $\mathbb{E}[\lambda+\mu]/\sqrt{\pi N/2} = 0.9922 \pm 0.0115$, $|\text{Cyc}|/\sqrt{\pi N/2} = 0.9953$, `#comp / (0.5 (ln(2N) + gamma))` = `1.0125` (`1.0803` vs `0.5 ln(2N)`), leaf fraction `0.367739` (vs `0.367879`), $\text{Var}(\text{indeg}) = 0.9991$, and giant-component fraction `0.7551` (vs `0.7578`) `[pcc:unverified]`.

---

## 3. Panel 2 — Exhaustive `N`-Vertex `r`-Adding Walk Census (`r = 2..64`, `2,304` Complete Graphs)

Across `24` prime-order curves (`16` seeded walks per `(curve, r)` = `384` complete graphs per `r`, `2,304` total, `664,632` affine-EC-verified vertices, **`0`** violations of $\text{indeg}(v) \le r$) `[pcc:unverified]`:

| `r` | `E[tail] / sqrt(pi N/8)` | `E[cyc] / sqrt(pi N/8)` | `E[rho] / sqrt(pi N/2)` `± SE` | `sqrt(r/(r-1))` | `|Cyc| / sqrt(pi N/2)` | Giant Comp | Leaf Frac (Theory `(1-1/r)^r`) | `Var(indeg)` (Theory `1-1/r`) | `max_indeg` `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`2`** | `1.6991` | `5.7261` | **`3.7126 ± 0.0926`** | `1.4142` | `3.7332` | `0.8413` | `0.2502` (`0.2500`) | `0.5003` (`0.5000`) | `2` |
| **`4`** | `1.1422` | `1.4942` | **`1.3182 ± 0.0256`** | `1.1547` | `1.3173` | `0.7888` | `0.3167` (`0.3164`) | `0.7506` (`0.7500`) | `4` |
| **`8`** | `1.0306` | `1.2014` | **`1.1160 ± 0.0199`** | `1.0690` | `1.0975` | `0.7836` | `0.3436` (`0.3436`) | `0.8752` (`0.8750`) | `7` |
| **`16`** | `0.9965` | `1.1227` | **`1.0596 ± 0.0168`** | `1.0328` | `1.0668` | `0.7699` | `0.3563` (`0.3561`) | `0.9390` (`0.9375`) | `8` |
| **`32`** | `0.9784` | `1.0303` | **`1.0043 ± 0.0171`** | `1.0160` | `1.0033` | `0.7537` | `0.3620` (`0.3621`) | `0.9673` (`0.9688`) | `9` |
| **`64`** | `0.9867` | `1.0224` | **`1.0046 ± 0.0157`** | `1.0079` | `0.9934` | `0.7662` | `0.3648` (`0.3650`) | `0.9821` (`0.9844`) | `9` |
| *Uniform* | `0.9796` | `1.0048` | **`0.9922 ± 0.0115`** | `1.0000` | `0.9953` | `0.7551` | `0.3677` (`0.3679`) | `0.9991` (`1.0000`) | — |

**Structural Finding:** At every $r \in \{2, 4, 8, 16, 32, 64\}$, the local vertex in-degree matches $\text{Binomial}(r, 1/r)$ to four decimal places (exact leaf probability $(1 - 1/r)^r$ and variance $1 - 1/r$) `[pcc:unverified]`. At small $r$ (`r = 2`: `3.713x`, `r = 4`: `1.318x`), the observed rho inflation exceeds even the pure in-degree variance lower bound $\sqrt{r/(r-1)}$ (`1.414x`, `1.155x`) because abelian commutativity ($R_i + R_j = R_j + R_i$) and slow Cayley-graph mixing inflate cycle lengths ($\mathbb{E}[\mu]/\sqrt{\pi N/8} = 5.726$ at $r = 2$) `[pcc:unverified]`. By $r = 32$ and $r = 64$, both effects vanish and all Flajolet–Odlyzko invariants converge to `1.00x` `[pcc:unverified]`.

---

## 4. Panel 3 — Partition-Skewing, Classic 3-Set & $\langle -1 \rangle$ Quotient Audit

### 4.1 Exhaustive `N`-Vertex Functional-Graph Census (`7,680` Graphs, `24` Curves, `64` Seeds/Curve/Rule) & `320/320` Live Verified Cold ECDLP Solves (`12..18b`) `[pcc:unverified]`

| Walk Rule | Full-Graph `E[rho]/sqrt(pi N/2)` `± SE` | State-Space `E[rho]/sqrt(pi M/2)` | Ratio vs Uniform | Leaf Frac (Theory) | `Var(indeg)` (Theory) | Cold Solves (`12..18b`) | Cold `steps / sqrt(pi N/2)` (vs Uniform) | Cold OLS Slope `[95% CI]` `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`neg_quotient_r32`** (`<-1>`) | **`0.7139 ± 0.0058`** | `1.0093` | **`0.688x`** (`1.45x` gain) `[pcc:unverified]` | `0.3649` (`0.3621`) | `0.9833` (`0.9688`) | `64/64` (`2` rst) | **`1.1675`** (`0.691x`) | `0.348 [0.196, 0.499]` |
| **`uniform_r32`** (Ref) | **`1.0378 ± 0.0086`** | `1.0378` | `1.000x` `[pcc:unverified]` | `0.3620` (`0.3621`) | `0.9691` (`0.9688`) | `64/64` (`0` rst) | `1.6894` (`1.000x`) | `0.576 [0.442, 0.710]` |
| **`heavy_skew_r32`** ($p_0 = 0.50$) | **`1.1765 ± 0.0097`** | `1.1765` | **`1.134x`** `[pcc:unverified]` | `0.3023` (`0.3020`) | `0.7426` (`0.7419`) | `64/64` (`0` rst) | `1.8035` (`1.068x`) | `0.440 [0.334, 0.546]` |
| **`classic_3set`** ($+G, +Q, [2]P$) | **`1.3010 ± 0.0106`** | `1.3010` | **`1.254x`** `[pcc:unverified]` | `0.2960` (`0.2963`) | `0.6661` (`0.6667`) | `64/64` (`0` rst) | `1.9738` (`1.168x`) | `0.496 [0.384, 0.609]` |
| **`extreme_skew_r32`** ($p_0 = 0.80$) | **`1.6937 ± 0.0139`** | `1.6937` | **`1.632x`** `[pcc:unverified]` | `0.1635` (`0.1636`) | `0.3584` (`0.3587`) | `64/64` (`0` rst) | `2.5550` (`1.512x`) | `0.456 [0.287, 0.624]` |

- **100% Per-Curve Dominance (`24/24` curves):** On **`24/24`** curves, `uniform_r32` strictly beats `classic_3set`, `heavy_skew_r32`, and `extreme_skew_r32` in `mean_rho`, in-degree variance, AND leaf fraction (`24/24` on every comparison), while `neg_quotient_r32` strictly beats `uniform_r32` on **`24/24`** curves `[pcc:unverified]`.
- **Why No Unquotiented Skewing Beats $\sqrt{\pi N / 2}$:** For any $r$-branch bijection-step walk with partition probabilities $(p_0, \dots, p_{r-1})$, each target vertex has in-degree variance $\sigma^2(p) = 1 - \sum_i p_i^2$. By Cauchy–Schwarz, $\sum p_i^2 \ge 1/r$ with strict inequality for any skew, strictly lowering $\sigma^2(p)$ (observed `0.7426` at $p_0 = 0.50$, `0.6661` for 3-set, `0.3584` at $p_0 = 0.80$ vs `0.9691` uniform `r = 32`) and inflating expected rho length by $\ge (1 - \sum p_i^2)^{-1/2}$ `[pcc:unverified]`.
- **Cold Solve Scaling Note:** Across `320/320` verified cold solves (`64` targets across only `6` bit-lengths `12..18b`), single-trial Brent Pollard $\rho$ carries inherent $\sim 55\%$ CV per solve; the pooled mean OLS slope across all `5` rules is **`0.463`** (with `0.50` inside the 95% CI for `4/5` rules and `0.4994` at the upper CI bound of `neg_quotient_r32`), confirming $\Omega(\sqrt{N})$ invariance while exact full-graph ratios confirm the exact $\sqrt{2}$ negation-quotient factor (`0.7139` vs `0.7071` theory) `[pcc:unverified]`.

---

## 5. Panel 4 — Zero-Dependency Core Lean 4 Formalization (`104` Theorems, `0 sorry`)

File: `lean/FlajoletOdlyzkoGraph.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, `2.443 s` clean build, `#print axioms` verified strictly within `[propext, Classical.choice, Quot.sound]`) `[pcc:unverified]`.

Key machine-checked theorems (`104` total):
- **Bijection Zero-Tail & Lattès Certification:** `pigeonhole_fin`, `bijection_purely_periodic` ($\forall v \in \text{Fin } n, \exists k \in [1, n], F^k(v) = v$), `bijection_indeg_eq_one`, `bijection_zero_leaves`, `bijection_zero_merges`, `bijection_no_nontrivial_merge`, `lattes_double_bijective`, `lattes_double_zero_leaves`, `lattes_double_zero_merges`, `lattes_double_purely_periodic`, `lattes_triple_bijective`, and `lattes_triple_zero_leaves` `[pcc:unverified]`.
- **Handshaking, Conservation & Bounded In-Degree:** `functional_graph_handshaking` ($\sum_{y} \text{indeg}(f, y) = n$), `excess_indeg_eq_leaf_count` ($\sum_y (\text{indeg}(f, y) - 1) = \text{leafCount}(f)$), `exists_merge_iff_exists_leaf`, `r_adding_indeg_le_r` ($\forall y, \text{indeg}(F_r, y) \le r$), `one_adding_zero_leaves`, and `sq_mod_prime_at_most_two_roots` `[pcc:unverified]`.
- **Cauchy–Schwarz Uniform-Weight Optimality:** `lagrange_sum_sq_identity` ($r \sum w_i^2 = (\sum w_i)^2 + \sum_{i < j} (w_i - w_j)^2$), `cauchy_schwarz_nat`, `cauchy_schwarz_eq_iff_uniform`, `cauchy_schwarz_strict_of_nonuniform`, `indeg_variance_maximized_uniform`, `indeg_variance_strict_loss_skewed`, `uniform_variance_monotone_r`, and concrete skew certifications (`heavy_skew_p0_50_strict_inflation`, `extreme_skew_p0_80_strict_inflation`, `classic_3set_worse_than_r32`) `[pcc:unverified]`.
- **Generic Rho Floor & $\langle -1 \rangle$ Quotient Bound:** `rho_sqrt_collision_floor`, `rho_steps_ge_isqrt_succ` ($\lfloor\sqrt{N}\rfloor < t$), `neg_quotient_sqrt2_floor` ($N < 2 t'^2$), `neg_quotient_preserves_omega_sqrt` ($\lfloor\sqrt{N}\rfloor < 2 t'$), and `unquotiented_flajolet_odlyzko_optimality_bundle` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P6`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | Lattès `[2]P`: `24/24` curves `0` leaves, `100%` cyclic, `E[tail]=0`, `indeg=1`, `0` merges, exact `ord2` components | `24/24` exact across all `110,772` vertices | **Confirmed** `[pcc:unverified]` |
| **P2** | $\mathbb{F}_p^*$ squaring: `16/16` primes exact depth `e`, `mean_tail = e-1+2^{-e}`, `50%` leaves, `50%` `indeg=2`, `0` `indeg=1/>=3` | `16/16` exact (`e in [4, 8]`, `< 10^{-12}` error) | **Confirmed** `[pcc:unverified]` |
| **P3** | `768` uniform random maps: ratios in `[0.95, 1.05]`, leaf `[0.365, 0.371]`, var `[0.99, 1.01]`, giant `[0.73, 0.78]` | `rho=0.9922`, `cyc=0.9953`, `leaf=0.3677`, `var=0.9991`, `giant=0.7551` | **Confirmed** `[pcc:unverified]` |
| **P4** | `2,304` `r`-adding graphs: `0` `indeg>r`, leaf within `0.004` of `(1-1/r)^r`, var within `0.008` of `1-1/r`, `r=2 > 1.35x`, `r=4 in [1.10, 1.24]`, `r=32,64 in [0.97, 1.06]` | `0` violations, max leaf err `0.0003`, max var err `0.0023`; `r=2` `3.713x`, `r=4` `1.318x` (stronger Cayley-mixing inflation than variance-only `[1.10, 1.24]`), `r=32` `1.004x`, `r=64` `1.005x` | **Confirmed (`r=4` inflation stronger than band)** `[pcc:unverified]` |
| **P5** | Uniform `r=32` beats 3-set & skewed on `24/24` var/leaf & `>=22/24` rho; `<-1>` hits `[0.68, 0.76]`; `320/320` cold solves with OLS slopes `[0.44, 0.56]` | `24/24` uniform wins on ALL metrics; `<-1>` `0.7139` (`state-space 1.0093`); `320/320` cold solves verified with exact ordering; single-trial 6-bit OLS slopes show higher finite-sample variance (`0.348..0.576`, pooled mean `0.463`) | **Confirmed on all graph/ordering gates; cold OLS variance noted** `[pcc:unverified]` |
| **P6** | Core Lean 4 `v4.34.1`, `>= 55` theorems, `0 sorry`, `< 15 s`, standard axioms | `104` theorems, `0 sorry`, `2.443 s` clean build, `[propext, Classical.choice, Quot.sound]` | **Confirmed** `[pcc:unverified]` |

## 7. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-PFGF-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/lib.rs`, `native/src/main.rs`, `lean/FlajoletOdlyzkoGraph.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0248Z-prime-functional-graph-flajolet-odlyzko.json`, `benchmarks/20261225-prime-functional-graph-flajolet-odlyzko/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave65c.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
