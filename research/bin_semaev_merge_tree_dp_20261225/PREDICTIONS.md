# Pre-Registered Predictions (`BIN-SEMAEV-MERGE-TREE-DP-20261225`)

All thresholds, hypotheses, and falsification conditions below are frozen in Commit 1 prior to code implementation and measurement (`[pcc:unverified]`).

- **P1 (Topology Invariance of Variable Count, Witness Parity, & `d_F4` in Live `msolve 0.11.0`):** Across all `64` live `msolve 0.11.0` F4 solves (`28` distinct instances spanning `m = 4` [`2` trees] and `m = 5` [`3` trees], `n in {5, 7, 9, 11}`):
  - Exact variable count `N = (m - 2)n + ml` and equation count `(m - 1)n` hold with `100%` invariance across all topologies at each `(n, m, l)` (`[pcc:unverified]`).
  - All `16` planted-SAT instances achieve `100%` exact `E(F_{2^n})`-rational witness parity across every topology (`36/36` planted-SAT `msolve` runs satisfy every polynomial of the reduced DRL Gröbner basis at the exact planted witness) (`[pcc:unverified]`).
  - No non-caterpillar merge tree reduces `d_F4(topology)` strictly below `d_F4(caterpillar)` consistently across instances; any peak-matrix difference between topologies tracks the block-arity `sigma_top` profile (with `m5_balanced_2_2_1`'s `(n, n, n)` merge node tending to equal or larger Macaulay cells than `m5_caterpillar`) (`[pcc:unverified]`).
  - *Falsification of obstruction / positive lead:* If any non-caterpillar merge tree reduces `d_F4` by `>= 1` strictly below `caterpillar` on `>= 75%` of matched `(n, m, l)` instances with `>= 2x` smaller peak Macaulay cells (`[pcc:unverified]`).

- **P2 (Symbolic Algebraic Elimination DP Degree Conservation):** Across all `13` distinct unlabelled full binary merge trees for `m in {2, 3, 4, 5, 6}` at `n in {7, 11}` (`3` instances per `(n, m)`):
  - Bottom-up Sylvester resultant elimination of the `m - 2` internal link variables yields exact univariate degree `deg_{x_1} = 2^{m-1}` (`2 -> 4 -> 8 -> 16 -> 32`) on `100%` of trees and instances (`[pcc:unverified]`).
  - At every `m in {4, 5, 6}`, all topologies produce the bit-for-bit identical normalized monic polynomial in `F_{2^n}[x_1]`, and `100%` of planted witnesses evaluate to `0` (`[pcc:unverified]`).
  - *Falsification:* Any topology yielding resultant degree `< 2^{m-1}` or a non-identical monic elimination polynomial (`[pcc:unverified]`).

- **P3 (Finite-State Value-Table DP & Cut-Describability Gate `IDEA-20261016-7a138a`):** Across all `60` `(n, l, topology)` cells (`n in {5, 7, 9, 11}`, `l in {2, 3, 4}`, `m in {4, 5}`, `120` planted tree runs):
  - Value-table DP recovers `100%` (`120/120`) of planted witnesses across all topologies at toy `n`, while requiring full state-vector width `2^n` per internal link (strictly exceeding `2^{n/2}` Pollard rho for all `n >= 2`) (`[pcc:unverified]`).
  - Positive control: `100%` of affine leaf subspaces `P_1 = V_1` give exact `d_zero(P_1) = 1` and `phi_1(P_1) = 0.0` (`[pcc:unverified]`).
  - Generic cut-entropy (`H_gen`): at non-leaf internal links with `1 < |P_u| < 2^n`, the closure leak `phi_D(P_u)` tracks size-matched random subsets (`phi_D` ratio near `1.0`, `d_zero(P_u)` tracking `d_count(|P_u|)` within `+-1`), failing `H_struct` (`d_zero <= 3` with `phi_ratio <= 0.5` across growing cuts) and confirming cut-entropy obstruction (`D >= 32, 46, 64` at `n = 283, 409, 571`) (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any affine leaf positive control with `d_zero != 1` or any planted-SAT DP backtracking failure (`[pcc:unverified]`).

- **P4 (Chain Length `t* = m*` Replication & Proves-Too-Much Control):** Across all `351` integers `n in [250, 600]` plus all `6` NIST/Certicom degrees `{131, 163, 233, 283, 409, 571}` (`[pcc:unverified]`):
  - `t* = m*` holds at `100%` (`351/351` and `6/6`) under all three solving-cost readings (`block_n4w`, `f4_std`, `macaulay4`), matching `EV-SEMBIN-1d36a3`'s `m* = (7, 7, 9, 10)` under `macaulay4` and `(9, 10, 11, 12)` under `block_n4w` at `n = (283, 310, 409, 571)` (`[pcc:unverified]`).
  - Zero saturated cells occur across `n in [250, 600] x m in [2, 20] x 2 <= t <= m` (`max log2 A = -1.0`), per-link yield loss at `(283, 310, 409, 571)` matches `(28.27, 27.68, 33.72, 44.00)` bits within `0.01` bits, and the `10`-bit/link shortening-reward positive control flips `t* < m*` at `n in {250, 300}` while staying pinned at `n in {409, 500, 571}` (`5/5` exact match) (`[pcc:unverified]`).

- **P5 (Memory-Charged `vOW` `6 n W` Invariance, Crossovers, & Prime-Field Non-Transfer):**
  - Across `(log2 w, log2 M) in [0, 60]^2`, `T_vOW * Mem_vOW >= 6 n W` with exact equality along `w = M` (`max |err| < 1e-9` bits) and exact `+29.0`-bit excess at the dominated record point `(M = 1, w = 2^{30})` (`[pcc:unverified]`).
  - Under `block_n4w` (`D = 4`), `M0` (`time_only`) crosses at `303` (record) / `300` (coherent), record-point `M2` (`T x Mem`) crosses at `435` (dense) / `375` (sparse), coherent `6 n W` `M2` crosses at `520` (dense) / `460` (sparse) (`+85` shift, replicating `EV-SEMBIN-4125ec` to `< 1e-4` bits), while under `macaulay4` (`D = 4`) or `D = 5` dense memory-charged `M2`, the coherent crossover exceeds `n = 571` (`> 571`) (`[pcc:unverified]`).
  - `transfers_to_prime_field_fp` is explicitly `false` (`[pcc:unverified]`).

- **P6 (Core Lean 4 Formalization):** `lean/BinSemaevMergeTreeDp.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 5 s` with `>= 35` theorems, `0 sorry`, `0 axiom`, `0 native_decide`, and standard axioms only (`[pcc:unverified]`).
