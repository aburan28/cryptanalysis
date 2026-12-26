# Pre-Registered Predictions (`L4-C4-DIFFUSIVE-SCHEDULE-AND-CORRELATED-LA-20261221`)

Frozen in Commit 1 prior to any Rust/Lean implementation or measurement on branch `research/prime-l4c4-diffusive-la-20261221` `[pcc:unverified]`.

- **P1 (`L4` Fokker-Planck ODE/SDE vs multi-component sparse hypergraph rank at `t = B`):**
  - On true mod-`r` prime-field EC Semaev `S_m` relation rows across all `8` scaling cells (`200` seeds/cell), empirical rank `E[R(B)]` agrees with the occupancy-driven Erdős–Rényi hypergraph mean-field prediction within `<= 3.0%` (`<< 10%`), confirming that EC discrete-log scrambling makes Semaev relation rows indistinguishable from uniform random `m`-sparse hypergraphs `[pcc:unverified]`.
  - Against the naive 1D autonomous rank-closure Fokker-Planck ODE `dr/dc = 1 - r^m` (`r_2(1) = tanh(1) = 0.7616`, `r_3(1) = 0.8105`), `m = 2` sits near the boundary (`<= 10.0%` relative deviation from `~0.838`), while `m = 3` exhibits `> 10.0%` underprediction (`~13%` vs `~0.933`), falsifying 1D rank-only Markov closure at `m = 3` because sparse hypergraph rank depends on column-occupancy and `2`-core topology rather than `R(t)` alone `[pcc:unverified]`.

- **P2 (`L4` Bellman optimal stopping `t*` is a constant-factor scheduler with `0` exponent change):**
  - Under `c_check << c_hit`, the Bellman SDP verification scheduler `t*` follows causal slack jumps `delta*(R) = (B - 1) - R` to stop at `R(t*) = B - 1` with `0` excess rows (`E[queries(t*)] / E[queries(online_pivot)] = 1.0000` exactly), while cutting rank-verification invocations from `Theta(B ln B)` down to `O(log B)` (`<= 16` checks/solve) and exhibiting non-decreasing batch thresholds `delta*(R, c_check)` as `c_check` increases `[pcc:unverified]`.
  - Relative to nominal fixed over-collection `t_fixed = ceil(1.10 * E[tau_{B-1}])`, `t*` saves `< 10.0%` of nominal budget queries (`~9.09% = 1 - 1/1.10`; `~12%..19%` once straggler `+10%` top-up batches are charged), and across `B in {256, 512, 1024}` the normalized query ratio `E[tau_{B-1}^{(queries)}] / (B / p_hit)` grows monotonically like `(ln B) / m` with log-log scaling slope of `E[tau_{B-1}^{(queries)}]` vs `B / p_hit` strictly `>= 1.00` (`0` super-constant exponent gain) `[pcc:unverified]`.

- **P3 (`C4 / SUBEXP-3` `100%` blind coordinate-only DLP recovery across Markowitz GE & Sparse Wiedemann):**
  - Across all `8` ladder cells (`n in {17, 19, 21, 23}`, `B in {64, 128, 256, 512}`, `m in {2, 3}`, `16` seeds x `5` schedules = `640` full-rank `B x B` matrices), both Markowitz structured GE and Berlekamp-Massey Sparse Wiedemann recover the exact blind discrete logarithm `x_secret` verified by `[x_recovered] G == Q` on `640 / 640` (`100.0%`) instances with `0` solver disagreements `[pcc:unverified]`.

- **P4 (`C4` kill gate — `[0.80, 1.25]x` invariance of `correlated_ap` vs `iid_uniform` and `erdos_renyi_null`):**
  - In every `(n, B, m)` cell across `n in {17, 19, 21, 23}`, `correlated_ap` (`R_j = R_0 + [j] T`) sits strictly inside `[0.80, 1.25]x` of both `iid_uniform` and `erdos_renyi_null` on Markowitz GE `F_r` multiplications, Sparse Wiedemann Krylov minimal-polynomial degree (`deg ~ B`), and `M^T M` spectral moments (`mu_2`, `mu_4`), matching the `iid_uniform_aa` A/A noise band `[pcc:unverified]`.

- **P5 (`C4` `planted_banded` positive control & A/A negative control calibration):**
  - `planted_banded` (`8 x 8` periodic banded blocks, `bandwidth <= 7 <= 8`, exact row weight `m`) achieves `>= 5.0x` Markowitz GE `F_r`-multiplication speedup in every `m = 3` cell (`15x` to `> 500x` across `B = 64..512`, whereas `m = 2` graph rows are closed under weight-`2` elimination so all `m = 2` ensembles cost `O(B)` GE ops) and `>= 5.0x` Wiedemann Krylov minimal-polynomial degree reduction (`deg <= 8` vs `~ B`, i.e. `8x..64x`) across every `m = 2` and `m = 3` cell `[pcc:unverified]`.
  - Disjoint-seed A/A controls (`l4_aa` and `iid_uniform_aa`) deviate by `<= 8.0%` (`[0.92, 1.08]x`) from primary baselines `[pcc:unverified]`.

## Pre-Registered Joint Falsifier

The null/closure thesis is falsified (reopening `L4` or `C4` as an active algorithmic lead) if, with all positive and A/A controls passing `[pcc:unverified]`:
1. **`L4` super-constant query scaling:** `E[tau_{B-1}^{(queries)}]` scales sub-linearly in `B / p_hit` (fitted log-log slope `< 1.00`, i.e. `E[tau_{B-1}^{(queries)}] / (B / p_hit)` decreases with `B` across `B in {256, 512, 1024}`), OR `[pcc:unverified]`
2. **`C4` correlated-walk LA speedup:** `correlated_ap` achieves `< 0.80x` (`> 20.0%` reduction) relative to `iid_uniform` or `erdos_renyi_null` in Markowitz GE `F_r` multiplications or Sparse Wiedemann Krylov minimal-polynomial degree across `n = 17..23` `[pcc:unverified]`.
