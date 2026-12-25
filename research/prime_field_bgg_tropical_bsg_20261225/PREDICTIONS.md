# Preregistered Predictions: PRIME-BGG-TROPICAL-BSG-20261225

Frozen prior to implementation and execution. All quantitative expectations are preregistered hypotheses tagged `[pcc:unverified]`.

- **P1 (Panel 1 — BGG Exactness & Regularity Invariance)** [pcc:unverified]:
  - Exact chain-complex identity $d_{k+1,j-1} \circ d_{k,j} = 0$ holds on `100%` of constructed $\mathbb{F}_p$ differential matrices across all `32` curves (`8` `j = 0`, `8` `j = 1728`, `16` `generic`).
  - Every `E(F_p)` curve matches the exact Castelnuovo–Mumford regularity and full graded Betti table of `generic_null`: `reg = 3` for `s3_hypersurface`, `reg = 5` for `s3_fb_ci`, `reg = 3` for `s4_sym_hypersurface`, `reg = 4` for `s4_sym_ci`, and `reg = 13` for `s4_raw_fb_ci` (`0/32` curves show any regularity drop).
  - Positive control `planted_reducible_ctrl` cleanly drops `reg` by `1` (`5 -> 4` on `(4,2,2)` and `4 -> 3` on `(4,2)`) with early exterior cohomology on `32/32` curves (`100%`).

- **P2 (Panel 2 — BKK Mixed Volume & Monomial-Order Audit)** [pcc:unverified]:
  - Positive control `toric_sparse_ctrl` collapses `MV / Bezout <= 0.01` (`>= 100x` reduction, well above `10x`), confirmed identically by Cayley-trick mixed cells and `msolve 0.11.0` torus root count.
  - Raw prime-field `S_3` square system has exact `MV = 2 * |B|^2` vs dense Bézout `4 * |B|^2` (`MV / Bezout = 0.500` constant across `|B| in {4, 6, 8}` and `j in {0, 1728, generic}`), and exact `msolve 0.11.0` affine root count `2 * |B|^2 - |B|` (`28, 66, 120`).
  - Raw prime-field `S_4` square system has exact `MV = 4 * |B|^3` vs dense Bézout `12 * |B|^3` (`MV / Bezout = 0.333` constant), and elementary-symmetric `S_3_sym` square system retains $\Theta(|B|^2)$ mixed volume and $\Theta(|B|^2)$ `msolve` quotient dimension with `100%` exhaustive solution-set parity on overdetermined decomposition systems.
  - No monomial/variable ordering or special-$j$ Newton-polytope sparsity reduces solving complexity below $\Theta(|B|^m)$ or Pollard rho $O(\sqrt{p})$.

- **P3 (Panel 3 — Elliptic Additive Energy & BSG Audit)** [pcc:unverified]:
  - Across all `48` prime-order curves (`12..20b`) and both regimes ($B \approx N^{1/3}$ and $B \approx N^{1/2}$), all `5` coordinate-defined factor bases (`interval_x`, `arith_prog_x`, `qr_subgroup_x`, `small_y`, `velu_isogeny_image`) exhibit maximal doubling $K = |A +_E A| / B \approx B / 2$ (specifically $K / (B/2) \in [0.85, 1.05]$ at $B \approx N^{1/3}$) and random-null excess collision ratio $\rho = (E_+(A) - (2B^2 - B)) / (B^4 / N) = 1.0 \pm o(1)$ with aggregate $|Z| < 2.5$ vs `random_subset_null`.
  - Positive control `planted_group_ap` achieves exact $K = 2 - 1/B < 2.0$ and exact $E_+(A) = (2B^3 + B)/3$, separating from all coordinate-defined factor bases and `random_subset_null` by `> 100x` in excess collision ratio across `48/48` curves.
  - Matched `W = 16` cycle-free Pollard rho achieves `48/48` (`100%`) verified discrete-log recovery with mean cost $S = \text{ops} / \sqrt{N} \approx 1.25..1.45$.

- **P4 (Panel 4 — Core Lean 4 Formalization)** [pcc:unverified]:
  - `lean/BggTropicalBsgEnergy.lean` compiles cleanly under `leanprover/lean4:v4.34.1` with `>= 32` theorems, `0 sorry`, zero external dependencies, and standard axioms only.
