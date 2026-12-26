# Pre-Registered Predictions (`PRIME-MINRANK-SUPPORT-MINORS-SEMAEV-20261225`)

All thresholds and expected ranges below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Panel 1 Positive Controls — Exact `SM`/`KS` MinRank Recovery & Collinear Rank-`2`):**
  - Control 1A: Exact Support-Minors (`SM`) `b = 1` linearization and live `msolve 0.11.0` Kipnis–Shamir (`KS`) F4 each achieve **`100.0%` (`48/48`)** exact recovery of planted secrets `x*` across all `6` configurations `(4,4,1,4)`, `(5,5,1,6)`, `(6,6,1,8)`, `(5,5,2,4)`, `(6,6,2,4)`, `(6,6,2,6)`, with `SM` solving in `< 1 ms/instance` and underdetermined `(6,6,2,8)` confirming exact `ker_dim == 15` (`8/8`) `[pcc:unverified]`.
  - Control 1B: Across `24` prime-order curves (`12..20b`), `C(P_1, P_2, Q)` has exact `rank == 2` on **`100.0%` (`2,400/2,400`)** of genuine relations `P_1 + P_2 = Q` and exact `rank == 3` on **`100.0%` (`2,400/2,400`)** of non-collinear triples `[pcc:unverified]`.
  - *Falsification / instrument failure:* Any recovery rate `< 100.0%` on Control 1A or Control 1B `[pcc:unverified]`.

- **P2 (Panel 2 — Full Non-Degenerate Rank of `M_3(x_Q)` and `S_4` Matrix Slices):**
  - Across `32` prime-order curves (`12..20b`), $\det(M_3(x)) \equiv \tilde{\psi}_4(x) \pmod{p}$ holds on **`100.0%` (`32,768/32,768`)** of evaluations; `rank(M_3(x_Q)) == 3` on **`100.0%` (`16,384/16,384`)** of prime-order curve points $Q \in E(\mathbb{F}_p)$ (zero rank drops because $4 \nmid N$) and on **`>= 99.9%`** of uniform field abscissas $x \in \mathbb{F}_p$ (every rank drop occurs solely at a quadratic-twist primitive $4$-torsion abscissa, `<= 6` per curve) `[pcc:unverified]`.
  - Across `8,192` pairs $(x_3, x_Q)$, both the unique $5 \times 5$ bilinear slice $M_4^{(5\times 5)}(x_3, x_Q)$ and the canonical $6 \times 6$ symmetric Gram slice $M_4^{(6\times 6)}(x_3, x_Q)$ achieve `100.0%` evaluation parity and full rank (`5` and `6`, respectively) on **`>= 99.0%`** of pairs with zero systematic low-rank drop `[pcc:unverified]`.
  - *Falsification of obstruction:* If `M_3(x_Q)` or `M_4(x_3, x_Q)` exhibits systematic rank drop (`> 1%` of curve points) `[pcc:unverified]`.

- **P3 (Panel 3 — Live `msolve 0.11.0` Macaulay Blowup of `KS`, `SM` & Sylvester-MinRank vs. Direct `S_3`, MITM & Pollard $\rho$):**
  - Across all `24` instances (`p in {103, 307, 1009}`, `|B| in {4, 6, 8, 10}`), all uncensored solvers (`Direct S_3`, `KS`, `SM`, `Sylvester-MinRank`, `MITM`) achieve **`100.0%` exact solution-set parity** (`0` mismatches) `[pcc:unverified]`.
  - Despite lowering `d_F4` from `|B| + 2` (`Direct S_3`) to `|B|` (`KS`, `SM`, `Sylvester`), variable inflation forces **`KS` and `SM` peak Macaulay cells to exceed Direct `S_3` by `>= 20x` across all `|B| in {4, 6, 8, 10}` (reaching `>= 60x` at `|B| = 10`)**, and **`Sylvester-MinRank` to explode from `>= 15x` (`|B| = 4`) to `>= 500x` (`|B| = 10`)** `[pcc:unverified]`.
  - Exact Hash-Table MITM solves every decomposition in `O(|B|)` EC operations (`<= 20` ops at `|B| = 10`, orders of magnitude faster than all `msolve` systems), and `W = 16` cycle-free Pollard $\rho$ verifies **`56/56` (`100.0%`)** ECDLP solves with `12..20b` OLS exponent in `[0.42, 0.58]` `[pcc:unverified]`.
  - *Falsification of obstruction:* If `KS`, `SM`, or `Sylvester-MinRank` achieves strictly fewer peak Macaulay cells than Direct `S_3` or breaks the `d_F4 >= |B|` degree floor on any instance `[pcc:unverified]`.

- **P4 (Panel 4 — Zero-Dependency Lean 4 Formalization):**
  - `lean/MinRankSupportMinorsSemaev.lean` compiles under `leanprover/lean4:v4.34.1` in `< 15 s` with **`>= 55` constructive proved theorems**, **`0 sorry`**, zero external dependencies, and standard axioms only `[pcc:unverified]`.
