# Pre-Registered Predictions (`PRIME-WARING-CATALECTICANT-APOLARITY-SEMAEV-20261225`)

All thresholds and expected bands below are frozen prior to implementation and measurement (`[pcc:unverified]`).

- **P1 (Positive Control 1A — Planted Waring-Rank Ternary Quartics & Apolarity Recovery):** Across all `50` planted Waring-rank-$r$ ternary quartics ($r \in \{1, 2, 3, 4, 5\}$, `10` instances per rank over `16..24b` prime fields), `50/50` (`100.0%`) achieve exact $\mathrm{rank}(\mathrm{Cat}_{2,2}(F)) = r$, and for $r \in \{1, 2, 3\}$, `30/30` (`100.0%`) achieve exact blind Sylvester / Stetter–Möller recovery of all linear forms, weights, and all `15/15` monomial coefficients of $F$ (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any rank mismatch (`< 50/50`) or any $r \in \{1,2,3\}$ reconstruction failure (`< 30/30`) `[pcc:unverified]`.

- **P2 (Positive Control 1B — Singular Curve $\Delta_E = 0$ Catalecticant Rank Collapse):** Across all `16` primes (`12..18b`):
  - On the `10 x 10` quaternary $\mathrm{Cat}_{2,2}(\tilde{S}_3(X_1,X_2,X_3,Z))$, cuspidal curves ($A = B = 0$) collapse cleanly to exact rank `6/10` (`16/16`), nodal curves ($A = -3c^2, B = 2c^3$) drop cleanly to exact rank `9/10` (`16/16`), and $j = 0$ smooth curves ($A = 0, B \ne 0$) drop cleanly to exact rank `8/10` (`16/16`), versus exact full rank `10/10` (`16/16`) on generic smooth and $j = 1728$ curves (`[pcc:unverified]`).
  - On the `6 x 6` ternary $\mathrm{Cat}_{2,2}(\tilde{S}_3(X_1,X_2,Z;x_Q))$, evaluating at the cusp $x_Q = 0$ (cuspidal) or node $x_Q = c$ (nodal) collapses rank cleanly from `6` to `3` (`16/16` each) (`[pcc:unverified]`).

- **P3 (Panel 2A & 2B — Smooth Prime-Order `E(F_p)` Exact $\tilde{S}_3$ Catalecticant Rank & Closed-Form Determinant):**
  - Across `32` generic smooth prime-order curves (`12..20b`, `16,384` points $x_Q$), the closed-form `6 x 6` determinant identity matches Gaussian-elimination $\det(\mathrm{Cat}_{2,2}(\tilde{S}_3(X_1,X_2,Z;x_Q)))$ on `16,384/16,384` (`100.0%`) points, and `>= 99.9%` of curve points attain maximal full rank `6/6` (certifying Waring rank $\ge 6$) (`[pcc:unverified]`).
  - Across all `32/32` curves, the `10 x 10` quaternary $\mathrm{Cat}_{2,2}(\tilde{S}_3(X_1,X_2,X_3,Z))$ determinant matches $108 \cdot 6^{-10} A^2(4A^3 + 27B^2) \bmod p$ with `100.0%` exact parity and attains maximal full rank `10/10` (`32/32`, certifying Waring rank $\ge 10$) (`[pcc:unverified]`).
  - *Falsification of obstruction / positive lead:* If any generic smooth prime-order curve exhibited `10 x 10` rank `< 10` or `6 x 6` full-rank fraction `< 99.0%` `[pcc:unverified]`.

- **P4 (Panel 2C — $m = 3$ Homogenized $\tilde{S}_4$ Maximal Non-Trivial Catalecticant Ranks):**
  - Across `32` curves (`2,048` targets $x_Q$), the `10 x 10` $\mathrm{Cat}_{2,2}(\tilde{S}_4^{\mathrm{sym}}(e_1,e_2,e_3,Z;x_Q))$ attains exact rank `9/10` on `>= 99.5%` of targets with its unique 1D kernel annihilated `100.0%` (`2,048/2,048`) by the exact universal triple-point vector $v_2(u(x_Q))$ (`[pcc:unverified]`).
  - Across `64` targets (`2` per curve), raw degree-12 $\tilde{S}_4(X_1,X_2,X_3,Z;x_Q)$ attains maximal non-trivial ranks `35/35` (`Cat_{4,8}`), `53/53` (`Cat_{5,7}`), and `72/72` (`Cat_{6,6}`, certifying Waring rank $\ge 72$) on `>= 95%` (`64/64` expected) of targets, with `0` low-rank Waring collapses (`[pcc:unverified]`).
  - *Falsification of obstruction / positive lead:* If $\tilde{S}_4^{\mathrm{sym}}$ rank fell below `8` or raw `Cat_{6,6}` rank fell below `60` on smooth curves `[pcc:unverified]`.

- **P5 (Panel 3 — Evaluation-Value Rank `3` vs Zero-Indicator Rank $\Theta(|B|)$ Separation & `64/64` Pollard $\rho$):**
  - Across `24` prime-order curves (`12..18b`) and $|B| \in \{16, 32, 64\}$ (`72` grid instances): the raw evaluation matrix $V_{i,j} = S_3(b_i,b_j,x_Q) \bmod p$ has exact $\mathbb{F}_p$-rank `3` on `72/72` (`100.0%`) instances, while the paired zero-indicator matrix $Z_{i,j}$ inflates to $\mathbb{F}_p$-rank $\ge 0.90 |B|$ (`~|B|`) and $\mathbb{R}$-SVD effective rank $\ge 0.85 |B|$, and the uniform target-relation matrix $R_{q,i}$ inflates to $\mathbb{F}_p$-rank and $\mathbb{R}$-SVD effective rank $\ge 0.75 |B|$, both matching their matched random sparse null distributions within `|Z| < 2.0` (`[pcc:unverified]`).
  - All `64/64` (`100.0%`) matched $W = 16$ Pollard $\rho$ solves across `32` prime-order curves (`12..20b`) verify `[k_rec]G == Q` with mean $S_\rho \in [1.0, 2.5]$ (`[pcc:unverified]`).
  - *Falsification of obstruction / positive lead:* If $Z_{i,j}$ or $R_{q,i}$ exhibited sublinear rank ($< 0.50 |B|$ at $|B| = 64$) or significant deviation (`|Z| > 3.0`) below the matched random sparse null `[pcc:unverified]`.

- **P6 (Panel 4 — Zero-Dependency Core Lean 4 Formalization):** `lean/WaringCatalecticantSemaev.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 55` constructive theorems, `0 sorry`, and standard axioms only (`[pcc:unverified]`).
