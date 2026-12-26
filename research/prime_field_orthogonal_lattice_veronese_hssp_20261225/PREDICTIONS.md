# Pre-Registered Predictions (`PRIME-ORTHOGONAL-LATTICE-VERONESE-HSSP-20261225`)

All thresholds, null bounds, and falsification criteria below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Panel 1 Positive Controls — `100.0%` Live Recovery):**
  - **Control 1A (Nguyen–Stern HSSP):** Exact Cohen LLL on $L^\perp(a) \bmod M$ extracts the $(m-n)$ integer-orthogonal basis vectors ($V C = 0$ over $\mathbb{Z}$) and blindly recovers the exact binary matrix $C$ and secret weights $x \bmod M$ on **`48/48` (`100.0%`)** instances (`28..36b`, `n in {2, 3, 4}`, `m in {10, 12, 16}`) (`[pcc:unverified]`).
  - **Control 1B (Kannan HNP):** Exact Cohen LLL on the Kannan-embedded HNP lattice recovers the exact secret key $d$ on **`48/48` (`100.0%`)** biased-nonce instances (`24..32b`, `8..12` known MSBs) (`[pcc:unverified]`).
  - **Control 1C (Collinear Riemann–Roch):** Exact $\mathbb{F}_p$ $3 \times 3$ Veronese $(1, x, y)$ determinant detects **`240/240` (`100.0%`)** planted collinear triples across `24` prime-order curves (`16..28b`) with `0` false positives (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any failed control recovery (`< 48/48`, `< 48/48`, or `< 240/240`) or any non-collinear false positive `[pcc:unverified]`.

- **P2 (Panel 2 Prime-Order `E(F_p)` Coordinate Orthogonal-Lattice Decoupling):**
  - Across `24` prime-order curves (`16..28b`) and $m \in \{6, 8, 12, 16\}$, all **`12,096/12,096` (`100.0%`)** LLL-reduced basis vectors (`6,048` from $L^\perp(x)$ + `6,048` from $L^\perp(x, y)$) satisfy exact $\mathbb{F}_p$ orthogonality and exact `[s_v]G == R_v` group parity (`[pcc:unverified]`).
  - **Group-zero hits (`R_v == O`):** **`0`** cold hits (matching $1/N$ null; `< 3` expected across all `12,096` vectors) (`[pcc:unverified]`).
  - **Small-$x$ smoothness (`x(R_v) < p/16`):** Both $L^\perp(x)$ and $L^\perp(x, y)$ match norm-identical random short vectors `v_rand` and the `1/16 = 6.25%` null with `|Z| < 2.0` (`[pcc:unverified]`).
  - **Scalar uniformity (`s_v mod N`):** `16`-bin Pearson $\chi^2$ Wilson–Hilferty `|Z| < 2.0` and Kolmogorov–Smirnov $p > 0.05$ for both $L^\perp(x)$ and $L^\perp(x, y)$ (`[pcc:unverified]`).
  - **Ternary $x$-coordinate subset-sum transfer:** Across hundreds/thousands of genuine verified ternary solutions $\sum v_i x(P_i) \equiv x(Q) \pmod p$ ($v_i \in \{-1, 0, 1\}^{16}$) and `96` LLL subset-sum trials, **`0.0%`** transfer to $\sum v_i P_i = \pm Q$ in $E(\mathbb{F}_p)$ (`[pcc:unverified]`).
  - *Falsification of obstruction / positive lead:* If $L^\perp(x)$ or $L^\perp(x, y)$ produced `|Z| >= 3.0` smoothness enrichment, `>= 5` cold group-zero hits, or `> 0.5%` subset-sum transfer to $E(\mathbb{F}_p)$ `[pcc:unverified]`.

- **P3 (Panel 3 Veronese Riemann–Roch Embeddings & `64/64` Cold Solver Comparison):**
  - **Sub-panel 3A:** Exact $\mathbb{F}_p$ Veronese determinants vanish on **`320/320` (`100.0%`)** planted `4`-point zero-sum tuples (`L(4O)`) and **`320/320` (`100.0%`)** planted `6`-point zero-sum tuples (`L(6O)`), versus **`0/320` (`0.0%`)** on random non-zero-sum `4`-tuples and **`0/320` (`0.0%`)** on random non-zero-sum `6`-tuples (allowing at most `<= 1` accidental $1/p$ hit on `12b` curves) (`[pcc:unverified]`).
  - **Sub-panel 3B:** Across `1,408` exact Veronese LLL orthogonal basis vectors (`640` deg-2 + `768` deg-3, `100.0%` verified orthogonal mod $p$), small-$x$ smoothness matches norm-identical `v_rand` with `|Z| < 2.0` and zero excess group-zero hits (`[pcc:unverified]`).
  - **Sub-panel 3C:** Across all **`64/64`** matched targets (`12..18b`, `192/192` verified `[k_rec]G == Q`), `lll_filtered_ic` is strictly slower in BOTH total `ops30` AND `wall_ms` than BOTH `direct_ic` AND `pollard_rho_w16` on **`64/64` (`100.0%`)** targets, with all three solvers scaling at $\Omega(N^{1/2})$ (OLS `ops30` slopes in `[0.45, 0.65]`) (`[pcc:unverified]`).
  - *Falsification of obstruction / positive lead:* If `lll_filtered_ic` beat `direct_ic` or `pollard_rho_w16` in `ops30` or `wall_ms` on `>= 5/64` targets or achieved OLS `ops30` slope `< 0.42` `[pcc:unverified]`.

- **P4 (Panel 4 Zero-Dependency Core Lean 4 Formalization):**
  - `lean/PrimeOrthogonalVeroneseHssp.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with **`>= 55`** constructive theorems, **`0 sorry`**, zero `native_decide`, and standard axioms only (`[pcc:unverified]`).
