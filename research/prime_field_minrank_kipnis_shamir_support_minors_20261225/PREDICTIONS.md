# Pre-Registered Predictions (`PRIME-MULTIVARIATE-MINRANK-KIPNIS-SHAMIR-SUPPORT-MINORS-EC-20261225`)

All thresholds and expected bands below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Panel 1 — Live Support-Minors `r = 1, 2` & Kipnis–Shamir Positive Control A):** Across all `24` primes (`12b..20b`), exact Support-Minors recovers `24/24` (`100.0%`) planted rank-`1` (`n = 5, K = 4`, `50 x 25`, unique 1D kernel) and `24/24` (`100.0%`) planted rank-`2` (`n = 6, K = 4`, `120 x 75`, unique 1D kernel) secrets $x^*$ with `48/48` (`100.0%`) exact Kipnis–Shamir kernel verification ($M(x^*)v = 0, v \ne 0$), and both exhibit constant $O(1)$ field-op complexity with OLS `ops30` slopes vs $\log_2(p)$ in `[-0.05, +0.05]` (`<< 0.50`) (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any failed secret recovery, non-unique kernel, KS verification failure, or `|OLS slope| > 0.08` `[pcc:unverified]`.

- **P2 (Panel 2 — Live $\mathbb{F}_p^+$ Additive-DLP & HFE Symmetric Rank-`2` Positive Control B):** Across all `24` primes (`12b..20b`), both the $\mathbb{F}_p^+$ additive-DLP rank-`1` pencil (`24/24`, `det [[G, Q], [1, k]] = 0` + `3x3` SM recovery) and HFE-style symmetric rank-`2` quadratic-form pencil (`24/24`, `n = 6, K = 4`, `120 x 75`) achieve `100.0%` exact recovery in $O(1)$ (`|OLS ops30 slope| <= 0.05 << 0.50`) (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any failed recovery or symmetry/rank violation `[pcc:unverified]`.

- **P3 (Panel 3A — Semaev `S_3` Symmetric Quadratic-Form Pencil Audit):** Across `28,000` cold prime-order targets (`28` curves `12b..18b` $\times$ `1,000` targets), `28,000/28,000` (`100.0%`) satisfy exact quadratic-form parity $v^T M_{S_3}(x_Q) v = S_3(x_1, x_2, x_Q)$, `0` targets show secret-$k$-specific rank drops (`det` is `100%` invariant under $k \mapsto N - k$), `|AUC - 0.50| < 0.015`, and `MI_bc < 0.005` bits (`[pcc:unverified]`).
  - *Falsification / positive lead:* If `|AUC - 0.50| >= 0.03` or `MI_bc >= 0.02` bits or any $k$-dependent rank drop occurs `[pcc:unverified]`.

- **P4 (Panel 3B & 3C — Cold `E(F_p)` Coordinate Hankel Full-Rank Wall & SM Combinatorial Blowup):** Across all `28` cold prime-order curves (`12b..18b`), `84/84` (`100.0%`) Hankel pencils $H_m(k)$ ($m \in \{6, 8, 12\}$) attain exact full rank `rank == m` (`0` MinRank defects, `0` non-trivial KS kernels), and `0/28` target-coupled `E(F_p)` pencils admit any non-trivial Support-Minors kernel at `r = 1` or `r = 2`. In Panel 3C, $\log_2(\text{cols}(n, n/2, n))$ grows linearly in $n$ with OLS slope in `[0.95, 1.15]` (exponential $2^n$ blowup), while `r = n - 2` is strictly underdetermined (`rows < cols`) for all $n \in \{6, 8, 10, 12, 16, 20\}$ (`[pcc:unverified]`).
  - *Falsification / positive lead:* If `>= 3` cold Hankel pencils show persistent `rank <= m - 2` or any cold target-coupled pencil recovers `k` via Support-Minors `[pcc:unverified]`.

- **P5 (Panel 4 — End-to-End Live Benchmarks):** `minrank_sm_r1_control` (`24/24`) and `minrank_sm_r2_hfe_control` (`24/24`) solve in $O(1)$ (`|slope| <= 0.05`), `cold_ec_pollard_rho_w16_neg` verifies `112/112` (`100.0%`) cold solves with OLS `ops30` slope in `[0.42, 0.58]` and $O(1)$ RAM (`< 2 KiB`), while `cold_ec_support_minors_pencil_probe` (`0/28`) and `cold_ec_hankel_minrank_probe` (`0/28`) achieve zero cold ECDLP solves (`[pcc:unverified]`).

- **P6 (Panel 5 — Zero-Dependency Core Lean 4 Formalization):** `lean/MinRankKipnisShamirSupportMinorsEcWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 120` public constructive theorems, `0 sorry`, and standard axioms `[propext, Quot.sound]` only (`[pcc:unverified]`).
