# Pre-Registered Predictions (`PRIME-GALOIS-DESCENT-ARTIN-SCHREIER-TRACE-ZERO-VARIETY-20261225`)

All thresholds and expected ranges below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Panel 1 — Live $E(\mathbb{F}_{p^3})$ & $T_3(E)$ Exact Algebra, Frobenius-Quotient $\rho$, and Sub-$\rho$ $O(p^{4/3})$ IC):**
  - Across all `16` cubic-extension curves (`p` in `5b..11b`, `#T_3(E)` in `10b..22b`, `#E(F_{p^3})` in `15b..33b`), `100.0%` satisfy exact `#T_3(E) == p^2 + (t - 1)p + (t^2 + t + 1)`, `#E(F_{p^3}) == #E(F_p) * #T_3(E)`, and `#T_3(E) + N*(2*p + t + 2) == 3*(p^2 + p + 1)`; `1,600 / 1,600` (`100.0%`) random points satisfy exact orthogonal splitting $P = P_{\mathbb{F}_p} + P_{T_3}$, $\pi^2(P_{T_3}) + \pi(P_{T_3}) + P_{T_3} = \mathcal{O}$, and $S_3(x, x^p, x^{p^2}) = 0$ symmetric compression; `320 / 320` (`100.0%`) cubic Weil-restriction $S_3$ decompositions recover exact roots; and the explicit $k = 3$ MNT control verifies $N \mid (p^2 + p + 1) \implies N \mid \#T_3(E)$ (`[pcc:unverified]`).
  - Across `12` curves (`96` targets), both bare $T_3(E)$ $\rho$ and $\langle -1, \pi \rangle$ Frobenius-quotient $\rho$ verify `96 / 96` (`100.0%`) exact $[k_{\text{rec}}]G_{T_3} == Q_{T_3}$, with Frobenius-quotient speedup inside `[1.90x, 2.90x]` (centered near $\sqrt{6} \approx 2.45\times$) (`[pcc:unverified]`).
  - Across `10` curves (`20` targets), live $O(p^{4/3})$ trace-zero subspace index calculus + sparse Wiedemann verifies `20 / 20` (`100.0%`) exact $[k_{\text{rec}}]G == Q$ in $E(\mathbb{F}_{p^3})$ with log-log OLS scaling slope `< 0.445` in $\log_2 |E(\mathbb{F}_{p^3})|$, strictly below bare $E(\mathbb{F}_{p^3})$ Pollard $\rho$ (`20 / 20` verified, OLS slope in `[0.47, 0.54]`) (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any failed algebraic identity, any unverified discrete log, Frobenius-quotient speedup `< 1.70x`, or $E(\mathbb{F}_{p^3})$ IC OLS slope `>= 0.46` (`[pcc:unverified]`).

- **P2 (Panel 2 — Live $T_5(E)$ Exact Quintic Trace-Zero Verification):**
  - Across all `8` quintic-extension curves (`p` in `5b..8b`), `8 / 8` (`100.0%`) satisfy exact `#T_5(E) == #E(F_{p^5}) / #E(F_p)`, `400 / 400` (`100.0%`) projected trace-zero points satisfy $\sum_{j=0}^4 \pi^j(P_{T_5}) = \mathcal{O}$ and $[#T_5(E)]P_{T_5} = \mathcal{O}$, and `8 / 8` satisfy $E(\mathbb{F}_p) \cap T_5(E) = \{\mathcal{O}\}$ (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any failed quintic trace-zero cardinality or annihilation check (`[pcc:unverified]`).

- **P3 (Panel 3 — Core Cold Prime-Order $E(\mathbb{F}_p)$ Triple Obstruction across `28` Curves, `28,000` Targets):**
  - **(3A)** `28 / 28` curves have $T_1(E) = \{\mathcal{O}\}$ (`0` non-trivial points) and `28,000 / 28,000` (`100.0%`) cold targets $(G, Q_i)$ lifted into $E(\mathbb{F}_{p^3})$ are annihilated to $\mathcal{O}$ by $\phi_{T_3}(P) = [3]P - \operatorname{Tr}_3(P)$ (`[pcc:unverified]`).
  - **(3B)** `28 / 28` cold curves satisfy $N \nmid (p^2 + p + 1)$ and $\gcd(N, \#T_3(E)) = 1$; `28,000 / 28,000` masked points $Q'_i = Q_i + R_i$ satisfy $\phi_{T_3}(Q'_i) = \phi_{T_3}(R_i)$ identically; pooled ROC AUC lies within `[0.485, 0.515]` and pooled bias-corrected mutual information satisfies $|\widehat{\text{MI}}_{\text{bc}}| < 0.005$ bits (`[pcc:unverified]`).
  - **(3C)** Base-change Gaudry–Diem $O(p^{2 - 2/n})$ is strictly super-$\rho$ ($2 - 2/n > 1/2$) on `28 / 28` curves for every $n \ge 2$, with `+213.3` bits ($n = 3$) and `+281.6` bits ($n = 5$) penalty at `256b` (`[pcc:unverified]`).
  - *Falsification of null / positive lead:* Any non-annihilated cold target under $\phi_{T_3}$, any cold non-$k=3$ curve with $\gcd(N, \#T_3(E)) > 1$, or masked-target AUC `> 0.53` / $\widehat{\text{MI}}_{\text{bc}} > 0.01$ bits (`[pcc:unverified]`).

- **P4 (Panel 4 — Live End-to-End 5-Arm Benchmark):**
  - `cold_ec_pollard_rho_w16_neg` verifies `112 / 112` (`100.0%`) cold $E(\mathbb{F}_p)$ solves (`28` curves $\times$ `4` targets) with OLS slope in `[0.45, 0.55]` and $O(1)$ RAM, while `cold_ec_t3_projection_probe` solves `0 / 28` curves (`0 / 28,000` targets) and `cold_ec_basechange_efp3_ic_cost` loses `28 / 28` curves with strictly super-$\rho$ scaling (`OLS > 1.25` in $\log_2 N$) (`[pcc:unverified]`).
  - *Falsification of null / positive lead:* Any cold curve where trace-zero projection or base-change extension IC beats $W = 16$ Pollard $\rho$ (`[pcc:unverified]`).

- **P5 (Panel 5 — Core Lean 4 Formalization):**
  - `lean/TraceZeroSubvarietyGaloisWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 120` public constructive theorems, `0 sorry`, zero external dependencies, and standard axioms `[propext, Quot.sound]` only (`[pcc:unverified]`).
