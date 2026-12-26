# Pre-Registered Predictions (`PRIME-TROPICAL-BERKOVICH-CHIPFIRING-20261225`)

All thresholds and expected ranges below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Control 1A — Polynomial-Time `Jac(G)` DLP & Exponential Speedup):** Across all `19` finite graphs (`70` instances, `|V| in [8..32]`, `|Jac(G)|` spanning `2^{10.8..43.6}` on high-order families plus plain cycles `C_n`), exact Laplacian adjugate/CRT recovery succeeds on **`70/70` (`100.0%`)** of Dhar-reduced targets with `L(G) * phi == D_2 - k_rec * D_1` verified identically, demonstrating `10^2x..10^6x` speedup over Pollard $\rho$ as `|Jac(G)|` reaches `43+` bits (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any unverified `Jac(G)` DLP recovery (`< 100%`) `[pcc:unverified]`.

- **P2 (Control 1B — Tate Curve Berkovich Skeleton Valuation Homomorphism):** Across all `4` split multiplicative-reduction Tate curves (`n in {5, 7, 11, 13}`, `v_p(Delta) = n > 0`, `v_p(j) = -n < 0`), the valuation map satisfies `trop(P + Q) == trop(P) + trop(Q) mod n` on **`6,000/6,000` (`100.0%`)** algebraic point pairs and recovers `k mod n` in $O(1)$ time on **`400/400` (`100.0%`)** targets (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any homomorphism or Weierstrass verification discrepancy `[pcc:unverified]`.

- **P3 (Good-Reduction `E(F_p)` Collapse & Factor-Base Graph `Jac(G_B)` Null):** All **`24/24` (`100.0%`)** prime-order curves $E(\mathbb{F}_p)$ (`12..18b`) exhibit smooth good reduction (`v_p(Delta) = 0`, `v_p(j) >= 0`, trivial 1-vertex dual graph `|Jac({v_0})| = 1`). Across all `288` synthetic factor-base graphs (`|B| in {16, 32, 64}`, `4` topologies), exact homology rank satisfies `rank(H_1(G)) == R - |V| + c` on **`288/288` (`100.0%`)** trials, chip-firing yields **`0`** new $E(\mathbb{F}_p)$ discrete-log relations outside the collected edge span, and mutual information of Laplacian potentials / Fiedler eigenvectors / Dhar chip counts with unknown `k mod N` matches the permutation null (`mean |Z| < 2.0`) (`[pcc:unverified]`).
  - *Falsification of null / positive lead:* If any synthetic factor-base graph generates genuine new $E(\mathbb{F}_p)$ discrete-log relations or persistent `|Z| > 4.0` MI across bit-lengths `[pcc:unverified]`.

- **P4 (Char-0 `E(Q)` Kapranov Positive Control):** On `3` rational elliptic curves $E(\mathbb{Q})$, **`100.0%`** of genuine rational `S_3` (`300/300`) and `S_4` (`120/120`) relations satisfy `S_m == 0` identically and attain the minimum $\ell$-adic valuation at least twice (`t_min >= 2`) for EVERY prime $\ell \in \{2, 3, 5, 7\}$, cleanly separating from matched random non-relation rational tuples (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any genuine `E(Q)` relation failing `t_min >= 2` for any $\ell \in \{2, 3, 5, 7\}$ `[pcc:unverified]`.

- **P5 (Prime-Field `E(F_p)` Mod-`p` Kapranov Destruction for `S_3` & `S_4`):** Across `24` prime-order curves (`12..20b`), `24,000` genuine vs `24,000` matched random `S_3` triples and `4,800` genuine vs `4,800` matched random `S_4` quadruples show **zero tropical enrichment** (`|Z| < 2.0` across all $\ell \in \{2, 3, 5, 7\}$ and Archimedean $\infty$, with `S_3` wraparound quotient $|q| = |S_3|/p \sim p^3$ erasing the char-0 Kapranov corner condition) (`[pcc:unverified]`).
  - *Falsification of null / positive lead:* If any prime $\ell \in \{2, 3, 5, 7\}$ or Archimedean amoeba criterion exhibits `|Z| > 3.5` enrichment on genuine $E(\mathbb{F}_p)$ relations relative to matched random point tuples `[pcc:unverified]`.

- **P6 (Constructive Lean 4 Formalization):** `lean/TropicalBerkovichChipFiring.lean` builds cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with **`>= 55` constructive proved theorems**, `0 sorry`, `0 axiom`, `0 native_decide`, and standard Lean core axioms only (`[pcc:unverified]`).
