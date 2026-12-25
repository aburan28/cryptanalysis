# Predictions: `LEAD-ICB-oakley-quintic-tower` (`RQ-OAKLEY-264353`, `EXP-OAKLEY-2c0552`, `H-OAKLEY-602f93`, `H-OAKLEY-2fae30`)

Status: Frozen preregistration (Commit 1). Every empirical assertion is tagged `[pcc:unverified]`.

## Preregistered Quantitative Predictions

- **P1 (Panel 1 — RFC 2409 Oakley Group 3 & Group 4 Audit & Non-Transfer, confidence 0.99):**
  Both RFC 2409 Oakley curves pass exact verification: $f_{155}(u) = u^{155} + u^{62} + 1$ and $f_{185}(u) = u^{185} + u^{69} + 1$ are irreducible over $\mathbb{F}_2$; `#E_3 = 12 * r_3` (`152`-bit prime $r_3$) and `#E_4 = 4 * r_4` (`183`-bit prime $r_4$) satisfy the Hasse bound and annihilate the RFC 2409 generators (`0x7b`, `0x18`); both curves satisfy $b^{2^p} \neq b$ and $b^{2^5} \neq b$ (non-Koblitz, not defined over $\mathbb{F}_{2^p}$ or $\mathbb{F}_{2^5}$); both yield exact GHS Artin–Schreier magic number $m(E) = 5$ and GHS genus $g = 16$; and `transfers_to_prime_field_fp: false` holds unconditionally against `secp256k1`, `NIST-P256`, and prime-degree binary `c2tnb191..431`. `[pcc:unverified]`

- **P2 (Panel 2 — Stage-0 Identity, Frobenius-Square Reduction of `S_6`, and `chained S_3` vs `unchained S_6`, confidence 0.95):**
  1. `EXP-OAKLEY-2c0552` (`H-OAKLEY-2fae30`): `disagreement_count == 0` across all `83,521` ordered quadruples on $y^2 = x^3 + x + 1 / \mathbb{F}_{17}$ (`planted_ok: true`), and `100%` equivalence across sign-search, chained $S_3$, $S_6$, and $\widetilde{S}_6$ on characteristic-2 quintic towers.
  2. Exact symbolic $S_6(E_1..E_6, b)$ over $\mathbb{F}_2$ has `703` terms, max degree `16` in each $x_i$, and **every monomial has strictly even exponents in $(E_1, E_2, E_3, E_4, E_5)$**, so $S_6(e_1, e_2, e_3, e_4, e_5; x_R, b)$ (`1,281` distinct monomials) has strictly even exponents in **all four** of $(e_1, e_2, e_3, e_4)$. Substituting $(u_1, u_2, u_3, u_4, e_5) = (e_1^2, e_2^2, e_3^2, e_4^2, e_5)$ is an exact bijection on $\mathbb{F}_{2^p}^5$ dropping the algebraic quotient dimension **$16\times$** ($D_5 = 2^{20} = 1{,}048{,}576 \to D_{5,\text{red}} = 2^{16} = 65{,}536$), FGLM state **$256\times$**, and FGLM work **$4096\times$** (`12` bits).
  3. Native Rust F4 and `msolve 0.11.0` agree `100%` on $n = 3$ ($D_3 = 64 \to 16$), $n = 4$ ($D_4 = 4096 \to 512$), and the $n = 5$ 1-variable-specialized slice $\widetilde{S}_6(u_1..u_4; e_5 = c)$ (total degree `8` in $(u_1..u_4)$).
  4. On identical Boolean Weil-restricted instance bytes (`p in {2, 3, 4}`), `unchained_s6` / `frob_s6_red` ($5p$ Boolean variables) dramatically outperform `chained_s3` ($20p$ Boolean variables) inside `msolve 0.11.0` (`100%` answer agreement on all completed instances, with `chained_s3` hitting steep Macaulay growth or timeout by $p = 3..4$).
  5. Calibrated $\mathbb{F}_q$-independent Gröbner constant $K_5$ in Oakley rho-step units sits in `[2^{39}, 2^{44}]` for Frobenius-reduced $\widetilde{S}_6$ (sparse-FGLM to dense-FGLM) and `[2^{51}, 2^{56}]` for unreduced $S_6$. `[pcc:unverified]`

- **P3 (Panel 3 — Live SAT / CDCL Arm `cadical` & `kissat` on `E / F_{2^{5p}}`, confidence 0.95):**
  1. `100%` of SAT witnesses returned by `cadical` and `kissat` on planted-SAT draws across $p \in \{2, 3, 4, 5\}$ verify on $E(\mathbb{F}_{2^{5p}})$ with $x_i \in \mathbb{F}_{2^p}$, and `0%` false-SAT occurs on certified-UNSAT draws.
  2. Consistent with `H-OAKLEY-602f93`, pure CDCL (`cadical`, `kissat` without native XOR-Gauss) exhibits exponential conflict growth $\text{conf}(p) = c \cdot 2^{\hat{k} p}$ with fitted slope $\hat{k} \ge 3.5$ on $n = 5$ (and $\hat{k}_{n=3} \ge 1.8$ on the $n = 3$ chained-$S_3$ bridge), far above the Gaudry–Diem $1.6p$ asymptotic, placing SAT-vs-Gröbner crossover at $p^* \in [9, 14]$ so small-$p$ ladder wins over $K_5$ are strictly a small-$p$ artifact.
  3. At $p = 2, 3$, size-matched random $p$-dim subspaces $V_{\text{rand}}$ do not improve SAT/Gröbner scaling over $V = \mathbb{F}_{2^p}$. `[pcc:unverified]`

- **P4 (Panel 4 — Three-Metric Pricing Verdict vs GHS Genus-16 & Matched Rho, confidence 0.95):**
  1. **Unreduced $S_6$ ($D_5 = 2^{20}$):** Dominated by BOTH GHS genus-16 AND matched rho on Oakley Group 3 and Group 4 across ALL three metrics (`M0`, `M1`, `M2`).
  2. **Frobenius-reduced $\widetilde{S}_6$ ($D_{5,\text{red}} = 2^{16}$):** Despite a `12`-bit FGLM breakthrough over unreduced $S_6$ (allowing `M0` time-only to beat rho on Group 4 by `~5..9` bits under sparse-FGLM, though still losing to rho on Group 3), **direct $n = 5$ decomposition STILL LOSES to GHS genus-16 on BOTH Oakley Group 3 AND Group 4 on `M0` (time-only)** (break-even requires $K_5 < 2^{39.0}$ on Group 3 and $K_5 < 2^{38.7}$ on Group 4, below the measured/calibrated $K_5^{\text{frob}}$), **and loses overwhelmingly on `M1` (mesh AT) and `M2` (`TxM` / `MM-1`)** because each worker holds $D_{5,\text{red}}^2 \cdot p \ge 2^{37}$ bits (`> 16 GiB`).
  3. **SAT / CDCL arm:** Extrapolates above exhaustive group search (`> 152b` on Group 3, `> 183b` on Group 4) under both the $2^{4p}$ affine-core lower bound and fitted CDCL slopes.
  4. **Closure Verdict:** Direct $n = 5$ Gaudry–Diem decomposition on Oakley Group 3 and Group 4 is **strictly dominated by the GHS genus-16 transfer route across all three metrics**, closing `LEAD-ICB-oakley-quintic-tower` as `closed_dominated` with `transfers_to_prime_field_fp: false`. `[pcc:unverified]`

- **P5 (Panel 5 — Core Lean 4 Formalization, confidence 0.99):**
  `lean/BinOakleyQuinticN5.lean` compiles cleanly under `leanprover/lean4:v4.34.1` with $\ge 32$ theorems, `0 sorry`, zero external dependencies, and standard axioms only. `[pcc:unverified]`
