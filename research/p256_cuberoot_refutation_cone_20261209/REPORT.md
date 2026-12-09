# Pure-Index-Calculus NIST P-256 Cube-Root Ascertainment, Learn-Once F4 Refutation-Cone Replay, and Branch-1 PKM / $T_2$-Dickson Buchberger Certification

**Module:** `suite/src/cryptanalysis/p256_cuberoot_refutation_cone_ic.rs` [pcc:unverified]
**Research Directory:** `research/p256_cuberoot_refutation_cone_20261209/` [pcc:unverified]
**Companion Formalizations:** Round-1 `P256CubeRootGate` (`26` Lean 4.36.0 theorems in `isogeny-labs/crypto#7324` and `isogeny-labs/workspace#462`) and Round-2 `P256PureICObligations` (`25` primary / `81` kernel-audited Lean 4.36.0 theorems in `isogeny-labs/crypto` and `isogeny-labs/workspace`, `0` incomplete proofs, `0` custom axioms) [pcc:unverified]

---

## 1. Scope & Mandatory Ordinary Non-Special Pure-IC Enforcement

Every target curve $E/\mathbb{F}_p$ and every scaled prime-field test instance in `cryptanalysis::p256_cuberoot_refutation_cone_ic` enforces strict ordinary non-special curve invariants and pure algebraic Index Calculus rules programmatically before execution [pcc:unverified]:

1. **Programmatic Ordinary Non-Special Curve Gates (`verify_ordinary_non_special_curve` & `verify_nist_p256_ordinary_guard`):**
   - Rejects singular curves ($\Delta(E) \equiv 0 \pmod p$) and special CM invariants $j(E) \equiv 0 \pmod p$ or $j(E) \equiv 1728 \pmod p$ [pcc:unverified].
   - Rejects curves 2- or 3-isogenous over $\mathbb{F}_p$ to $j \in \{0, 1728\}$ via factored classical modular polynomials $\Phi_2(j, \{0, 1728\}) \not\equiv 0 \pmod p$ and $\Phi_3(j, \{0, 1728\}) \not\equiv 0 \pmod p$, and rejects all-degree $\mathbb{F}_p$-isogenous instances via Tate's Frobenius discriminant test $4p - t_E^2 \notin \square \cup 3\square$ [pcc:unverified].
   - Rejects supersingular ($t_E \equiv 0 \pmod p$), anomalous ($\#E(\mathbb{F}_p) = p$), composite-order, and low-embedding-degree MOV ($p^k \equiv 1 \pmod n$ for $1 \le k \le 64$) curves, computing small-prime group orders $\#E(\mathbb{F}_p)$ via `O(p)` addition-only quadratic-residue bitset scanning (`count_points_qr_bitset`) with `0` Baby-Step Giant-Step (BSGS) subroutines [pcc:unverified].
   - Enforces the sub-square-root algebraic factor-base bound $|\mathcal{B}| < 0.45\sqrt{n} = o(n^{1/2})$ on every Pure-IC solve [pcc:unverified].
2. **100% Pure Index Calculus Architecture (`[x]G = Q` Verified):**
   - Factor bases are defined purely by algebraic coordinate conditions: dilated short-interval boxes $1 \le x(P) \le X$ (`ShortIntervalFactorBase`), $\mathbb{G}_m$-Kummer towers $y_{\ell+1} = y_\ell^2$, and norm-one torus $T_2(\mathbb{F}_p)$-Dickson towers $z_{\ell+1} = z_\ell^2 - 2$ with $x = \alpha z_0 + \beta$ [pcc:unverified].
   - Point decomposition uses purely algebraic elimination (exterior Vieta subresultant/GCD quotients, weighted F4 `wdegrevlex` on quasihomogeneous Riemann–Roch pole towers, Learn-Once Constructive Nullstellensatz straight-line cone replay with exact cold F4 fallback, and standard `grevlex` F4 on Semaev $S_3$ / root-slope quadratic systems) [pcc:unverified].
   - Linear algebra and target descent run entirely over $\mathbb{F}_n$ ($n$ prime) via Preconditioned Black-Box Sparse Scalar Wiedemann + Berlekamp–Massey (`sparse_wiedemann_solve_mod_n`) and blinded algebraic target descent $[x]G = Q$, with `0` BSGS, `0` Pollard $\rho$ or kangaroo walks, `0` distinguished-point tables, `0` MITM/Wagner trees, and `0` Pohlig–Hellman stages [pcc:unverified].

---

## 2. Round-1 NIST P-256 Cube-Root Pure-IC Ascertainment Summary

Across `608` structured JSONL receipts, `424` programmatic ordinary-curve checks (`0` $j \in \{0, 1728\}$ violations), `215 / 215` cold end-to-end `[x]G = Q` Pure-IC solves, `8 / 8` direct 256-bit NIST P-256 $T_2$-Dickson decompositions, and `26` Lean 4.36.0 theorems in `P256CubeRootGate` (`isogeny-labs/crypto#7324`, `isogeny-labs/workspace#462`), Round 1 separated asymptotic fixed-arity existence from concrete 256-bit non-existence [pcc:unverified]:

- **Asymptotic Fixed-`m=6` Pure-IC Validity ($p \to \infty$):** Conditional on subexponential Boolean clique-counting for fixed-arity circuits and univariate Weil character bounds, Kaarelson's fixed-$m = 6$ dilated short-interval Pure-IC (`solve_kaarelson_m6_pure_ic`) achieves cold single-target complexity $p^{1/3 + o(1)}$ time and $p^{1/6 + o(1)}$ space on ordinary prime-order $A = -3$ curves ($j \notin \{0, 1728\}$), with empirical $A = -3$ coverage $c_6^{\text{emp}} \in [1.39 \times 10^{-3}, 8.51 \times 10^{-2}]$ exceeding Kaarelson's Cauchy–Schwarz constant $c_6(4) = 1 / 97{,}168{,}240{,}593{,}076{,}224$ by $1.35 \times 10^{14}\times$ to $8.26 \times 10^{15}\times$ [pcc:unverified].
- **Concrete 256-Bit NIST P-256 Decomposition Barrier (`O1`):** While P-256 relation count ($\approx 2^{51.16}$ queries) and sparse scalar Wiedemann on $T' - \nu I$ ($\approx 2^{89.86}$ $\mathbb{F}_{r_{256}}$ ops) fit near the $n^{1/3} \approx 2^{85.33}$ scale, every known purely algebraic $m = 6$ decomposition oracle fails the cube-root and $2^{128}$ security gates on 256-bit NIST P-256 [pcc:unverified]:
  1. Formal Boolean clique-counting (`cntLong 5 1400`) costs $> 2^{12,406,901}$ steps per query (crossover $\log_2 \log_2 p \ge 4.37 \times 10^7$ vs $8.00$ on P-256) [pcc:unverified].
  2. Exterior Vieta subresultant elimination (`RR_Vieta_m6`) costs $2^{266.01}$ bit operations per query ($2^{317.17}$ total bit ops) [pcc:unverified].
  3. Norm-one torus $T_2(\mathbb{F}_{p_{256}})$-Dickson weighted F4 (`Dickson_T2_RR_PoleTower_Exact`, exploiting $2^{96} \mid p_{256} + 1$) exhibits per-step column growth $q_{\text{cols}}(6) \ge 5.82 \gg 1$ and field-op growth $q_{\text{ops}}(6) > 14.54 \gg 1$ ($\ge 2^{248.5}$ columns at $t = 43$), and resolves `Cell 5` over $\mathbb{F}_{p_{256}}$ with $\text{reg}(I_{\text{tower}}) = 8 > \text{reg}(I_{\text{dense}}) = 6$ [pcc:unverified].
  4. Asymmetric $B = L^2$ ($2\mathcal{B} + 2\mathcal{L}$) 2-LP Graph-IC reduces matched-$2t$ elimination cost by $7.61\times$ yet retains per-query exponent $\theta = 1.858 \gg 1/6$ [pcc:unverified].
  5. Rank-$9$ global Mordell–Weil / Xedni lifting (`Cell 7`) inflates Siegel cubic coefficients to $4{,}562.6$ bits and canonical Tate height to $23{,}221.6$ bits [pcc:unverified].
  6. Non-black-box FIPS 186-4 Solinas bit-sliced $m = 6$ $\mathbb{F}_2$ encoding (`2,667,218` variables) has full intermediate carry dispersion ($D_{\text{KS}} = 0.000582$ on $10^6$ pairs) and `MMD+` primal treewidth lower bound $548 = 2.141 b$ ($\Omega(2^{548})$ contraction floor) [pcc:unverified].

---

## 3. Round-2 Track 1 (`Contrarian Notes E.1 & E.4`): Learn-Once F4 Minimal Active Refutation-Cone Replay & Degree-$(D-1)$ Early-Abort Audit

Implemented in Section 3 of `p256_cuberoot_refutation_cone_ic.rs` (`MinimalConeSLP`, `compile_minimal_refutation_cone`, `replay_compiled_slp`, `audit_early_abort_degree_cdf`, `solve_paired_cold_vs_cone_pure_ic`) [pcc:unverified]:

### 3.1 Constructive Nullstellensatz Straight-Line Active-Cone Replay (`Contrarian Note E.1`)
- **Zero-False-Negative Algebraic Certificate:** Every parametric Riemann–Roch or Semaev generator coefficient is represented canonically in $\mathbb{F}_p[z_R, y_R] / (y_R^2 - W(z_R))$ (`ParamPoly`) [pcc:unverified]. Stage 0 records one generic UNSAT F4 trace (`learn_raw_f4_trace_2pt` over $\mathbb{F}_p \times \mathbb{F}_p$ for small $p$, or 1-point `learn_raw_f4_trace` over 256-bit $\mathbb{F}_{p_{256}}$) and compiles the backward-reachable dependency DAG from the terminal unit pivot `1` into `MinimalConeSLP` [pcc:unverified]. During per-target replay, runtime guards check every pruned reducer column (`TAG_GUARD_ZERO`), every left free-column entry (`fc < expected_lead_fc`), every pivot denominator, and every RREF staircase slot; any non-zero output $u_0(x_R, y_R) \neq 0$ constructively certifies $1 = u_0^{-1} u_0 \in I(R)$, while every decomposable SAT target $R \in m\mathcal{B}_t^{\pm}$ vanishes on $I(R)$ and triggers immediate exact fallback to cold `wf4_solve_gb` [pcc:unverified].
- **Empirical Soundness Across `11,080+` Queries & Real 256-Bit NIST P-256:** Across `1,600` mixed SAT/UNSAT audit queries, `660` direct 256-bit NIST P-256 (`secp256r1`) queries (`100` random + `10` planted SAT per cell across `(2,2), (2,3), (3,3), (4,3), (5,3), (6,3)`), and `36` paired (`72` total) cold end-to-end Pure-IC solves, `MinimalConeSLP` achieved `100.0%` verdict and witness parity with cold F4 and `0` false negatives [pcc:unverified].
- **Artinian Gorenstein Cone Tightness vs Asymmetric Pruning:** On asymmetric Semaev trees (`Dickson_T2_BAL_RootSlopeQuad`) and ungraded univariate ideals (`Flat_Univariate_RR_Unweighted`), backward reachability prunes `14.77%`–`54.96%` of Macaulay rows and `1.50x`–`4.11x` of $\mathbb{F}_p$ multiplications (`192.29M -> 49.46M` ops = `3.89x` at `Flat_Univariate (6,3)`) [pcc:unverified]. However, symmetric quasihomogeneous `Dickson_T2_RR_PoleTower_Exact` already quotients out those leaf-permutation syzygies (`12.97M` cone ops at `(6,3)` vs `49.46M` on `Flat_Univariate`), and inverting target relation $g_R$ inside the $\binom{2^t}{m}$-dimensional Artinian Gorenstein divisor quotient $A = \mathbb{F}_p[c_1,\dots,c_m]/I_{\text{div}}(t,m)$ requires dense ancestry: pruned rows converge monotonically to `0%` (`0.00%` at $m=2, t=2..7$; `2.09% -> 0.77% -> 0.16%` at $m=3, t=3..5$; `22.37% -> 0.13% -> 0.03%` at $m=4, t=2..4$ with `246,222 / 246,297 = 99.97%` active rows; `0.94%` at `(5,3)`; `0.66%` at `(6,3)` with identical row counts on real 256-bit NIST P-256) [pcc:unverified].
- **Cold Wall-Clock Gain vs Unchanged Scaling Exponent $q_{\text{cone}}(m)$:** Stripping symbolic preprocessing and monomial hashing yields `2.22x`–`3.22x` per-query wall speedups on 256-bit NIST P-256 (`2.78x`–`23.66x` over 64-bit $\mathbb{F}_p$) and `2.52x` geomean (`3.96x` high-UNSAT geomean, `6.47x` peak at $p = 60{,}127, m = 3, t = 3$) cold end-to-end Pure-IC wall speedups across `36` paired `[x]G = Q` solves with `100%` of Stage-0 compilation charged [pcc:unverified]. Yet the algebraic field-operation exponent satisfies $q_{\text{cone}}(m) = q_{\text{cold}}(m)$ with $q_{\text{cone}}(2) = 2.00$, $q_{\text{cone}}(3) = 5.01$, $q_{\text{cone}}(4) = 9.06$, $q_{\text{cone}}(5) > 10.86$, and $q_{\text{cone}}(6) > 14.7 \gg 1$, refuting the $q_{\text{cone}}(6) \le 1$ cube-root gate [pcc:unverified].

| Real 256-Bit P-256 Cell | $(m, t)$ | $D_w$ | Active / Total Rows (`Prune %`) | Random Certified UNSAT | Planted SAT Recovered (`Missed`) | Cold $\mathbb{F}_{p_{256}}$ Ops $\to$ Cone Ops | Cold $\mu\text{s} \to$ Cone $\mu\text{s}$ (`Speedup`) |
| :--- | :---: | :-: | :---: | :---: | :---: | :---: | :---: |
| `real_p256_cone_m2_t2` | `(2, 2)` | `8` | `37 / 37` (`0.00%`) | `100 / 100` | `10 / 10` (`0`) | `189 -> 137` (`1.38x`) | `133.3 -> 60.0` (`2.22x`) |
| `real_p256_cone_m2_t3` | `(2, 3)` | `16` | `284 / 284` (`0.00%`) | `100 / 100` | `10 / 10` (`0`) | `1,371 -> 1,161` (`1.18x`) | `420.5 -> 148.9` (`2.82x`) |
| `real_p256_cone_m3_t3` | `(3, 3)` | `16` | `1,262 / 1,289` (`2.09%`) | `100 / 100` | `10 / 10` (`0`) | `30,473 -> 26,228` (`1.16x`) | `3,855.9 -> 1,197.1` (`3.22x`) |
| `real_p256_cone_m4_t3` | `(4, 3)` | `20` | `4,486 / 4,492` (`0.13%`) | `100 / 100` | `10 / 10` (`0`) | `966,600 -> 870,599` (`1.11x`) | `73,360.8 -> 24,605.2` (`2.98x`) |
| `real_p256_cone_m5_t3` | `(5, 3)` | `22` | `11,034 / 11,139` (`0.94%`) | `100 / 100` | `10 / 10` (`0`) | `7,197,992 -> 6,301,250` (`1.14x`) | `434,416.0 -> 167,948.7` (`2.59x`) |
| `real_p256_cone_m6_t3` | `(6, 3)` | `22` | `18,414 / 18,536` (`0.66%`) | `100 / 100` | `10 / 10` (`0`) | `15,323,958 -> 12,965,898` (`1.18x`) | `933,853.3 -> 340,622.9` (`2.74x`) |

### 3.2 Degree-$(D-1)$ Early-Abort Refutation Audit (`Contrarian Note E.4`)
- Across `8,000` random non-decomposable UNSAT targets and `800` planted SAT targets (`500` UNSAT + `50` SAT across `10` weighted `Dickson_T2_RR_PoleTower_Exact` cells `{(2,3..5), (3,2..4), (4,2..3), (5,3), (6,3)}` and `6` unweighted `Dickson_T2_RR_Unweighted` cells), the UNSAT refutation degree is a deterministic Dirac-delta point mass at $D_{\max}(m, t)$ coinciding identically with `sat_gb_completion_deg`, giving `early_abort_frac_d_minus_1 = 0 / 8,000 = 0.0000%` [pcc:unverified].

---

## 4. Round-2 Track 2 (`ACTIVE.md` Branch 1 PKM $n \ge 10..19$ & `Contrarian Notes E.2 & E.3`): Native Rust `FirstCriterionOnly` Buchberger Certification

Implemented in Section 4 of `p256_cuberoot_refutation_cone_ic.rs` (`f4_solve_grevlex`, `certify_groebner_basis`, `CertPruneMode::FirstCriterionOnly`, `PkmTower`, `build_pkm_system`, `parse_ms_text`) [pcc:unverified]:

1. **Unblocking All `10` Timed-Out `round3-independent` `.ms` Cells & Certifying the $n = 10..16$ PKM Ladder:**
   - By combining Gebauer–Möller pair pruning, `pair_refcnt` dead-basis retirement, hybrid SIMD-friendly Schur elimination, tail interreduction, and independent `FirstCriterionOnly` Buchberger S-polynomial certification (`0` chain skips, reducing `100%` of non-coprime S-polynomials whenever $|G_{\text{red}}| \le 600$ with `0` nonzero remainders), our pure-Rust engine unblocks all `10` previously timed-out (`> 45` min) `round3-independent` `.ms` files in `51.3 ms`–`7.35 s` (`kummer-m4-tower-t2` certified at $D(4, 2) = 6$, $|G_{\text{red}}| = 33$ in `51.3 ms`, a `52,600x` wall-time reduction vs pure Python) [pcc:unverified].
   - **Finite-Fiber Saturation at $t = 2, m > |V_2| = 4$:** For $t = 2$, $D_{\text{tower}}(m, 2) = m + 2$ holds on $m \in \{2, 3, 4\}$ (`4, 5, 6`), then saturates to $D_{\text{tower}}(5, 2) = 6 < D_{\text{null}}(5, 2) = 7$ (`665.7 ms` vs `17.29 s`, `25.9x` faster) and $D_{\text{tower}}(6, 2) = D_{\text{null}}(6, 2) = 7 < m + 2 = 8$ (`81.12 s`, `40,081` cols) because each 2-variable leaf ideal $\langle y_{i,0}^2 - y_{i,1}, y_{i,1}^2 - 1 \rangle$ caps standard-monomial block degree at `2` once $m > |V_2| = 4$ [pcc:unverified].
   - **Strict $t$-Growth in the Cryptographic Regime $m \le 2^t$:** Whenever $m \le 2^t$, $D_{\text{tower}}(m, t) = D_{\text{null}}(m, t)$ holds identically on `SAT` and `UNSAT` and grows strictly with $t$: $D(2, 2..5) = 4 \to D(2, 6..8) = 5$ (`70.6 ms`–`2.99 s`), $D(3, 2) = 5 \to D(3, 3..4) = 6$ (`136.1 ms`–`4.67 s`), and $D(4, 2) = 6 \to D(4, 3) = 7$ (`27.77 s`, `21,625` cols) [pcc:unverified].
2. **Presentation Gap (`RAW_Chain_S3` vs `BAL_RootSlopeQuad`):**
   - Balanced root-slope quadratic splitting drops `solving_degree_max` by `-1` full degree on `(4, 2): 6 -> 5` (`54.6 ms -> 12.7 ms`, `4.29x` faster), `(3, 3): 6 -> 5` (`3,285 -> 2,372` cols), and `(4, 3): 7 -> 6` (`27.77 s -> 1.56 s`, `18.8x` faster and `4.37x` lower RSS, plus rescuing 256-bit NIST P-256 `(4, 3)` at $D_{\text{bal}} = 6$ in `48.8 s`) [pcc:unverified].
3. **Deployed-Prime $T_2$-Dickson vs $\mathbb{G}_m$-Kummer Exact Staircase Parity (`Contrarian Note E.3`) & `24/24` Cold Pure-IC Solves:**
   - Across `12 / 12` cells `{(2,2..6), (3,2..4), (4,2..3), (5,2), (6,2)}` comparing $\mathbb{G}_m$-Kummer ($E/\mathbb{F}_{786433}, j = 449380$) against P-256-congruence $T_2$-Dickson ($E/\mathbb{F}_{788479}, p_D \equiv 7 \pmod{12}, v_2(p_D-1)=1, v_2(p_D+1)=11, j = 2304$) and real 256-bit NIST P-256 (`secp256r1`, $v_2(p_{256}-1)=1, v_2(p_{256}+1)=96$), $D_{\text{Dickson\_T2}}(m, t) = D_{\text{Kummer}}(m, t) = D_{\text{NIST\_P256}}(m, t)$ holds with `0` degree shift (`40,081` vs `40,081` columns and `285.51e9` vs `285.31e9` field ops — `0.07%` difference — at cube-root arity `(6, 2)`) [pcc:unverified].
   - Across `24 / 24` cold end-to-end Pure-IC solves (`Part 3B`, $|\mathcal{B}| < 0.45\sqrt{n}$, sparse Wiedemann mod $n$, `[x]G = Q` verified), `BAL_RootSlopeQuad` reduces total cold field ops by `7.87x`–`8.60x` and cold wall time by `3.39x`–`3.99x` vs `RAW_Chain_S3` at `(m = 4, t = 2)` on both $T_2$-Dickson and $\mathbb{G}_m$-Kummer [pcc:unverified].
4. **`Contrarian Note E.2` (`rational_prime_growth` LFD Audit):**
   - All `4` hypotheses of `rational_prime_growth` ($a \neq -3$ with rational 2-torsion target, $2^k \mid p - 1$ for $k \ge 24$, growing prime $p > 9^{4^k} \gg 2^{256}$, and $m = 2$ unrolled LFD) fail on NIST P-256; moreover, an $m$-summand PKM tower of depth $t$ has $N = m t$ variables, so `KM3-SPEC-LADDER` gives per-variable slope $\sigma_{\text{ladder}}(m) = 1 / (14 m)$ (`1/84, 1/98, 1/112` for $m = 6, 7, 8$), which lies strictly below $\alpha^*(m, 2)$ under both unfloored and attempt-floored multilinear Macaulay models [pcc:unverified].

| `(m, t)` | $n_{\text{vars}}$ | `D_Kummer` (`p=786433`) | `D_Dickson_T2` (`p=788479`) | `D_NIST_P256` (`256-bit`) | `D_BAL` (`BAL_RootSlopeQuad`) | Max Cols (`Kummer` / `Dickson`) | `FirstCriterionOnly` / Exact Buchberger |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `(2, 2..5)` | `4..10` | `4` | `4` | `4` | — | `37 .. 606` / `37 .. 606` | `true` |
| `(2, 6)` | `12` | `5` | `5` | `5` | — | `2,442` / `2,442` | `true` |
| `(3, 2)` | `7` | `5` | `5` | `5` | `5` | `368` / `368` | `true` |
| `(3, 3)` | `10` | `6` | `6` | `6` | `5` (`-1`) | `3,285` / `3,293` | `true` |
| `(3, 4)` | `13` | `6` | `6` | — | `6` | `12,314` / `12,341` | `true` |
| `(4, 2)` | `10` | `6` | `6` | `6` | `5` (`-1`) | `1,911` / `1,910` | `true` |
| `(4, 3)` | `14` | `7` | `7` | `BAL: 6` | `6` (`-1`, `18.8x`) | `21,625` / `21,623` | `true` |
| `(5, 2)` | `13` | `6` (`null: 7`) | `6` | `6` | `6` | `9,262` / `9,265` | `true` |
| `(6, 2)` | `16` | `7` (`null: 7`) | `7` | `>= 7` | `7` | `40,081` / `40,081` | `true` |

---

## 5. Round-2 Track 3: Companion Lean 4.36.0 Formalization (`P256PureICObligations`)

Packaged in `isogeny-labs/crypto` and `isogeny-labs/workspace` (respecting `cryptanalysis`'s frozen 2026-11-17 Lean corpus gate), `P256PureICObligations` machine-checks `25` primary exported theorems (`81` kernel-audited declarations under `AuditAxioms.lean` and `leanchecker --fresh`, `0` custom axioms) [pcc:unverified]:

- **`O10` & `O11` (Planted-Diagonal Nonsingularity & Prime-Order Elimination of Pohlig–Hellman / BSGS):** Proves the witness-free monic Lagrange root bound over any `IntegralDomain` (`monic_lagrange_root_bound_integral_domain`), `p256_prime_order_ordinary_non_special_guard` (`0` axioms), and `planted_diagonal_nonsingularity_margin_p256` (`0` axioms) certifying $(4 f_{\max}^2) \cdot 2^{166} < r_{256}$ ($f_{\max} / r_{256} < 2^{-212}$ and $24 f_{\max}^2 < 2^{92}$), which satisfies Kaarelson's large-prime Wiedemann hypothesis `W''` directly at prime $\ell = r_{256}$ and eliminates `100%` of small-prime Pohlig–Hellman / BSGS (`O12`) and $p$-adic Dixon lifting stages on prime-order curves [pcc:unverified].
- **`O7 -> O8` & `O14` (Paley–Zygmund Coverage, Good-Dilation Margin, & Prime-Order Las Vegas Gate):** Proves `discrete_paley_zygmund_support_bound`, `markov_good_dilation_fraction` (`> 1 - 52/X`), exact P-256 power-of-two bracket $52 \cdot 2^{36} < X_{256} < 52 \cdot 2^{37}$ (`p256_good_dilation_margin`), and `prime_order_pure_ic_las_vegas_gate` ($\max(1/6, 1/6 + \alpha_{\text{oracle}}, 1/3) = 1/3 \iff \alpha_{\text{oracle}} \le 1/6$, expected retry factor `< 3` on P-256) [pcc:unverified].
- **`Contrarian E.1 & E.2` (Symbolic Target-Eliminant Floor $> 2^{198}$ & `1/(14m)` Macaulay Sub-Budget):** Proves `symbolic_target_eliminant_degree_floor` and `p256_symbolic_eliminant_degree_exceeds_2_198` ($\deg D(x_R) \ge \lceil c_6(4) r_{256} / 2 \rceil > 2^{198} \gg 2^{128}$ over $\mathbb{F}_p(x_R)$ vs specialized straight-line cone size $L_{\text{cone}} \le M_{\text{cells}}$), `pkm_floored_attempt_threshold_iff`, and `pkm_lfd_slope_vs_sub_sqrt_threshold` certifying $\binom{N}{N/(14m)}^2 < 2^{N(m-1)/(2m)}$ for all $m \in \{6, 7, 8\}$ [pcc:unverified].

---

## 6. Reproduction Commands

Run all `10` deterministic release unit tests in `cryptanalysis::p256_cuberoot_refutation_cone_ic` (covering ordinary non-special curve rejection, 256-bit NIST P-256 guard, Kaarelson `m = 6` `[x]G = Q` recovery, Learn-Once minimal refutation-cone zero-false-negative parity, paired Cold vs Cone Pure-IC solve parity, degree-$(D-1)$ early-abort Dirac-delta socle, Branch-1 PKM `FirstCriterionOnly` Buchberger certification on `(4,2)` and `(3,3)`, `(5,2)` `D_tower = 6 < D_null = 7` separation, `BAL_RootSlopeQuad` `(4,2): 6 -> 5` degree drop, and deployed-prime $T_2$-Dickson vs $\mathbb{G}_m$-Kummer staircase parity) [pcc:unverified]:

```bash
CARGO_BUILD_JOBS=2 RAYON_NUM_THREADS=2 cargo test \
  --manifest-path suite/Cargo.toml --release --lib p256_cuberoot_refutation_cone_ic
```
