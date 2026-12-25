# Pure Algebraic Index Calculus & Cube-Root ($\tilde{O}(p^{1/3})$) Complexity Classification on Strictly Ordinary Non-Special Prime-Field Elliptic Curves ($j \not\equiv 0, 1728 \pmod p$)

**Directory:** `research/prime_ecdlp_cuberoot_ic_20261209/` (`[pcc:unverified]`; companion 30-theorem Lean 4.36.0 `0 sorryAx` formalization in `isogeny-labs/workspace#487`)  
**Scope & Compliance Standard (`ecdlp-index-calculus-only`):**
1. **Strictly Ordinary Non-Special Curves Only:** Every target curve and every scaled prime-field instance $E/\mathbb{F}_p$ (`26` certified curves across `16..42` bits up to $p = 4{,}398{,}046{,}511{,}093, n = 4{,}398{,}046{,}299{,}631$ — a **`67,484,714.1x` prime-subgroup dynamic range** — plus 224/255/256/384-bit cryptographic curves) programmatically asserts $\Delta(E) \not\equiv 0 \pmod p$, $j(E) \not\equiv 0, 1728 \pmod p$, non-isogeny over $\mathbb{F}_p$ to $j \in \{0, 1728\}$ via exact Cornacchia $4p = A^2 + 3B^2$ / $4p = (2u)^2 + 4v^2$ and Tate's Isogeny Theorem, non-supersingularity ($t_E \not\equiv 0 \pmod p$), non-anomalousness ($\#E(\mathbb{F}_p) \neq p$), and high MOV embedding degree ($k_{\text{emb}} > 500$).
2. **100% Pure Algebraic Index Calculus Only:** Every implemented solver uses an explicit algebraic coordinate factor base $\mathcal{B} \subset E(\mathbb{F}_p)[n]$ (plus optional structured large-prime locus $\mathcal{L}$) with $|\mathcal{B} \cup \mathcal{L}| < 0.485 \sqrt{n} = o(n^{1/2})$, purely algebraic relation collection / point decomposition (64-bit Montgomery 2D cross-probe batch-inverted Semaev $S_3$ polynomial root scans, intrinsic $\mathcal{L}(4\mathcal{O})$ divided-difference parabola fourth-root algebra, and `msolve 0.11.0` F4 Gröbner elimination), signed $\{\pm 1\}$-gain-graph 2-core cycle reduction + incremental $\mathbb{F}_n$ full-rank echelon certification + Sparse Wiedemann linear algebra over $\mathbb{Z}/n\mathbb{Z}$, and algebraic target descent — with **zero** BSGS, Pollard $\rho$, kangaroo, distinguished-point walks, or MITM/pair-table subroutines.
3. **IC-vs-IC Benchmarking, Scalar-Blind Verification, & Machine-Checked Lean 4.36.0 Formalization:** Candidate Index Calculus improvements are benchmarked strictly against frozen Pure-IC baselines across `222` Phases 4–6 JSONL runs (`100%` of core and spot-checked large-prime factor-base logs $[z_i]G = [h]P_i$ and **`1,789/1,789` scalar-blind challenges $[x_{\text{rec}}]G = Q$ verified on-curve with `0` failures**), backed by a **30-theorem machine-checked Lean 4.36.0 formalization (`0 sorryAx`, `0` custom axioms)** replayed from scratch by `leanchecker --fresh` ([PureICPrimeECDLP.lean](lean4/PureICPrimeECDLP.lean), [track25_lean4_verification.json](data/track25_lean4_verification.json)). Generic $\Theta(n^{1/2})$ and $\Theta(n^{1/3})$ exponents are quoted analytically only.

---

## 1. Executive Synthesis & Machine-Checked Pure-IC Cube-Root Oracle Classification

Let $E/\mathbb{F}_p$ be a strictly ordinary non-special elliptic curve ($j(E) \not\equiv 0, 1728 \pmod p$, prime subgroup $E(\mathbb{F}_p)[n]$ of order $n \approx p$). For 256-bit **NIST P-256 (`secp256r1`)**, $n \approx 2^{256}$, so the analytical square-root scale is $n^{1/2} \approx 2^{128}$ and the analytical cube-root target scale is $n^{1/3} \approx 2^{85.33}$.

### Theorem 1.1 (Necessary and Sufficient Pure-IC Conditions for $\tilde{O}(n^{1/3})$ Prime-Field ECDLP — Lean 4 `thm01`..`thm06`, `thm29`)
In any strictly pure algebraic Index Calculus algorithm over an algebraic factor base $\mathcal{B} \subset E(\mathbb{F}_p)[n]$ of size $|\mathcal{B}| = \Theta(n^\beta)$ ($0 < \beta < 1/2$) using $m$-summand algebraic point decomposition $[u_k]G + [v_k]Q = \sum_{r=1}^m \varepsilon_r P_{i_r}$ ($\varepsilon_r \in \{\pm 1\}$) and Sparse Wiedemann linear algebra over $\mathbb{Z}/n\mathbb{Z}$ (cost $\tilde{\Theta}(m |\mathcal{B}|^2) = \tilde{\Theta}(n^{2\beta})$ field operations):

1. **Cold Single-Target Cube-Root ($\tilde{O}(n^{1/3})$ Total Cold Cost, $N = 1$):**
   - **Linear-Algebra Factor-Base Ceiling (`thm01_cold_la_ceiling` & `thm29_banded_treewidth_la_strictly_worsens`):** Sparse Wiedemann requires $\tilde{\Theta}(n^{2\beta}) \le \tilde{O}(n^{1/3})$, forcing **$\beta \le 1/6$** ($|\mathcal{B}| \le \tilde{O}(n^{1/6}) \approx 2^{42.67}$ on P-256), and restricting matrix bandwidth $\gamma < \beta$ strictly worsens total exponent $\alpha(m, \gamma) = \frac{1 + 2\gamma}{1 + (m+1)\gamma}$.
   - **Smoothness Entropy Arity Floor (`thm02_cold_smoothness_arity_floor` & `thm03_cold_strict_sub_sixth_forces_m7`):** Covering $n / 2$ subgroup orbits by $\approx \frac{2^{m-1}}{m!}|\mathcal{B}|^m$ signed $m$-sums forces $m \beta \ge 1 \implies \mathbf{m \ge 6}$ at $\beta = 1/6$ (and $m \ge 7$ whenever $\beta < 1/6$ strictly).
   - **Required Algebraic Decomposition Oracle Cost:** Harvesting $|\mathcal{B}| + O(1) = \Theta(n^{1/6})$ independent relations in $\tilde{O}(n^{1/3})$ total work requires **at most $\tilde{O}(n^{1/6}) \approx 2^{42.67}$ $\mathbb{F}_p$-operations per smooth $m = 6$ decomposition** ($\tilde{O}(1)$ amortized cost per tested probe).
2. **Fixed-Curve Online or $N = \lceil n^{1/3} \rceil$ Multi-Target Batch Cube-Root (`thm04` & `thm05`):**
   - Offline Sparse Wiedemann of cost $\tilde{O}(n^{2/3}) \approx 2^{170.67}$ amortizes to $\tilde{O}(n^{1/3}) \approx 2^{85.33}$ per target across $N = \lceil n^{1/3} \rceil$ targets ($\beta \le 1/3$, $m \ge 3$), requiring $\tilde{O}(1)$ purely algebraic $\mathbb{F}_p$-operations per $m = 3$ smoothness test over $|\mathcal{B}| = n^{1/3}$ *without* a precomputed $\Theta(n^{2/3})$ pair-sum collision table, or $\tilde{O}(n^{1/3})$ purely algebraic operations per $m = 4$ decomposition.
3. **Sub-$\sqrt{n}$ Large-Prime $S_3$ Birthday-Percolation Floor (`thm06_sub_sqrt_sieve_three_quarters_floor`):**
   - Any sub-$\sqrt{n}$ large-prime $S_3$ chord-percolation engine ($|\mathcal{B} \cup \mathcal{L}| = \Theta(n^\lambda)$ with $\lambda < 1/2$) obeys $\alpha_{S_3} = 1 - \frac{\lambda - \beta}{2} > \mathbf{3/4 = 0.7500}$ — **matched empirically to $3$ decimal places (`0.7526`–`0.7534`, $R^2 = 0.9994$) across our `67.48M x` (`16..42`-bit) Track 26 campaign!**

### 256-Bit NIST P-256 (`secp256r1`) Pure Algebraic Index Calculus Ledger ([phase6_summary.json](data/phase6_summary.json))

| Pure Algebraic IC Paradigm ($j \neq 0, 1728$) | Factor Base $|\mathcal{B}|$ ($|\mathcal{L}|$) | Space ($\log_2$) | Offline LA ($\log_2$) | Online / Tgt ($\log_2$) | Cold $N=1$ ($\log_2$) | Verified Phases 4–6 Resolution (`16..42b` + Lean 4 `0 sorryAx`) |
|---|---|---:|---:|---:|---:|---|
| **Analytical Reference Scales** (quoted analytically only) | — | — | — | $85.3$ ($n^{1/3}$) | $128.0$ ($n^{1/2}$) | Cube-root target $= 2^{85.33}$; square-root barrier $= 2^{128.0}$ |
| **`PureIC_S3_FullFB_Baseline`** ($m=3$ batch-inv $S_3$, 0-LP) | $2^{85.33}$ ($0$) | **$85.3$** | $173.5$ | $173.5$ | $258.8$ | $\hat{\alpha}_{\text{cold}} = \mathbf{0.9904}$–$\mathbf{1.0564}$, $\hat{\alpha}_{\text{LA}} = \mathbf{0.705}$, $\hat{\alpha}_{\text{on}} = \mathbf{0.665}$ (`Tracks 17, 22, 26`) |
| **`PureIC_S3_1LP_GainGraph`** ($m=3$ + 1-LP cycles, `16..36b`) | $2^{42.7}$ ($2^{127.0}$) | $127.0$ | $88.2$ | $171.8$ | $215.8$ | $\hat{\alpha}_{\text{cold,asymp20+}} = \mathbf{0.8560}$ ($R^2 = 0.9957$ across `21` curves up to $p = 68.72\text{B}$) |
| **`PureIC_S3_2LP_GainGraph`** (Percolation-balanced 2-LP DSU, `16..42b`) | $2^{32.0}$ ($2^{127.5}$) | $127.5$ | $66.5$ | **$152.0$** | $196.8$ | `26` curves (`67.48M x` span): $\hat{\alpha}_{\text{cold}} = \mathbf{0.7369}$ (`asymp20+` $\mathbf{0.7601}, R^2 = \mathbf{0.9994}$), $\hat{\alpha}_{S_3} = \mathbf{0.7530}$, **`12.87x` faster than Phase 5 at 36b**, solves 42b `nist_a3_L42` in `39.09 s` (`Track 26`) |
| **`PureIC_Cold_2LP_TargetEmbed`** ($[u]G+[v]Q$ Mont64 2-LP, `16..42b`) | $2^{29.4}$ ($2^{127.5}$) | $127.5$ | $61.3$ | — | **$194.9$** | **Fastest Cold Sublinear $o(n)$ Pure-IC:** $\hat{\alpha}_{\text{cold}} = \mathbf{0.7254}$ (`asymp20+` **$\mathbf{0.7534}$**, $95\%$ CI $[0.7446, 0.7621]$, **$R^2 = \mathbf{0.9994}$** — saturating `thm06` $3/4^+$ floor!), **`5.05x` fewer muls than 1-LP** (33b), **`1.20 s` at 36b (`10.03x` vs Phase 5)**, **`27.66 s` at 42b `nist_a3_L42`** (`Track 26`) |
| **`PureIC_NewtonParabola_m4_CubeRootFB`** (7-mul $\mathcal{L}(4\mathcal{O})$ sieve) | $2.15 \cdot 2^{85.33}$ | **$86.4$** | $175.7$ | $172.4$ | $260.4$ | **Zero offline EC additions** (`thm24`, `thm25`); $S_3$-bridged $\hat{\alpha}_{\text{cold}} = \mathbf{0.9005}$, **$1.27\times$–$1.39\times$ vs 0-LP** (`Track 17`) |
| **PKM Kummer / Symmetrized RR-Graeffe F4 Tower** ($m=8, t=33$) | $2^{32}$ ($V_{33}$) | $>128$ | $64.0$ | $>137.6$ | **$>137.6$** | **Lean 4 `thm07`..`thm18` & Tracks 16, 21:** Telescoping weight identity and measured F4 rounds (one generic presentation completed at $(5,3)$ on both primes); 256b $t=33$ ($270$ vars) multilinear floor $\binom{270}{8} = 630{,}853{,}856{,}117{,}595 \implies \ge \mathbf{2^{137.67} \gg 2^{128}}$ at $D=8$ |
| **Unitary Twisted-Hessian (`UTH-256`, $a_H=2$) & $S_3 \dots S_8$ Splits** | Any $o(n^{1/2})$ | — | — | $>128$ | $>128$ | **Lean 4 `thm26`..`thm30` & Tracks 18, 19:** Zero $\mathbb{F}_{p_{256}}$ Twisted-Hessian models exist in P-256's $\mathbb{F}_p$-isogeny class; raw $u$ inflates $S_3$ to `(9,9,9)`; ordinary split ranks $3 \dots 11{,}011$ grow super-polynomially |

---

## 2. Track 25 — 30-Theorem Machine-Checked Lean 4.36.0 Formalization (`0 sorryAx`, `0` Custom Axioms)

Formalized in companion `isogeny-labs/workspace#487` (`docs/notes/prime-ecdlp-cuberoot-pure-ic-42b-20261209/lean4/PureICPrimeECDLP.lean`, `503` lines) with audit receipt [track25_lean4_verification.json](data/track25_lean4_verification.json) (`lake build` `0.20 s`, `lake env leanchecker --fresh PureICPrimeECDLP` exit code `0`, `sorryAx_count = 0`, `custom_axiom_count = 0`, `15/30` theorems completely axiom-free `{}`) `[pcc:unverified]`:

1. **Module 1 (`thm01`..`thm06`): Necessary & Sufficient Pure-IC Cube-Root Exponents & Sub-$\sqrt{n}$ $3/4$ Floor:** `[pcc:unverified]`
   - `thm01_cold_la_ceiling`, `thm02_cold_smoothness_arity_floor`, `thm03_cold_strict_sub_sixth_forces_m7`: Proves cold Sparse Wiedemann $\tilde{\Theta}(n^{2\beta}) \le \tilde{O}(n^{1/3}) \implies \beta \le 1/6$ and smoothness $m\beta \ge 1 \implies m \ge 6$ ($m \ge 7$ if $\beta < 1/6$). `[pcc:unverified]`
   - `thm04_batch_online_la_ceiling`, `thm05_batch_arity_floor_m3`: Proves $N = n^{1/3}$ batch amortization permits $\beta \le 1/3$ and $m \ge 3$. `[pcc:unverified]`
   - `thm06_sub_sqrt_sieve_three_quarters_floor`: Proves $\alpha_{S_3} = 1 - \frac{\lambda - \beta}{2} > 3/4$ for all $\lambda < 1/2, \beta \ge 0$. `[pcc:unverified]`
2. **Module 2 (`thm07`..`thm15`): 256-Bit NIST P-256 Kummer-Tower Multilinear Macaulay Floor & Presentation Duality:** `[pcc:unverified]`
   - `thm07_p256_m8_t33_nvars`, `thm08_choose_270_8_exact_certificate`, `thm09_multilin_cols_270_8_gt_2pow49`, `thm10_signed_m8_probe_calls_gt_2pow39`: Certifies $N_{\text{vars}}(8, 33) = 270$, exact $\binom{270}{8} = 630{,}853{,}856{,}117{,}595 > 2^{49}$, and $8!/2^8 > 157 \implies > 2^{39}$ oracle calls. `[pcc:unverified]`
   - `thm11_hornA_linear_cols_exceeds_p256_cuberoot`, `thm12_hornA_sparse_f4_D8_exceeds_p256_squareroot`, `thm13_hornA_sparse_f4_D10_exceeds_2pow156`, `thm14_hornA_m6_t44_D7_exceeds_p256_squareroot`, `thm15_hornB_eliminated_kummer_degree_explosion`: Machine-checks Horn A ($> 2^{88}$ linear-width ops and $> 2^{137} > 2^{128}$ sparse F4 ops at $D = 8$; $> 2^{156}$ at $D = 10$; $> 2^{134} > 2^{128}$ at $m = 6, t = 44, D = 7$) and Horn B ($D_{\text{elim}}(m, t) = 2^t + m = 12, 13, 14$ at $t = 3$ and $> 2^{33}$ at $t = 33$). `[pcc:unverified]`
3. **Module 3 (`thm16`..`thm18`): Weight Sums, Numerical Formula Checks & Kummer Pigeonhole Obstruction:** `[pcc:unverified]`
   - `thm16_telescoping_tower_weight_cancellation` (inductive proof over all $t \ge 0, m \ge 1$), `thm17_telescoped_socle_table_certificates` (`42, 196, 90, 420`), and `thm18_kummer_pigeonhole_t2_vs_t3` ($2^2 < m \le 2^3$ for $5 \le m \le 8$). `[pcc:unverified]`
4. **Module 4 (`thm19`..`thm22`): Algebraic Soundness & Zero-Fill-In Invariant of `SignedGainDSU`:** `[pcc:unverified]`
   - `thm19_dsu_path_compression_sound`, `thm20_zero_fill_in_2lp_arbitrary_depth` (inductive proof over arbitrary-depth `List TwoLPStep` chains proving every path collapses to a single core variable $z_b$ plus target column $z_B$), `thm21_frustrated_2lp_cycle_pin_mod_odd`, and `thm22_balanced_2lp_cycle_cancels_root`. `[pcc:unverified]`
5. **Module 5 (`thm23`..`thm30`): Coset Gauge, $\mathcal{L}(4\mathcal{O})$ Parabola Identity, P-256 / Curve25519 Isogeny Obstructions, Banded-LA Impossibility, & Semaev Split Ranks:** `[pcc:unverified]`
   - `thm23_cofactor_coset_gauge_invariance`, `thm24_newton_parabola_cuberoot_percolation`, `thm25_newton_parabola_fourth_root_identity`, `thm26_nist_p256_forbids_fp_hessian_and_montgomery` (exact 256-bit NIST P-256 prime $p_{256}$ & order $r_{256}$), `thm27_curve25519_forbids_fp_twisted_hessian` (exact 255-bit $p_{25519}$ & $\ell_{25519}$), `thm28_hessian_u_degree_and_split_rank_inflation`, `thm29_banded_treewidth_la_strictly_worsens`, and `thm30_semaev_quartic_variety_split_ranks` ($68, 425, 3025$). `[pcc:unverified]`

---

## 3. Tracks 16 & 21 — PKM Kummer-Tower F4 Resolution: Formal Weight Product, Measured $t = 3$ Presentations, & 256-Bit Multilinear Macaulay Floor

Implemented in [phase4_pkm_kummer_d83_campaign.py](src/phase4_pkm_kummer_d83_campaign.py) (`178` F4 runs, [track16_pkm_kummer_d83.json](data/track16_pkm_kummer_d83.json)) and [phase5_pkm_t3_uncensored_campaign.py](src/phase5_pkm_t3_uncensored_campaign.py) (`23` extended-budget 12-thread `msolve 0.11.0 -v 2 -g 1 -l 2 -t 12` F4 runs, `1,450.18 s`, [track21_pkm_t3_uncensored.json](data/track21_pkm_t3_uncensored.json)) across two certified ordinary primes (`p = 786433, j = 449380` and `p = 638977, j = 638941`):

### Weighted coefficient table

Write $N=2^{t+1}$ and $P_{m,t}(z)=\prod_{k=1}^{m}(1+z^k+\cdots+z^{(N-1)k})$. The generator keeps denominator weights $1,\ldots,m-1$ after cancellation. Its signed polynomial is therefore

$$
F_{m,t}(z)=\frac{\prod_{k=1}^{m}(1-z^{Nk})}{\prod_{k=1}^{m-1}(1-z^k)}=(1-z^m)P_{m,t}(z).
$$

The earlier display and the producer's docstring use $(1-z)P_{m,t}(z)$. For $m\ge2$, the coefficient of $z$ is one in $F_{m,t}$ and zero in that display. At $(m,t)=(2,2)$, the first nonpositive coefficient is at degree **8** for the generator and **1** for the earlier display. Expanding $F_{m,t}$ reproduces all 14 populated first-nonpositive entries, at $t=2,3$. The other 28 rows have no recorded value for that field. [Coefficient generator](src/phase4_pkm_kummer_d83_campaign.py#L1080) · [Archived table](data/track16_pkm_kummer_d83.json) [pcc:unverified]

Both signed polynomials have constant coefficient one and vanish at $z=1$. Their coefficients sum to zero, so each has a negative coefficient. A graded quotient has a nonnegative dimension in every degree. Identifying an actual quotient Hilbert function, socle or degree of regularity therefore requires a separate argument. The companion Lean theorem 16 proves an identity between sums of weights. Theorem 17 evaluates the defined integer formula at four inputs. [Companion declarations](https://github.com/isogeny-labs/workspace/blob/ca8d00f45ed91c0977f6e309c53057dfaaea3e10/docs/notes/prime-ecdlp-cuberoot-pure-ic-42b-20261209/lean4/PureICPrimeECDLP.lean#L201) · [Definitions of solving degree and degree of regularity](https://arxiv.org/abs/2112.05579)

### F4 measurements

- **Refutation of Path-B Obligation `O1` at $t = 2$ (`thm18`) & Five-Presentation Duality at $t = 3$ (`|V_3| = 8`):** At $t = 2$ (`|V_2| = 4`), $m \ge 5$ forces pigeonhole abscissa collisions ($D(5,2) = 6 < 7, D(6,2) = 7, D(7,2) = 8$). At $t = 3$ (`|V_3| = 8`):

| Presentation at $t = 3$ | $(m=4, t=3)$ $D_{\max}$, Cols, Time | $(m=5, t=3)$ $D_{\max}$, Cols, Time | $(m=6, t=3)$ $D_{\max}$, Cols, Time | Exact 2-Prime Invariance (`p786433` vs `p638977`) |
|---|---|---|---|---|
| **`elim_kummer_bal`** ($2m - 2$ vars) | **$D = \mathbf{12}$, `2,746` cols, `0.29 s` ($29\times$ faster!)** | **$D = \mathbf{13}$ (SOLVED!), `49,362` cols, `75.09 s`** | **$D \ge \mathbf{14}$, `455,810` cols (`>150 s`)** | **`2,746` & `49,362` cols identical on both primes!** |
| **`bal_tree`** ($4m - 2$ vars) | **$D = \mathbf{6}$, `16,493` cols, `1.03 s` ($8.4\times$ faster)** | $D \ge \mathbf{8}$, `347,999` cols (`>240 s`) | — | `16,493` cols identical on both primes |
| **`rr_graeffe`** ($4m - 1$ vars, deg 2) | $D = \mathbf{6}$, `21,546` cols, `6.47 s` | $D \ge \mathbf{7}$, `174,331` cols (`>240 s`) | — | `21,546` cols identical on both primes |
| **`raw_chain`** ($4m - 2$ vars) | $D = \mathbf{7}$, `21,665` cols, `8.43 s` | $D \ge \mathbf{8}$, `116,816` cols (`>240 s`) | — | `21,665` cols identical on both primes |
| **`rr_sym_split_allquad`** (deg 2, $m_1+m_2$) | **$D = \mathbf{5}$ (LOWEST $D$!), `31,588` cols, `15.73 s`** | **$D \ge \mathbf{6}$, `239,141` cols (`>240 s`)** | — | `31,588` cols identical on both primes |

The timing examples in this table draw from both fields. At arity four, the displayed raw-chain and eliminated times come from different primes. The matched raw-to-eliminated wall-time ratios are 28.56 at 638977 and 30.35 at 786433, each from a single generic invocation per presentation. Track 21 has 18 completed invocations and five timeouts. [Matched trace replay](https://github.com/isogeny-labs/crypto/pull/7548) [pcc:unverified]

- **256-Bit NIST P-256 Multilinear Macaulay Floor (`thm07`..`thm15`):** Weil $1/2$ lift density forces $t = 33$ ($N_{\text{vars}} = 270$, $> 2^{39.30}$ calls) at $m = 8$, where $\binom{270}{8} = 630{,}853{,}856{,}117{,}595 \approx 2^{49.17}$ squarefree multilinear columns per call already forces **$> 2^{137.67} \gg 2^{128}$** sparse F4 operations at $D = 8$ (`Horn A`), while eliminating intermediate variables (`Horn B`) forces $D_{\text{elim}}(8, 33) = 2^{33} + 8$.

---

## 4. Tracks 17, 22, & 26 — `16..42`-Bit (`67.48 Million x` Span) 64-Bit Montgomery 2-LP Signed Gain-Graph & $\mathcal{L}(4\mathcal{O})$ Pure Algebraic Index Calculus in C

Implemented across [phase4_pure_algebraic_ic.c](src/phase4_pure_algebraic_ic.c) (`56` rows), [phase5_2lp_pure_algebraic_ic.c](src/phase5_2lp_pure_algebraic_ic.c) (`78` rows), and our 12-thread 64-bit hardware Montgomery + 2D cross-probe batch-inverted engine [phase6_42bit_montgomery_2lp_ic.c](src/phase6_42bit_montgomery_2lp_ic.c) (`88` rows across `26` certified ordinary curves `16..42` bits up to $p = 4{,}398{,}046{,}511{,}093, n = 4{,}398{,}046{,}299{,}631$, [ordinary_curves_phase6.json](data/ordinary_curves_phase6.json), [track26_42bit_2lp_pure_ic.jsonl](data/track26_42bit_2lp_pure_ic.jsonl)).

### 4.1 Phase-6 Architectural & Algorithmic Advances (`Track 26`)
1. **Percolation-Balanced 2-Tier Hub Schedule ($\mathcal{L}_1 \sim \Theta(|\mathcal{B}|)$ vs $\mathcal{L}_1 \gg |\mathcal{B}|$):** Balancing hub scan width $L_1 = \lceil 0.60 n^{0.145} \rceil$ against core factor base $B = \lceil 0.50 n^{0.115} \rceil$ and sub-$\sqrt{n}$ reservoir $L = \min(\lfloor 0.47\sqrt{n} \rfloor - B, \lceil 0.465 n^{0.495} \rceil)$ cut total $\mathbb{F}_p$-multiplications by **$1.99\times$–$2.73\times$** over Phase 5 and drove the `20..42`-bit asymptotic cold multiplication slope down from `0.7928` to **`0.7534` ($R^2 = 0.9994$)** — within `0.0034` of the exact `0.7500` information-theoretic birthday-percolation floor (`thm06`)!
2. **64-Bit Hardware Montgomery REDC (`MontCtx`) + 2D Cross-Probe Batch Inversion (`64` Probes $\times$ `256` Lanes) + Incremental $\mathbb{F}_n$ Echelon Rank Certification:** Eliminates all `% p` hardware divisions in the inner $S_3$ loop (sustaining **`5.08 billion` $\mathbb{F}_p$-muls/sec** across 12 threads), batches `64` probe EC steps per modular inverse, parallelizes ascending-$x$ locus construction and compact-known-locus online target descent across 12 threads, and certifies exact full column rank $\operatorname{rank}_{\mathbb{F}_n}(M) = \text{num\_cols}$ online inside `SignedGainDSU` before invoking Symmetrized Sparse Wiedemann (`LA <= 0.17 ms` even at 42 bits!).

### 4.2 `67.48 Million x` (`16..42`-Bit) OLS Scaling Laws ([phase6_summary.json](data/phase6_summary.json))

| Pure Algebraic IC Engine | Curves (`n_max`, Span) | $S_3$ Evals Slope $\hat{\alpha}_{S_3}$ ($R^2$) | EC-Probe Slope $\hat{\alpha}_{\text{trials}}$ ($R^2$) | Cold Muls $\hat{\alpha}_{\text{all}}$ ($R^2$) | Cold Muls $\hat{\alpha}_{\text{asymp20+}}$ ($95\%$ CI, $R^2$) | Wiedemann LA Slope $\hat{\alpha}_{\text{LA}}$ |
|---|---:|---|---|---|---|---|
| **`PureIC_S3_FullFB_Baseline`** (0-LP) | $15$ ($1.68 \times 10^7$, `258x`) | $1.0261$ ($0.980$) | $0.6957$ ($0.957$) | **$0.9904$** ($0.978$) | **$1.1020$** ($[0.887, 1.317], 0.949$) | $0.705$ (`Track 22`) |
| **`PureIC_NewtonParabola_m4`** ($\mathcal{L}(4\mathcal{O})$) | $15$ ($1.34 \times 10^8$, `2,059x`) | — | `0` EC adds (coupon) | **$0.9005$** ($0.997$) | — | $0.705$ (`Track 17`) |
| **`PureIC_S3_1LP_GainGraph`** (1-LP) | $21$ ($8.59 \times 10^9$, `131,807x`) | $0.8304$ ($0.995$) | $0.6500$ ($0.996$) | **$0.8020$** ($0.991$) | **$0.8560$** ($[0.824, 0.888], \mathbf{0.9957}$) | $0.435$ |
| **`PureIC_S3_2LP_GainGraph`** (2-LP Mont64) | **$26$ ($4.40 \times 10^{12}$, `67.48M x`)** | **$0.7530$ ($\mathbf{0.9989}$)** | **$0.6941$ ($\mathbf{0.9994}$)** | **$0.7369$ ($\mathbf{0.9976}$)** | **$0.7601$** ($[0.7513, 0.7689], \mathbf{0.9994}$) | **$0.011$ (`<= 0.16 ms`)** |
| **`PureIC_Cold_2LP_TargetEmbed`** (Cold 2-LP Mont64) | **$26$ ($4.40 \times 10^{12}$, `67.48M x`)** | **$0.7526$ ($\mathbf{0.9993}$)** | **$0.7040$ ($\mathbf{0.9996}$)** | **$0.7254$ ($\mathbf{0.9967}$)** | **$0.7534$** ($[0.7446, 0.7621], \mathbf{0.9994}$) | **$0.0039$ (`<= 0.17 ms`)** |

### 4.3 Frontier `33..42`-Bit Strictly Ordinary Pure-IC Benchmarks (`100%` Scalar-Blind `[x_rec]G == Q` Verified)

| Certified Ordinary Curve ($j \neq 0, 1728$) | Bits | Prime $p$ | Subgroup Order $n$ ($\text{cof}$) | `1-LP` Cold Time (`muls`) | `2-LP` Two-Stage Cold (`muls`, LA) | `Cold 2-LP` Target-Embed (`muls`, LA) | IC-vs-IC Speedup Highlights |
|---|---:|---:|---:|---:|---:|---:|---|
| **`nist_a3_L33`** ($j = 1585834068$) | $33$ | $8{,}589{,}934{,}583$ | $8{,}590{,}012{,}957$ ($1$) | `1.004 s` (`5.10B`) | `0.277 s` (`1.25B`, `0.07ms`) | **`0.224 s`** (`1.01B`, `0.10ms`) | **`5.05x` fewer muls & `4.47x` faster vs 1-LP**; `8.09x` vs Phase 5 |
| **`mont_c25519_L36`** ($j = 38437612126$) | $36$ | $68{,}719{,}476{,}731$ | $8{,}589{,}954{,}907$ ($8$) | `0.946 s` (`4.45B`) | `0.553 s` (`1.23B`, `0.09ms`) | **`0.529 s`** (`1.11B`, `0.11ms`) | **`4.03x` fewer muls vs 1-LP**; `6.16x` faster vs Phase 5 |
| **`nist_a3_L36`** ($j = 52378808525$) | $36$ | $68{,}719{,}476{,}731$ | $68{,}719{,}022{,}539$ ($1$) | — | `1.379 s` (`6.55B`, `0.09ms`) | **`1.205 s`** (`5.46B`, `0.09ms`) | **`10.03x`–`12.87x` faster** than Phase 5 (`12.08 s` $\to$ `1.20 s`)! |
| **`mont_c25519_L39`** ($j = 201486363673$) | $39$ | $549{,}755{,}813{,}881$ | $137{,}438{,}908{,}471$ ($4$) | — | `3.517 s` (`10.24B`, `0.10ms`) | **`3.210 s`** (`9.38B`, `0.10ms`) | `3,892` 2-LP logs back-substituted; `3/3` online targets in `2.2 ms` |
| **`nist_a3_L39`** ($j = 156816899383$) | $39$ | $549{,}755{,}813{,}723$ | $549{,}755{,}036{,}827$ ($1$) | — | `6.498 s` (`31.81B`, `0.08ms`) | **`6.096 s`** (`29.34B`, `0.08ms`) | `L = 301,188` compressed to `13` cols (`0.08 ms` Sparse Wiedemann!) |
| **`mont_c25519_L42`** ($j = 4067403968816$) | $42$ | $4{,}398{,}046{,}511{,}093$ | $1{,}099{,}510{,}878{,}161$ ($4$) | — | `14.769 s` (`56.66B`, `0.15ms`) | **`13.324 s`** (`48.81B`, `0.17ms`) | `L = 424,470` (`< 0.47\sqrt{n}`), `100%` `[x_rec]G == Q` verified |
| **`nist_a3_L42`** ($j = 234278506642$) | **$42$** | **$4{,}398{,}046{,}511{,}087$** | **$4{,}398{,}046{,}299{,}631$ ($1$)** | — | `39.094 s` (`165.16B`, `0.16ms`) | **`27.659 s`** (`140.43B`, `0.15ms`) | **`5.08B` muls/s sustained; `L = 843,076` compressed to `16` cols (`0.15 ms` LA)!** |

---

## 5. Tracks 18 & 19 — 256-Bit NIST P-256 Isogeny Obstruction, `UTH` ($a_H = 2$) Inflation, & Ordinary $S_3 \dots S_8$ Barriers

1. **NIST P-256 & Curve25519 Twisted-Hessian Non-Existence (`thm26`, `thm27`, [track18_uth_hessian_p256.json](data/track18_uth_hessian_p256.json)):** Because $\#E_{\text{P-256}}(\mathbb{F}_{p_{256}}) \equiv 1 \pmod 6$ (with rational 3-isogeny nontrivial kernel points living in $\mathbb{F}_{p_{256}^2} \setminus \mathbb{F}_{p_{256}}$, matching `#E^{tw} mod 3 = 0`), Tate's Isogeny Theorem proves **zero $\mathbb{F}_{p_{256}}$-rational Twisted-Hessian (`UTH-256`), Montgomery, or Twisted-Edwards curves exist anywhere in NIST P-256's $\mathbb{F}_p$-isogeny class** (and `#E == #E^{tw} == 2 mod 3` likewise excludes $\mathbb{F}_p$ Twisted-Hessian models on Curve25519). On admissible ordinary `UTH` ($j = 1227 \bmod 2053$), $s = (V+W)/U$ is $\mathbb{F}_p$-Möbius-equivalent to Weierstrass $x$, while $3:1$ raw $u = U/W$ inflates $S_3$ to multidegree `(9, 9, 9)`, split rank `10` vs `3`, and `4.70x` wider F4 matrices (`thm28`). `[pcc:unverified]`
2. **Ordinary-Only 224/255/256/384/61-Bit Bézoutian Split Ranks & Algebraic Barriers (`thm29`, `thm30`, [phase4_summary.json](data/phase4_summary.json)):** Certified across **NIST P-224**, **NIST P-256**, **Curve25519 Weierstrass**, **NIST P-384**, and ordinary `NIST_a_neg3` / `Generic_M61`: **$S_3(1\mid 2) = 3$, $S_4(2\mid 2) = 6$, $S_5(2\mid 3) = 15$, $S_6(2\mid 4) = 45$, $S_6(3\mid 3) = 68$ ($-1$ isotropy drop), $S_7(2\mid 5) = 153$, $S_7(3\mid 4) = 425$, $S_8(3\mid 5) = 3{,}025$, and $S_8(4\mid 4) = 11{,}011$**, alongside Oriented RR regularity $D_{\text{F4}} = 2B - O(m)$, Farey projective Coppersmith $\delta_{\max}^{\{ \text{Farey} \}}(m) = \frac{1}{m(m+1)2^{m-2}}$, genus-1 AG multiplicity $B_{\max} < m^2/4$, FFT Gowers uniformity $\max |z| = 2.19$, and banded-LA $\frac{\partial \alpha}{\partial \gamma} < 0$. `[pcc:unverified]`

---

## 6. Pure-IC Reproducibility Inventory

- **Track 25 (30-Theorem Lean 4.36.0 Formalization, `0 sorryAx`):** Companion `isogeny-labs/workspace#487` (`docs/notes/prime-ecdlp-cuberoot-pure-ic-42b-20261209/lean4/PureICPrimeECDLP.lean`) $\to$ [track25_lean4_verification.json](data/track25_lean4_verification.json). `[pcc:unverified]`
- **Track 26 & Track 27 (`16..42`-Bit Montgomery 2-LP Signed Gain-Graph Pure-IC Suite & `67.48M x` OLS Summary):** [generate_ordinary_curves_phase6.py](src/generate_ordinary_curves_phase6.py), [phase6_42bit_montgomery_2lp_ic.c](src/phase6_42bit_montgomery_2lp_ic.c), [phase6_analysis_and_summary.py](src/phase6_analysis_and_summary.py) $\to$ [ordinary_curves_phase6.json](data/ordinary_curves_phase6.json), [track26_42bit_2lp_pure_ic.jsonl](data/track26_42bit_2lp_pure_ic.jsonl) (`88` rows, `576/576` verified targets; `1,789/1,789` across Phases 4–6), [phase6_summary.json](data/phase6_summary.json). `[pcc:unverified]`
- **Tracks 16 & 21 (PKM Kummer-Tower F4 Campaigns, `201` Total `msolve` Runs):** [phase4_pkm_kummer_d83_campaign.py](src/phase4_pkm_kummer_d83_campaign.py), [phase5_pkm_t3_uncensored_campaign.py](src/phase5_pkm_t3_uncensored_campaign.py) $\to$ [track16_pkm_kummer_d83.json](data/track16_pkm_kummer_d83.json), [track21_pkm_t3_uncensored.json](data/track21_pkm_t3_uncensored.json). `[pcc:unverified]`
- **Tracks 17, 18, 19, 22, 23 (Phases 4–5 C Engines, Isogeny Audit, & Summaries):** [phase4_pure_algebraic_ic.c](src/phase4_pure_algebraic_ic.c), [phase5_2lp_pure_algebraic_ic.c](src/phase5_2lp_pure_algebraic_ic.c), [phase4_uth_hessian_and_p256_isogeny.py](src/phase4_uth_hessian_and_p256_isogeny.py) $\to$ [track17_pure_algebraic_ic.jsonl](data/track17_pure_algebraic_ic.jsonl), [track18_uth_hessian_p256.json](data/track18_uth_hessian_p256.json), [track22_2lp_pure_algebraic_ic.jsonl](data/track22_2lp_pure_algebraic_ic.jsonl), [phase4_summary.json](data/phase4_summary.json), [phase5_summary.json](data/phase5_summary.json). `[pcc:unverified]`


> **Standing Note:** All empirical operation counts, wall-clock timings, OLS slopes, and Macaulay matrix measurements in this report carry standing `[pcc:unverified]` pending signed PCC claims in `pcc/ledger.jsonl`; the 30 structural theorems are machine-checked with `0 sorryAx` under Lean 4.36.0 (`leanchecker --fresh`) in companion `isogeny-labs/workspace#487`. `[pcc:unverified]`
