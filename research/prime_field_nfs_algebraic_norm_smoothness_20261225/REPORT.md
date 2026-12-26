# Wave 92D Report: Number Field Sieve (`NFS`) Algebraic Norm Smoothness & Schirokauer Obstruction vs Prime-Order `E(F_p)` (`PRIME-NUMBER-FIELD-SIEVE-ALGEBRAIC-NORM-SMOOTHNESS-VS-EC-20261225`)

- **Study ID:** `PRIME-NUMBER-FIELD-SIEVE-ALGEBRAIC-NORM-SMOOTHNESS-VS-EC-20261225` (`EXP-PNFS-001`)
- **Branch:** `research/prime-nfs-algebraic-norm-smoothness-20261225`
- **Bench Record:** `benchmarks/records/20261226T1228Z-prime-nfs-algebraic-norm-smoothness.json` (`commit_dirty: false`, `wall_s: 0.50 s`, raw `benchmarks/20261225-prime-nfs-algebraic-norm-smoothness/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/lib.rs`, `5/5` release unit tests in `0.00 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/NumberFieldSieveAlgebraicNormEcWall.lean`, `leanprover/lean4:v4.34.1`, `137` public constructive theorems, `0 sorry`, standard axioms `[propext, Quot.sound]` only, `1.65 s` build) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, Z-score, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 92D Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed triple `NFS` algebraic-norm obstruction on prime-order `E(F_p)` with live sub-rho `F_p^*` `NFS` and `q`-stride positive controls `[pcc:unverified]`.**

1. **Positive Control A (Live Two-Sided `NFS` & Schirokauer Map on `F_p^*`, `14..26b`):** Our zero-dependency Rust two-sided `NFS` solver (monic base-$m$ maximal real quadratic $\mathbb{Z}[\alpha] = \mathcal{O}_K$ with Murphy root scoring, two-sided $q$-stride line sieve, exact Schirokauer map $\lambda_q$ in $(\mathbb{Z}/q^2\mathbb{Z})[\alpha]/(f)$, Markowitz sparse Gaussian elimination mod $q$, and individual-log descent) solves **`18/18`** (`100.0%`) prime-order subgroup $\mathbb{F}_p^*$ DLPs with **`1,800/1,800`** (`100.0%`) exact Schirokauer additivity and **`1,800/1,800`** (`100.0%`) exact norm-trace identity, achieving strictly sub-rho OLS ops scaling **`0.3091 [0.2052, 0.4131]`** (`< 0.35 << 0.50`) versus **`0.5499 [0.4913, 0.6085]`** ($R^2 = 0.9611$) for matched $\mathbb{F}_p^*$ $W = 16$ Pollard $\rho$ `[pcc:unverified]`.
2. **Positive Control B (Base-`m` Norm Compression & `q`-Stride Periodicity, `20..56b`):** Across **`24`** primes (`20..56b`), base-$m$ polynomial norms compress strictly below $\log_2 p$: $d = 2$ rational/algebraic mean ratios **`0.5211` / `0.5105`** (max `0.5572 < 1.0`) and $d = 3$ rational/algebraic mean ratios **`0.3431` / `0.3848`** (max `0.4312 < 1.0`), while **`60,000/60,000`** (`100.0%`) $q$-stride checks and **`35,500/35,500`** (`100.0%`) ideal-root checks verify exact $F_d(a + k q, b) \equiv F_d(a, b) \pmod q$ periodicity `[pcc:unverified]`.
3. **Core Prime-Field Cold `E(F_p)` Triple `NFS` Obstruction (`28` Cold Curves `12..18b`, `28,000` Targets):**
   - **3A (No Ring Homomorphism & Smoothness Closure Failure):** Across `28,000` cold pairs $(P, Q)$, $E(\mathbb{F}_p)$ fails multiplicative $x$-homomorphism on **`27,998/28,000`** (`99.993%`) and additive $x$-homomorphism on **`27,996/28,000`** (`99.986%`); mapping **`28,000`** genuine two-sided $B$-smooth `NFS` pairs $(a, b)$ onto $E(\mathbb{F}_p)$ lifts only `14,139` targets and `2,597` all-factors sets, yielding **`0 / 28,000`** (`0.000%`) valid EC group-law factorizations `[pcc:unverified]`.
   - **3B (Ideal `q`-Stride Sieve Collapse):** Across **`56,000`** conditioned $q$-stride checks ($q \in \{3..31\}$) on `28` cold curves, persistence collapses to **`6,011/56,000`** (`10.734%`), matching the exact random $1/q$ null (`10.662%`, **`Z_null = +0.578`**) and sitting **`716.2 sigma`** (`>> 100 sigma`) below `100.0%` `NFS` algebraic-ideal persistence `[pcc:unverified]`.
   - **3C (Frobenius $\mathbb{Z}[\pi]$ Collapse):** Across **`28,000`** cold $(a, b, P)$ triples on `28` curves, **`28,000/28,000`** (`100.0%`) satisfy $\pi(P) = P$ and $(a - b\pi)(P) = [a - b]P$ identically, collapsing the 2D quadratic endomorphism ring $\mathbb{Z}[\pi]$ to trivial 1D scalar multiplication with mean norm ratio **`2.0622 >> 1.0`** (`0%` algebraic norm compression) `[pcc:unverified]`.
4. **End-to-End Live Benchmarks & Machine-Checked Wall:** `cold_ec_pollard_rho_w16_neg` verifies **`112/112`** cold solves (`28` curves $\times$ `4` targets) at OLS slope **`0.4855 [0.3900, 0.5810]`** and **`736 B`** $O(1)$ RAM, while both `cold_ec_nfs_base_m_sieve_probe` (`0/28`, `0` valid EC rels) and `cold_ec_frobenius_norm_nfs_probe` (`0/28`, `0` independent 2D rels) achieve zero solves; **`137`** zero-dep Core Lean 4 theorems (`0 sorry`, `[propext, Quot.sound]`) certify the complete mechanism `[pcc:unverified]`.

---

## 2. Panel 1 — Live Two-Sided `NFS` & Schirokauer Control A (`18` Primes `14..26b`)

All `18/18` prime-order subgroup DLPs (`p = 2 c q + 1`, $c \le 12$) verified exact recovery $g^{x_{\text{rec}}} \equiv h \pmod p$ for both two-sided `NFS` (`wall_ms = 8.92 ms` total across all 18 primes) and matched $W = 16$ $\mathbb{F}_p^*$ Pollard $\rho$ (`4`-target mean per prime) `[pcc:unverified]`.

| Bits | Prime `p` | Subgroup `q` | Base `m` | `(c_1, c_0)` | `B` | Rels | `NFS` Ops (`sieve / la / desc`) `[pcc:unverified]` | `F_p^*` Rho Ops `[pcc:unverified]` | Schirokauer (`100` pairs) |
|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|
| `14b` | `13,037` | `3,259` | `99` | `(33, -31)` | `44` | `49` | `3,536` (`2,030 / 1,476 / 30`) | `96` | `100/100` |
| `16b` | `58,967` | `29,483` | `234` | `(18, -1)` | `54` | `53` | `5,821` (`3,871 / 1,905 / 45`) | `647` | `100/100` |
| `18b` | `231,107` | `115,553` | `466` | `(30, -29)` | `66` | `56` | `6,698` (`3,952 / 2,707 / 39`) | `984` | `100/100` |
| `20b` | `717,581` | `35,879` | `822` | `(51, -25)` | `79` | `65` | `7,649` (`4,044 / 3,558 / 47`) | `274` | `100/100` |
| `22b` | `3,433,273` | `143,053` | `1,749` | `(214, -14)` | `93` | `79` | `20,634` (`13,314 / 7,226 / 94`) | `863` | `100/100` |
| `24b` | `8,560,763` | `611,483` | `2,867` | `(119, -99)` | `109` | `82` | `15,575` (`9,494 / 5,929 / 152`) | `2,083` | `100/100` |
| `25b` | `30,013,003` | `1,667,389` | `5,399` | `(160, -38)` | `117` | `77` | `113,367` (`105,611 / 7,577 / 179`) | `3,442` | `100/100` |
| `26b` | `66,777,917` | `16,694,479` | `8,112` | `(120, -67)` | `127` | `82` | `41,813` (`34,449 / 7,166 / 198`) | `14,118` | `100/100` |

- **OLS Scaling (`n = 18`, `14..26b`):** `fp_star_nfs_two_sided_subrho` slope **`0.3091 [0.2052, 0.4131]`** ($R^2 = 0.7129$) vs matched `fp_star_pollard_rho_w16` slope **`0.5499 [0.4913, 0.6085]`** ($R^2 = 0.9611$), demonstrating genuine sub-rho scaling driven by base-$m$ norm compression and sparse linear algebra `[pcc:unverified]`.
- **Schirokauer Verification:** **`1,800/1,800`** (`100.0%`) pairs satisfied $\lambda_q(u v) \equiv \lambda_q(u) + \lambda_q(v) \pmod q$ in both coordinates $(s_0, s_1)$, and **`1,800/1,800`** (`100.0%`) satisfied the exact norm-trace identity $2 s_0(u) - c_1 s_1(u) \equiv (N(u)^\varepsilon - 1)/q \pmod q$, certifying why the single independent coordinate $s_1$ suffices to span the rank-1 real quadratic unit obstruction `[pcc:unverified]`.

---

## 3. Panel 2 — Degree-`d` Base-`m` Norm Compression & Ideal `q`-Stride Control B (`24` Primes `20..56b`)

Across all `24` primes (`20..56b`), exact base-$m$ monic polynomials ($f_d(m_d) = p$, $|c_i| \le m_d$) compress both rational and algebraic norms strictly below $\log_2 p$, while maintaining `100.0%` exact $q$-stride ideal periodicity `[pcc:unverified]`.

| Bits | Prime `p` | `d=2` Rat Ratio | `d=2` Alg Ratio | `d=3` Rat Ratio | `d=3` Alg Ratio | `q`-Strides OK `[pcc:unverified]` | Ideal Roots OK `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `20b` | `947,357` | `0.5363` | `0.5572` | `0.3480` | `0.4091` | `2,500/2,500` | `1,150/1,150` |
| `28b` | `170,358,043` | `0.5253` | `0.5030` | `0.3454` | `0.3215` | `2,500/2,500` | `1,500/1,500` |
| `37b` | `72,590,532,257` | `0.5207` | `0.5304` | `0.3422` | `0.3979` | `2,500/2,500` | `1,550/1,550` |
| `46b` | `69,749,133,102,617` | `0.5175` | `0.5071` | `0.3411` | `0.4186` | `2,500/2,500` | `1,700/1,700` |
| `56b` | `57,035,635,197,380,149` | `0.5125` | `0.5161` | `0.3396` | `0.4303` | `2,500/2,500` | `1,350/1,350` |
| **Mean / Total (`24` primes)** | — | **`0.5211`** | **`0.5105`** | **`0.3431`** | **`0.3848`** | **`60,000/60,000` (`100%`)** | **`35,500/35,500` (`100%`)** |

---

## 4. Panel 3 — Core Prime-Field Cold `E(F_p)` Triple `NFS` Obstruction (`28` Curves `12..18b`)

Aggregated across `4` cold ordinary prime-order curves per bit-length (`28` curves total, `1,000` targets/curve = `28,000` targets; `2,000` conditioned $q$-stride checks/curve = `56,000` stride checks) `[pcc:unverified]`:

| Bits (`n=4`) | 3A Mult Fail (`/4k`) | 3A Add Fail (`/4k`) | 3A Valid EC Facs (`/4k`) | 3B Stride Hits (`/8k`) | 3C `pi(P)=P` & Collapse (`/4k`) | 3C Mean `Z[pi]` Norm Ratio `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|
| `12b` | `3,998` | `3,999` | **`0`** | `877` (`10.96%`) | `4,000/4,000` | `2.3206` |
| `13b` | `4,000` | `3,997` | **`0`** | `879` (`10.99%`) | `4,000/4,000` | `2.1824` |
| `14b` | `4,000` | `4,000` | **`0`** | `900` (`11.25%`) | `4,000/4,000` | `2.1157` |
| `15b` | `4,000` | `4,000` | **`0`** | `811` (`10.14%`) | `4,000/4,000` | `2.0701` |
| `16b` | `4,000` | `4,000` | **`0`** | `851` (`10.64%`) | `4,000/4,000` | `1.9877` |
| `17b` | `4,000` | `4,000` | **`0`** | `867` (`10.84%`) | `4,000/4,000` | `1.9033` |
| `18b` | `4,000` | `4,000` | **`0`** | `826` (`10.33%`) | `4,000/4,000` | `1.8558` |
| **Total (`28` curves)** | **`27,998/28k` (`99.993%`)** | **`27,996/28k` (`99.986%`)** | **`0 / 28,000`** | **`6,011/56k` (`10.734%`)** | **`28,000/28,000` (`100.0%`)** | **`2.0622`** |

- **Why all three pillars of `NFS` collapse simultaneously on $E(\mathbb{F}_p)$:**
  1. **No ring homomorphism $\mathcal{O}_K \to E(\mathbb{F}_p)$ (3A):** Unlike $\mathbb{F}_p^*$, whose elements inherit the exact ring structure of $\mathbb{Z}/p\mathbb{Z}$ so $\phi(a - b\alpha) = a - b m \bmod p$ turns algebraic-norm factorizations into group relations, elliptic-curve addition is a rational chord-and-tangent map on $x$-coordinates with half of $\mathbb{F}_p$ failing QR lifting to $E(\mathbb{F}_p)$ (`14,139/28,000` lift, `2,597/28,000` all-factors lift, **`0/28,000`** valid group-law factorizations) `[pcc:unverified]`.
  2. **Zero $q$-stride sieve periodicity (3B):** Stepping scalar indices by $k q$ in $E(\mathbb{F}_p)$ acts as a pseudorandom walk on $x([a + k q]G)$, collapsing divisibility persistence from `100.0%` (`NFS` algebraic ideals) to **`10.734%`** vs exact random $1/q$ null `10.662%` (`Z_null = +0.578`, **`716.2 sigma`** collapse below `NFS`) `[pcc:unverified]`.
  3. **Frobenius $\mathbb{Z}[\pi]$ trivialization (3C):** Even though $\operatorname{End}(E) \supseteq \mathbb{Z}[\pi]$ is a genuine imaginary quadratic ring ($\pi^2 - t\pi + p = 0$), every $\mathbb{F}_p$-rational point satisfies $x^p = x, y^p = y$, forcing $\pi(P) = P$ and $(a - b\pi)(P) = [a - b]P$ on **`28,000/28,000`** (`100.0%`) triples while $N_{\mathbb{Z}[\pi]/\mathbb{Z}}(a - b\pi) = a^2 - t a b + p b^2$ remains $\Theta(p b^2)$ (mean ratio **`2.0622 >> 1.0`**, zero norm compression) `[pcc:unverified]`.

---

## 5. Panel 4 — End-to-End Live Benchmarks & Panel 5 — Core Lean 4 Formalization (`137` Theorems)

| Live Arm | Suite | Verified Solves | Scaling Slope `[95% CI]` `[pcc:unverified]` | Peak RAM / Diagnostics `[pcc:unverified]` |
|---|---|---:|---:|---|
| **`fp_star_nfs_two_sided_subrho`** | `18` $\mathbb{F}_p^*$ primes (`14..26b`) | **`18 / 18`** | **`0.3091`** `[0.205, 0.413]` | Strictly sub-rho (`< 0.35 << 0.50` vs `0.5499` $\mathbb{F}_p^*$ rho) |
| **`cold_ec_pollard_rho_w16_neg`** | `28` cold curves (`12..18b`) | **`112 / 112`** | **`0.4855`** `[0.390, 0.581]` | **`736 B`** $O(1)$ RAM (`18b` mean `656.2` ops, `0.148 ms`) |
| **`cold_ec_nfs_base_m_sieve_probe`** | `28` cold curves (`12..18b`) | **`0 / 28`** | N/A (zero solves) | `0` valid EC factor-base relations across all `28` curves |
| **`cold_ec_frobenius_norm_nfs_probe`** | `28` cold curves (`12..18b`) | **`0 / 28`** | N/A (zero solves) | `0` independent 2D $\mathbb{Z}[\pi]$ relations (`100%` $\pi = \mathrm{id}$ collapse) |

**Panel 5 (`lean/NumberFieldSieveAlgebraicNormEcWall.lean`):** Compiles cleanly under `leanprover/lean4:v4.34.1` in **`1.65 s`** with **`137`** public constructive theorems (`>= 120`), **`0 sorry`**, zero external dependencies, and `#print axioms` strictly within **`[propext, Quot.sound]`** (zero `Classical.choice`, zero `native_decide`) `[pcc:unverified]`. Key theorems include `base_m_deg2_homomorphism_zero` / `base_m_deg3_homomorphism_zero`, `homogDeg2_q_stride_mod` / `homogDeg3_q_stride_mod`, `quadNorm_mul` ($N(x y) = N(x) N(y)$), `quadEval_ring_hom_mod_p`, `schirokauer_int_quot_add_mod` & `quadSchirokauer_s1_additive_mod` & `quadSchirokauer_unit_trace_constraint`, `frob_linear_comb_collapse` ($(a - b\pi)(P) = [a - b]P$), `frob_norm_lower_bound_no_compression` ($2 N(a - b\pi) \ge p b^2$), `bsgs_sum_lower_bound`, and `secp256k1_am_gm_wall_2pow128` `[pcc:unverified]`.

---

## 6. Pre-Registered Prediction Audit (`P1`–`P7`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `18/18` $\mathbb{F}_p^*$ `NFS` solves, `1,800/1,800` Schirokauer additivity, `NFS` slope `< 0.35` vs `[0.45, 0.56]` rho | `18/18` verified, `1,800/1,800` (`100.0%`) additivity & norm-trace, `NFS` slope `0.3091` vs rho `0.5499` | **Confirmed** `[pcc:unverified]` |
| **P2** | `24` primes `20..56b` norm ratios `< 1.0`, `60,000/60,000` `q`-stride periodicity | `d=2` `0.5105` (max `0.5572`), `d=3` `0.3431`/`0.3848` (max `0.4312`), `60,000/60,000` (`100.0%`) | **Confirmed** `[pcc:unverified]` |
| **P3** | `> 99.9%` EC non-homomorphism, `0/28,000` valid smooth EC factorizations | `99.993%` mult / `99.986%` add failures, `0/28,000` valid EC factorizations | **Confirmed** `[pcc:unverified]` |
| **P4** | `56,000` EC `q`-strides collapse to `1/q` (`|Z_null| < 3.0`), `> 100 sigma` gap vs `NFS` | `10.734%` vs `10.662%` null (`Z_null = +0.578`), **`716.2 sigma`** gap below `NFS` | **Confirmed** `[pcc:unverified]` |
| **P5** | `28,000/28,000` $\pi(P)=P$ & $(a-b\pi)(P)=[a-b]P$, mean norm ratio `>= 1.0` | `28,000/28,000` (`100.0%`) exact collapse, mean ratio `2.0622 >> 1.0` | **Confirmed** `[pcc:unverified]` |
| **P6** | `112/112` EC rho verified, slope `[0.44, 0.56]`, RAM `< 2048 B`; `0/28` + `0/28` EC probes | `112/112` verified, slope `0.4855`, `736 B` RAM; `0/28` + `0/28` EC probes | **Confirmed** `[pcc:unverified]` |
| **P7** | Core Lean 4 `v4.34.1`, `>= 120` theorems, `0 sorry`, `< 15 s`, `[propext, Quot.sound]` | `137` theorems, `0 sorry`, `1.65 s` build, strictly `[propext, Quot.sound]` | **Confirmed** `[pcc:unverified]` |
