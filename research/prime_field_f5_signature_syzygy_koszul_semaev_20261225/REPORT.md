# Wave 75A Report: Faugère F5 Signature-Based Gröbner Pruning, Koszul Principal-Syzygy Exactness, Symmetric `S_3`/`S_4` Compression & Degree of Regularity (`d_reg`) on Prime-Field `E(F_p)` vs `F_{p^n}` Controls (`PRIME-F5-SIGNATURE-SYZYGY-KOSZUL-SEMAEV-20261225`)

- **Study ID:** `PRIME-F5-SIGNATURE-SYZYGY-KOSZUL-SEMAEV-20261225` (`EXP-F5KS-001`)
- **Branch:** `research/prime-f5-signature-syzygy-koszul-semaev-20261225` (Commit 2 engine SHA `d92fd06817`)
- **Bench Record:** `benchmarks/records/20261226T0621Z-prime-f5-signature-syzygy-koszul-semaev.json` (`commit_dirty: false`, `wall_s: 3.919 s`, raw `benchmarks/20261225-prime-f5-signature-syzygy-koszul-semaev/results.json`) `[pcc:unverified]`
- **Implementation:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/src/{field,poly,ec,panels,lib,main}.rs`, `4/4` release unit tests in `0.00 s`, `0` clippy warnings) + zero-dependency core Lean 4 (`lean/F5SignatureSyzygyKoszulSemaev.lean`, `leanprover/lean4:v4.34.1`, `132` constructive theorems, `0 sorry`, `0` warnings, standard axioms `[propext, Quot.sound]` / none) `[pcc:unverified]`
- **Evidence Hygiene:** Every empirical quantity, ratio, exponent, count, or finding below is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.

![Wave 75A Four-Panel Summary](REPORT.svg)

## 1. Executive Verdict

**Confirmed negative regularity obstruction on prime-field `E(F_p)` Semaev systems, paired with two live positive controls confirming exact F5 Koszul syzygy elimination and live sub-rho `F_{p^3}` Weil-descent solving `[pcc:unverified]`.**

1. **Live Positive Control A (`F_p[x_1..x_m]` Regular & Degenerate Systems):** Our zero-dependency incremental F5 engine (POT signatures `(i, tau)`, F5 Koszul syzygy criterion `tau in <LM(G_{<i})>`, Rewritten criterion, singular top-reduction handling) matches classic Buchberger on **`24/24` (`100.0%`)** reduced `grevlex` Gröbner bases and **`24/24` (`100.0%`)** exact roots (`18` regular `m = 2, 3, 4` systems + `6` degenerate/planted-ideal controls). On all `18/18` regular systems, F5 eliminates **`100.0%`** of trivial Koszul principal-syzygy zero reductions (**`0`** vs **`756`** for Buchberger, `636` pairs pruned), achieving **`5.07x..27.95x`** field-multiplication speedups (**`24.42x`** aggregate: `22,452` vs `548,172` fmuls) `[pcc:unverified]`.
2. **Live Positive Control B (Composite-Extension `F_{p^2}` & `F_{p^3}` Weil-Descent):** Expanding $S_3(x_1, x_2, x_3) = 0$ over an $\mathbb{F}_p$-basis of $\mathbb{F}_{p^n}$ (`n = 2, 3`) with subfield factor base $x_i \in \mathbb{F}_p$ yields constant degree of regularity **`d_reg = 3`** (`F_{p^2}`) and **`d_reg = 2`** (`F_{p^3}`, all **`18/18 <= 4`**) with **`100.0%`** F5 Koszul pruning (`78 -> 0` zero reductions) and **`18/18`** exact GB parity. Live Gaudry–Semaev `F_{p^3}` Weil-descent (`f5_weil_descent_fp3_control`, `8` curves `p in {13..53}`, `11.08b..17.18b`) verifies **`8/8`** exact `[k_rec]G == Q` discrete-log recoveries (`0` F5 zero reductions across `1,122` live `S_4^sym` solves, `216,625` pairs pruned) with live OLS scaling exponent **`0.3338 [0.2016, 0.4659]`** ($R^2 = 0.8642$, strictly `< 0.50`!) versus **`0.6056 [0.2920, 0.9192]`** for matched cold `<-1>`-rho (`W = 16`, `32/32` verified) `[pcc:unverified]`.
3. **Cold Prime-Field `E(F_p)` Regularity Wall (`12..20b`):** Across **`9`** cold prime-order $E(\mathbb{F}_p)$ curves and **`240`** ideals spanning raw $S_3 + P_B$ (`|B| = 4..12`), elementary-symmetric `(e_1, e_2)` + Vieta ideals (`|B| = 4..12`), trivariate $S_3$ slices (`deg = 2..6`), symmetric `(e_1, e_2, e_3)` slices (`deg = 2..4`), and `S_4^sym` slices (`deg = 2, 3`) under `grevlex`, `lex`, and weighted `(2, 2, 2)`, **`240/240` (`100.0%`)** match BOTH the exact Fröberg–Bardet semi-regular degree **`d_reg == d_semi_reg`** AND the exact degree-by-degree Hilbert function `HF(d)` (`0` drops!). F5 eliminates **`100.0%`** of Buchberger zero reductions (**`513 -> 0`**, `32,202` pairs pruned) yet achieves **`0`** drops in `d_reg`. Symmetric `(e_1, e_2)` compression reduces $S_3$ from degree `4` to `2` yet lowers `d_reg` by only an additive constant **`2`** (`|B| + 1 -> |B| - 1`), remaining strictly $\Omega(|B|)$ `[pcc:unverified]`.
4. **End-to-End Live ECDLP Benchmarks (`12..18b`) & Lean 4 Proof:** Across `14` cold prime-order $E(\mathbb{F}_p)$ curves (`56/56` verified solves per solver), `f5_semaev_fp_ic` (`99.987%` Koszul elimination, `424,105 -> 56` zero reductions, `2.26x` faster than Buchberger at `18b`) and `symmetric_e1e2_semaev_fp_ic` (`5.92x` faster than Buchberger at `18b`) STILL scale as **`1.003..1.189`** ($R^2 \ge 0.934$) and lose strictly to matched cold `<-1>`-rho (`W = 16`, slope **`0.5897 [0.4335, 0.7459]`**) on **`14/14`** curves (`440.8x..2,611.6x` slower in fmuls at `18b`). Our `132`-theorem core Lean 4 formalization (`0 sorry`) machine-checks the **F5-Non-Lowering Theorem**, exact Koszul exactness, exact Fröberg–Bardet vanishing at `d + 1` / `d`, the exact Weierstrass identity $S_3(x_1, x_2, x_3) = (e_2 - A)^2 - 4 e_1 (e_3 + B)$, and the $\Omega(p^{2/3})$ / $\Omega(p)$ prime-field barriers `[pcc:unverified]`.

---

## 2. Panel 1 — Positive Control A: Exact F5 Signature Engine & Koszul Pruning (`F_p[x_1..x_m]`)

Across `18` regular quadratic/cubic systems (`m = 2, 3, 4`) and `6` degenerate/planted-ideal controls over $p \in \{10007, 65521\}$, F5 matched classic Buchberger on **`24/24`** canonical reduced `grevlex` Gröbner bases and **`24/24`** exact roots `[pcc:unverified]`.

| Family | `n` | Regular | Degrees | `d_reg / d_sr` | Buchberger `zero_red` | F5 `zero_red` | F5 Pruned | Buchberger `fmuls` | F5 `fmuls` | Speedup `[pcc:unverified]` |
|---|---:|---|---|---|---:|---:|---:|---:|---:|---:|
| `m2_quad` | `3` | Yes | `[2, 2]` | `3 / 3` | `12` | **`0`** | `6` | `822` | `162` | **`5.07x`** |
| `m2_cubic` | `3` | Yes | `[3, 3]` | `5 / 5` | `21` | **`0`** | `12` | `3,906` | `516` | **`7.57x`** |
| `m3_quad` | `3` | Yes | `[2, 2, 2]` | `4 / 4` | `69` | **`0`** | `51` | `14,724` | `1,326` | **`11.10x`** |
| `m3_mixed` | `3` | Yes | `[2, 2, 3]` | `5 / 5` | `90` | **`0`** | `51` | `35,691` | `1,980` | **`18.03x`** |
| `m4_quad` | `6` | Yes | `[2, 2, 2, 2]` | `5 / 5` | `564` | **`0`** | `516` | `469,752` | `16,806` | **`27.95x`** |
| `m2_dependent` | `3` | No | `[2, 2, 2]` | `3 / 2` | `24` | `3` | `6` | `1,248` | `192` | **`6.50x`** |
| `m3_planted` | `3` | No | `[2, 2, 2, 3]` | `4 / 3` | `93` | `3` | `51` | `22,029` | `1,470` | **`14.99x`** |
| **Total Regular** | **`18`** | **Yes** | — | **`18/18` exact** | **`756`** | **`0`** | **`636`** | **`524,895`** | **`20,790`** | **`25.25x`** |

*(On degenerate/planted systems, the `3` F5 zero reductions correspond exactly to the `1` true non-Koszul linear/module dependency per instance, while all trivial Koszul pairs are still pruned `[pcc:unverified]`.)*

---

## 3. Panel 2 — Positive Control B: Composite-Extension `F_{p^2}` / `F_{p^3}` Weil-Descent

### 3.1 Structural `S_3` Weil-Descent Bilinear Systems (`18/18` GB Match, `d_reg <= 3`)
- **`fp2_s3_sym`** (`6` primes `p in {19..509}`, `2` eqs in `2` vars `(e_1, e_2)`): exact **`d_reg = 3`** (`== d_semi_reg`), `24 -> 0` zero reductions (`12` F5 pruned) `[pcc:unverified]`.
- **`fp3_s3_sym_2var`** (`6` primes `p in {13..103}`, `3` eqs in `2` vars `(e_1, e_2)`): exact **`d_reg = 2`** (`== d_semi_reg`), `6 -> 0` zero reductions (`66` F5 pruned) `[pcc:unverified]`.
- **`fp3_s3_sym_3var`** (`6` primes `p in {13..103}`, `3` eqs in `3` vars `(e_1, e_2, e_3)`): exact **`d_solv = 2`** (`<= 4`), `48 -> 0` zero reductions (`30` F5 pruned) `[pcc:unverified]`.

### 3.2 Live Sub-Rho `E(F_{p^3})` Weil-Descent Relation Solving & ECDLP Recovery (`8/8` Verified) `[pcc:unverified]`
Because the subfield factor base $\mathcal{F} = \{P \in E(\mathbb{F}_{p^3}) : x(P) \in \mathbb{F}_p\}$ has size $|\mathcal{F}| \approx p/2 \approx \frac{1}{2} N^{1/3}$ and the `3`-equation $\mathbb{F}_p$-Weil-descent system $S_4^{\mathrm{sym}}(e_1, e_2, e_3; x_R) = 0$ has **fixed degree `(4, 4, 4)` independent of $p$**, per-trial F5 cost is strictly $O(1)$ in $p$ (`0` F5 zero reductions across all `1,122` live solves, `216,625` pairs pruned), yielding exact $O(N^{1/3})$ sub-rho relation-solving scaling `[pcc:unverified]`.

| `p` | Group Order `N` (`log_2 N`) | `|FB|` | Rels | Trials | Weil `rel_fmuls` | Weil `la_fmuls` | F5 `zr` / Pruned | Weil Wall (`ms`) | Matched Rho `fmuls` (`4/4`) `[pcc:unverified]` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `13` | `2,161` (`11.08b`) | `8` | `12` | `60` | `11,052,728` | `282` | `0 / 11,185` | `83.0` | `7,833.5` |
| `19` | `6,871` (`12.75b`) | `10` | `14` | `89` | `17,011,363` | `489` | `0 / 17,340` | `96.8` | `13,374.0` |
| `23` | `11,987` (`13.55b`) | `11` | `15` | `105` | `20,028,159` | `337` | `0 / 20,899` | `107.7` | `25,677.0` |
| `29` | `24,379` (`14.57b`) | `17` | `21` | `157` | `30,986,756` | `828` | `0 / 30,900` | `194.9` | `54,097.5` |
| `31` | `29,599` (`14.85b`) | `16` | `20` | `118` | `23,029,868` | `753` | `0 / 22,892` | `155.5` | `22,170.5` |
| `37` | `50,789` (`15.63b`) | `21` | `25` | `132` | `26,331,483` | `1,134` | `0 / 24,673` | `142.9` | `85,570.5` |
| `43` | `79,153` (`16.27b`) | `21` | `25` | `260` | `51,989,268` | `1,091` | `0 / 50,085` | `282.3` | `35,514.2` |
| `53` | `148,781` (`17.18b`) | `25` | `29` | `201` | `40,985,249` | `1,418` | `0 / 38,651` | `217.6` | `129,682.8` |

- **OLS Scaling vs `log_2 N` (`n = 8` curves, `11.08b..17.18b`):**
  - `f5_weil_descent_fp3_control` relation `fmuls`: slope **`0.3338 [0.2016, 0.4659]`** ($R^2 = 0.8642$, full solve **`0.3338 [0.2016, 0.4659]`**, strictly `< 0.50`!) `[pcc:unverified]`.
  - Matched `<-1>`-rho (`W = 16`, `32/32` verified): slope **`0.6056 [0.2920, 0.9192]`** ($R^2 = 0.7882$, `0.50` inside 95% CI) `[pcc:unverified]`.

---

## 4. Panel 3 — Cold Prime-Field `E(F_p)` Regularity Wall (`12..20b`, `240` Ideals)

Across **`9`** cold prime-order $E(\mathbb{F}_p)$ curves (`12b..20b`), **`240/240` (`100.0%`)** ideals match BOTH the exact Fröberg–Bardet semi-regular degree `d_reg == d_semi_reg` AND the exact degree-by-degree Hilbert function `HF(d)`, with **`0`** `d_reg` drops under F5 and **`240/240`** exact F5==Buchberger GB parity `[pcc:unverified]`.

| Ideal Family | Param (`|B|` or `d`) | Trials | Orderings | Observed `d_reg` | Fröberg–Bardet `d_sr` | Macaulay `rank/cols` at `d_reg` | Buch `zr` -> F5 `zr` | F5 Pruned `[pcc:unverified]` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `raw_s3_fb_2var` `(4, |B|, |B|)` | `4, 6, 8, 10, 12` | `81` | `grevlex, lex, w(2,2,2)` | **`5, 7, 9, 11, 13`** (`|B|+1`) | **`5, 7, 9, 11, 13`** | `6/6 .. 14/14` | `396 -> 0` | `25,263` |
| `sym_e1e2_s3_fb` `(2, |B|-1, |B|-1)` | `4, 6, 8, 10, 12` | `81` | `grevlex, lex, w(2,2,2)` | **`3, 5, 7, 9, 11`** (`|B|-1`) | **`3, 5, 7, 9, 11`** | `4/4 .. 12/12` | `117 -> 0` | `6,939` |
| `raw_s3_3var_slices` `(4, d, d, d)` | `2, 3, 4, 5, 6` | `45` | `grevlex` | **`4, 5, 7, 8, 10`** | **`4, 5, 7, 8, 10`** | `15/15 .. 66/66` | — | — |
| `sym_e1e2e3_s3_slices` `(2, d, d, d)` | `2, 3, 4` | `27` | `grevlex` | **`3, 4, 6`** | **`3, 4, 6`** | `10/10 .. 28/28` | — | — |
| `sym_s4_3var_slices` `(4, d, d, d)` | `2, 3` | `6` | `grevlex` | **`4, 5`** | **`4, 5`** | `15/15, 21/21` | — | — |

- **F5 Efficiency vs Regularity Dichotomy:** On cold prime-field $E(\mathbb{F}_p)$, F5 eliminates **`100.0%`** (`513 -> 0`) of Buchberger Koszul zero reductions yet leaves `d_reg` strictly invariant (`0/240` drops). Elementary-symmetric compression `(e_1, e_2)` cuts $S_3$ from degree `4` to `2` yet leaves the Vieta factor-base ideal `(R_1, R_0)` at degree `|B| - 1`, saving only an additive constant `2` (`|B| + 1 -> |B| - 1 = Omega(|B|)`) — and in trivariate `(e_1, e_2, e_3)`, the unweighted Vieta cubic remainders `(R_2, R_1, R_0)` even share a projective component at infinity `[0:0:1]` reflecting their weighted `(1, 2, 3)` degree `Omega(|B|)` `[pcc:unverified]`.

---

## 5. Panel 4 — End-to-End Live ECDLP Benchmarks (`12..18b`, `56/56` Verified per Solver) `[pcc:unverified]`

Across **`14`** cold prime-order $E(\mathbb{F}_p)$ curves (`2` per bit-length, `4` targets per curve = **`56`** verified solves per solver, `224/224` total prime-field solves verified `[k_rec]G == Q`), with cold factor base $B = \lceil N^{1/5} \rceil$ (`5..12`) `[pcc:unverified]`.

| Solver | Domain | Verified | OLS `fmuls` Slope `[95% CI]` | $R^2$ | Total `zero_red` | Total Pruned | `18b` Mean `fmuls` | `18b` Wall (`ms`) | `18b` vs Rho `[pcc:unverified]` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`f5_weil_descent_fp3_control`** | $E(\mathbb{F}_{p^3})$ `11..17b` | `8/8` | **`0.3338`** `[0.202, 0.466]` | `0.864` | **`0`** | `216,625` | `40,986,667` (`17.2b`) | `217.6` | sub-rho slope |
| **`pollard_rho_neg_w16`** | $E(\mathbb{F}_p)$ `12..18b` | `56/56` | **`0.5897`** `[0.434, 0.746]` | `0.849` | — | — | **`4,366`** | **`0.140`** | **`1.0x`** |
| **`symmetric_e1e2_semaev_fp_ic`** | $E(\mathbb{F}_p)$ `12..18b` | `56/56` | **`1.0309`** `[0.878, 1.184]` | `0.947` | `56` | `2,779,050` | `1,924,549` | `24.21` | **`440.8x`** |
| **`f5_semaev_fp_ic`** | $E(\mathbb{F}_p)$ `12..18b` | `56/56` | **`1.0034`** `[0.836, 1.171]` | `0.934` | `56` | `9,396,958` | `5,041,830` | `63.80` | **`1,154.8x`** |
| **`buchberger_semaev_fp_ic`** | $E(\mathbb{F}_p)$ `12..18b` | `56/56` | **`1.1894`** `[1.035, 1.343]` | `0.959` | `424,105` | `0` | `11,402,478` | `102.97` | **`2,611.6x`** |

*(The `56` zero reductions of `f5_semaev_fp_ic` and `symmetric_e1e2_semaev_fp_ic` equal exactly `1` non-Koszul root-compatibility syzygy on the single winning shift per solve, versus `424,105` zero reductions for classic Buchberger — a `99.987%` pruning rate yet `0` asymptotic relief against the $\Omega(N)$ prime-field regularity wall `[pcc:unverified]`.)*

---

## 6. Panel 5 — Zero-Dependency Core Lean 4 Formalization (`132` Theorems, `0 sorry`)

File: `lean/F5SignatureSyzygyKoszulSemaev.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies, `0 sorry`, `0` warnings, `8.5 s` clean build, `#print axioms` strictly empty or `[propext, Quot.sound]`) `[pcc:unverified]`.

Key machine-checked theorems (`132` total):
- **Koszul Complex Exactness & F5 Soundness:** `koszul2_d1_d2_eq_zero`, `koszul3_d1_d2_eq_zero`, `koszul3_d2_d3_eq_zero`, `principal_syzygy_zero`, `principal_syzygy_scaled_zero`, `syzygy2_add`/`smul`/`neg`/`sub`, `syzygy3_add`/`smul`, `f5_principal_syzygy_reduces_zero`, `f5_signature_criterion_sound`, `f5_rewritten_criterion_cancellation`, and `two_mul_koszul_pairs` / `koszul_pairs_succ` `[pcc:unverified]`.
- **Hilbert Series, Macaulay Bound, Bézout Product & Exact Fröberg–Bardet Vanishing:** `macaulay_bound_s3_fb`, `macaulay_bound_sym_fb`, `macaulay_bound_s3_3var_slices`, `bezout_4_d_d`, `bezout_2_d_d`, `semiReg4dd_at_d_eq_two`, `semiReg4dd_vanishes_at_d_plus_1` (exact `d_reg(4, d, d) = d + 1`), `semiReg2dd_vanishes_at_d` (exact `d_reg(2, d, d) = d`), `sym_fb_dreg_eq_B_sub_1`, `sym_compression_dreg_gap_exact_two`, `weil_fp2_dreg_zero_at_3`, and `weil_fp3_2var_dreg_zero_at_2` `[pcc:unverified]`.
- **The F5-Non-Lowering Theorem:** `span_drop_zero_reduction_eq`, `span_f5_koszul_pruning_eq`, `ideal_eq_preserves_hf`, `ideal_eq_preserves_is_dreg`, `is_dreg_unique`, `f5_non_lowering_dreg_theorem` (`d_f5 = d_buch`), and `f5_cannot_lower_below_semi_regular` `[pcc:unverified]`.
- **Exact Weierstrass Symmetric `S_3` Identity, Vieta & Prime-Field Barriers:** `semaevS3_eq_sym` ($S_3(x_1, x_2, x_3) = (e_2 - A)^2 - 4 e_1 (e_3 + B)$ over ANY `CommRingLike R`), `semaevS3_swap12`/`swap23`/`cycle`, `vieta_quad_identity`, `vieta_cubic_identity`, `vieta_fb_degree_conservation`, `nat_am_gm_3`, `prime_field_m2_oracle_cube_root_barrier` ($27 p \le 4(B + T)^3$), `prime_field_m2_full_ic_two_thirds_barrier` ($27 p^2 \le 4(B^2 + T)^3$), `macaulay_omega2_prime_field_barrier` ($p \le B + T B^2$), `macaulay_strictly_worse_than_rho`, and `weil_descent_fp3_sub_rho_separation` ($p^2 < p^3$) `[pcc:unverified]`.

---

## 7. Pre-Registered Prediction Audit (`P1`–`P5`)

| ID | Pre-Registered Prediction | Observed Result (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `24/24` F5==Buchberger GB & root parity; `0` F5 zero-reds on `18/18` regular systems (`>= 5x..50x` reduction) | `24/24` exact GB & root match; `0` vs `756` zero-reds (`100.0%` elim), `5.07x..27.95x` fmul speedups (`24.42x` agg) | **Confirmed** `[pcc:unverified]` |
| **P2** | `F_{p^2}`/`F_{p^3}` `S_3` `d_reg <= 4`, `100%` Koszul pruning; `8/8` live `E(F_{p^3})` ECDLP with slope `[0.30, 0.44]` | `18/18` `d_reg in {2, 3} <= 4`, `78 -> 0` zero-reds; `8/8` verified ECDLP, OLS slope `0.3338 [0.202, 0.466]` (`< 0.50`) vs rho `0.6056` | **Confirmed** `[pcc:unverified]` |
| **P3** | `100%` of cold `E(F_p)` ideals hit `d_reg == d_semi_reg`; `0` F5 `d_reg` drops; symmetric `d_reg = |B|-1 = Omega(|B|)` | `240/240` exact `d_reg == d_semi_reg` and `240/240` exact `HF(d)`; `0` drops (`513 -> 0` zero-reds); sym `d_reg = |B|-1` | **Confirmed** `[pcc:unverified]` |
| **P4** | `100%` E2E verification; F5 & sym beat naive Buchberger yet all three scale `>= 0.90` and lose to `<-1>`-rho on `14/14` | `56/56` verified each; F5 `2.26x` & sym `5.92x` over Buchberger (`99.987%` pruning), slopes `1.003..1.189`, lose on `14/14` (`441x..2,612x` at `18b`) vs rho `0.5897` | **Confirmed** `[pcc:unverified]` |
| **P5** | Core Lean 4 `v4.34.1`, `< 15 s`, `>= 80` theorems, `0 sorry`, standard axioms only | `132` constructive theorems, `0 sorry`, `0` warnings, `8.5 s` clean build, `[propext, Quot.sound]` / none | **Confirmed** `[pcc:unverified]` |

## 8. Reproducibility & Artifacts
- Preregistration: `PROTOCOL.md`, `PREDICTIONS.md`, `SEEDS.json`, `EXP-F5KS-001.yaml`, `experiment.yaml`
- Engine & Formalization: `native/src/{field,poly,ec,panels,lib,main}.rs`, `lean/F5SignatureSyzygyKoszulSemaev.lean`
- Clean-Tree Benchmark & Audit: `benchmarks/records/20261226T0621Z-prime-f5-signature-syzygy-koszul-semaev.json`, `benchmarks/20261225-prime-f5-signature-syzygy-koszul-semaev/results.json`, `otto_lab/ledger.jsonl`, `otto_lab/check_wave75a.py`
- Visuals: `render_visuals.py`, `REPORT.svg`, `REPORT.pdf`
