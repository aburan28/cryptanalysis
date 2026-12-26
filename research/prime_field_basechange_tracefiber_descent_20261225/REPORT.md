# Wave 56C Report: Base-Change Trace-Fiber Lifting (`E(F_p) -> E(F_{p^r})`) & Weil-Descended `F_{p^r} / F_p` Decomposition (`PRIME-BASECHANGE-TRACEFIBER-DESCENT-20261225`)

- **Study ID:** `PRIME-BASECHANGE-TRACEFIBER-DESCENT-20261225` (`EXP-BCTF-001`)
- **Branch:** `research/prime-basechange-tracefiber-descent-20261225`
- **Benchrec Record:** [20261225T2049Z-prime-basechange-tracefiber-descent.json](file:///home/adamburan/work/wt-prime-basechange-tracefiber-descent-20261225/benchmarks/records/20261225T2049Z-prime-basechange-tracefiber-descent.json) (`commit_dirty: false`, wall time `5.625 s` `[pcc:unverified]`)
- **Raw Data:** [results.json](file:///home/adamburan/work/wt-prime-basechange-tracefiber-descent-20261225/benchmarks/20261225-prime-basechange-tracefiber-descent/results.json)
- **Visuals:** [REPORT.svg](file:///home/adamburan/work/wt-prime-basechange-tracefiber-descent-20261225/research/prime_field_basechange_tracefiber_descent_20261225/REPORT.svg) | [REPORT.pdf](file:///home/adamburan/work/wt-prime-basechange-tracefiber-descent-20261225/research/prime_field_basechange-tracefiber-descent-20261225/REPORT.pdf)
- **Lean 4 Formalization:** [BaseChangeTraceFiber.lean](file:///home/adamburan/work/wt-prime-basechange-tracefiber-descent-20261225/research/prime_field_basechange_tracefiber_descent_20261225/lean/BaseChangeTraceFiber.lean) (`78` theorems, `leanprover/lean4:v4.34.1`, `0 sorry`, standard core axioms only, `lake build` `0.75 s` `[pcc:unverified]`)
- **Otto Verification:** [otto_lab/ledger.jsonl](file:///home/adamburan/work/wt-prime-basechange-tracefiber-descent-20261225/research/prime_field_basechange_tracefiber_descent_20261225/otto_lab/ledger.jsonl) (`otto audit --reverify` exit `0`, V0-certificate `accept` `[pcc:unverified]`)
- **Hygiene:** Zero `PCC-*` claims minted; every empirical count, ratio, exponent, or finding is tagged `[pcc:unverified]`.

---

## 1. Executive Summary

Testing the base-change trace-fiber lifting loophole for prime-order $E(\mathbb{F}_p)$ — lifting $E / \mathbb{F}_p$ to $E(\mathbb{F}_{p^2})$ or $E(\mathbb{F}_{p^3})$, widening the target $Q \in E(\mathbb{F}_p)$ across the entire $(r-1)$-dimensional free Frobenius trace-zero fiber $Q + T_r(E)$ (size $\approx p^{r-1}$), and running Weil-descended decomposition into an extension-field line factor base $\mathcal{F}_{\text{ext}} \subset E(\mathbb{F}_{p^r}) \setminus E(\mathbb{F}_p)$ — yields a **complete, airtight negative result** backed by exact conservation, live `msolve 0.11.0` F4 measurements, verified E2E solves, and a `78`-theorem Lean 4 formalization `[pcc:unverified]`:

1. **Panel 1 — Exact Frobenius Trace Identities, Two-Way Conservation & Zero Yield Gain (`24` Prime-Order Curves, `12..18b` `[pcc:unverified]`):**
   - Across `24,000` random extension points (`12,000` in $E(\mathbb{F}_{p^2})$ + `12,000` in $E(\mathbb{F}_{p^3})$), **`24,000 / 24,000` (`100.0%`, `0` failures)** satisfy $\mathrm{Tr}_r(R) \in E(\mathbb{F}_p)$, $\mathrm{Tr}_r(R_1 + R_2) = \mathrm{Tr}_r(R_1) + \mathrm{Tr}_r(R_2)$, $\mathrm{Tr}_r(P) = [r]P$, $\mathrm{Tr}_r(R - \pi(R)) = \mathcal{O}$, and exact Lagrange order $[|T_r(E)|](R - \pi(R)) = \mathcal{O}$, with $|T_2(E)| = \#E^d(\mathbb{F}_p) = p + 1 + t_E$ independently confirmed by exact quadratic-twist point counting on all `24/24` curves `[pcc:unverified]`.
   - Across **`219,840` `m = 2, 3` extension-line tuples** (`879,360` tuple-target checks: `294` TRUE-TRUE hits + `879,066` FALSE-FALSE misses), two-way trace-fiber conservation holds with **`0` counterexamples (`1.000000` exact parity)**:
     $$R_1 + \dots + R_m \in Q + T_r(E) \iff \mathrm{Tr}_r(R_1) + \dots + \mathrm{Tr}_r(R_m) = [r]Q \text{ in } E(\mathbb{F}_p) \quad \text{`[pcc:unverified]`}.$$
   - Because the free fiber $T_r(E)$ divides $|E(\mathbb{F}_{p^r})| = N \cdot |T_r(E)|$ by $|T_r(E)|$ back down to $N$, projected $\mathrm{Tr}_r(\mathcal{F}_{\text{ext}})$ bases add **zero relation yield** over plain $E(\mathbb{F}_p)$ `x`-interval and random bases (`13,578` `Tr_2` and `13,672` `Tr_3` vs `13,457` `fp_interval` and `13,566` `fp_random`; all four Poisson Z-scores lie inside `|Z| <= 1.31 < 2.5` `[pcc:unverified]`).

2. **Panel 2 — Live `msolve 0.11.0` F4 Weil-Descent Comparison & Matched E2E Solves (`39` Live F4 Solves + `64/64` Verified E2E Solves `[pcc:unverified]`):**
   - **Positive Control (Genuine Non-Subfield $E_{\text{ext}} / \mathbb{F}_{p^3}$, `p in {11, 13, 17, 19}`):** Live `msolve 0.11.0` achieves **`12/12` (`100.0%`)** exact parity against exhaustive $V^3$ search on the Weil-descended `S_4(e1, e2, e3; x_Q) = 0` system over $V = \mathbb{F}_p$, with **constant $O(p^0)$** solving degree `d_F4 = 10..11` and peak Macaulay matrix size `1,280..1,377` cells as $|E_{\text{ext}}|$ grows `5.1x` (`1,322 -> 6,795` `[pcc:unverified]`).
   - **Base-Changed $E / \mathbb{F}_p$ in $\mathbb{F}_{p^2}$ & $\mathbb{F}_{p^3}$ (`p in {103, 307, 1009}`, `|B| in {4, 6, 8}`):** Across all `9/9` cells, live `msolve 0.11.0` achieves **`100.0%` exact solution-set parity** against exhaustive $B^2$ search for direct `E(F_p)` `S_3` (`9/9`), base-changed $\mathbb{F}_{p^2}$ free-fiber Weil descent (`9/9`), and oracle-shifted $\mathbb{F}_{p^3}$ Weil descent (`9/9`). Lifting $E / \mathbb{F}_p$ into $\mathbb{F}_{p^2}$ with free trace-zero fiber strictly raises `d_F4` (`7 -> 8` at `|B|=4`, `9 -> 10` at `|B|=6`, `11 -> 12` at `|B|=8`) and inflates peak Macaulay cells by **`93.8x` (`255 -> 23,920`)** at `|B| = 4`, **`153.8x` (`567 -> 87,200`)** at `|B| = 6`, and **`226.5x` (`975 -> 220,792`)** at `|B| = 8` — identically across all three primes `[pcc:unverified]`.
   - **Matched E2E Solves (`16` Prime-Order Curves, `12..18b`):** All **`64/64` (`100.0%`)** scalar-blind solves recover `[k_rec]G == Q` (verifying `862` explicit $Z \in T_2(E)$ and `887` explicit $Z \in T_3(E)$ shifts). Relative to `direct_fp_m2_ic`, relation yield per trial is unchanged (`0.980x` for $\mathbb{F}_{p^2}$, `1.010x` for $\mathbb{F}_{p^3}$), while weighted $\mathbb{F}_p$ field ops strictly inflate **`3.56x`** (`trace_fiber_f2_ic`) and **`10.86x`** (`trace_fiber_f3_ic`), leaving all three IC solvers far behind matched `W = 16` Pollard $\rho$ (`S_fp = 57.2` at `18b` vs `217.8` direct IC, `762.8` `F_{p^2}` IC, and `2,306.2` `F_{p^3}` IC `[pcc:unverified]`).

3. **Panel 3 — Core Lean 4 Formalization (`78` Theorems, `0 sorry` `[pcc:unverified]`):**
   - [BaseChangeTraceFiber.lean](file:///home/adamburan/work/wt-prime-basechange-tracefiber-descent-20261225/research/prime_field_basechange_tracefiber_descent_20261225/lean/BaseChangeTraceFiber.lean) builds with zero external dependencies under `leanprover/lean4:v4.34.1` in `0.75 s`, certifying **`78` theorems** with `0 sorry`, `0 axiom`, `0 native_decide`, and standard core axioms only `[pcc:unverified]`.

---

## 2. Pre-Registered Prediction Scorecard

| ID | Pre-Registered Prediction | Measured Outcome (`[pcc:unverified]`) | Verdict |
|---|---|---|---|
| **P1** | `24,000/24,000` trace identities (`0` failures) & `24/24` twist-order matches | `24,000/24,000` (`0` failures), `24/24` exact `|T_2| == #E^d(F_p)` matches | **Supported `[pcc:unverified]`** |
| **P2** | `219,840` conservation tuples (`0` counterexamples); `|Z| < 2.5` vs `E(F_p)` | `219,840` tuples (`879,360` checks, `294` TT, `879,066` FF, `0` counterexamples); `Z_tr2 = (+0.74, +0.07)`, `Z_tr3 = (+1.31, +0.64)` | **Supported `[pcc:unverified]`** |
| **P3** | `12/12` non-subfield `E_ext/F_{p^3}` `msolve` parity & constant $O(p^0)$ F4 | `12/12` (`100%`) parity vs exhaustive `V^3`; constant `d_F4 = 10..11`, cells `1,280..1,377` across `p in {11, 13, 17, 19}` | **Supported `[pcc:unverified]`** |
| **P4** | `9/9` base-change `msolve` parity, `d_F4` inflation, `> 50x` (`|B|=4`) / `> 150x` (`|B|=8`) cells | `9/9` direct, `9/9` `F_{p^2}`, `9/9` `F_{p^3}` oracle parity; `d_F4 +1` on every cell; Macaulay inflation `93.8x` (`|B|=4`), `153.8x` (`|B|=6`), `226.5x` (`|B|=8`) | **Supported `[pcc:unverified]`** |
| **P5** | `64/64` verified E2E solves, unchanged yield, `>= 3x` (`F_{p^2}`) / `>= 8x` (`F_{p^3}`) field-op inflation behind rho | `64/64` verified; yield ratio `0.980x` (`F_{p^2}`), `1.010x` (`F_{p^3}`); field-op inflation `3.56x` (`F_{p^2}`), `10.86x` (`F_{p^3}`); `18b` rho `S_fp = 57.2` vs `217.8 / 762.8 / 2306.2` | **Supported `[pcc:unverified]`** |
| **P6** | Lean 4 `v4.34.1` builds `< 5 s` with `>= 35` theorems, `0 sorry`, standard axioms only | `78` theorems, `0 sorry`, `0 axiom`, `0 native_decide`, standard core axioms only, `lake build` `0.75 s` | **Supported `[pcc:unverified]`** |

---

## 3. Panel 1: Exact Trace-Fiber Conservation & Projected Yield (`24` Curves, `12..18b`)

| Bits | Curves | Mean Distinct `Tr_2(F_ext)` | Mean Distinct `Tr_3(F_ext)` | Conservation TT Hits | Counterexamples | Yield `Tr_2` | Yield `Tr_3` | Yield `fp_interval` | Yield `fp_random` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 12b | 4 | 63.0 / 64 | 60.8 / 64 | 77 | **0** | 5,678 | 5,805 | 5,603 | 5,609 |
| 13b | 4 | 62.5 / 64 | 61.8 / 64 | 61 | **0** | 3,161 | 3,208 | 3,312 | 3,265 |
| 14b | 4 | 63.8 / 64 | 62.8 / 64 | 51 | **0** | 1,919 | 1,835 | 1,637 | 1,854 |
| 15b | 4 | 63.8 / 64 | 63.8 / 64 | 35 | **0** | 686 | 717 | 694 | 652 |
| 16b | 4 | 64.0 / 64 | 64.0 / 64 | 36 | **0** | 1,446 | 1,422 | 1,575 | 1,522 |
| 17b | 2 | 64.0 / 64 | 64.0 / 64 | 16 | **0** | 481 | 485 | 446 | 461 |
| 18b | 2 | 64.0 / 64 | 64.0 / 64 | 18 | **0** | 207 | 200 | 190 | 203 |
| **Total** | **24** | — | — | **294** | **0 / 879,360** | **13,578** | **13,672** | **13,457** | **13,566** |

*All table metrics `[pcc:unverified]`. Pooled Poisson Z-scores: `Tr_2 vs interval = +0.736`, `Tr_2 vs random = +0.073`, `Tr_3 vs interval = +1.305`, `Tr_3 vs random = +0.642` (`[pcc:unverified]`).*

---

## 4. Panel 2: Live `msolve 0.11.0` F4 Weil-Descent Comparison & Matched E2E Solves

### 4.1 Positive Control: Genuine Non-Subfield $E_{\text{ext}} / \mathbb{F}_{p^3}$ (`V = F_p`, `S_4(e1, e2, e3; x_Q) = 0` `[pcc:unverified]`)

| Prime $p$ | $\#E_{\text{ext}}(\mathbb{F}_{p^3})$ | $|V|$ (`x in F_p`) | Targets Solved | Exact Parity vs $V^3$ | `d_F4` Range | Peak Macaulay Matrix | Peak Cells | Ideal Degree |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 11 | 1,322 | 5 | 3 | **3 / 3** | 11 | `17 x 81` | 1,377 | 64 |
| 13 | 2,220 | 3 | 3 | **3 / 3** | 10..11 | `17 x 81` | 1,377 | 64 |
| 17 | 4,887 | 10 | 3 | **3 / 3** | 11 | `16 x 80 .. 17 x 81` | 1,280..1,377 | 64 |
| 19 | 6,795 | 10 | 3 | **3 / 3** | 11 | `17 x 77 .. 17 x 81` | 1,309..1,377 | 60..64 |

Because $j(E_{\text{ext}}) \notin \mathbb{F}_p$, the $\mathbb{F}_p$-abscissa base $V$ genuinely embeds into the full group $E_{\text{ext}}(\mathbb{F}_{p^3})$ with $|V| = \Theta(p) = \Theta(|E_{\text{ext}}|^{1/3})$, and Weil descent of $S_4(e_1, e_2, e_3; x_Q) = 0$ produces `3` fixed-degree (`deg = 4`) equations in `3` $\mathbb{F}_p$-variables with $O(p^0)$ Macaulay complexity (`1,280..1,377` cells across all 4 primes `[pcc:unverified]`). On a base-changed curve $E / \mathbb{F}_p$ over $\mathbb{F}_{p^3}$, by contrast, $\{P \in E(\mathbb{F}_{p^3}) : x(P) \in \mathbb{F}_p\} = E(\mathbb{F}_p)$ identically because $2 \nmid 3$, forcing any extension-field factor base onto a restricted line $x = c + t \alpha$ with vanishing polynomial $f_B(t)$ of degree $|B|$.

### 4.2 Base-Changed $E / \mathbb{F}_p$ in $\mathbb{F}_{p^2}$ & $\mathbb{F}_{p^3}$ vs Direct $E(\mathbb{F}_p)$ `S_3` (`msolve 0.11.0` `[pcc:unverified]`)

| Prime $p$ | $|B|$ | Exhaustive Pairs | Direct `S_3` `d_F4` | Direct Peak Cells | `F_{p^2}` Free-Fiber `d_F4` | `F_{p^2}` Peak Matrix (Cells) | `F_{p^2}` Cell Inflation | `F_{p^3}` Oracle `d_F4` (Cells) | Parity (Dir / `F_{p^2}` / `F_{p^3}`) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 103 | 4 | 2 | 7 | `17 x 15` (255) | **8** | `115 x 208` (**23,920**) | **93.8x** | 6 (65) | **3 / 3** |
| 103 | 6 | 4 | 9 | `21 x 27` (567) | **10** | `218 x 400` (**87,200**) | **153.8x** | 6 (484) | **3 / 3** |
| 103 | 8 | 4 | 11 | `25 x 39` (975) | **12** | `386 x 572` (**220,792**) | **226.5x** | 8 (961) | **3 / 3** |
| 307 | 4 | 2 | 7 | `17 x 15` (255) | **8** | `115 x 208` (**23,920**) | **93.8x** | 6 (65) | **3 / 3** |
| 307 | 6 | 2 | 9 | `21 x 27` (567) | **10** | `218 x 400` (**87,200**) | **153.8x** | 6 (484) | **3 / 3** |
| 307 | 8 | 2 | 11 | `25 x 39` (975) | **12** | `386 x 572` (**220,792**) | **226.5x** | 8 (961) | **3 / 3** |
| 1009 | 4 | 2 | 7 | `17 x 15` (255) | **8** | `115 x 208` (**23,920**) | **93.8x** | 6 (65) | **3 / 3** |
| 1009 | 6 | 2 | 9 | `21 x 27` (567) | **10** | `218 x 400` (**87,200**) | **153.8x** | 6 (484) | **3 / 3** |
| 1009 | 8 | 2 | 11 | `25 x 39` (975) | **12** | `386 x 572` (**220,792**) | **226.5x** | 8 (961) | **3 / 3** |

Notice the structural dilemma highlighted by the `F_{p^3}` oracle column: if an omniscient oracle supplies the exact trace-zero shift $Z_0 \in T_3(E)$, the overdetermined 3-equation Weil descent in `(t1, t2)` solves quickly (`65..961` cells) — *precisely* because a fixed $Z_0$ targets only a single point in $E(\mathbb{F}_{p^3})$ (hit probability $1/p^3$ instead of $1/p$); whereas freeing $Z \in T_3(E)$ to recover the $1/p$ trace-fiber density requires adding `(w0, w1, w2)` and the degree-`12` trace-fiber equation $S_4(e_1(w), e_2(w), e_3(w); x([3]Q)) = 0$, inflating the F4 system far beyond even the `226.5x` $\mathbb{F}_{p^2}$ blowup `[pcc:unverified]`.

### 4.3 Matched E2E Solves (`16` Prime-Order Curves, `12..18b`, `64/64` Verified `[pcc:unverified]`)

| Bits | Curves | $B$ | Pollard $\rho$ `fp_ops` ($S_{\text{fp}}$) | Direct `E(F_p)` IC `fp_ops` | `F_{p^2}` Trace-Fiber IC `fp_ops` (Ratio) | `F_{p^3}` Trace-Fiber IC `fp_ops` (Ratio) | Checked $Z \in T_2 / T_3$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 12b | 3 | 18 | 8,364 (145.3) | 6,906 | 24,659 (3.57x) | 73,801 (10.69x) | 78 / 74 |
| 13b | 3 | 21 | 10,316 (136.1) | 9,531 | 35,028 (3.68x) | 104,484 (10.97x) | 86 / 84 |
| 14b | 2 | 25 | 9,946 (104.4) | 13,392 | 44,170 (3.30x) | 151,164 (11.29x) | 66 / 127 |
| 15b | 2 | 36 | 12,540 (78.3) | 26,416 | 97,784 (3.70x) | 272,018 (10.30x) | 146 / 104 |
| 16b | 2 | 42 | 14,122 (61.5) | 39,136 | 136,905 (3.48x) | 422,462 (10.77x) | 123 / 127 |
| 17b | 2 | 52 | 21,472 (74.8) | 49,620 | 181,367 (3.66x) | 567,452 (11.44x) | 131 / 145 |
| 18b | 2 | 65 | **24,804 (57.2)** | 99,359 | 347,564 (**3.50x**) | 1,049,635 (**10.60x**) | 232 / 230 |

*All table metrics `[pcc:unverified]`. Mean across all `16` curves: `F_{p^2}` field-op inflation `3.56x` (yield ratio `0.980x`), `F_{p^3}` field-op inflation `10.86x` (yield ratio `1.010x`), `64/64` verified `[k_rec]G == Q` (`[pcc:unverified]`).*

---

## 5. Panel 3: Zero-Dependency Lean 4 Formalization (`78` Theorems, `0 sorry`)

File: [BaseChangeTraceFiber.lean](file:///home/adamburan/work/wt-prime-basechange-tracefiber-descent-20261225/research/prime_field_basechange_tracefiber_descent_20261225/lean/BaseChangeTraceFiber.lean) (`leanprover/lean4:v4.34.1`, zero external dependencies, `lake build` `0.75 s`, `#print axioms` checked to standard core axioms `[propext, Classical.choice, Quot.sound]` only `[pcc:unverified]`):

- **Abelian Group & Frobenius Endomorphism:** `AbGroup` laws, `nsmul`, `sumList`, `iterFn`, `frob_map_zero`, `frob_map_neg`, `frob_map_sub`, `iter_map_add`, `iter_of_fixed`.
- **Frobenius Trace Homomorphism & Fixed-Point Scaling:** `trace_add`, `trace_zero`, `trace_neg`, `trace_sub`, `trace_nsmul`, `trace_sumList`, `trace_of_fixed`, `trace2_eq`, `trace3_eq`, `trace2_of_fixed`, `trace3_of_fixed`, `trace_pi_invariant`, `pi_trace_fixed`.
- **Trace-Zero Kernel `T_r(E) = ker(Tr_r)`:** `zero_mem_traceKer`, `add_mem_traceKer`, `neg_mem_traceKer`, `sub_mem_traceKer`, `nsmul_mem_traceKer`, `sub_pi_mem_traceKer`, `pi_sub_mem_traceKer`, `fixed_mem_traceKer_iff`.
- **Two-Way Trace-Fiber Conservation & Zero Extra Solutions:** `inTraceFiber_iff_sub_mem_ker`, `inTraceFiber_iff_trace_eq`, `trace_fiber_conservation_list`, `trace_fiber_conservation_fixed_list`, `trace_fiber_conservation_m2`, `trace_fiber_conservation_m3`, `trace_fiber_shift_invariance`, `trace_fiber_zero_extra_solutions`.
- **Scalar Invertibility, Exact Order Factorizations & Barrier:** `coprime_mul_cancel_mod`, `coprime_two_of_odd`, `coprime_three_of_mod_one`, `coprime_three_of_mod_two`, `scalar_recovery_unique`, `f2_order_factorization`, `f3_order_factorization`, `fiber_density_cancellation`, `m2_sub_sqrt_strictly_sparse`, `m2_pair_table_sqrt_barrier`, `extension_field_op_strict_inflation`, `gaudry_f3_beats_rho_exponent`.

---

## 6. Reproducibility & Verification Commands

```bash
export PATH=$HOME/.rustup/toolchains/1.98.0-x86_64-unknown-linux-gnu/bin:$HOME/.elan/bin:$HOME/.local/bin:$PATH
cargo clippy --manifest-path research/prime_field_basechange_tracefiber_descent_20261225/native/Cargo.toml --all-targets -- -D warnings
cargo test --release --manifest-path research/prime_field_basechange_tracefiber_descent_20261225/native/Cargo.toml
(cd research/prime_field_basechange_tracefiber_descent_20261225/lean && lake build)
/home/adamburan/work/otto/bin/otto --lab research/prime_field_basechange_tracefiber_descent_20261225/otto_lab audit --reverify
python3 tools/prepush_research_gate.py --base 90d8b167a9
```
