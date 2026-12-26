All cited producer records are marked `[pcc:unverified]`.

## 1. Measured last-fall / solving degree and the PKM cost wall

- **`/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/docs/prime-field-ecdlp-lead-assessment-20261122/FINDING_B1_solving_degree.md`**
  - Source table: **5,818 settled systems**.
  - Prime-family measured LFD:
    - `m=2, k=1..14`: `3,4,4,4,4,5,5,5,5,6,6,6,6,7`; slope `0.25`.
    - `m=3, k=1..4`: `4,7,7,7`.
    - `m=4, k=1..4`: `5,9,13,13`; slope `2.8`.
    - `m=5, k=1..4`: `6,11,16,21`; slope `5.0`, exactly `mk+1`.
    - `m=6, k=1..4`: `7,13,19,25`; slope `6.0`, exactly `mk+1`.
    - `m=7, k=1..3`: `8,15,22`; slope `7.0`, exactly `mk+1`.
    - `m=8, k=1..3`: `9,17,25`; slope `8.0`, exactly `mk+1`.
  - Binary comparison: `m=3,k=2..7`: `6,7,7,7,7,7`; `m=4,k=2..5`: `8,12,13,9`.
  - Recorded negative: bounded prime-field degree appears only at `m=3`; every measured `m≥5` saturates `mk+1`.

- **`/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/docs/prime-field-ecdlp-lead-assessment-20261122/SEAL_costmodel.md`**
  - Cost-model validation: **63/63** cell prices within `[1/2,2]`; median `|log2(pred/meas)|=0.067`.
  - At operation price `0.1`, `log2(IC/rho)` under measured LAW:
    - 64 bits: `+4.0`.
    - 128 bits: `+6.9`.
    - 256 bits: `+10.0`.
  - Across **40–256 bits**, measured LAW, CEIL, LAW-dense and enumeration-only produce **0 sizes** where IC beats rho at all three prices.
  - Counterfactual constant `D=2`: 64 bits `−12.8`, 128 bits `−30.2`, 256 bits `−65.4`; wins at all **217** integer sizes.
  - LAW minimizing degrees across 40–256 bits: `D=57..65`; CEIL: `D=57..273`.

- **`/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/docs/prime-field-ecdlp-lead-assessment-20261218/docs/prime-field-ecdlp-lead-assessment-20261122/budget_table.txt`**
  - Balanced factor-base policy, maximum per-decomposition cost at 256 bits:
    - `m=3`: `2^61.2`, but IC exponent `0.500` and LA gate fails.
    - `m=4`: `2^72.0`, IC exponent `0.400`.
    - `m=5`: `2^78.3`, IC exponent `0.333`.
    - `m=6`: `2^81.8`, IC exponent `0.286`.
    - `m=7`: `2^83.5`, IC exponent `0.250`.
    - `m=8`: `2^84.1`, IC exponent `0.222`.
  - Existing in-house F4 comparison point: `5e8..5e9` operations, `log2 ≈ 28.9..32.2`.

## 2. PKM towers: direct F4, Macaulay and presentation measurements

- **`/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/pkm_aux_curve_odd_isogeny_20261123/README.md`**
  - Ran Kummer, Dickson and Vélu towers, odd/mixed isogeny degrees, F4, msolve, FLINT univariate elimination and exhaustive enumeration.
  - 60-second frontier:
    - `m=2`: completes `|V|=128` degree-2, `243` degree-3, `125` degree-5; next sizes time out.
    - `m=3`: completes `8–9`; times out at `16–27`.
    - `m=4`: completes `4`; times out at `8–9`.
    - `m=5,6,7`: **0 completed**, including smallest `|V|=8`.
    - `m=8,9`: not reached.
  - Degree-3 equal-size improvement: `1.4–2.5×` wall and `1.3–2.0×` matrix width.
  - Degree-5: `3.3–5.7×` wall and `1.1–2.5×` matrix width.
  - F4 growth: about `8–10×` per `|V|` doubling at `m=2`, `25–60×` at `m=3`.
  - Univariate elimination: `1–8×` faster than Python enumeration but same order.
  - Exact solution agreement: **36/36 systems**.

- **`/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/relation_leads_20261202/README.md`**
  - Raw/presentation `max_cols`:
    - `rr`: `1.57`, `1.32`, `0.64` at `m=2,3,4`.
    - `rrsub`: `1.83`, `2.42`, `1.37`.
    - `sym`: `1.66`, `2.17`, `1.34`.
  - Largest completed `N`, raw/rr/rrsub/sym:
    - `m=2`: `16/16/16/16`.
    - `m=3`: `12/12/12/12`.
    - `m=4`: `8/8/8/12`.
    - `m≥5`: **0 completed rows** for raw, rr and rrsub.
  - `rr` and `rrsub`: phase-1 FAIL; `sym`: PASS.
  - Three raw baseline arms: **197 shared completed rows, 0 mismatches**.
  - `rr`’s three contention timeouts: `60.1–60.4 s` concurrently, `29.8–30.3 s` alone; matrices `24,915` versus raw `13,249` columns.
  - `rrsub` memory diagnostic: raw `2.41 GiB`, rrsub `7.31 GiB`; all three recovered random rows completed, raw/rrsub `1.24`.
  - The required `--jobs 1` verdict remains unresolved in the checked record.

- **`/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/prime_field_presentation_wall_20261214/REPORT.md`**
  - Panel: **288 cells**, two primes, `m=2,3`, `|V|=4,8,16`, dense and QRS presentations.
  - Status: `272 ok`, `8 timeout`, `8 not_constructed`.
  - Exact oracle and msolve agreement: **272/272**; planted recovery **129/129**.
  - Replay: **135/135** identical degree, width and columns.
  - Dense degrees:
    - `m=2`: `6,10,18` at `|V|=4,8,16`.
    - `m=3`: `7,12,20`.
  - Kummer-QRS degrees:
    - `m=2`: `4,4,4`; random/flat/kernel at `|V|=16`: `5`.
    - `m=3`: `5,6,6`.
  - Kummer versus random first-basis columns:
    - `37 vs 42`, `126 vs 141`, `276 vs 369`; differences `13.5%`, `11.9%`, `33.7%`.
  - Lead falsifier at three consecutive sizes: **did not fire**.
  - At `m=3,|V|=16`: chain `7.5–58 s` versus dense `0.4–1.5 s`; lower degree did not lower measured time.
  - Recorded status: **OPEN LEAD**, not a speedup.

- **`/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/prime_field_qrs_tower_split_20261213/REPORT.md`**
  - Exact enumeration agreement: **200/200 solver calls**.
  - Best QRS arm: degree and columns no worse than PKM on **26 jointly completed cells**, plus **6** cells where only QRS completed; **0 violations** over 32 counted cells.
  - Examples:
    - `(3,4)`: PKM `12,287` cols, `D=6`, `35.8 s`; QRS split `1,290`, `D=5`, `0.08 s`.
    - `(4,3)`: PKM `16,493`, `D=6`, `6.7 s`; split `668`, `D=5`, `0.05 s`.
    - `(5,3),(6,3),(7,3)`: split `1,025/1,998/1,122` cols, `0.03–0.05 s`.
  - Per-level NNZ growth:
    - `m=2`: expE `6.0×`, split `5.2×`, PKM `5.1×`.
    - `m=3`: expE `36×`, split `35×`, PKM `28×`.
    - `m=4`: expE `330–430×`, split `233–250×`.
  - Bilinear section: slower on **6/6** cells.
  - Relations-only lower bound versus same-target rho: at least approximately `2×10^4` rho wall time; full end-to-end cost unknown.

- **`/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/prime_field_graeffe_membership_20261214/REPORT.md`**
  - **7,056 samples over 84 cells**; **0** Graeffe/root-finding disagreements on squarefree inputs.
  - Repeated-root discriminator: Graeffe accepts and QRS rejects **1,008/1,008** repeated-root cases.
  - Exact multiplication law: `t(m+1)^2 + m(m+1)/2` in all **84/84** cells.
  - Graeffe cheaper than quotient-ring in only **6/84** cells; median QRS/Graeffe ratio `0.706`.
  - Root finding costs `2.76–22×` Graeffe.
  - Symbolic degrees: Graeffe `2^k`; quotient ring `2^k-(m-1)`; both double per level.
  - Decision: **negative-for-this-protocol**.

## 3. Native F4, Buchberger, refutation cones and resultants

- **`/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/p256_cuberoot_refutation_cone_20261209/REPORT.md`**
  - Learn-once cone: **11,080+ queries**, including `660` direct P-256 queries; **0 false negatives**.
  - End-to-end paired solves: **36 pairs / 72 solves**; geomean wall gain `2.52×`, high-UNSAT geomean `3.96×`, peak `6.47×`.
  - Operation-growth ratios:
    - `q_cone(2)=2.00`
    - `q_cone(3)=5.01`
    - `q_cone(4)=9.06`
    - `q_cone(5)>10.86`
    - `q_cone(6)>14.7`
  - Degree-`(D−1)` early abort: **0/8,000 UNSAT**.
  - Native certifier unblocked all **10** prior `>45 min` timeouts in `51.3 ms–7.35 s`; maximum reported wall reduction `52,600×`.
  - Tower degrees:
    - `D(2,2..5)=4`, `D(2,6..8)=5`.
    - `D(3,2)=5`, `D(3,3..4)=6`.
    - `D(4,2)=6`, `D(4,3)=7`.
    - `D(5,2)=6` versus null `7`.
    - `D(6,2)=7`.
  - Balanced splitting degree drops: `(4,2):6→5`, `(3,3):6→5`, `(4,3):7→6`.
  - Kummer, Dickson and P-256 staircase parity: **12/12 cells**.

- **`/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/m31_p256_resultant_multiradix_20261213/REPORT.md`**
  - Resultant campaign: **125 receipts**, peak `1.39 GiB`.
  - M31 all three symmetry-quotiented arms completed **50/50 UNSAT + 10/10 SAT per cell** through `(6,3)`, zero false negatives.
  - Depth-4 cells where all four F4 arms timed out:
    - `(5,4)`: resultant `0.724 s`, `6.746×10^8` equivalent multiplications, `3/3 SAT`.
    - `(6,4)`: `17.42 s`, `1.223×10^10`, `2/2 SAT`.
  - Real P-256 `(5,3)`: resultant `1,801,243` versus cone `6,372,449` and cold F4 `7,325,576` operations; `3.60×` fewer than cone and `3.87–10.23×` faster wall.
  - Cold scaling: `q_res(5)=387.3`, `q_res(6)=1,146.8`.
  - Four-arm cold solves: **52/52 verified**; best cold wall gain `22.90×` versus cold F4.
  - Second certifier: **321/321 completed F4 cells certified**, including **84/84 P-256** and **32/32 cold solves**.
  - `(7,2)` BAL: `D=7`, `140,862` cols, `184.1–212.7 s`.
  - `(8,2)` BAL: `D=7`, `246,511–246,948` cols, `106.8–107.0 s`; RAW/null `D≥8`.
  - Depth growth: `(4,4):D=7`, `(3,5):D≥7`, `(5,2):D=6 → (5,3):D≥8`.
  - Multi-radix positive: `Radix_8` versus binary tower gives `10.63–10.76×` fewer cold operations despite `D=11–12` versus `D=5–6`.

- **`/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/prime_ecdlp_cuberoot_ic_20261209/REPORT.md`**
  - PKM F4 campaigns: **201 msolve runs** on two ordinary primes.
  - `t=3` measurements:
    - eliminated Kummer `(4,3)`: `D=12`, `2,746` cols, `0.29 s`.
    - eliminated Kummer `(5,3)`: `D=13`, `49,362` cols, `75.09 s`.
    - balanced tree `(4,3)`: `D=6`, `16,493` cols, `1.03 s`.
    - sym-split `(4,3)`: `D=5`, `31,588` cols, `15.73 s`.
    - `(6,3)` eliminated Kummer: `D≥14`, `455,810` cols, `>150 s`.
  - P-256 analytical floor: `m=8,t=33`, `270` variables, `binom(270,8)=630,853,856,117,595`; sparse-F4 estimate `>2^137.67`.
  - Positive IC-versus-IC result: **1,789/1,789** scalar-blind checks across Phases 4–6.
  - Cold 2-LP scaling: asymptotic multiplication slope `0.7534`, 95% CI `[0.7446,0.7621]`, `R²=0.9994`.
  - Largest measured solve: 42-bit `nist_a3_L42`, `27.659 s`, `140.43×10^9` multiplications; still above the square-root target.

## 4. Generic PDP/MITM and split-graph measurements

- **`/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/ecdlp-ideas/prime-ic-52-20261118/m4-backend-20261129/REPORT.md`**
  - Measured law `cand/rel = c p / b^a`:
    - `a=2`: `c≈3–5`, `b`-exponent `2.38`, `p`-exponent `0.93`.
    - `a=3`: `c≈13.1`, `b`-exponent `3.08`, `p`-exponent `1.00`.
    - `a=4`: `c≈42–47`, `b`-exponent `4.08`, `p`-exponent `1.02`.
    - `a=5`: `c=108–182` across 32–48-bit fields.
  - `3+1` versus `2+2` at `b=64`: `0.0082` versus `0.179 s/relation`, **21.8× faster**.
  - Asymptotic balanced time/memory:
    - `a=2`: `p^0.667 / p^0.667`.
    - `a=3`: `p^0.500 / p^0.750`.
    - `a=4`: `p^0.400 / p^0.800`.
    - `a=5`: `p^0.333 / p^0.833`.
  - Table thinning: entries×candidates/relation conserved within `±6%` over `8×` memory change.
  - End-to-end mixed-arity recovery: rank `49/49` at 32 bits and `65/65` at 40 bits; scalar multiplication verified.
  - Fixed memory `p^1/4`: best measured time exponent `0.857` versus requested `0.333`; all arities worse than equal-memory BSGS.
  - Equal-memory domination at `a=4`: BSGS `p^0.2` versus MITM-IC `p^0.5`.

- **`/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/prime_field_shifted_m2_qq_20261213/REPORT.md`**
  - Shifted-m2 QQ-Horner: **0 mismatches on 832 targets**.
  - Against prior PRS: `21.6×`, `22.2×`, `95.2×`, `257.5×` fewer operations.
  - Generic pair table remains cheaper at every `d=3..6`; at `d=5`, roughly `200` versus `12,300` operations/target.
  - End-to-end hybrid versus matched rho: `37.4×` and `101.5×` field operations.
  - Trial drift: `+38.7%`, `+29.4%`; original decision inconclusive.

- **`/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/prime_field_shifted_m2_trial_drift_20261215/REPORT.md`**
  - **17,280 solves**, every recovered logarithm verified.
  - Prior trial semantics: `1.95`, `4.11`, `14.67` fewer trials, `26–34%` fewer.
  - Attribution identifies walk schedule and stop rule; algebraic arm remains more expensive than generic pair table.

- **`/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/prime_field_m4_scaling_20261214/REPORT.md`**
  - **12 cells**, `d=3..6`, exhaustive `16×C(2d,4)` signed tuples; all solvers matched ground truth.
  - Pruned pair-shift: approximately `22.3–26.3` operations per signed tuple.
  - Log-log slope versus `d`: pruned `4.84`, generic table `2.13`, cubic quotient `7.95`.
  - Pruned/generic ratio grows from `9.6×` at `d=3` to `63.1–66.9×` at `d=6`.
  - Measured algebraic cost/relation approximately `23×r`; no growing advantage over enumeration.

## 5. SAT, CDCL(T), MinRank and low-bidegree Macaulay

- **`/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/sat-pdp-leads-20261118/l2_sbva/RESULT.md`**
  - `m=4`, `l=4` UNSAT: **48 pairs**; SBVA/CaDiCaL conflict ratio `1.061`, 95% CI `[0.979,1.143]`; wall `1.061`.
  - A/A interval `[0.793,1.108]`; result: **KILL**.
  - Full run: **288 rows**, zero censored; 23 incomplete printed models all independently rechecked SAT.

- **`/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/sat-pdp-leads-20261118/l2b_rref/RESULT.md`**
  - `l=4` UNSAT: RREF conflicts `1.061 [0.918,1.225]`, wall `1.134`; **KILL**.
  - Exploratory SAT subset: conflicts `0.358 [0.204,0.556]`, wall `0.382`.
  - **288 rows**, zero invalid/censored.

- **`/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/sat-pdp-leads-20261118/l2c_sat_confirm/RESULT.md`**
  - Fresh planted panel: **96 pairs** at `l=4`.
  - RREF conflicts `0.631 [0.494,0.809]`; wall `0.742 [0.576,0.957]`; **CONFIRMED solver effect**.
  - Baseline costs: `416,996` conflicts/UNSAT and `239,134`/SAT.
  - Net expected-conflict break-even decomposable fraction: approximately `0.22`; actual low-yield cells below it.
  - **384 rows**, zero invalid/censored.

- **`/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/sat-pdp-leads-20261118/l4_minrank/RESULT.md`**
  - Relaxed MinRank acceptance: `0.114–0.396`; true `u` acceptance `0.131–0.405`, statistically indistinguishable from random.
  - Relaxed solution set approximately `2^(n−2)` versus only about `2^d` true values: **killed**.

- **`/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/sat-pdp-leads-20261118/r4d_macaulay/RESULT.md`**
  - Real bilinear cells certify `L=1` at every bidegree through `(2,2)`, versus required `L_max=21–34`.
  - Random null: `L=0`.
  - Amended planted control at `(2,2)`: `L=36=L_max`.
  - Largest real matrix: `29,414` columns; real rank `11,644`, null `11,645`.
  - Frozen-rule status: **INCONCLUSIVE**; amended-control status: **KILL**.

- **`/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/crates/prime-field-m3-cdclt/README.md`**
  - Prime-field `m=3`, `s=5..12` compact CDCL(`F_p`) scaling screen completed with exact replay.
  - Online exponent `e≈1.33`, required `<0.5`: **not met**.
  - Setup exponent `a≈0.79`, required `<1.5`: met.
  - UNSAT decision counts near `2^(2s)`.
  - Selector representation reduction at `s=27`: `805,306,365` one-hot variables to `3s+3=84` compact variables.

- **`/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/sat-pdp-leads-20261118/README.md`**
  - Surveyed SAT/SMT/XOR baseline: no generic-target solver below leaf/pair scan for `m=3..5`.
  - Prior CDCL costs: `1.4–3×` scan conflicts and `120–270×` native-leaf wall.
  - L1 inverted CDCL(T): desk-killed; no run.
  - Dedicated F5 PDP result located in these records: **0**; measured algebraic engines are F4, msolve, Macaulay and Buchberger certification.

## 6. Xedni lifts: measured positives and strongest negatives

- **`/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/xedni_lift_success_20261112/RESULTS.md`**
  - **504,304 scheduled / 500,242 valid trials**, 12 prime stages.
  - **572 certified successes**: `476` line events (`83%`), `3` torsion, `96` non-line.
  - Non-line successes at `p≥127`: **13**; above `p=4093`: **0**.
  - At `p=65521`: **0/150,057**, 95% upper rate `2.46×10^-5`.
  - Pooled slopes: all `−1.174`, generic `−1.412`, j0 `−1.105`.
  - Target DL recovery: **423/572**.
  - No bounded-away-from-`1/p` family among **16 units**.

- **`/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/xedni_plane_group_20261117/RESULTS.md`**
  - **1,600 trials**, `1,205` eligible.
  - Certified relations: `67`; target recoveries: `23`.
  - Relation rates by `r=6,7,8,9`: `2.80%`, `5.16%`, `6.16%`, `8.54%`.
  - Field trend: `32/197` at `p=31` to `3/363` at `p=251`.
  - **44/67** relations had zero target coefficient.
  - Subsequent diagnosis in the Phase-1 record: **58/58** earlier `r=7..9` hits were pre-lift collinearities; genuine cubic-dependent relations **0/961** at `p=67,127,251`.

- **`/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/xedni_scaling_20261118/README.md`**
  - Non-collinear solves through `p=1021`:
    - `p=67`: `S/S_rho=268.4`.
    - `p=127`: `8,480.0`.
    - `p=251`: `3,077.4`.
    - `p=509`: `1,102.7`.
    - `p=1021`: `20,077.2`.
  - `p=2039`: **0/1,200 trials**.
  - `p=4093`: **0/1,500 trials**.
  - Positive engineering result: first verified non-collinear ladder to 10 bits, but no improvement over rho.

- **`/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/relation_leads_20261202/README.md`**
  - Fixed-factor-base harvest: **12,000 draws**, **9,728 distinct curves**.
  - Relations at `b=10,12,14`: `36,11,5`, all collinear, from only `4,4,2` distinct curves.
  - Distinct factor-base relations: **2** at `b≤14`; **0** at `b=16,18,20`.
  - Non-collinear relations: **0**; pooled 95% upper bound `3.1×10^-4` per distinct curve.
  - Mod-p line/tangent reference ranks: `7–114`.

- **`/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/experiments/xedni-phase2-20261119/REPORT.md`**
  - Cayley–Bacharach: **960/960** certified pencils reduce to `0=0`; strict non-collinear hits **0/640** for `p≥1021`.
  - Shared CoordinateFb:
    - `p=251`: `67,956` operations versus rho `396`.
    - `p=509`: `101,297` versus `487`.
  - Nodal genus-2 route: **0/73** certified principal divisors over `p=251..2039`; sextic coefficients `179–288` bits.
  - Public height selector, populated cells:
    - coefficient-height ROC-AUC `0.430–0.601`.
    - Gram-ratio ROC-AUC `0.388–0.562`.
  - At 24–28 bits, minimum coefficient-height ratios:
    - `r=7`: `2.04–2.14 log2 p`.
    - `r=8`: `3.19–3.50 log2 p`.
    - `r=9`: `6.85–7.46 log2 p`.
  - These exceed the `0.5 log2 p` threshold by `4.1–14.9×`; L4 public-selector mechanism falsified.

- **`/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/xedni_phase2a_cb_t_cancellation_20261202/README.md`**
  - Forced all-ones Cayley–Bacharach relation cancels the target exactly: **0 discrete-log information**.
  - Required independent relation: **0 produced by this note**.

- **`/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/xedni_target_relation_20261118/RESULTS.md`**
  - Fresh paired selector: `24→26` recoveries among `1,219` eligible rows.
  - Candidate-only `2`, baseline-only `0`.
  - Certified-relation supply unchanged: **61=61**.
  - Stage-level selector improvement only; no yield or asymptotic change.

- **`/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/xedni_target_origin_frequency_20261202/RESULTS.md`**
  - Recoveries: `42→37` among `1,176` eligible rows; net `−5`.
  - Origin-only `2`, baseline-only `7`.
  - Certified relations `72→65`; invertible channels `42/72` versus `37/65`.
  - Frozen decision rule: **not met**.

- **`/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/xedni_rank_controlled_relations_20261210/README.md`**
  - Box-point counts at ranks `0,1,2,3`: `3,6,8,11`.
  - Exact relations: `0,4,0,0`.
  - Rank-1 relation was planted from dependent multiples; higher-rank rows used displayed independent generators.
  - No causal rank or natural-yield conclusion.

## 7. Unresolved measured bottlenecks

- **`/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/docs/prime-field-ecdlp-lead-assessment-20261122/README.md`**
  - High-arity LFD measurements stop at `k≤4`; `m=5,k=5,6` remain **0 measured cells**.
  - Alternative split/System-(4) presentations remain unmeasured in this assessment.

- **`/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/prime_field_ic_workstream_synthesis_20261215/REPORT.md`**
  - Fall-degree staircase at `t≈45` and `D(8,3)`: **0 completed cells**; estimated memory `130–380 GB`.
  - QRS larger-`t` growth for `m≥5`: unresolved.
  - Synthesis records no measured sub-rho result.

- **`/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/pkm_tower_registered_m5m6_20261121/PREPARATION.md`**
  - Registered `m=5,6` phase-1 panel: **0 protocol cells run**.
  - Earlier `m=5,t=2` did not invoke F4 because four abscissae cannot supply five distinct points.

- **`/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/a3_pkm_m5_inputs_20261129/ATTEMPT3_RESULTS.md`**
  - Accepted frozen panel: **36 systems**, `m=5,t=3..5`, Kummer/isogeny, 18 planted + 18 random.
  - Solver invocations: **0**; degree/matrix/A3 outcomes: **0**.

- **`/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/ecdlp-ideas/prime-ic-52-20261118/ab-farey-20261123/PKM_LADDER_BLOCKER.md`**
  - Required `m=4,t=4,σ=6` mirrored-prime ladder at 48/64/80 bits: **0 runnable backend cells**.
  - Existing PKM producers cap at `m≤3`; explicit `m=4` occurrences found: **0**.
  - No substitute run performed.

- **`/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/research/xedni_rank_decay_20261118/README.md`**
  - Natural 16–32-bit rank-decay panel: **0 natural rows**.
  - Calibration/sentinel/discovery/replication all unrun.
  - Frozen useful-event requirement: at least **30** high-bit events; observed: **0**.

- **`/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/problems/rr-presentation-narrows-but-does-not-reach.md`**
  - Required `rr`/`rrsub` `--jobs 1` rerun remains open in the checked record.
  - Reach gain at `m≥4`: **0** for rr/rrsub.
  - Rows completed at `m≥5`: **0**.

- **`/Users/adamburan/cryptanalysis-worktrees/index-calculus-bottleneck-leads-20261218/problems/lifts-only-decode-existing-short-relations.md`**
  - Required forced-rank-`≥3` fixed-factor-base harvest with non-line/non-conic classification: **0 completed panel**.
  - Existing non-collinear relations: **0**.
