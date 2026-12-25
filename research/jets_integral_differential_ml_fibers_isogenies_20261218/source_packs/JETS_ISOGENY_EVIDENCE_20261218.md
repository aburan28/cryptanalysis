## Scope and evidence status

I inventoried the requested worktree at commit `45d7b069f`. Midway through the audit, `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218` was removed by another process. I continued read-only against the same commit’s Git objects in `/Users/adamburan/cryptanalysis`; paths below are the corresponding absolute paths in the requested worktree. No files were edited.

Unless explicitly noted otherwise, the underlying reports label their results `[pcc:unverified]`. The entries below distinguish executed measurements and controls from proposals, censored searches, and missing comparisons.

## 1. Jets: measured results and limits

### ATJCS tensor jets

- **Implementation/tests:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/suite/src/cryptanalysis/atjcs_tensor_jet_ic.rs`  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/suite/tests/atjcs_tensor_jet_pure_ic.rs`
- The integration suite checks:
  - rejection of `j=0`, `j=1728`, and Tate-isogenous special models;
  - admission of 48/50/52-bit frontier certificates;
  - 64 division-polynomial jets against scalar multiplication;
  - Golomb-8 Sidon uniqueness and 64 antipodal-free cross-polytope vectors;
  - 0/1/2/3-LP catalecticant extraction;
  - seven cold solves spanning 12–34 bits, plus one direct coordinate-input recovery.
- **Not present:** a matched rho comparison, a random-presentation control, an independent research report, or a measured jet-specific cost advantage. The 48/50/52-bit rows are admissibility certificates, not DLP solves.

### First-order Jacobian jets

- **Report:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/experiments/xedni-jacobian-jet-20261118/RESULT.md`
- **Actual measurements:** 512 public queries and 6,656 vector tests produced 14 public relation hits. Jets selected exact rational residual depth two on 11/14 hits; an independent full-grid audit checked 33,614 models with zero residue or lookup mismatches.
- Jet propagation used 28 `[q]` evaluations versus 70 ordinary modular probes, but cost **0.0164 s versus 0.0015 s**. This is explicitly a **negative component-cost result**, not a speedup or Tier 0/1 measurement.
- **Controls:** every ordinary modular and Sage `Qp` value matched the jet prediction; the Lean product-rule proof is only partial—the Jacobian branch formulas and elliptic deformation bridge remain unformalized.

### Wronskian/jet sparse-circuit decoding

- **Assessment:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/research/prime_field_pdp_relations_20261210/REPORT.md`
- **Parent experiment:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/research/prime_field_relation_execution_20261210/lanes/lane5/REPORT.md`
- **Follow-up controls:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/research/prime_field_relation_next_20261211/pqnd/REPORT.md`
- The Wronskian identity is genuinely different from another Semaev presentation, but tested jet sequences have random-like linear complexity. The missing object is a minimum-weight decoder, not another determinant identity.
- **Parent PQND measurements:** 576 target comparisons. Largest-base PQND/exhaustive field-cost ratios were:
  - `k=2`: jet `0.263564`, random `0.260617`;
  - `k=3`: jet `0.239820`, random `0.250890`;
  - `k=4`: jet `0.283586`, random `0.285691`.
- All 576 outputs matched exhaustive results, all 288 jet group witnesses replayed, and all 144 four-target relation sets had rank four. Three individual negative rows remained.
- **Crucial negative control:** the random base gained as much as the jet base. Jet/random normalized-cost ratios were near one, so the finite PQND improvement is generic linear algebra, **not jet-specific structure**.
- Follow-up Gray-fresh, pivot-reuse, and projective-Stern arms all lost to original PQND; 16 Stern targets required exhaustive fallback. Pivot reuse helped only the `k=4` Gray schedule and still lost to original PQND.

### Selected generalized-Jacobian Miller jets

- **Report:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/research/prime_field_relation_execution_20261210/lanes/lane6/REPORT.md`
- **Outcome:** negative for a useful selected-section advantage.
- Small exact controls showed real curve-specific selection effects but also dependencies: the order-seven selected rows had target rank three and support rank two from four split rows.
- On S59 holdouts, no cohort met the split-frequency criterion and rank per split stayed one. Selected evaluation cost thousands of field operations plus Miller/jet work versus `2` multiplications and `1` squaring for uniform selection; selected/uniform total field-multiplication ratios were about **19.6–34.5**.
- **Untested:** other sections and asymptotic laws. Root-internal operation totals remained unknown, not zero.

### Tensor/Hermite jets in hashed ECDL

- **Reports:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/docs/hashed-ecdl.md`  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/docs/hashed-ecdl-tensor-validation.md`
- Tapered Hermite reconstruction and integral Cauchy deformation have exact small-case controls, including forced recursion versus direct summation and corrupted-certificate rejection.
- The practical admission threshold selects the finite-size fallback; no practical graph exercises the claimed recursive asymptotic path. The reports explicitly make **no performance, deployed-curve, general correctness, or complexity claim**.

### Jets in closed Richelot fibres

- **Reports:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/experiments/chained-transfer-reference/CLOSED_FIBRES.md`  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/experiments/chained-transfer-reference/CLOSED_FIBRES_STATUS.md`
- Repeated-support Mumford jets are preserved by a finite-algebra isomorphism. Completed checks cover all 12,317 classes in each map direction, 49 actual kernel classes, 2,401 additions, Frobenius actions, and explicit chart boundaries.
- This is correctness evidence for representation and multiplicities. **No field-operation or timing advantage was measured**, and the global geometric/Picard formalization remains partial.

## 2. Integral, cube, zero-sum, and differential structure

### Symmetric integral distinguishers

- **Evidence index:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/docs/symmetric-round2-3-claims.md`
- **Source-frame audit:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/docs/symmetric-source-check.md`
- Implemented controls report:
  - Speck32/64 six-round, ChaCha two-round, and SHA-256 eight-step integral distinguishers;
  - SIMON32 conventional 13 rounds and three-subset 14 rounds in the **analysis frame**, with balanced bits `{1,8,15}`.
- The source audit explains the off-by-one issue: publication headlines add one “free” round, giving 14/15. It also notes that the crate’s three-subset-without-unknown-subset result is consistent with TM16’s variant but is not itself a published Hao et al. SIMON32 measurement.
- **Unimplemented distinction:** cube/interpolation remains a documented gap in  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/docs/DEFERRED.md`. There is no generic cube-attack measurement to cite.

### Differential recovery is not automatically full key recovery

- **AES holdout report:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/docs/CRAX_AES_HOLDOUT.md`
- The two-round differential model recovers **four last-round key bytes**, not a full AES-128 key. Holdout differential constraints are checked separately; imported corpora without a reference key remain `candidate`.
- The one-round linear model is the separate case that can recover and verify a complete key.
- **Differential trail evidence:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/docs/symmetric-round2-3-claims.md` records AES-128 four-round best trail weight 150 with 25 active S-boxes and controls at weights 6/30/54. These are trail measurements, not a four-round key-recovery demonstration.

### Unified hash differential/linear engine

- **Report:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/docs/hash-diff-linear.md`
- Controls include MD4 KATs, 1,000 full compressions, all reduced step counts, GC containment on actual pairs, the MD5 Wang pair, and exhaustive addition-correlation checks.
- A four-step MD5 linear relation had predicted correlation about `0.4166`, matched by 16,384 samples within three standard errors.
- **Boundary:** no full-round collision, key recovery, or security result. GC propagation is sound but incomplete; linear weights are piling-up estimates over candidate-limited masks; empirical top candidates are selected on noise and require fresh confirmation.

### Integral chord filter for CRT Xedni

- **Report:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/experiments/xedni-integral-chord-filter-20261115/RESULT.md`
- Exact retrospective reduction: **472 reduced rows → 12 integral slopes → 10 accepted → 2 monic equalities → 2 rational relations**.
- At `p=101,191,251,347`, zero integral slopes imply zero rational relations under the frozen centered lifts.
- **Controls:** 30,008 raw rows replayed, all reduced relations recomputed, and the central monic-root/chord-tangent implication checked in Lean.
- **Untested:** changing lifts by multiples of `p`, allowing rational `a1,a2`, and fresh-field prediction. This was derived after the parent panel, not preregistered.

### Zero-sum factor-base representations

- **Farey/a-b report:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/ecdlp-ideas/prime-ic-52-20261118/ab-farey-20261123/report.md`
- Exact identities show the total representation count is shape-blind at fixed factor-base size. Interval, Farey, and random bases at `2^20` and `2^24` had equal means to six decimals; `P(r≥1)` differed by at most 0.3%, with sign reversals between rungs.
- The compact rational description is real, but the advantage is cancelled by twice as many unknowns. Replacing a materialized interval table with rational-reconstruction membership cost a median **135 EEA divisions per probe**, approximately `1.6×10^4` times a comparison.
- The earlier target-height “law” was retracted: off-base, 88 buckets gave maximum `|z|=3.31`, consistent with noise. No key recovery or sub-rho claim was made.

### N41/N131 zero-sum searches

- **Successful public relation:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/experiments/ecc2k130-ic-goal-20260929/n41_n131_zero_sum_triple_20261009/RESULT.md`
  - An independently replayed 12-point row on an unpinned N41 public point used 3.030657 s reusable setup and 1.389082 s target-dependent search.
  - The constructed control and public query both replayed. A producer failure from an omitted mask-validity check is preserved.
  - N131 descriptor counts are support bounds, **not measured yields**; no N131 states were enumerated.
- **Target-conditioned formula:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/experiments/ecc2k130-ic-goal-20260929/n41_n131_zero_sum_joint_20261009/RESULT.md`
  - With four block outputs fixed, the S5 formula recovered the correct target fibre in 0.552 s; with only source masks fixed, it reached the 65.128 s cap.
- **Forward roots:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/experiments/ecc2k130-ic-goal-20260929/n41_n131_zero_sum_forward_20261009/RESULT.md`
  - Eight privileged branch bits made the solve take 1.100 s; without them, the same public formula was censored at 65.201 s. Thus the fast result measures post-branch-selection propagation, not ordinary public-target solving.
- **Cube partitions:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/experiments/ecc2k130-ic-goal-20260929/n41_public_code_cube_20261017/RESULT.md`
  - All 40 first-code cubes ended `BOUNDED_UNKNOWN`, totaling 482.878 s.
  - A retrospective witness satisfies cube 6, proving that at least one censored cube was satisfiable. No other cube can be called UNSAT.
- **Boolean norm:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/experiments/ecc2k130-ic-goal-20260929/n41_boolean_cube_norm_20261017/RESULT.md`
  - Every tested ANF was fully dense with 512 coefficients.
  - Norm construction required 172,911–172,914 field multiplications versus 38,896 by direct evaluation, an exact operation-count rejection of the expanded-ANF route.
- **Two N131 leaf cubes:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/experiments/ecc2k130-ic-goal-20260929/n131_d13_two_leaf_cubes_20261009/RESULT.md`
  - Both attempts were censored at about 290 s each, totaling 580.174 s; no model or relation was obtained.

### SHA-3 zero sums are permutation distinguishers, not hash attacks

- **Literature inventory:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/research/cross_scheme_cryptanalysis_leads_20261217/sha3/MYTHOS_REPORT.md`
- Full 24-round zero-sum distinguishers are listed with costs around `2^1575`, explicitly structurally irrelevant to SHA-3 sponge security.
- The same report separates reduced-round collisions, MAC cube attacks, and full standardized security. It is a source review, not a new experiment, and stresses that trail weight is not collision cost and a full-permutation distinguisher is not a hash attack.

## 3. ML scores and distinguishers versus key/rank recovery

### Shared ML contract is documentation only

- `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/docs/crypto-ml-v1.md`
- Requires grouped splits by independent key, permutation instance, curve isogeny class, or equivalent unit; matched acquisition pipelines; held-out intervals; classical baselines; multiple-testing correction; and label-shuffle controls.
- Explicitly: **classification accuracy alone is not key recovery or a full-round break**.
- Generators, training baselines, label-shuffle pipeline, and immutable receipts remained unimplemented at this snapshot.

### Generic learners on `x([k]P)`

- **Main harness:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/experiments/ec-leakage-harness-20261114/README.md`
- **Feature calibration:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/experiments/ec-leakage-harness-20261114/leads/2-feature-calibration/README.md`
- Blind linear and gradient-boosting learners failed to find Pohlig–Hellman or Smart leakage that structured attacks recovered exactly.
- On smooth curves, even with `10^6` samples, both learners returned majority-class accuracy `0.600/0.601/0.666` on `c mod 2`, while Pohlig–Hellman scored `1.000`.
- The original tiny-curve +0.05 apparent advantage was diagnosed as memorization from overlapping `x` values:
  - `x`-consistent nulls reproduced most of it;
  - disjoint-`x` splits were at chance.
- **Positive and negative controls:**
  - The planted default-feature leak `y=[x mod 7<3]` scored about `1.000`.
  - Shuffled labels stayed at chance.
  - Adding `x([n/q]Q)` exposed the subgroup: HGB accuracy `1.000` on 20/20 smooth curves; linear accuracy `0.9709`; prime/anomalous controls stayed at chance.
- This last success is deliberately **not discovery**: the feature already performs the Pohlig–Hellman computation. Other multiples, isogeny images, and higher-degree features were explicitly untested.

### Weak-class coordinate instruments: strong AUC, wrong cause

- **Report:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/research/prime_field_weak_class_instruments_20261214/REPORT.md`
- **Panel:** 3,600 curves, 24 primes, six classes, 200 curves/class, at 16–18 bits.
- Anomalous-class separation reached two-sided AUC **0.80–0.91** at `T=4096`, replicating at all three sizes and 8/8 primes.
- A/A cells were clean, a planted control passed, and an independent full point count reproduced every trace.
- **Negative/confounding controls:**
  - readings correlated with `log2 r` at Spearman `−0.86` to `−0.97`;
  - after subgroup-order matching, AUC fell to **0.51–0.60**;
  - low versus high subgroup order within one trace class yielded AUC `0.94–0.99`, larger than the supposed trace-class effect.
- Sampling `T=4096` cost 25,807 group operations per curve, while matched rho recovered all 18 targets in 788–2,059 operations: instrumentation cost **13–33 times** the solve it might screen for.
- There was no coordinate-input scalar evaluator and therefore no PCC claim. This is not key recovery, rank recovery, an ECDLP speedup, or a useful trace-class distinguisher.

### Xedni selector scores are not successful-lift prediction

- **Report:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/experiments/xedni-phase2-20261119/REPORT.md`
- `MultiShiftKummerTorsion` reduced coefficient heights and produced 44/390 strict solves versus 0/390 for `NaiveBox`.
- Yet within that arm, `ROC-AUC(coef_bits)` was `0.601,0.563,0.430,0.496`, and `ROC-AUC(rho_G)` was `0.442,0.562,0.390,0.388` across `p=251..2039`: approximately null for predicting modular relation success.
- At 24–28 bits, minimum coefficient height grew to `2.04–7.46 log2 p`, exceeding the intended `0.5 log2 p` ceiling by `4.1–14.9×`.
- **Interpretation:** selecting smaller public heights can help some toy cases while the score itself does not predict whether the modular sum vanishes, and it does not produce scalable recovery.

### Library attribution is not cryptanalytic recovery

- **Report:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/tools/pqbias/results/report.md`
- **Method/limits:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/tools/pqbias/README.md`
- Public ML-KEM keys formed one indistinguishable group across 14–17 implementations; random-forest accuracy was at chance, e.g.:
  - ML-KEM-512 `0.076±0.005`, chance `0.071`;
  - ML-KEM-768 `0.062±0.006`, chance `0.059`;
  - ML-KEM-1024 `0.061±0.008`, chance `0.059`.
- Private encodings and signature format do separate implementation groups, and malformed-input behavior separates more groups. These are library/source fingerprints, not ML-KEM or ML-DSA key recovery.
- A planted one-bit public-seed bias was detected at batch 50, showing the pipeline had power. Bouncy Castle coverage and raw private datasets were absent; report numbers are producer-local.

## 4. Fibers and representation-dependent cost

### Torus fibers: coordinate information is not branch information

- **Main report:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/experiments/prime-field-auxiliary-ic/m31-four-coverage/README.md`
- **Implementation contract:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/crates/prime-field-auxiliary-ic/README.md`
- On Torus7, iterated `g(x)=x²−2` destroys class information:
  - after three steps, every one of 16 images receives both base and twist inputs;
  - after seven, all 128 inputs share one image.
  A classifier using only `g³(x)` therefore cannot distinguish the classes, but this does not constrain methods retaining branch history.
- Every branch key occurs with both labels over 32 fibers; a key-only classifier makes at least 1,761 errors on 4,096 records.
- **Measured representation costs:**
  - directory lookup: 136.70 ns;
  - branch extraction plus classification: 935.06 ns;
  - precomputed-key mask: 59.40 ns.
  The warm timings exclude key generation, transport, and validation.
- Separate and joint base/twist lifts produced identical tables; joint preparation had median paired speedup `1.410`. Usefulness of the twist points for the original curve remains open.
- Other measured panels cover root generation and filtering, but explicitly do **not** establish natural relation yield, cold mask discovery, or end-to-end IC improvement.
- The auxiliary crate’s field-fiber section likewise says new multiplicative/torus encodings have correctness checks but their effect on relation yield, cold setup, and end-to-end time remains unmeasured.

### All-fiber N131 searches remain censored

- **All raw fibers:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/experiments/ecc2k130-ic-goal-20260929/n131_w18_all_fibers_inverse_20261011/RESULT.md`
  - All four raw preimages and 32 terminal states were encoded.
  - Public query ended `BOUNDED_UNKNOWN` at 600.052 s, with 230,293,504 B peak RSS.
  - The support ceiling of 4,532 labeled tuples is a conditional combinatorial mean, not observed yield.
- **CPU extension:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/experiments/ecc2k130-ic-goal-20260929/n131_w18_all_fibers_cpu300_20261011/RESULT.md`
  - Reached 303.247 solver CPU seconds over 3,829.828 s wall and still ended `BOUNDED_UNKNOWN`.
- **Trace parity control:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/experiments/ecc2k130-ic-goal-20260929/n131_w18_fourfiber_trace_parity_20261017/RESULT.md`
  - The exact 40-literal parity row was checked on 8,320 public and 8,320 constructed entries.
  - The tempting stronger zero-trace predicate was false for the valid assignment.
  - The public query again ended `BOUNDED_UNKNOWN`; baseline versus gated timing differences cannot rank search cost.
- **Expanded raw-fiber source:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/experiments/ecc2k130-ic-goal-20260929/n131_d13_phi_raw_fiber_20261115/RESULT.md`
  - `P+tau(P)` doubled raw choices to 16,536 per position while retaining 4,134 subgroup-log unknowns and covering all four cofactor classes.
  - Ten-leaf support increased by roughly `2^10`, but ordinary yield, SAT cost, rank, descent, and online time were not measured.

## 5. Isogenies: equivalent DLP, different representation and relation cost

### Same-base transport preserves the entire relation distribution

- **Gate:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/research/cm_joint_s4_20261123/TRANSPORTED_RELATION_GATE.md`
- For injective additive `φ`, every signed sum transports with the **same indices, multiplicities, coefficient pair, informativeness, and rank**. Uniform queries remain uniform.
- Therefore same-base transport cannot change mean relation yield. Only the coordinate presentation, a newly selected codomain base, or solver cost can differ—and those need matched source controls and map charges.
- The associated Lean declarations prove additive transport only; the elliptic prime-to-order application and cost distinction remain written arguments.

### A proper source-native advantage is prerequisite to transport

- **Lane closure:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/research/prime_field_relation_execution_20261210/lanes/lane7/REPORT.md`
- No candidate combined a measured source-native relation-production advantage with an exact certified isogeny partner injective on the source subgroup.
- Recent PKM winners used prime full groups, where a proper rational isogeny cannot be injective on that whole group. Composite-order alternatives had stage-only gains or lost to source-generic references.
- The four-arm transport panel was correctly **not run**. Wrong-map, noninjective, map-cost, and independent-rank comparisons remain untested.
- Prior R7.3 checks had relation-yield factor `0.9998` and best-strategy ratio `0.9999`: conservation, not a new advantage.

### Rational 2-isogeny: identical solver work plus map overhead

- **Report:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/experiments/examine-2isogeny-20261118/REPORT.md`
- Both groups had order `982=2·491`; the hard prime factor did not become smoother.
- All `491²=241,081` subgroup pair laws and all 491 subgroup inverses were checked; all 64 direct and transferred DLPs recovered.
- Group additions/doubles were identical. Transferred BSGS added exactly **2 inversions, 6 multiplications, 2 squares, and 6 additions/subtractions per DLP** from mapping `G` and `Q`.
- Full-group inversion fails because the map is two-to-one; the inverse exists only on the odd subgroup via the dual.
- A mutated recovered-log row was rejected. No cold wall-clock or scaling claim was made.

### Horizontal isogeny-pullback: hit-rate and total-cost signals diverge

- **Summary:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/benchmarks/20261212-isogeny-pullback-lead-phase1/SUMMARY.md`
- **Independent recomputation:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/benchmarks/20261212-isogeny-pullback-lead-phase1/validation/validator_report.json`
- **Coordinate-only exhaustive control:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/benchmarks/20261212-isogeny-pullback-lead-phase1/validation/eval_point_exhaustive.json`
- All 36 rows verified, arms used identical seeds and same recovered logs, and an independent validator recomputed every headline exactly.
- Phase 1 failed:
  - 16-bit: baseline/lead `S` geomean `0.717` at `m=2`, `0.590` at `m=3`;
  - 18-bit: `0.784` and `0.635`.
- **Important contrast:** at `m=3`, lead/baseline hit-rate ratios were about **14.4× and 23.0×**, yet total `S` was much worse and lead `S/rho` reached **17.2 and 20.1**. More hits did not mean cheaper relation production or better ECDLP cost.
- The 10-bit control solved 976/976 coordinate-only targets on both arms; baseline/lead `S` ratio was `0.683`.
- Arity `m=4..9` was unsupported, not a negative measurement.

### ECC2K-130: same effective hardness, very different native representations

- **Full-class report:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/experiments/ecc2k130-isogeny-class/REPORT.md`
- E0 and all 262 conductor-263 floor curves have the same prime subgroup and 118-bit embedding degree.
- Native floor rho costs about `2^64.33` versus E0’s `2^60.81`, because the floor loses cheap Frobenius self-maps. But explicit degree-263 transport to E0, built and verified on all 262 curves, costs at most about `2^15.6` field multiplications. Effective best-known cost is therefore `2^60.81` on every explicitly known curve.
- Toy controls solved and verified 24,300 planted DLPs over 52,600 solver runs; transported/E0 costs were near parity.
- Index-calculus densities and presentation differences did not yield a better method; the nearest non-generic model remained 23.6 bits slower than rho.
- **Untested:** the unconstructed `p` and `263p` levels. Their effective hardness is bounded `[60.81,64.33]`, pending an unimplemented characteristic-2 Kani pipeline. Curve construction itself is estimated far above one E0 rho solve.

### F2^83 volcano descendants: coordinate differences disappear under complete accounting

- **Report:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/ecc2k130/research/volcano-m83/report/REPORT.md`
- All 6,474 floor models were constructed and matched to explicit degree-6473 maps. Prime subgroup and 74-bit embedding degree are invariant.
- Early adapted-subspace gains of 25–29% decayed: best ratio at `k=16` was `0.9772`, with the 5–95% band `0.9958–1.0340`.
- Equal-cardinality deviations were at most `0.0141%`.
- Frobenius atlases gained 8.9–41.7× coverage but cost **137–513×** total work; the horizontal atlas gained 169× coverage at **5052×** work.
- **Negative controls:** public natural-target probes found zero natural rows on every selected curve, while planted recovery succeeded 2/2 per curve. No target-RHS matrix, sparse LA, extraction, or final DLP exists.
- This is strong evidence that “equally hard group” does not imply identical coordinate bases or solver traces, while those differences did not survive matched cost accounting.

### Gluing and covers: measured representation advantages remain scoped

- **Report:**  
  `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/research/gluing_conservation_pure_ic_20261210/REPORT.md`
- Same-target Pure-IC comparisons show real representation-dependent differences:
  - `(2,2)` self-gluing beat twist-gluing on all 21/21 `p≡1 mod4` cells by `1.83–7.85×` trials and `1.82–7.58×` charged FPM;
  - across 15/15 four-arm cells, self-gluing beat `(3,3)` Kuhn by `2.84–26.61×` trials and `23.01–185.17×` FPM;
  - quadratic and cubic extension cover rows also have measured trial/FPM reductions.
- These are meaningful **IC-versus-IC representation results**, with negative Prym controls and scalar replay, not evidence that isogeny changes the abstract DLP or a general sub-rho win. Host wall times are exploratory.

### Coordinate-system comparison still unlaunched

- `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/experiments/curve-representation-controlled-20261118/README.md`
- The Montgomery `u`, Edwards `y`, torsion-invariant `z`, retained-point, and short-Weierstrass arms have a frozen design and fixture tests, but **no growing-instance measured comparison**.
- Cofactor-one controls cannot establish a torsion-only causal effect. Complete collection cost stays null if no usable rows are produced.

### A concrete coordinate-model obstruction

- `/Users/adamburan/cryptanalysis-worktrees/jets-integral-differential-ml-fibers-isogenies-20261218/research/prime_ecdlp_cuberoot_ic_20261209/REPORT.md`
- Tate’s theorem rules out rational Twisted-Hessian, Montgomery, and Twisted-Edwards models in NIST P-256’s `F_p`-isogeny class.
- On an admissible UTH model, Möbius-equivalent `s=(V+W)/U` preserves the representation, while raw `u=U/W` inflates `S3` to multidegree `(9,9,9)`, split rank 10 versus 3, and about **4.70× wider F4 matrices**. Coordinate equivalence therefore does not imply equation-cost equivalence.

## 6. Central untested distinctions to preserve

1. **Score versus recovery:** AUC, classifier accuracy, hit rate, split frequency, and matrix width are not scalar recovery, rank, or lower total cost.
2. **Same transported base versus newly selected base:** additivity proves conservation only for the same labelled base. A different codomain base requires its own size-matched source control.
3. **Natural versus planted relations:** planted witnesses validate equations and replay, not ordinary-query yield or rank.
4. **Relation count versus independent rank:** duplicate witnesses, projected collisions, and split rows can increase counts without adding useful rank.
5. **Subgroup injection versus full-group inverse:** an isogeny can preserve the prime-order DLP while being noninvertible on the whole curve.
6. **Compact description versus cheap membership:** a small base specification can require much more work per probe than a materialized table.
7. **Presentation gain versus source-native algorithmic gain:** smaller matrices or lower degree are insufficient unless they reduce complete natural-relation cost before transport is considered.
8. **Coverage versus reusable independent relations:** atlases can increase nominal coverage with disjoint columns while multiplying solver work.
9. **Warm primitive timing versus cold complete cost:** key/mask/table generation, map construction, rejected attempts, descent, verification, and LA are often outside the reported intervals.
10. **Censored search versus UNSAT or nonexistence:** repeated `BOUNDED_UNKNOWN` outcomes are not proofs of no relation, no decoder, or no attack.
