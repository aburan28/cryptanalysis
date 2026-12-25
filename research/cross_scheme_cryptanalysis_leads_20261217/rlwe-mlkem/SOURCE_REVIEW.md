# Source review — RLWE/MLWE/LWE and ML-KEM

**Review date:** 2026-12-17  
**Original reviewed:** [`MYTHOS_REPORT.md`](MYTHOS_REPORT.md), left unchanged  
**Reconciliation sources:** [`../source_packs/PQ_20261217.md`](../source_packs/PQ_20261217.md), [`../source_packs/SOLVERS_20261217.md`](../source_packs/SOLVERS_20261217.md), and [`../source_packs/PRIMARY_CHECKS_20261217.md`](../source_packs/PRIMARY_CHECKS_20261217.md); lane prompts [`../prompts/RLWE_MLKEM.md`](../prompts/RLWE_MLKEM.md) and [`../prompts/COMMON.md`](../prompts/COMMON.md).

This is a literature and scope review, not independent attack verification. Source-pack readings are author/abstract/table-level evidence and remain **[pcc:unverified]**. No experiment, benchmark, proof, or PCC claim is made here.

## 1. Bottom line

The original report's central black-box conclusion still holds: no published practical mathematical key recovery against full FIPS 203 ML-KEM is identified by the supplied sources. Its frontier and priorities are nevertheless outdated in four important ways.

1. A **coded dual attack** now gives model-dependent Kyber-512/768/1024 estimates of **139.5/195.1/259.7 bits**, while avoiding MATZOV's flawed independence assumption. Thus the report's statements that a dual advantage survives only under the contradicted MATZOV heuristic, and that the corrected dual cost at ML-KEM scale remains simply open, are no longer current. These are estimates in a nearest-neighbor RAM model, not executed full-size attacks or universally comparable gate counts. [pcc:unverified]
2. Final merged CRYPTO 2026 work reports about a **1-bit structure-aware primal/dual-hybrid advantage** for standardized ML-KEM. This refutes any interpretation of the report as saying that flattened-LWE and structured-MLWE costs are exactly identical. Preliminary 2026/279 and 2026/366 estimates must not replace the merged figure.
3. Several 2026 algorithms are asymptotic or explicitly “galactic.” They do not change standardized-parameter concrete costs and must not be promoted as ML-KEM breaks.
4. The implementation frontier moved substantially: noisy decryption-failure oracles, seven-share PCOs, key-generation faults, incomplete FO comparisons, and measured power attacks are now documented. Each has a stronger oracle, leakage, or fault model than black-box IND-CCA.

FIPS 203 parameters in the original remain aligned with the source pack. Use the more precise DFR anchors **2^-138.8 / 2^-164.8 / 2^-174.8**. NIST IR 8547 is now a current final status source and recommends **ML-KEM-768 by default**; SP 800-227 is also final. The original's queries about their draft/final status are resolved by the source pack.

## 2. Wrong, outdated, or overbroad claims

| Original location | Review disposition |
|---|---|
| §2.1 #4, MATZOV DOI `10.5281/zenodo.6412487` | Outdated/incorrect anchor for the version to reconcile. The supplied current citation is **MATZOV v2, DOI `10.5281/zenodo.6493704`**. Preserve the roughly 2^137-gate historical estimate only with its exponential-memory RAM model and disputed heuristic. |
| §2.1 #5; §3 “Dual attacks are faster than primal: true only under the now-contradicted independence heuristic”; L4 premise | **Outdated.** Ducas–Pulles still invalidates MATZOV's independence heuristic, but Carrier–Meyer-Hilfiger–Shen–Tillich, CRYPTO 2025, ePrint 2022/1750, gives coded-dual estimates **139.5/195.1/259.7 bits** without that assumption. The proper current comparison is coded dual versus primal in the same nearest-neighbor RAM accounting, not MATZOV alone versus primal. |
| §3 disagreement 1, historical NIST reconciliation | The original omits the useful historical uncertainty interval. NIST's 2023 FAQ reported about **2^147 gates**, or **2^145 with very large memory**, with uncertainty windows **2^135–2^158** and alternatively **2^133–2^156**. These are historical reconciliation numbers, explicitly not current best-attack costs. Do not average or mix them with the 2025 coded-dual estimates. |
| §2.1 #14 and §3 open question (ii) | Too broad if read as “module structure has no concrete effect.” Hou–Jiang–Ogilvie's merged CRYPTO 2026 paper reports approximately **1 bit** for standardized ML-KEM in primal/dual hybrids with shared offline preprocessing over coefficient-isometry-derived instances. It remains valid that earlier module-LLL/reduction results gave no full-size recovery and that no super-polynomial ML-KEM attack is supplied. The up-to-14.2-bit result is for **sparse-secret FHE RLWE**, not ML-KEM. |
| L1 hypothesis that the only structured effect is rotations | Superseded as a general hypothesis. Coefficient isometries and shared preprocessing are now part of the matched baseline. A null experiment limited to BKZ profiles cannot close structure-aware hybrid attacks. |
| L3 expected null for CBD hybrids | No longer an adequate frontier lead as stated. The final structure-aware hybrid literature must be reproduced before proposing a representation-enumeration variant. A small toy null would not overturn the merged asymptotic/concrete model. |
| §3 “corrected dual analyses as far as known” and “only live below-Cat-1 claim's mechanism” | Outdated. The 2025 coded-dual row is the strongest supplied concrete estimate and is below the nominal 143/207/272 targets in its own model. This is a **margin/model result**, not a practical break. |
| §2.1 #6 and tooling discussion of rigorous dual attacks | Supplement with 2026 provable FFT-dual preprints 2026/2166, 2026/2186, and 2026/2565. Their reported lines **210/300/410** and **216/317/426 bits** do not beat category targets or the heuristic coded-dual estimates. Their structured-matrix heuristics and inherited conventions prevent direct numerical comparison. |
| §3 disagreement 4 and L6 | The source pack supplies no 2026 ML-KEM dependency-corrected DFR result. Keep this open. More importantly, conditioning only on `||s||` and `||e||` does **not** generally capture the full joint dependence among all 256 coefficient failures. The proposed “exact certified dependency correction” is not justified by that formula. Rounding error also must be modeled jointly with the actual compressed values, not assumed independent merely because inputs are uniform in a simplified analysis. |
| §4 MATZOV scripts “existence/scope verify”; Guo–Johansson ePrint identifiers | Still unresolved bibliography in the supplied evidence. Do not silently select between the original lanes' differing identifiers. Any future experiment must pin the exact paper version, code revision, and estimator configuration. |

The statement “nothing at standardized parameters is mathematically broken” remains defensible only in the practical/key-recovery sense used by the source pack. It must not be rewritten as “no estimate is below a NIST nominal target” or “no concrete structural advantage exists.” [pcc:unverified]

## 3. Concrete costs: preserve the disagreements

There is no supplied basis for declaring one universal cost winner. Keep at least these ledgers separate:

- **Core-SVP:** `2^(0.292β+o(β))` time and `2^(0.2075β+o(β))` memory classically; quantum `2^(0.265β+o(β))` under its memory assumptions. This ignores tours, polynomial factors, full memory traffic, and success calibration. [pcc:unverified]
- **Coded dual:** 139.5/195.1/259.7 bits in the paper's nearest-neighbor RAM model, with reduced-dimensional experimental support. Report samples, FFT/scoring work, sieve output, memory capacity and accesses, success probability, and preprocessing together.
- **Structure-aware hybrid:** approximately one bit against standardized ML-KEM in the final merged model. Charge shared offline lattice preprocessing and all isometry-derived instances; do not present a preliminary preprint's larger estimate as final.
- **Provable FFT dual:** 210+ bit rigorous-framework costs. These neither refute nor beat heuristic coded-dual numbers because the abstractions differ.
- **NIST historical gate reconciliation:** 147/145 bits and wide uncertainty windows, retained only as historical context.
- **Spatial-memory models:** Jaques reports asymptotic `2^(0.2925d+o(d))` in at least three spatial dimensions and `2^(0.3113d+o(d))` in 2-D. Memory cost can vanish asymptotically in one geometry and remain concretely decisive in another. Streamed-BGJ (ePrint 2024/739) is a counterpoint, not a reason to merge ledgers.

A fair future row must state target/version, attack goal, `β`, lattice dimension, sample count, classical/quantum model, time, memory capacity, memory accesses or geometry, preprocessing, success probability, and verification. NIST nominal targets 143/207/272 are comparison lines, not measurements of ML-KEM.

## 4. Asymptotic results with no standardized-parameter impact

The following belong in a separate asymptotic section, not in a concrete frontier ranking:

- ePrint **2026/2386** and module version **2026/2420**: Wagner/Gaussian-sampling attacks in specified growing, polynomial-modulus/low-error/sample regimes, expected time and space `2^((1/2+o(1))n/ln ln n)`. The authors explicitly disclaim a concrete reduction for standardized sets.
- The structured-module **quantum quasi-polynomial** result: its ML-KEM-512 discussion involves sampling lattices of rank above **2^10400**, is explicitly galactic, and gives no unstructured-LWE subexponential consequence. The later exponent audit 2026/3153 does not change that applicability boundary.
- ePrint **2026/3290**: decision-level Known-Covariance Ring/Module-LWE for an **augmented assumption**, not ordinary ML-KEM key recovery.

These results can matter asymptotically without changing any charged concrete baseline above.

## 5. Implementation, fault, and leakage reconciliation

The original I1–I7 list remains useful background but is no longer a 2026 frontier. Add the following with their exact boundaries:

| Current result | Required interpretation and charged baseline |
|---|---|
| ePrint 2026/070 | ML-KEM-768 noisy DF oracle with adaptive LDPC/BP: **2,950 queries at 95% accuracy**. GoFetch use is microarchitectural leakage. Neither is ordinary black-box decapsulation. |
| ePrint 2026/777, TCHES 2026(4) | Profiled Cortex-M4 PCOs through **seven shares**, about **50 profiling executions**. Charge profiling and attack traces separately; soft likelihoods are part of the baseline. |
| ePrint 2026/3259 | Hertzbleed reaches standardized **Indcpa.Dec** using chosen compressible ciphertexts and frequency measurements. **Full FO-protected ML-KEM.Decaps remains open** because re-encryption dilutes the signal. Do not headline this as full KEM key recovery. |
| ePrint 2026/2766 (“Keyber”) | One known additive keygen-error fault plus local encapsulations/failure observations and at most **30,000 inequalities**; end-to-end ML-KEM-512 Cortex-M4 demonstration. This is keygen SIFA, not passive cryptanalysis. |
| ePrint 2026/2069 | One sub-instruction glitch zeroes Kyber's comparison mismatch flag and enables PC-oracle recovery on evaluated builds/optimization levels. Preserve Kyber-versus-FIPS and exact-build labels. |
| ePrint 2026/1682 and 2026/2239 | Faulty/incomplete FO comparison, including ML-KEM-1024 wolfSSL AVX2/NEON. Queries range from hundreds to roughly 10^5–10^6 depending on implementation/model. This is an implementation defect, not a failure of implicit rejection mathematics. |
| ePrint 2026/3027 | Adams Bridge v2.0.3 ML-KEM-1024 non-profiled chosen-ciphertext power recovery with device countermeasures enabled: **18,580 traces, 49.5 min**. |
| ePrint 2026/3166 | KAT-assisted profile then one attack trace on wolfSSL all levels/OpenSSL ML-KEM-512; reported recovery rates **93.80%/86.60%**. Charge the public-KAT profiling trace and target trace separately. |

Machine-checked ROM IND-CCA proofs do not cover these leakage/fault models. Malicious-key binding failures likewise are not IND-CCA breaks. [pcc:unverified]

## 6. Revised lead ranking

Only leads still useful after the corrections are ranked. Costs below are accounting requirements, not measured predictions. Every mathematical comparison must use the same target, success criterion, preprocessing boundary, RAM model, and verification rule on both arms.

### R1 — Coded-dual and structure-aware hybrid reconciliation (replaces original L4/L3 priority)

- **Question:** reproduce the 2025 coded-dual calculation and then test whether the final 2026 isometry/shared-preprocessing mechanism changes the matched result. [pcc:unverified]
- **Charged baselines:** coded dual **139.5/195.1/259.7 bits** in its native nearest-neighbor RAM model; flattened-LWE primal and hybrid under identical sieve/memory accounting; final Hou–Jiang–Ogilvie **about 1 bit** for ML-KEM. Keep MATZOV and Ducas–Pulles as historical/negative controls, not the sole baseline.
- **Smallest useful check:** independently reproduce one published reduced-dimensional coded-dual success/cost row before evaluating any new scoring implementation. Pin all three 2026 provable-FFT papers separately.
- **Support:** exact parameter/cost reproduction within a predeclared numerical tolerance and a success curve consistent with the cited reduced-dimensional experiments; report all cost components.
- **Kill:** stop a proposed improvement if it cannot reproduce the coded-dual baseline or if its advantage disappears after charging sieve output, FFT/scoring, RAM accesses, shared preprocessing, and failed trials. A toy score-distribution fit alone cannot support a full-size cost claim.

### R2 — Versioned implementation/oracle replay harness (retains original L7, updated)

- **Charged baselines:** 2,950 noisy-DF queries; seven-share PCO with profiling separated; 30,000 Keyber inequalities; 18,580 traces/49.5 min; one-trace KAT-assisted attack with its profiling trace; exact query ranges for incomplete FO comparisons.
- **Support:** faithful known-answer and negative-vector replay plus reproduction of at least one deliberately vulnerable positive control, with compiler, build, device, oracle accuracy, traces, queries, acquisition time, and offline work recorded.
- **Kill:** no security conclusion from a failed port. Retire a harness configuration if it cannot reproduce its positive control or cannot distinguish Indcpa.Dec from full decapsulation. No mathematical lead is established by this lane.

### R3 — Exact-distribution module calibration (merges original L1/L2)

- **Charged baselines:** matched flattened and structured primal **and hybrid** attacks, including coefficient isometries and shared preprocessing; same seeds, dimensions, samples, success probability, sieve model, and memory.
- **Support:** a preregistered confidence interval for the structured-minus-flattened effect across several rungs, including ciphertext compression noise and both key/ciphertext instances.
- **Kill:** close only the tested BKZ-profile hypothesis if no effect is resolved. Do not claim “module structure irrelevant” or extrapolate a toy null to full ML-KEM. If compute prevents four rungs with adequate replicates, report a censored calibration, not certification.

### R4 — Leakage-constrained CP/PB/MaxSAT crossover (retains original L5 with real 2026 baselines)

- **Charged baselines:** DBDD+BKZ **and** the published adaptive LDPC/BP, soft-PCO, and Keyber inequality pipelines for the same leakage. Compare solution quality and total acquisition plus offline cost, not solver time alone. Pin solver releases/proof formats per `SOLVERS_20261217.md`; MaxSAT optimality needs a certificate. [pcc:unverified]
- **Support:** a reproducible regime where CP/PB/MaxSAT improves the complete charged cost by a preregistered factor at identical recovery probability, using a leakage model tied to one cited implementation result.
- **Kill:** close the combinatorial-solver lead if no solver improves the matched full pipeline at up to 90% exact coefficient knowledge, or if its advantage vanishes after trace/query acquisition and proof checking are charged.

### R5 — DFR computation only after a valid joint-dependence model (substantially revises original L6)

- **Charged baseline:** FIPS/Kyber DFR values 2^-138.8/2^-164.8/2^-174.8 and the original estimator's exact distributional assumptions.
- **Support:** an independently checked joint computation or rigorous bound, with a toy exhaustive-enumeration control and explicit treatment of compression and cross-coefficient dependence.
- **Kill:** do not publish a “dependency-corrected exact delta” from norm conditioning alone. Stop that method if the joint model cannot be justified; retain the DFR question as open. An 8-bit difference is an escalation trigger, not a validated kill criterion.

### R6 — Concrete quantum/depth/memory tables (retains original L8 as analysis only)

- **Charged baseline:** AGPS-style concrete rows under declared MAXDEPTH and QRAM, with classical comparison in the same geometry/depth ledger. Asymptotic 0.257/0.2563 exponents are controls, not concrete answers.
- **Support:** reproduce published concrete rows before extending them; expose every circuit and memory assumption.
- **Kill:** stop if source rows cannot be reproduced within the predeclared tolerance. Do not spend this lane re-deriving galactic algorithms that disclaim standardized-parameter impact.

**Not ranked:** original standalone PMF-HYBRID L3 is folded into R1/R3 because its null premise and baseline are obsolete. Generic Wagner and quasi-polynomial quantum follow-ups are not concrete ML-KEM leads under the supplied evidence.
