# Independent source review — SHA-2 Mythos report

**Review date:** 2026-12-17  
**Object reviewed:** [`MYTHOS_REPORT.md`](MYTHOS_REPORT.md), explicitly limited to an early-2025 recollection.  
**Evidence boundary:** This review uses the supplied 2026 source packs and direct primary records. It does not rerun an attack, recompute a published pair, validate a heuristic tail probability, or verify a solver proof. “Practical” means an author-reported executed search/witness. Later preprints remain preprints even when they publish pairs. Research rankings and proposed next steps are **[pcc:unverified]**; no PCC claim is made.

## 1. Overall assessment

The report correctly insists on the distinctions among standard-IV hash collisions, semi-free-start (SFS), free-start (FS), truncated-output equality, reduced steps, and full functions. Its proposed certificate and matched-runtime infrastructure remains useful.

Its frontier is nevertheless obsolete by a wide margin. In 2026, standard-IV collision work reached:

- **38/64 steps of SHA-256 with a reported pair** and **39/64 theoretically**;
- **36/80 steps of SHA-512 with reported pairs**, **37/80 and 38/80 theoretically**, and **39/80 theoretically**.

The older practical **39-step SFS SHA-256**, **39-step SFS SHA-512**, and **40-step FS SHA-224** results are separate compression-function models and must not be used as synonyms for those standard-IV records. Full SHA-2 still has 64/80 steps, and no supplied source reports a collision or preimage attack on any full standardized output size.

The report also misses the 2024 ASIACRYPT practical 31-step SHA-256 paper, the 2025 29-step SHA-512 result, and the 2026 preimage improvements. Several lead-novelty claims are overtaken by published SAT/SMT trail search, memory-efficient two-block frameworks, exact-carry propagation, local-collision automation, TMTO message modification, and free-state-word/list methods.

## 2. Reconciled standard-IV collision frontier

### 2.1 SHA-256: the 38/39-step distinction

| Steps | Exact result | Cost and status | Primary source |
|---:|---|---|---|
| 38/64 | Two-block differential attack from the **standard IV**, with a reported colliding pair | Expected \(T=2^{54.8}\) reduced-compression calls **plus \(2^{57.5}\) uncharged table accesses**; 7.4 GB tables; 52,300 vCPU-hours to find fixed state words. A 53-GPU-hour search finished after about 10% of expected work. **Practical witness; preprint.** | Omer Goldzweig, *A Collision for 38-Step SHA-256*, [ePrint 2026/2913](https://eprint.iacr.org/2026/2913) |
| 39/64 | Free-state-word/claw/list two-block attack from the standard IV | \(T\approx2^{98.7}\) compression-equivalents per expected collision; first-collision bound \(2^{98.8}\); \(M=1\) MiB. The cost includes operations under the paper’s bitsliced model, but rests on heuristic premises including an estimated tail probability. **No pair and no full-scale run.** | Porechna et al., *Free State Words, Claws and Lists*, [arXiv:2611.38903](https://arxiv.org/abs/2611.38903) |
| 39/64 | Newer Dual-\(Q_0\)-inversion/exact-prefix conditional estimate | Conditional \(T\approx2^{87.68}\) scalar compression-equivalents; 48.01 GiB precomputed table payload; 121.8 million prefix trials/s on a 10-core Apple M1 Max; 3,182 prefix hits checked through step 17. **Amortizes table construction and excludes rare-continuation checking; no collision.** | Sebastian R. Wain, [arXiv:2612.11613](https://arxiv.org/abs/2612.11613) |

The \(2^{87.68}\) figure is **not** a like-for-like replacement for \(2^{98.7}\). Different table, amortization, continuation-checking, and hardware/scalar-operation assumptions are involved. Neither is a practical 39-step collision.

Likewise, Goldzweig’s \(2^{54.8}\) is not total attack cost: the table accesses exceed that exponent, preparation is separately reported, and the lucky actual run is not a new expected-complexity estimate. The report’s old statement “best practical hash collision: 31 steps” must therefore be replaced by **38 steps with an author-reported witness**, while “39 steps” remains theoretical.

### 2.2 SHA-512: the 36–39-step distinction

| Steps | Exact result | Cost and status | Primary source |
|---:|---|---|---|
| 36/80 | Coordinated front–rear TMTO from the standard IV, with a reported pair | Expected online \(T=2^{49.8}\), \(M=7.05\) GiB; source pack records \(P_{36}\approx103.3\) CPU-s. **Practical witness; preprint.** | Yuan–Yu, [ePrint 2026/3005](https://eprint.iacr.org/2026/3005) |
| 36/80 | Independent implementation and pair | About \(2^{49.2}\) 36-step evaluations at measured device throughput; 8.9 GPU-hours, about three hours wall time on one RTX 5090 and two RTX PRO 6000 GPUs. Independent implementation verification and tail-probability remeasurement are reported. **Practical witness; preprint.** | Junhong Huang, [ePrint 2026/2991](https://eprint.iacr.org/2026/2991) |
| 37/80 | TMTO with exact internal-branch unions | \(T=2^{75.0}\), \(M=24.5\) MiB on a new core; public core \(2^{75.2}\), 32.5 MiB. **Theoretical.** | [ePrint 2026/3005](https://eprint.iacr.org/2026/3005) |
| 38/80 | Single-word pinning with offline front templates | \(T=2^{99.0}\), \(M=38.1\) KiB. One-time \(2^{23}\)–\(2^{29}\) preprocessing is separate and negligible relative to online work. **Theoretical.** | [ePrint 2026/3005](https://eprint.iacr.org/2026/3005) |
| 39/80 | Lowest located estimate: free-state-word/list method | \(T\approx2^{101}\) per expected collision; memory for this variant not reported in the checked abstract. **Heuristic, no witness.** | [arXiv:2611.38903](https://arxiv.org/abs/2611.38903) |
| 39/80 | Fully specified alternative TMTO | \(T=2^{128.6}\), \(M=3.11\) MiB; separate small preprocessing. **Theoretical alternative, not the lowest estimate.** | [ePrint 2026/3005](https://eprint.iacr.org/2026/3005) |

Thus “36–39-step SHA-512” is not one result with four equivalent costs. Only 36 steps has reported pairs in the checked sources. The 39-step \(2^{101}\) and \(2^{128.6}\) figures arise from different methods and assumptions; the smaller number is not an implemented speedup over the larger one. [pcc:unverified]

Huang’s abstract also records Yuan–Yu’s execution as 8,960 CPU cores for 16.9 hours and credits Yuan–Yu with the first published 36-step pair. This is useful independent corroboration of the pair/checking scope, but still not verification performed by this review.

### 2.3 Important lineage omitted by the Mythos report

- **EUROCRYPT 2026:** Zhang, Li, Gao, Wang, [ePrint 2026/232](https://eprint.iacr.org/2026/232), automates high-quality local-collision discovery and improves Boolean-function condition models. The source pack records 37-step SHA-256 at \(2^{119.1}\) with \(2^{39.9}\) memory and a 36-step attack at \(2^{94.4}\). These are theoretical lineage, now superseded in step count/cost by later rows. [pcc:unverified]
- **CRYPTO 2026:** Li, Liu, Wang, Shi, [ePrint 2026/1080](https://eprint.iacr.org/2026/1080), reports practical 35-step SHA-256 and SHA-512 collisions and theoretical 36/37-step attacks. This directly contradicts the report’s claim that progress was driven *entirely* by generic search tooling: message-difference selection and memory-efficient attack frameworks are central.
- **Later 2026 framework:** Li et al., [ePrint 2026/1120](https://eprint.iacr.org/2026/1120), reports 38-step theoretical attacks at \(2^{104.3}\) for SHA-256 and \(2^{125.4}\) for SHA-512, a practical 36-step SHA-256 pair, and improved memory-efficient two-block message modification. Its 39-step SHA-512 \(2^{178}\) result is superseded by the lower estimates above.

These intermediate results matter for lead deduplication even where later preprints improve their headline numbers. [pcc:unverified]

## 3. SFS, FS, truncation, and earlier practical records

These rows must remain in a separate attack-model table:

| Target | Reconciled result | Boundary | Primary source |
|---|---|---|---|
| SHA-256 SFS | Practical 39/64-step pair | Attacker-selected common chaining value; **not** the 2026 standard-IV 39-step theoretical attack | Li–Liu–Wang, [ePrint 2024/349](https://eprint.iacr.org/2024/349), EUROCRYPT 2024; journal DOI [10.1007/s00145-026-09582-9](https://doi.org/10.1007/s00145-026-09582-9) |
| SHA-224 FS | Practical 40/64-step pair | FS **and** truncated-output equality; previous theoretical 40-step cost \(2^{110}\) | [ePrint 2024/349](https://eprint.iacr.org/2024/349) |
| SHA-512 SFS | Practical 39/80-step pair | Predates 2026 standard-IV work | Dobraunig–Eichlseder–Mendel, [ePrint 2016/374](https://eprint.iacr.org/2016/374), ASIACRYPT **2015** |
| SHA-512/224 | Practical 27/80-step standard-IV collision; practical 44/80-step FS collision | Different IV and 224-bit output; FS row exploits truncation | [ePrint 2016/374](https://eprint.iacr.org/2016/374) |
| SHA-512/256 | Practical 27/80-step standard-IV collision; practical 43/80-step FS collision | Different IV and 256-bit output; FS row exploits truncation | [ePrint 2016/374](https://eprint.iacr.org/2016/374) |

The Mythos “high 30s–low 40s” placeholder is therefore resolved to **44 and 43 FS steps**, respectively. The same paper reports practical 27-step collisions for SHA-512 and both truncated variants. Although one row in the supplied hash pack says ASIACRYPT 2016, the primary ePrint metadata and DOI identify **ASIACRYPT 2015**; use the primary metadata.

Results for exact SHA-256/SHA-512 do not transfer unchanged to SHA-224/384 or SHA-512/\(t\): IVs and truncation differ. Conversely, an FS result on a chopped variant is not comparable to a full compression-function collision.

## 4. Corrections to pre-2026 and generic assertions

### 4.1 The 31-step SHA-256 practical result is now directly identifiable

The report’s tentative “FSE 2024 rump, attribution to verify” should be replaced by:

Yingxin Li, Fukang Liu, Gaoli Wang, Xiaoyang Dong, Siwei Sun, *The First Practical Collision for 31-Step SHA-256*, **ASIACRYPT 2024**, DOI [10.1007/978-981-96-0941-3_8](https://doi.org/10.1007/978-981-96-0941-3_8). It reports a pair in **1.2 hours with 64 threads and negligible memory**.

That practical run must not be conflated with the earlier EUROCRYPT 2024 attack’s estimated \(T=2^{49.8}\), \(M=2^{48}\). The ASIACRYPT paper introduced the memory-efficient method that made the pair practical. The report’s §3 “disagreement” over whether the practical pair cost \(2^{49.8}\) is therefore based on mixing two records.

### 4.2 SHA-512’s 2024/2025 records were already better than the report states

- The ASIACRYPT 2024 paper above improves 31-step SHA-512 from the EUROCRYPT figures to \(T=2^{94.7}\), \(M=2^{35.2}\); the report’s \(2^{115.6}\) is only the earlier record. [pcc:unverified]
- Li, Liu, Wang, Qian, Jia, Kong, *New Collision Attacks on Round-Reduced SHA-512*, **CRYPTO 2025**, DOI [10.1007/978-3-032-01901-1_7](https://doi.org/10.1007/978-3-032-01901-1_7), reports a practical **29-step** collision and improves theoretical 31-step cost to \(2^{85.5}\).

Consequently, “28 steps practical / 31 steps at \(2^{115.6}\)” was not even a complete early-2025-plus-2026 reconciliation.

### 4.3 Reduced-step preimage records changed in 2026

| Target | Current located record | Status | Primary source |
|---|---|---|---|
| SHA-256 preimage | 47/64 steps, \(T=2^{255.6}\), \(M=2^5\) | Theoretical; 0.4 bit below exhaustive \(2^{256}\) | Guo et al., [ePrint 2026/353](https://eprint.iacr.org/2026/353), EUROCRYPT 2026 |
| SHA-512 preimage | 51/80 steps, \(T=2^{511.7}\), \(M=2^{12}\) | Theoretical; 0.3 bit below exhaustive \(2^{512}\) | Same |

The old 45/50-step records remain historical. The report’s “no preimage lead because no discriminating experiment exists” is too categorical: the 2026 dual-syncopation MITM framework automated search and produced the first such step improvements in a decade. This does not make the near-generic attacks practically meaningful or justify a full-round-break claim, but it makes automated MITM model evaluation a legitimate literature-monitoring/reproduction target.

The source pack rejects a self-hosted 48-step SHA-256 pseudo-preimage claim that depends on an unproved carry-independence conjecture; it does not supersede the peer-reviewed 47-step preimage record.

### 4.4 Generic chopped-variant second-preimage formulas are wrong

The report’s table incorrectly gives constant \(2^{224}\), \(2^{256}\), or \(2^{384}\) second-preimage costs for chopped variants regardless of message length. At the report’s own level of approximation, long-message bounds should be presented as minima of output exhaustive search and internal-state long-message work, for example:

- SHA-224: \(\min(2^{224},\,2^{256-M})\);
- SHA-384: \(\min(2^{384},\,2^{512-M})\);
- SHA-512/224: \(\min(2^{224},\,2^{512-M})\);
- SHA-512/256: \(\min(2^{256},\,2^{512-M})\),

where \(M=\log_2\) message blocks and the usual generic attack overheads/constants are omitted only by explicit convention. The report’s parenthetical “chop blunts the attack” does not justify deleting the message-length dependence.

For the same reason, the categorical statement that multicollision/herding cost is always dominated by internal-state width is too strong. Output-width attacks and internal-state/expandable-message attacks need separate minima and memory/data accounting; do not infer one chopped-variant bound from the full-output formula.

### 4.5 Other assertions requiring qualification

1. **“All preimage numbers exclude nothing” is unsupported.** Time, memory, matching, table access, and conversion conventions differ by paper. Use each paper’s stated unit and do not declare every cost fully charged without checking its model. [pcc:unverified]
2. **“Progress is driven entirely by search tooling” is falsified by 2026 work.** New local collisions, exact Boolean models, two-block frameworks, TMTO, front/rear message modification, free state words, claws, and lists all matter.
3. **“No nontrivial full-round distinguisher” is a bounded literature statement, not a security proof.** No supplied source reports a full standardized SHA-2 collision/preimage break; that does not prove absence of every conceivable distinguisher.
4. **Padding belongs to full-hash final-block checks, not inherently to arbitrary FS/SFS compression checks.** L4 should not impose final-message padding on compression-only witnesses unless the claimed model requires it.
5. **SHA-512/224 bit wording should be explicit.** The leftmost 224 output bits retain all of \(a,b,c\) and the high-order/leftmost 32 bits of \(d\); the discarded low-order 32 bits of \(d\) are difference-free for the attacker. This avoids endianness ambiguity in the report’s “low 32 bits” phrasing.
6. **The 38-step Alamgir et al. result is modified-IV/SFS, not standard-IV.** The primary [arXiv:2406.20072](https://arxiv.org/abs/2406.20072) confirms CaDiCaL/IPASIR-UP, a 38-step modified-IV pair, pure SAT reaching only 28 steps, and slower performance than the dedicated Mendel tool. It is a tooling milestone, not the 2026 standard-IV record.
7. **Quantum 38/39-step dedicated attacks remain a different model.** Do not place them in the same step/cost ranking as classical standard-IV or SFS pairs; qRAM/no-qRAM and circuit-cost assumptions must accompany each claim.
8. **Full SHA-224/384 coverage remains incomplete in this review.** No automatic transfer from another IV/truncation is made, and absence of a newly cited variant-specific record is not evidence of resistance.

## 5. Mandatory cost and evidence cautions

1. **Expected work is not observed time.** Goldzweig’s actual 53-GPU-hour run ended unusually early; it does not replace expected \(2^{54.8}\) work. [pcc:unverified]
2. **Table accesses can dominate.** The same 38-step row separately reports \(2^{57.5}\) table accesses and 7.4 GB tables. A compression-only headline is incomplete.
3. **Preparation is not free.** Record fixed-state/characteristic/core preparation and the reported 52,300 vCPU-hours separately from online search.
4. **Amortized conditional estimates need their exclusions in the headline.** Wain’s \(2^{87.68}\) amortizes table construction and excludes rare continuation checks; prefix throughput and verified-through-step-17 hits are not collision throughput or a 39-step witness.
5. **Heuristic tail probabilities are assumptions until tested at scale.** Porechna et al. explicitly report no full-scale run and no collision. The same applies to the 39-step SHA-512 \(2^{101}\) estimate.
6. **Online and preprocessing costs stay separate.** This is essential for Yuan–Yu’s 36–39-step TMTO rows; small preprocessing may be negligible relative to online work but should still be reported.
7. **Memory units are not interchangeable.** GB/GiB/MiB/KiB, table payload, total RAM, and compression-equivalent memory exponents must retain the paper’s units.
8. **Hardware-normalized work is not universal CF complexity.** GPU-hours, vCPU-hours, scalar operations, bitsliced operations, and reduced-compression calls require a declared conversion. The report’s generic \(2^{24}\)–\(2^{25.5}\) SHA-256 CF/s per core is not a safe universal constant; measure the exact reduced-step kernel and host.
9. **Practical is not synonymous with peer-reviewed.** Goldzweig, Porechna et al., Wain, Yuan–Yu, and Huang are preprints in the checked records. EUROCRYPT/CRYPTO 2026 lineage has separate publication status.
10. **Verification has its own cost and scope.** Huang reports independent implementation and probability checks; this review did not perform them. A SAT witness still requires recomputation from FIPS 180-4 semantics.
11. **UNSAT and optimality require certificates.** Current CaDiCaL uses DRAT/LRAT and incremental LIDRUP/LIDRUPE; CryptoMiniSat uses XLRUP; MaxSAT optimality requires more than an incumbent. Search and proof-checking time must be separate.
12. **Pin exact solver versions.** The supplied pack identifies CaDiCaL 3.1.1, Kissat 4.0.5, CryptoMiniSat 5.18.1, Z3 5.5.0, and cvc5 1.5.0. Kissat is non-incremental; CaDiCaL XOR-gate reasoning is not Gaussian elimination; proof support varies by solver and mode.

Zaikin’s 2026 SAT inversion of 19-round SHA-256 compression (DOI [10.1007/s10601-025-09383-0](https://doi.org/10.1007/s10601-025-09383-0)) is another reduced compression-function result. It is not a standard-IV collision record and does not alter the 38/39-step collision tables.

## 6. Deduplicated and reprioritized research leads

### 6.1 Mechanisms that can no longer be claimed as new

- **L1’s broad carry/differential/IPASIR-UP framing:** Alamgir–Nejati–Bright 2024 already publishes bitsliced multi-addend carries, explicit differential variables, and programmatic propagation. Goldzweig 2026 uses an external exact-carry propagator. EUROCRYPT/CRYPTO 2026 also use SAT/SMT trail search and improved condition models. [pcc:unverified]
- **L3’s word-set/local-collision search:** Li–Liu–Wang 2024 controls characteristic sparsity with SAT/SMT; ePrint 2026/232 automates local-collision discovery; ePrint 2026/1080 systematically selects message-word differences. An “exact word-set optimizer” may be an implementation choice, but not an untouched research direction.
- **L4’s basic truncation tail:** ePrint 2016/374 already exploits SHA-512/\(t\) truncation and reaches 44/43-step FS collisions. Li–Liu–Wang’s 40-step SHA-224 FS result is another explicit truncation result.
- **L7’s generic SFS-to-two-block conversion:** This is precisely the lineage of EUROCRYPT 2013, ASIACRYPT 2024, and the 2026 memory-efficient/fixed-core attacks. Its proposed 32-step target and simple \(2^c\) block-one model are obsolete and do not capture table/TMTO/front–rear costs.
- **L6’s premise that the literature supplies only uncalibrated single runs:** 2026 work now includes measured stage probabilities, independent implementations, and actual executions. Dispersion studies can still add value, but the baseline must include those papers.

### 6.2 Residual ranking

After removing those duplicate mechanisms, the following ranking preserves useful residual work rather than repackaging published attacks. All predicted gains are **[pcc:unverified]**.

| Rank | Original lead | Residual scope and reason |
|---:|---|---|
| 1 | **L5 — EXACT-VERIFY** | Keep first. Extend the corpus to ASIACRYPT 2024 31-step, CRYPTO 2025 29-step, 2026 35/36/38-step witnesses, and SFS/FS/truncated pairs. Certificates must state standard/chosen/different IV, exact window/indexing, feed-forward, output truncation, padding, message expansion, and independent digest recomputation. Expected costs and heuristic assumptions belong in metadata, not in a boolean “verified attack” field. |
| 2 | **L6 — MATCHED-RUNTIME** | Keep, but baseline against 2026 calibrated implementations. Measure complete stage ledgers: characteristic/core search, fixed-state preparation, table construction/access, online prefix/root/tail work, rare continuations, memory traffic, failed/censored runs, and verification. Do not convert between architectures using an unmeasured universal CF/s constant. |
| 3 | **L1 — CARRY-SAT, narrowed** | Retain only the incremental question of whether a *minimal-reason multi-operand S-function propagator and explicitly validated carry-difference branching* improve on Alamgir’s and Goldzweig’s exact-carry/programmatic baselines on identical models. A 38-step SFS instance and a 38-step standard-IV instance are not interchangeable controls. Pin solver/proof versions and charge propagator overhead and proof checking. |
| 4 | **L2 — 2BIT-LEARN** | Retain as a genuinely narrower clause-reuse question, below the verifier and baselines. Every imported clause must be proved valid for the destination hard formula; recurrence in a learned database is not validity. Step-relative renaming must account for constants and window boundaries. Replace the “random clauses must cause UNSAT or no speedup” control: random overconstraint causing UNSAT is not evidence of a sound performance methodology. |
| 5 | **L4 — TAIL-TRUNC, narrowed** | Keep only a standard-IV, variant-specific question beyond the known 27-step collision and 44/43-step FS baselines, with padding enforced for actual final-block hash witnesses. The residual value is exact output-map/padding certification and a measured condition/cost comparison, not discovery of truncation freedom itself. Do not claim a 29-step result until a pair or fully costed characteristic exists under that model. |

**Retire as independent leads:** L3 and L7. Fold any exact word-set certificate into L1/L6 and any chaining-value-condition analysis into replication of the current two-block frameworks. Their original 31–34-step targets and novelty statements no longer define a frontier experiment.

**Preimage monitoring:** do not retain the report’s blanket “no credible path” statement. Track and independently reproduce the dual-syncopation MITM model where feasible, while preserving the fact that 47/51-step costs remain within 0.4/0.3 bit of exhaustive search and entirely theoretical.

## 7. Sources checked

Primary coordination material:

- `source_packs/HASH_20261217.md`, especially §§1, 3 and 6 items 1, 2 and 5.
- `source_packs/SOLVERS_20261217.md`, especially encoding prior art, 2026 SHA-2 applications, current solver/proof support, and reproducibility cautions.
- `source_packs/PRIMARY_CHECKS_20261217.md`, especially the direct Goldzweig/Porechna accounting checks and retrieval boundary.
- `prompts/COMMON.md` and `prompts/SHA2.md`.

Direct primary records checked during this review:

- [ePrint 2026/2913](https://eprint.iacr.org/2026/2913), [arXiv:2611.38903](https://arxiv.org/abs/2611.38903), and [arXiv:2612.11613](https://arxiv.org/abs/2612.11613) — SHA-256 38/39-step distinctions and exclusions. [pcc:unverified]
- [ePrint 2026/3005](https://eprint.iacr.org/2026/3005) and [ePrint 2026/2991](https://eprint.iacr.org/2026/2991) — SHA-512 36–39-step distinctions, witnesses, independent checking, and online/preprocessing costs.
- [ePrint 2026/232](https://eprint.iacr.org/2026/232), [ePrint 2026/1080](https://eprint.iacr.org/2026/1080), and [ePrint 2026/1120](https://eprint.iacr.org/2026/1120) — 2026 trail, local-collision, message-difference, and memory-efficient framework lineage.
- [ePrint 2026/353](https://eprint.iacr.org/2026/353) — dual-syncopation MITM and 47/51-step preimage records.
- [ePrint 2024/349](https://eprint.iacr.org/2024/349) — 39-step SFS SHA-256, 40-step FS SHA-224, and 28/31-step SHA-512 lineage.
- [ASIACRYPT 2024, DOI 10.1007/978-981-96-0941-3_8](https://doi.org/10.1007/978-981-96-0941-3_8) — exact authorship and practical 31-step SHA-256 run; improved 31-step SHA-512 costs.
- [CRYPTO 2025, DOI 10.1007/978-3-032-01901-1_7](https://doi.org/10.1007/978-3-032-01901-1_7) — practical 29-step and theoretical 31-step SHA-512 improvements.
- [ePrint 2016/374](https://eprint.iacr.org/2016/374) — exact 27/44/43-step truncated-variant results, 39-step SFS lineage, and ASIACRYPT 2015 metadata.
- [arXiv:2406.20072](https://arxiv.org/abs/2406.20072) — programmatic-SAT prior art and modified-IV scope.

Metadata and abstract/table retrieval supports bibliographic and author-claim reconciliation only. It does not independently validate attack derivations, heuristic probabilities, witness bytes, code, or measured performance. No full-round weakness, experiment, benchmark, or PCC standing is asserted here.
