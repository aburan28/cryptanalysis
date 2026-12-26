# Independent source review — MD5 / SHA-1 Mythos report

**Review date:** 2026-12-17  
**Object reviewed:** [`MYTHOS_REPORT.md`](MYTHOS_REPORT.md), written from an early-cutoff recollection without tools.  
**Evidence boundary:** This review reconciles that recollection with the supplied 2026 primary-source packs and direct primary records. It does not independently rederive attacks, execute solver pipelines, or recompute published witnesses. “Practical” below means that the cited authors report an executed attack or publish a witness, not that this review ran it. Research prioritization is **[pcc:unverified]**; no PCC claim is made.

## 1. Overall assessment

The report is strong on attack-model boundaries: identical-prefix collision (IPC), chosen-prefix collision (CPC), free-start/semi-free-start compression results, preimage, second preimage, HMAC, and protocol misuse are not casually conflated. Its warnings about SHAttered, SHA-mbles, HMAC, Git, and quantum query costs remain useful.

It is **not a current 2026 frontier report**. The largest substantive update is the 2026 full-MD5 preimage result. The rogue-CA cost is wrong by about ten bits, the later general MD5 CPC result is attached to the wrong construction, and the SHA-mbles dollar figures are assigned to the wrong years. Several absolute novelty statements in the research leads are unsupported once the 2024–2026 programmatic-SAT and exact-carry literature is included.

No supplied 2026 primary source replaces SHA-mbles as the full-SHA-1 CPC record or demonstrates a dedicated full-SHA-1 preimage break. That is a bounded retrieval result, not a proof that no newer work exists.

## 2. Corrected frontier

### 2.1 MD5

| Exact goal | Reconciled result | Status and accounting | Primary source |
|---|---|---|---|
| Full 64-step IPC, standard IV | About \(2^{16}\) MD5 compression calls | Practical; small memory and subsecond optimized implementations. This is much later than, and should not be confused with, the historical Wang et al. \(2^{39}+2^{32}\) construction. | Stevens et al., [ePrint 2009/111](https://eprint.iacr.org/2009/111) |
| Short CPC used for the rogue CA | About \(2^{49}\) compression calls; three near-collision block pairs | Practical rogue-CA witness. **Not \(2^{39}\).** | Stevens et al., [ePrint 2009/111](https://eprint.iacr.org/2009/111) |
| General full MD5 CPC | About \(2^{39}\) compression calls; about one day on a quad-core PC in the authors’ implementation | Practical, but a different/later construction from the short rogue-CA row above. | Stevens et al., *Chosen-prefix collisions for MD5 and applications*, IJACT 2(4), 2012; indexed in `source_packs/HASH_20261217.md` |
| Full 64-step preimage | Detailed analysis \(T\approx2^{122.5}\), \(M\approx2^{14}\) | Theoretical; only 5.5 bits below \(2^{128}\). Replaces the report’s older \(2^{123.4}\) record as the current frontier. | Guo, Li, Liu, Wang, Zhang, [ePrint 2026/353](https://eprint.iacr.org/2026/353), EUROCRYPT 2026, DOI [10.1007/978-3-032-25333-0_5](https://doi.org/10.1007/978-3-032-25333-0_5) |

The 2026 MD5 paper has an internal presentation discrepancy: its summary table gives \(2^{122.4}\), while the detailed MD5 analysis gives \(2^{122.5}\). The source pack deliberately adopts the detailed derivation. A review should report that discrepancy rather than silently selecting the smaller headline.

The old Sasaki–Aoki \(2^{123.4}\) preimage result remains valid historical lineage; it is not “wrong,” merely superseded. Its pseudo-preimage cost and large memory must not be carried into a description of the 2026 result.

### 2.2 SHA-1

| Exact goal | Reconciled result | Status and accounting | Primary source |
|---|---|---|---|
| Full 80-step IPC | \(2^{63.1}\) compression calls; about 6,500 CPU-years and 100 GPU-years | Practical SHAttered PDF witness | Stevens et al., [ePrint 2017/190](https://eprint.iacr.org/2017/190), CRYPTO 2017 |
| Improved full IPC and first full CPC | IPC \(2^{61.2}\), CPC \(2^{63.4}\) GPU-normalized SHA-1 equivalents; actual CPC took two months on 900 GTX 1060 GPUs | Practical PGP impersonation witness. Rental estimates were **US$11k IPC / US$45k CPC in the 2020 paper**; actual expenditure was US$75k because of higher GPU prices and preparation time. | Leurent–Peyrin, [ePrint 2020/014](https://eprint.iacr.org/2020/014) |
| Full 80-step free-start compression collision | About \(2^{57.5}\); ten days on 64 GPUs | Practical compression-function witness; **not** a standard-IV SHA-1 hash collision | Stevens–Karpman–Peyrin, [ePrint 2015/967](https://eprint.iacr.org/2015/967), EUROCRYPT 2016 |
| Long-message second preimage, target length \(2^k\) blocks | Approximately \(k2^{n/2+1}+2^{n-k+1}\), abundant memory | Generic narrow-pipe Merkle–Damgård result, not a dedicated full-SHA-1 shortcut | Kelsey–Schneier, [ePrint 2004/304](https://eprint.iacr.org/2004/304), EUROCRYPT 2005 |

The 2019 theoretical CPC estimate in the report should be a **range**, \(2^{66.9}\)–\(2^{69.4}\), depending on near-collision-block assumptions, rather than only \(2^{66.9}\); see [ePrint 2019/459](https://eprint.iacr.org/2019/459). SHA-mbles subsequently supplied the practical \(2^{63.4}\) result.

The supplied 2026 hash pack found no newer primary CPC or full-preimage paper superseding these rows. It specifically declines to promote a 2026 blog’s vague “limited improvements” statement into a cryptanalytic record because it supplies neither a new witness nor a revised peer-reviewed cost accounting.

## 3. Assertion-level corrections and unresolved details

1. **Rogue-CA complexity is wrong (report §2.1, “Short CPC / rogue CA”).** Replace \(2^{39}\) with \(2^{49}\). The \(2^{39}\) figure belongs to the later general CPC work. The three-near-collision-block detail is correct for the rogue-CA construction.
2. **The current best MD5 IPC row is missing.** Add the \(2^{16}\) result from ePrint 2009/111. The historical Wang, Klima, fastcoll, and single-block rows can remain as lineage with their own costs.
3. **The MD5 preimage frontier is stale.** Use \(2^{122.5}\) and \(2^{14}\) memory from ePrint 2026/353, with the \(2^{122.4}\) summary-table caveat. The report’s statement that full preimage resistance remains only marginally below generic search remains true.
4. **SHA-mbles prices are misdated.** The US$45k CPC and US$11k IPC values are 2020 rental-cost estimates, not “projected for 2025.” The actual run cost US$75k. Do not mix actual expenditure, expected rental cost, and compression-equivalent work.
5. **SHAttered’s second phase is about 100 GPU-years in the primary abstract.** “100–110 GPU-years” is a reasonable source-pack range, but 100 is the directly confirmed abstract value. Its \(2^{63.1}\) figure is total attack effort, not generic \(2^{80}\) birthday work.
6. **The 2019 CPC estimate needs its upper end.** Use \(2^{66.9}\)–\(2^{69.4}\), not a single lower-bound-like number.
7. **The second-preimage formula should retain the \(+1\) in \(2^{n-k+1}\).** The report’s approximate table hides a factor of two; use the primary formula when presenting exact exponents. This is a long-message generic attack and does not contradict the absence of a dedicated full-SHA-1 preimage break.
8. **Single-block MD5 CPC \(2^{53.2}\) is not independently confirmed by the supplied pack or the ePrint 2009/111 abstract.** The abstract confirms a practical single-block CPC construction and example, but not that exponent in the checked text. Keep the exponent marked unverified rather than citing it as reconciled.
9. **The report’s broad protocol and HMAC boundaries remain supported.** Collision resistance failures do not by themselves yield standard-model HMAC-MD5/HMAC-SHA-1 key recovery or forgery. Conversely, secret-prefix length extension and collision-sensitive protocol uses are separate issues. A full free-start result is not a full hash collision.
10. **CA serial-number randomization is not a universal CPC countermeasure.** It mitigates the particular predictable-certificate issuance scenario; CPC itself is defined for arbitrary prefixes and does not inherently require predictable serial numbers.
11. **“No meaningful rotational/integral/rebound results” and similar absence statements are recollection-bounded.** They were not established by the supplied 2026 retrieval and should not be promoted to exhaustive negative claims.
12. **The many `[V]` historical exponents, step counts, tool capabilities, standards transitions, and code-release statements remain unreconciled unless listed above.** In particular, this review does not certify the reduced-step MD5/SHA-1 preimage table, all old GPU-day estimates, HashClash feature history, HACL* scope, or current Git/OpenSSH/OpenSSL defaults.

## 4. Cost-accounting rules that must survive any rewrite

- **Compression calls are not universal wall time.** Early aborts, neutral bits, boomerangs, partial-step evaluation, GPU normalization, memory traffic, and birthday-phase storage change the meaning of a “compression equivalent.”
- **Separate IPC, CPC, free-start, and preimage costs.** A \(2^{57.5}\) free-start compression collision is not cheaper evidence of a standard-IV hash collision in the same model, and a CPC includes birthday plus near-collision phases.
- **Separate expected work from a particular run.** SHAttered and SHA-mbles each have modeled compression work, actual hardware/time, and financial cost; none substitutes for the others.
- **Include memory and data.** This matters especially for generic long-message second-preimage attacks and CPC birthday phases. “Small memory” must be stated per row, not inferred from a low time exponent.
- **Do not compare quantum query counts directly with classical attack work.** qRAM, depth, classical memory, and parallel collision-search accounting remain distinct.
- **A SAT/SMT witness is not a proof of the encoding.** Recompute the collision from the original MD5/SHA-1 specification. UNSAT, optimality, and exhaustive-family claims need separate certificates.
- **Record search and verification separately.** DRAT/LRAT/XLRUP/VeriPB checking can be expensive and is not automatically included in solver time.

For current solver pins, the supplied solver pack identifies CaDiCaL 3.1.1, Kissat 4.0.5, and CryptoMiniSat 5.18.1. CaDiCaL supplies IPASIR-UP and DRAT/LRAT, with LIDRUP/LIDRUPE for incremental proofs. Kissat remains non-incremental. CryptoMiniSat supports CNF+XOR and now uses XLRUP, not the report’s generic older DRAT/FRAT assumption. MaxSAT optimality needs an optimality certificate; a good incumbent or solver-printed `OPTIMAL` alone is insufficient.

Zaikin’s 2026 *Constraints* paper (DOI [10.1007/s10601-025-09383-0](https://doi.org/10.1007/s10601-025-09383-0)) reports SAT/cube-and-conquer inversion of **29-step MD5 and 24-round SHA-1 compression functions**. These are reduced compression-function inversion results, not new full-hash collision or full-preimage records, and must not be used to alter the tables above.

## 5. Deduplicated and reprioritized research leads

The explicit-carry/difference-channel and external-propagation ingredients are no longer clean novelty claims. Alamgir–Nejati–Bright’s [arXiv:2406.20072](https://arxiv.org/abs/2406.20072) already uses CaDiCaL/IPASIR-UP, bitsliced multi-addend addition with carries, and explicit differential variables for SHA-256. Goldzweig’s 2026 38-step SHA-256 preprint uses CaDiCaL with an external exact-carry propagator. Those results do **not** publish the proposed MD5/SHA-1 DV-specific system, but they remove the broad “not previously published” framing.

The following ranking retains only residual value after merging overlapping mechanisms and downgrading reproduction to engineering rather than new cryptanalysis. All gates and predictions remain **[pcc:unverified]**.

| Rank | Original lead(s) | Disposition and residual question |
|---:|---|---|
| 1 | **L4 — pathcheck** | Keep first as infrastructure. The defensible residue is an independent, stable certificate schema plus a versioned public-artifact corpus, not the unsupported absolute claim that no comparable verifier exists. Recompute hashes independently, record exact IV/block/feed-forward conventions, and treat inability to reconstruct a path as an unresolved classification result rather than automatically a new finding. |
| 2 | **L2 — controlled encoding benchmark** | Keep as the cheap selector before any large solver campaign. Its value is matched MD5/SHA-1 instances and independent model checking, not a claim that carry-aware encodings are new. Include 2024/2026 programmatic-SAT baselines, current proof formats, censored runs, and measured verification costs. |
| 3 | **L1 + L3 — MD5/SHA-1-specific optimization and propagation** | Merge into one lead. Remove duplicated explicit differential variables, generic carry propagation, and generic IPASIR-UP novelty. The residual research question is whether a **cost-model-aware MaxSAT objective plus DV/local-collision propagation and sound cross-instance clause reuse** improves on published HashClash/DC&R and modern programmatic-SAT baselines on identical MD5/SHA-1 boundaries. Cross-DV clauses are reusable only when valid for the shared hard constraint set; learned clauses from one instance are not automatically lemmas of another. |
| 4 | **L5 — GPU near-collision reproduction and calibration** | Keep as reproduction/engineering, not a new attack. Public CUDA near-collision code already exists. Calibrate against it and publish stage pass rates, memory traffic, preparation, early-abort conversion, failures, and named hardware. The predicted 8× GTX 970 rate and 40-GPU-day budget are unsupported until measured. |
| 5 | **L6 — CPC phase calibration** | Keep only as an open measurement/replay model. Birthday/near-collision tradeoffs are already in the 2007/2009 and 2019/2020 literature. Charge birthday storage, table accesses, restarts, near-collision generation, and verification separately. Do not extrapolate an MD5 fit to SHA-1 without independently measured SHA-1 stage constants. |
| 6 | **L7 — family enumeration / md5dc** | Retain last and narrow sharply. Counter-cryptanalysis and known-family detection are published; only a explicitly bounded enumeration and independently tested coverage claim remain. A \(2^{-60}\) false-positive statement cannot be called “measured” from \(2^{36}\) random blocks plus extrapolation. The claim that a one-word \(m_0\) difference is trivially impossible is not a valid control without proof: later state/message interactions cannot be dismissed merely because \(m_0\) enters first. Family completeness must be limited to the stated search space and cost model. |

**Removed as standalone novelty:** generic explicit carry/difference variables, generic external carry propagation, generic neutral-bit/boomerang GPU search, and the already-published CPC phase tradeoff. They remain components or baselines, not new Mythos mechanisms.

## 6. Sources checked

Primary coordination material:

- `source_packs/HASH_20261217.md`, especially §§1–2 and §6 items 4 and 8.
- `source_packs/SOLVERS_20261217.md`, especially current releases, proof formats, programmatic SAT, reduced compression inversion, and reproducibility cautions.
- `source_packs/PRIMARY_CHECKS_20261217.md`, especially its abstract-level verification boundary.
- `prompts/COMMON.md` and `prompts/LEGACY_MD5_SHA1.md`.

Direct primary records checked during this review:

- [ePrint 2009/111](https://eprint.iacr.org/2009/111) — rogue-CA \(2^{49}\), IPC \(2^{16}\), three near-collision block pairs.
- [ePrint 2017/190](https://eprint.iacr.org/2017/190) — SHAttered work and practical status.
- [ePrint 2019/459](https://eprint.iacr.org/2019/459) — theoretical CPC range.
- [ePrint 2020/014](https://eprint.iacr.org/2020/014) — SHA-mbles costs, actual expenditure, and PGP witness.
- [ePrint 2026/353](https://eprint.iacr.org/2026/353) — 2026 MD5/SHA-2 MITM lineage and publication status.
- [arXiv:2406.20072](https://arxiv.org/abs/2406.20072) — prior programmatic-SAT mechanism and its modified-IV 38-step scope.

Metadata and abstract checks do not independently validate derivations, witness bytes, or full-scale experiments. This review therefore changes the evidence labels and research priorities; it does not mint a verified attack, implementation, measurement, or absence claim. [pcc:unverified]
