# Direct primary-source checks

Checked by the coordinating session on 2026-12-17. These checks confirm bibliographic records and abstract-level claims only; they are not independent attack verification and remain `[pcc:unverified]`.

| Source | Directly confirmed scope and caution |
|---|---|
| [Goldzweig, ePrint 2026/2913](https://eprint.iacr.org/2026/2913) | Preprint claims a standard-IV 38-step SHA-256 collision. The abstract gives expected `2^54.8` reduced-compression calls but separately excludes `2^57.5` table accesses, 7.4 GB tables, 52,300 vCPU-hours of fixed-state preparation, and reports a 53-GPU-hour search finishing at about 10% of expected work. Do not headline the compression count as total attack cost. |
| [Porechna et al., arXiv:2611.38903](https://arxiv.org/abs/2611.38903) | A heuristic, unexecuted 39-step SHA-256 attack estimates about `2^98.7` compression-equivalents with one MiB and explicitly says no collision was found. The same abstract gives about `2^101` for 39-step SHA-512. It is not comparable to a practical witness without charging all assumptions and work. |
| [Strenzke, ePrint 2026/2635](https://eprint.iacr.org/2026/2635) | Preprint describes multi-target second-preimage attacks on SHA-256/SHA-256/192 message hashing in HSS/LMS and XMSS. It reports about `2^166`/`2^156` for full SHA-256 in the stated signature/message regimes and about `2^153` for SHA-256/192; SHAKE256 sets are unaffected by this mechanism. These are theoretical preprint estimates, not demonstrated forgeries. |
| [Vedenev, ePrint 2026/1747](https://eprint.iacr.org/2026/1747) | Revised preprint claims heuristic key recovery from essentially one hold-out distinguisher run, with small TII challenge witnesses and estimated `2^90`–`2^101` bit operations for Classic McEliece excluding memory access. Full standardized-size recovery was not demonstrated and heuristic rank assumptions remain part of the claim. |
| [NIST statement, 2026-12-03](https://www.nist.gov/pqc/nist-statement-implications-recent-research-cryptographic-security) | NIST says it remains confident in its PQC standards while urging accelerated migration and re-evaluation of quantum-vulnerable algorithm timelines. The statement does not claim that ML-KEM or ML-DSA has been broken. |
| [HQC specification v5.1, 2026-11-09](https://pqc-hqc.org/doc/hqc_specifications_v5.1.pdf) | PDF SHA-256 `45be0bc16b6a44836a5f6d9f7bafbaf39e368d0bceac6aa1fea64d1320471b2f`. The changelog increases `ω` by one for HQC-1/3/5 and `ωr` by one for HQC-1/5. Table 8 confirms `n=17,669/35,851/57,637`, `ω=67/101/132`, and `ωr=ωe=76/114/150`. Version 5.1 remains the team specification, not a finalized FIPS. |

## Retrieval boundary

The independent source packs in this directory provide much broader coverage. A successful metadata or PDF-text fetch verifies that the source exists and supports the abstract/table-level characterization above; it does not validate derivations, witness files, or full-scale experiments.
