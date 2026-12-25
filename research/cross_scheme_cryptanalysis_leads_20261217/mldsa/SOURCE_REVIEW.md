# Source review — ML-DSA / Dilithium

**Review date:** 2026-12-17  
**Original reviewed:** [`MYTHOS_REPORT.md`](MYTHOS_REPORT.md), left unchanged  
**Reconciliation sources:** [`../source_packs/PQ_20261217.md`](../source_packs/PQ_20261217.md), [`../source_packs/SOLVERS_20261217.md`](../source_packs/SOLVERS_20261217.md), and [`../source_packs/PRIMARY_CHECKS_20261217.md`](../source_packs/PRIMARY_CHECKS_20261217.md); lane prompts [`../prompts/MLDSA.md`](../prompts/MLDSA.md) and [`../prompts/COMMON.md`](../prompts/COMMON.md).

This is a literature and scope review, not independent attack verification. Source-pack readings are author/abstract/table-level evidence and remain **[pcc:unverified]**. No experiment, benchmark, proof, or PCC claim is made here.

## 1. Bottom line

The original report's core distinction remains correct: the supplied sources identify **no general full-standard structural key recovery or forgery attack** against FIPS 204 ML-DSA-44/65/87 in the ordinary black-box model. The strongest 2026 developments are instead:

- concrete implementation attacks using one noisy mask bit, accepted/rejected signing trials, horizontal power leakage, key unpacking, or faults; [pcc:unverified]
- proof/model clarifications showing that rejection sampling protects distributions of honestly accepted signatures, not leaked or rejected trials;
- attacks on threshold proposals or earlier Dilithium versions that **do not transfer** to final single-party ML-DSA;
- asymptotic lattice algorithms whose own scope gives no standardized-parameter concrete improvement.

The original mathematical baseline should not be overwritten with ML-KEM numbers. The supplied 139.5-bit coded-dual and approximately 1-bit structure-aware hybrid figures are stated for **Kyber/ML-KEM**, not ML-DSA. They motivate a refreshed ML-DSA estimator review but do not establish an ML-DSA-44/65/87 cost.

## 2. Wrong, outdated, or overbroad claims

| Original location | Review disposition |
|---|---|
| §2.2 T1 and §3.3 rejection-sampling discussion | The algebra about the `z` rejection interval can be retained for honestly generated accepted signatures, but “no key leakage known” is outdated. ePrint **2026/056** reports ML-DSA-44 accepted/rejected-trial templates in hedged mode, challenges in **96 traces** and key recovery in about **300 traces** on Cortex-M4, using public templates and no clone device. Rejection independence does not sanitize leakage from rejected trials. |
| §3.3 “nonce bias … statistical averaging needs 10^8–10^9 signatures” and L4 novelty | Too categorical and no longer a frontier estimate. ePrint **2026/580** reports feasibility from one noisy bit of `y` per signature, leakage indices 4 or 5, bit error up to 0.49, and a favorable noise-free case below **1,000 signatures**. ePrint **2026/2091** reports a noise-free timing/ILWE average reduction from **139 million to 2.25 million signatures**, still not a small-data universal attack. These replace the original speculative signature thresholds as baselines. |
| L3/L4 claimed novelty for noisy/inequality mask-hint solving | Superseded. Integer-LWE/Concealed-ILWE and soft belief propagation are now required baselines, building on PKC 2025 ePrint **2025/820** as well as the 2026 papers. CP-SAT/MaxSAT remains useful only if it beats those complete pipelines, not merely least squares or generic LLL. |
| L5 claim that an exhaustive hedged rejection-check map is unexplored | Novelty is narrowed by ePrint **2026/2567**: hedged `z`-norm or second-rejection-check skips recover full `s1` against the evaluated third-check-protected implementation, and sign-then-verify alone misses one evaluated path. The original H5a is therefore partially confirmed by literature rather than a new hypothesis. |
| §2.2 implementation frontier | Add ePrint **2026/1904** (ACM CCS 2026): ML-DSA-87 horizontal power analysis reusing ephemeral `y` across matrix rows, **4 traces unprotected** and at most **90 traces first-order masked**. Also add ePrint **2026/2643**: ML-DSA-65 non-profiled single-trace secret-key unpacking with ISD correction under a **2^70 Zq-operation** budget and 99% reported success. The latter is not “one trace and negligible computation.” |
| §2.2 S1 and deterministic/hedged discussion | Retain deterministic DFA results, but add ePrint **2026/1344**: one faulted signature plus public information can identify the intended glitch and recover enough material to forge for **deterministic ML-DSA challenge sampling only**. Do not generalize it to hedged signing. |
| §2.1 M15 challenge costs | The wording conflates collision and preimage costs. Classical generic preimage is about `2^(2λ)` and classical collision about `2^λ`; Grover preimage is about `2^λ`, while generic quantum collision uses a different exponent/model. Challenge entropy is not itself a proof of those costs for ML-DSA forgery. State the attack goal explicitly. |
| §2.3 V5 | “Expanded-sk tampering … signer outputs failing signatures” is too universal. Some inconsistent `s2`/`t0` values can instead produce accepted but faulty signatures and thereby create leakage. Treat expanded-secret-key tampering as implementation/API-specific, not a required FIPS behavior. |
| §3.1 mathematical “nothing below baseline” | Still supported at the supplied full-standard structural level, but do not use it to deny cost-model changes for other module-LWE schemes. No supplied source gives a new concrete ML-DSA coded-dual or structure-hybrid number. |
| L3 “certificate” and support gate `≥ N* signatures required at measured SNR` | Overclaim. A successful solver curve gives an observed sufficient attack threshold under a model, not a generally necessary lower bound. The proposed Fano expression must account for all leaked variables per signature, conditioning on public `c,z,pk`, adaptivity, and dependence; per-coefficient mutual information alone does not certify computational infeasibility. Rename outputs “modeled/observed thresholds,” not security certificates. |
| L6 kill rule “irreproducible as described” after a 3× miss | Too strong. A failed reimplementation establishes non-reproduction on that target/build/model, not that the literature paper is invalid. Preserve exact target and leakage differences and record the attempt as censored or failed. |
| M4/M5 bibliographic identifiers and older trace/fault rows marked `[verify]` | The supplied packs do not resolve every legacy identifier or count. Keep them explicitly unresolved rather than guessing. No original numeric legacy claim is promoted by this review. |

## 3. Protocol and proof/model boundaries

Three distinctions are mandatory:

1. **Earlier Dilithium is not final ML-DSA.** ePrint **2026/2258** describes Q2 superposition key recovery for earlier Dilithium versions, but its authors state that NIST-process changes preclude the attack against final ML-DSA.
2. **Threshold protocols are not FIPS 204.** TALUS-MPC (ePrint **2026/1386**) broadcasts invertible `A`-images and has a removed rejection check; its passive share/nonce recovery is not an ML-DSA break. Threshold ML-DSA/Mithril fault replay (ePrint **2026/2566**) likewise produces FIPS-204-valid forgeries through a threshold-protocol failure, not single-party key recovery.
3. **Black-box assumptions do not include side information.** MLWE/MSIS/SelfTargetMSIS ROM/QROM analyses do not cover mask bits, rejected trials, power traces, skipped checks, faulty challenges, or cross-session nonce replay. Hedged signing mitigates deterministic-fault classes but is not a side-channel defense.

The FSwA proof-repair discussion in the original remains relevant. No supplied 2026 result turns those proof repairs into a full-standard forgery.

## 4. Asymptotic lattice results: no concrete ML-DSA impact

The same source-pack cautions apply here:

- ePrint **2026/2386** and **2026/2420** concern growing LWE/MLWE families in specified modulus/error/sample regimes and explicitly disclaim standardized-parameter concrete reductions.
- The structured-module quantum quasi-polynomial algorithm is explicitly galactic; its ML-KEM-512 illustration requires lattices of rank above **2^10400** and gives no unstructured-LWE subexponential consequence. The 2026/3153 exponent audit does not change that applicability conclusion.
- Known-Covariance Ring/Module-LWE (ePrint **2026/3290**) is a decision result for an augmented assumption, not ordinary ML-DSA key recovery.

These works must not be used to lower the original Core-SVP rows. Conversely, the original Core-SVP rows are not full gate/RAM costs: preserve classical/quantum, capacity/access, depth, success, and preprocessing disagreements.

## 5. Updated implementation frontier and charged costs

A meaningful comparison must charge signature-oracle queries, accepted and rejected trials, profiling traces/device access, attack traces, faults, acquisition wall time, verification queries, offline operations, memory, and success probability separately.

| Result | Exact scope and baseline to retain |
|---|---|
| ePrint 2026/580 | All ML-DSA sets; one noisy bit of `y` per signature; ILWE/Concealed-ILWE; leakage indices 4/5, BER up to 0.49; favorable noise-free case below 1,000 signatures. |
| ePrint 2026/2091 | Timing-derived one-bit mask leakage and soft BP; noise-free average **2.25 million** signatures, improved from 139 million. Large-data result, not universal practical recovery. |
| ePrint 2026/1904 | ML-DSA-87 unprotected/first-order masked; horizontal reuse across rows; **4 / at most 90 traces**, respectively. |
| ePrint 2026/056 | ML-DSA-44 hedged, accepted and rejected trials, public templates/no clone; **96 traces for challenges, about 300 for key** on Cortex-M4. |
| ePrint 2026/2643 | ML-DSA-65 key unpacking; one non-profiled trace plus ISD correction, **2^70 Zq operations**, 99% reported success. |
| ePrint 2026/1344 | Deterministic-only challenge-sampling fault; one faulted signature plus public data. |
| ePrint 2026/2567 | Hedged rejection-check skips; full `s1` recovery on evaluated implementations; sign-then-verify alone insufficient on one path. |

These results strengthen, rather than weaken, the original report's conclusion that implementation security is the active frontier. They do not contradict ML-DSA's black-box mathematical security.

## 6. Revised lead ranking

Only still-useful leads are ranked. The original standalone L3 “certification curves” and L6 accounting benchmark are folded into stronger measured/solver leads; their lower-bound and novelty claims are not retained.

### R1 — Adversarial FIPS 204 conformance and API replay (retains original L1)

- **Charged baseline:** reference FIPS 204 behavior and ACVP agreement, with implementation/build versions, valid/invalid verification queries, signing queries, and wall time recorded separately. Context length, HashML-DSA, ExternalMu, and expanded-key behavior must be labelled standardized interface, protocol option, or implementation extension.
- **Smallest check:** malformed hints and canonical-`z` boundaries, then context/prehash domain separation and cross-parameter keys. Positive valid-ACVP and negative flipped-challenge controls remain mandatory.
- **Support:** every divergence maps to a normative algorithm line or an explicitly documented API choice and reproduces on pinned builds.
- **Kill:** retire a corpus family only after adequate coverage and version review; zero divergence is a conformance result, not proof of implementation security. Do not require expanded-secret-key consistency where the standard does not expose that API.

### R2 — Cost-separated replication of current leakage results (merges original L3/L6)

- **Charged baselines:** **4/90 traces** for ML-DSA-87 unprotected/first-order masked; **96/300 traces** for ML-DSA-44 challenges/key with rejected trials; one trace plus **2^70 operations** for ML-DSA-65 unpacking; **2.25 million** noise-free timing signatures. Include acquisition, profiling, rejected-trial access, offline work, and success in every row.
- **Support:** reproduce at least one result on the same target class or clearly establish a different-target outcome with the complete cost vector and confidence intervals.
- **Kill:** stop ranking an attack archetype on a target after a documented failed port; label it non-reproduced there, not “irreproducible as described.” Do not convert measured sufficient thresholds into necessary-security lower bounds.

### R3 — Noisy-mask solver benchmark against ILWE/Concealed-ILWE (revises original L4)

- **Charged baselines:** ePrint 2025/820, 2026/580, and 2026/2091, including soft BP, signature count, BER, leakage index, offline operations, and success. Compare CP-SAT/MaxSAT/ILP to those pipelines, not only HiGHS or LLL-with-hints. Pin solver versions and proof formats from the solver pack; a MaxSAT incumbent is not an optimality proof. [pcc:unverified]
- **Smallest check:** the same one-bit `y` leakage distribution and BER on one parameter set, with equal signature and compute budgets for every solver.
- **Support:** a preregistered improvement in full charged cost at equal recovery probability, or a new feasible BER/leakage-index regime independently checked against the original `z=y+cs1` equations.
- **Kill:** abandon the SAT/MaxSAT branch if it fails to beat the matched ILWE/BP and ILP baselines on toys and one full-size encoding, or if proof/checking and signature acquisition erase the claimed gain. Keep the best-performing non-SAT method as the result.

### R4 — Focused hedged fault-propagation matrix (retains original L5 with reduced novelty)

- **Charged baselines:** deterministic 2026/1344 and hedged 2026/2567, plus legacy S1/S3/S5 positive controls. Charge faults, faulty signatures, verification queries, correction searches, and offline work separately.
- **Support:** a source-mapped matrix that reproduces published rejection-check skips and identifies any additional exploitable class with a working recovery, while distinguishing full verification from hash-only re-checks.
- **Kill:** if positive controls fail, fix the model before interpreting negatives. If the complete matrix adds no class beyond 2026/2567 and legacy work, publish the coverage matrix and close the search for new classes; “safe” cells remain non-proofs.

### R5 — Conditional `w`-leakage identity and solver check (retains original L7, lower priority)

- **Charged baseline:** direct `y`/unpacking attacks above and DDGR modular-hint solving; include number of signatures, leaked bits, wrap variables, offline lattice/solver cost, and success. The identity `w-r ≡ c(s2-t0)` and the `s1` recovery route are algebraic/model statements, not a demonstrated physical leak.
- **Support:** validate exact-LSB thresholds and key recovery in simulation, then identify a measured intermediate that actually supplies the assumed bits before promoting an attack claim.
- **Kill:** fold into R2/R3 as a model if DDGR/ILWE matches it at all tested noise levels or no plausible measured `w` leakage is found. A full-`w` simulation alone is only a correctness control.

### R6 — ML-DSA-specific lattice calibration (retains original L2, no imported speedup)

- **Charged baselines:** Dilithium's primal MLWE and MSIS estimates under one declared Core-SVP/gate/RAM ledger, matched flattened-LWE instances, and any ML-DSA-specific coded-dual/hybrid calculation that can be sourced. Do **not** substitute ML-KEM's 139.5-bit or 1-bit figures.
- **Support:** preregistered success-versus-β curves with full-`t` and `t1`-only instances, confidence intervals, memory and preprocessing charged, and explicit heuristic extrapolation.
- **Kill:** stop at the feasible scale if the budget is exhausted and report censoring. A null automorphism result closes only that tested mechanism and scale; it never “certifies” full ML-DSA or excludes module-hybrid advantages.

**Not ranked:** standalone Fano-based “required-signature certificates,” attacks specific to TALUS/Mithril, deterministic-only fault work presented as hedged ML-DSA, and asymptotic algorithms that disclaim concrete standardized-parameter impact.
