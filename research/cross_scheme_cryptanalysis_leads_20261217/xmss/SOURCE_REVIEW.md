# XMSS / LMS / SLH-DSA source review

**Review date:** 2026-12-17  
**Object reviewed:** [`MYTHOS_REPORT.md`](MYTHOS_REPORT.md)  
**Review basis:** the lane prompt and `prompts/COMMON.md`; `source_packs/HASH_20261217.md`, `source_packs/SOLVERS_20261217.md`, and `source_packs/PRIMARY_CHECKS_20261217.md`.

This is a documentation-only reconciliation. The supplied primary checks establish bibliographic and abstract/table-level scope, not independent attack verification. In particular, the 2026 ePrint/arXiv results below remain preprint author claims. No experiment was run and no PCC claim is made.

## 1. Bottom line after reconciliation

No general black-box forgery of a correctly implemented, correctly state-managed standardized XMSS/LMS/SLH-DSA deployment is supplied by the reviewed sources. That conclusion has important qualifications:

- **The original's claim that long-message Merkle–Damgård attacks are irrelevant at standardized sizes is wrong.** A 2026 preprint gives theoretical multi-target second-preimage attacks against SHA-256-based LMS/HSS and XMSS with concrete signature-count, message-length, and storage regimes.
- **Generic distinct-function multi-target bounds are not the whole concrete-security story.** The new mechanism exploits SHA-256 message hashing/Merkle–Damgård structure across signatures and potentially keys; it is not a contradiction obtained by simply dividing \(2^n\) by a target count.
- **SHAKE256 parameter sets are specifically unaffected by that mechanism.** It must not be described as a uniform LMS/XMSS break or as an attack on SLH-DSA.
- **Security-proof improvements are not attacks.** New 2026 analyses recover bits for SLH-DSA and give exact ROM results in specified models.
- **Fault and side-channel prior art is broader than the original reports.** WOTS checksum faults, Rowhammer/fault post-processing, and a 2026 practical SLH-DSA-SHAKE power-analysis preprint materially change the novelty assessment of the proposed leads.

Reduced-step/round SHA-2/SHA-3 results remain attacks on underlying primitives, not signature forgeries. Conversely, the new long-message structural attacks are full-SHA-256 construction-level analyses and must not be dismissed as reduced-round hash cryptanalysis.

## 2. New multi-target and long-message results

### 2.1 Strenzke, ePrint 2026/2635 — theoretical preprint

The source pack and direct abstract check report the following. These are estimated second-preimage costs, **not demonstrated forgeries**, and they await independent cryptanalytic review.

| Exact target / regime | Reported cost and storage | Distinction that must be preserved |
|---|---|---|
| **SHA-256/192 LMS/HSS and XMSS, multi-target second preimage** | Optimum merges \(2^{41}\) signatures; \(T\approx2^{152.9}\) compression calls versus nominal \(2^{192}\), with about \(2^{41}\) digest targets plus diamond storage. | Any message length; signatures may span keys. This is not generic \(2^{192}/p\) accounting and not a practical attack. |
| **Full SHA-256 LMS/HSS and XMSS, multi-target second preimage** | With \(2^{64}\) signatures: \(T\approx2^{166.3}\) for messages up to 4 GiB and \(T\approx2^{155.9}\) at the formal maximum message length. Target table about \(2^{90}\) entries (\(\approx2^{95}\) bytes) for the 4-GiB case and about \(2^{102}\) entries for the maximal case. | Message length and enormous storage are part of the attack, not optional footnotes. The two exponents are different regimes. |
| **Single-signature SHA-256 long-message second preimage** | \(2^{236}\) for a 64-MiB message, \(2^{230}\) for 4 GiB, and \(2^{201}\) at the formal maximum length. | Kelsey–Schneier-style single-target cases; do not mix them with the multi-target exponents above. |
| **SHAKE256 LMS/HSS and XMSS sets** | Unaffected by this mechanism in the preprint's scope. | No corresponding SHAKE256 cost or break is asserted. |

Primary source: Strenzke, [ePrint 2026/2635](https://eprint.iacr.org/2026/2635), **preprint**.

Required corrections to the original:

1. §2.2's MD row calling long-message second preimage “irrelevant at standardized sizes” must be rejected.
2. §2.3/§3's blanket statement that hash-level cryptanalysis is irrelevant to standardized signature security today is too broad.
3. The generic table's “distinct functions ⇒ no \(p\)-gain” remains a useful model-level baseline, but cannot be used to deny structured cross-signature attacks.
4. Any MTCAL-style ledger must add message-length expansion, diamond/target-table construction, cross-key signature merging, memory access, and second-preimage verification as separate rows. The nominal output size alone is insufficient.

### 2.2 LMS concrete proof/model gap

Guo–Cheng–Preneel–Wang, [ePrint 2026/2624](https://eprint.iacr.org/2026/2624), **preprint**, gives forgery constructions showing that Katz/Fluhrer random-oracle bounds do not directly apply to concrete Merkle–Damgård/Davies–Meyer SHA-256. Its ideal-cipher bounds are approximately:

- M32: \(256-\log_2\widehat B\);
- M24: \(\min\{192-\log_2\widehat\Gamma,\ 256-\log_2\widehat B\}\).

The paper describes exact guarantees as still unknown. This is a proof/model issue and theoretical analysis, **not a practical LMS forgery**. The original §2.1 table should therefore not present older ROM/QROM bounds as automatically concrete for standardized SHA-256 compression.

## 3. SLH-DSA and XMSS security results that are not attacks

| Result | Exact scope | Consequence for the original |
|---|---|---|
| Do et al., [ePrint 2026/632](https://eprint.iacr.org/2026/632) | Conjecture-free SM-openPRE/SM-PRE analysis avoids assumed SM-DSPR and limits degradation to practically revealed targets; recovers up to **18 classical or 9 quantum bits** versus NIST's loose evaluation. **Preprint.** | This improves a security analysis. It does not weaken SLH-DSA and must not appear in an attack frontier. MTCAL must distinguish loose parameter-evaluation formulas from tighter proof-derived estimates. |
| Kudinov–Wagner–Wambsgans, [ePrint 2026/2626](https://eprint.iacr.org/2026/2626) | Lean-checked ROM analysis: two **custom XMSS examples with \(n=128\), lifetime \(2^{32}\)** have 122–127-bit strong unforgeability depending on query accounting, with matching attacks; SLH-DSA-128s has a tight **127-bit** strong-unforgeability result. **Preprint with Lean artifact.** | Custom XMSS examples are not RFC 8391 parameter sets. SLH-DSA-128s's 127-bit result is model- and goal-specific and must not be confused with the original table's approximate 133-bit parameter-evaluation number or with NIST category gate cost. |
| *Completing the Chain*, [ePrint 2026/134](https://eprint.iacr.org/2026/134) | Formally verified Jasmin XMSS/XMSS\(^{MT}\) implementations linked to EasyCrypt security proofs. | Verification, not cryptanalysis. It weakens any broad novelty claim about first formally checked XMSS work, but does not itself model crash/replica state reuse. |

The SPHINCS+ submission category-5 SHA-256 attack should also be stated precisely: about \(2^{217.4}\) compression equivalents with \(2^{64}\) genuine signatures against the submitted 256s/256f sets, theoretical, Perlner–Kelsey–Cooper, [ePrint 2022/1061](https://eprint.iacr.org/2022/1061), PQCrypto 2022. FIPS 205's SHA-512 changes for category 3/5 SHA2 \(H_{\rm msg}\), PRF\(_{\rm msg}\), \(H\), and \(T_\ell\) address that submitted-set mechanism; they are not a blanket proof against future structural attacks.

## 4. Fault and side-channel reconciliation

### WOTS checksum faults

Genêt et al., [ePrint 2023/1572](https://eprint.iacr.org/2023/1572), reports that faulting **signing or verification** can yield existential or universal forgery through WOTS checksum faults in LMS, XMSS, and SPHINCS+. This is an implementation/physical attack class, not reduced-hash cryptanalysis. It is missing from the original's fault table and must be included in any checksum/SAT or robustness experiment.

### SLasH-DSA

SLasH-DSA, [arXiv:2509.13048](https://arxiv.org/abs/2509.13048), is a **Rowhammer/fault attack with computational post-processing**, not a SAT/SMT attack. The supplied pack does not provide enough detail to assign it a new exact parameter/cost row, so none is invented here. Its existence defeats a broad claim that the proposed fault-injection matrix is unexplored territory without a narrower comparison.

### SLH-DSA-SHAKE non-profiled power analysis

Carrera Rodriguez et al., [ePrint 2026/2584](https://eprint.iacr.org/2026/2584), **preprint**, analyzes all SHAKE parameter sets and reports:

- an average of **280–559 signatures**;
- residual exhaustive search under **45 minutes on 72 cores**;
- full seed recovery enabling universal forgery;
- both simulation and a **32-bit MCU experiment**.

This is a practical side-channel author result, not a mathematical SLH-DSA break. It substantially undermines original L7's novelty: simulating SHAKE address-driven leakage and predicting easier recovery is no longer an unexplored direction. Any follow-up must compare against this exact non-profiled attack, signature counts, residual search, device, and verification outcome rather than present a generic CPA simulation as new.

## 5. Standards and tooling updates

- Additional LMS/HSS SHA-256/192 and SHAKE256 parameter sets are now anchored by [RFC 9858](https://www.rfc-editor.org/rfc/rfc9858), not left as an unresolved post-cutoff query.
- [SP 800-230 IPD](https://csrc.nist.gov/pubs/sp/800/230/ipd) is **initial public draft only** at the cutoff. It specifies six limited-use SLH-DSA sets capped at \(2^{24}\) signatures per key and is not approved for general-purpose use. The original's bounded-use discussion must preserve that status.
- FIPS 205 remains the standardized SLH-DSA anchor: SHA2/SHAKE × 128/192/256 × small/fast. Pure and pre-hash goals remain distinct.
- No comparable direct SAT/SMT break of standardized XMSS or SLH-DSA was located in the supplied solver search. This is a bounded retrieval result, not evidence of absence.

## 6. Unsupported or misleading original claims flagged

1. **Long-message attacks are irrelevant at standardized sizes (§2.2/§2.3): contradicted** by ePrint 2026/2635's explicit standardized SHA-256 LMS/XMSS analysis. [pcc:unverified]
2. **Hash-level cryptanalysis is irrelevant to signature security today (§2.3/§3): contradicted as a blanket statement.** Reduced-round primitive results remain non-transferable, but full-SHA-256 message-hashing structure now matters in the stated theoretical regimes.
3. **All exact reuse-forgery exponents and per-chain formulas (§1.3, §2.2, §3): unsupported estimates.** The supplied source supports catastrophic two-message reuse qualitatively, not the report's \(2^{36}/2^{21}/2^{52}\) numbers or checksum adjustments. They require exact dynamic programming and independent verification.
4. **SK.prf-leak costs (§2.2/L2): unsupported derivation.** The \(2^{63}\) online/\(2^{37}\) setup figures are hypotheses for a specified leakage and adaptive-query model, not established SLH-DSA security facts.
5. **MTCAL's predicted 30-bit qRAM-truncation loss and changed quantum ordering (L1): unsupported.** The FORS predicate's qRAM/depth costs need an explicit attacker algorithm, not just a truncated probability sum.
6. **“Index leakage is harmless” (L2): overbroad.** At most a theorem can cover a precisely defined leakage model; it is not a universal implementation guarantee.
7. **“No public exact-verification toy forgeries” and “no public harness” (§3/§4/L5): bounded absence assertions only.** The source packs do not prove these absences.
8. **“Stateless SLH-DSA is strictly worse” under faults (L6): overgeneralized.** Cached upper-layer XMSS\(^{MT}\) signatures may prevent one grafting condition, but do not imply immunity to checksum faults, side channels, state reuse, or every root-computation fault model.
9. **L3(A)'s Monte-Carlo support gate is not resource-consistent.** Obtaining \(10^4\) successes at probability about \(2^{-36}\) would require roughly \(2^{49.3}\) trials, far beyond the report's small brute-force illustration. Exact enumeration at reduced parameters must replace that gate.
10. **SHA-256 SAT inversion prior art in L3(B) is incomplete.** Zaikin's 2026 work reports 19-step SHA-256 **compression inversion**, while programmatic SAT collision work and 2026 standard-IV/SFS collision records address different goals. None establishes a full-hash or standardized-signature break, but all future comparisons must name these goal differences.
11. **Original solver certificate guidance needs current formats.** Pin CaDiCaL 3.1.1/Kissat 4.0.5/CryptoMiniSat 5.18.1 as applicable; use LRAT/DRAT/XLRUP correctly, independently recompute every witness, and do not equate an ApproxMC/Ganak count with unconditional exactness unless its modes and projection justify that label.

## 7. Ranked leads that survive the novelty screen

This is a **bounded novelty assessment**, not a global first claim. Necessary replication of the 2026 preprints and generic reimplementation work are not counted as novel. Every ranked item below is an executable lab-key/toy/reduced-primitive experiment with an independent verifier and an explicit kill rule.

### R1 — Exact checksum-coupled exposure analysis for reuse and checksum faults (reworked L3(A))

**Novel component.** One exact exposure-vector model covering XMSS WOTS+ and LM-OTS W1/W2/W4/W8, including checksum coupling and the now-relevant signing/verification checksum-fault class, followed by standard-verifier forgeries. The exact DP—not the already known reuse attack—is the proposed contribution.

**Experiment.**

1. Define exposure vectors from two or more distinct-message signatures and from precisely specified checksum faults. Compute exact forgeable-digest fractions by DP; exhaustively validate on reduced chain lengths and Winternitz parameters.
2. Generate exposures on lab keys, grind only within a predeclared budget, assemble the forged OTS signature plus copied authentication data, and verify using independent xmss-reference/Cisco `hash-sigs` code.
3. Reconcile any full-size estimate with Bruinderink–Hülsing before publishing a number. Use reduced digest spaces for statistical rate checks rather than attempting \(10^4\) full-size \(2^{-36}\) successes.
4. Controls: a single honestly generated signature permits no distinct dominating digest; identical-message reuse gives no new exposure; an independent enumerator must match the DP on toy cases.

**Support gate.** Exact toy enumeration equality and at least one independently verified forgery for each exposed scheme family tested; all reported full-size exponents derived from the same checked DP. [pcc:unverified]

**Kill criteria.** Kill the claimed unified model if any exposure class cannot be mapped soundly to the DP or if the toy DP disagrees with exhaustive enumeration after defects are resolved. Kill the practical full-size demonstration at its frozen hash budget; do not replace the failed verification with Monte-Carlo estimates presented as a forgery.

**Artifacts.** DP source and exhaustive oracles, exposure transcripts, lab keys, raw trials including failures, forged signatures, and independent verifier logs.

### R2 — Topology-aware SLH-DSA forgery after SK.prf compromise (reworked L2)

**Novel component.** A verified, adaptive-query leaf-concentration attack and exact cost decomposition under an explicit **SK.prf-only compromise**. No matching quantified result appears in the supplied 2026 frontier. [pcc:unverified]

**Experiment.**

1. Implement a toy FIPS-structured SLH-DSA instance with an unmodified verification path and frozen \((n,h,d,a,k)\).
2. Give the attacker SK.prf but not SK.seed. Measure message/randomizer work and adaptive signatures needed to concentrate exposures on a selected leaf, then grind a target to that leaf and verify the forgery independently.
3. Compare same-parameter generic FORS grinding, exact leaf-load calculations, and a no-SK.prf negative control. Record online versus adaptive setup work separately; do not extrapolate toy \(h\) to 128s without an exact formula.

**Support gate.** Verified forgery and paired measured costs within a predeclared factor of two of the exact toy prediction over enough repetitions for a stated interval. [pcc:unverified]

**Kill criteria.** Kill the claimed advantage if the attack fails to beat same-toy generic grinding by the predicted factor, requires SK.seed inadvertently, or cannot produce an independently verified forgery within 100 core-hours. Publish any corrected cost formula rather than retaining the original \(2^{63}/2^{37}\) estimate by analogy. [pcc:unverified]

**Artifacts.** Complete adaptive-query transcript, parameter files, target selections, all work counters, forged signature, and verifier output.

### R3 — Executable crash/replica state-reuse traces ending in independent forgeries (reworked L4)

**Novel component.** The link from a model-checked persistence/synchronization counterexample to an executable signer trace and then a verified forgery. *Completing the Chain* does not itself supply this crash/replica semantics experiment. [pcc:unverified]

**Experiment.**

1. Model atomic persist, release, crash/restart, snapshot restore, and multi-replica index-range allocation in TLA+/Alloy with explicit HSM assumptions.
2. Compile counterexamples into Rust tests for lab LMS/XMSS keys. Check duplicate q/idx detection, derive the exposure vector, and invoke R1 only where the trace yields distinct-message reuse.
3. Controls: persist-before-release must produce no duplicate in the model; same-message replay must not be marketed as a new forgery; an overlapping-range allocation is a separate provisioning fault from a crash fault.

**Support gate.** At least one model-generated distinct-message reuse trace leads to an independently verified forgery, and the safe model has no violating trace within the checked finite bounds. [pcc:unverified]

**Kill criteria.** If atomicity/HSM behavior cannot be represented faithfully, abandon claims from the formal model and retain only an explicitly labeled implementation harness. If no independent forgery is obtained within R1's frozen budget, do not claim the end-to-end link.

**Artifacts.** Model and bounds, counterexample traces, implementation configuration, duplicate-index monitor output, forgery transcript, and verifier logs.

### R4 — Fault-mechanism-specific comparative robustness matrix (narrowed L6)

**Novel component.** A same-harness comparison that separates top-tree grafting, WOTS checksum faults, deterministic/hedged behavior, and cached versus recomputed upper-layer signatures, using verified forgeries rather than a qualitative “strictly worse” label. [pcc:unverified]

**Experiment.**

1. Use toy SLH-DSA, XMSS\(^{MT}\), and HSS configurations. Inject one fault at a time in named hash/checksum/root-computation locations and record the exact affected OTS exposure.
2. Test cached and recomputed upper-layer XMSS\(^{MT}\)/HSS signatures separately. Attempt grafting or R1 exposure forgery only where the mechanism supplies the required transcripts.
3. Include a FORS-only fault negative control and a top-tree positive control. Report results per injected successful fault, not per physical glitch attempt.

**Support gate.** Every claimed forgeable cell has an independent verifier transcript; every non-forgeable cell states the failed mechanism and bounded search rather than “secure.” [pcc:unverified]

**Kill criteria.** Drop any cross-scheme row whose fault locations cannot be made semantically equivalent. Drop physical-cost claims entirely if no measured device model is available. Kill the matrix if fewer than the predeclared core mechanism cells can be populated with executable evidence; do not fill gaps using the original estimates.

**Artifacts.** Fault-location map, signatures before/after injection, per-cell costs and failures, and verification logs.

### R5 — Digit-dominance plus checksum constrained SAT on reduced-step SHA-256 (narrowed L3(B))

**Novel component.** The conjunction of WOTS/LM-OTS digit dominance and checksum constraints with reduced-step hash inversion. Existing 2026 SAT compression-inversion and collision records do not answer this exact question.

**Experiment.**

1. Start at 16 reduced SHA-256 steps with an exposure pattern whose exact R1 probability permits matched CPU brute force. Compare CaDiCaL/IPASIR-UP, an appropriate CNF baseline, and a word-level SMT baseline on identical frozen instances.
2. Recompute every satisfying assignment through an independent reduced-step implementation and the exact digit/checksum predicate. Compare against brute-force wall time, CPU time, memory, and all encoding/preprocessing costs.
3. Use one-step inversion as a positive control and a single-signature dominance instance as the checksum negative control. Increase steps only after the matched 16-step gate.

**Support gate.** A solver beats matched brute force by at least 10× at 16 or more steps with all costs charged and all witnesses independently verified. [pcc:unverified]

**Kill criteria.** Kill the solver lead if no solver wins by 10× at 16 steps within 2,000 core-hours, or if the brute-force comparison cannot be made statistically meaningful within budget. UNSAT claims without checked proofs and solver wins from unlike encodings/goals do not pass. No result is extrapolated to 64-step SHA-256 or a standardized signature break.

**Artifacts.** Frozen instances/seeds, solver versions/builds, encodings, raw runs including timeouts, checked UNSAT proofs where claimed, witness recomputation, and brute-force logs.

## 8. Work not ranked as novel

- **L1/MTCAL:** useful accounting, but not by itself a real attack experiment; its quantum-truncation hypothesis is unsupported and its baselines now require the 2026 proof results.
- **Generic L5 toy FORS/preimage replays:** useful validation, not new cryptanalysis. A toy reproduction of Strenzke's diamond/multi-target mechanism would be valuable independent replication, but should be labeled replication rather than novelty.
- **L7/PRFLEAK:** the 2026 SLH-DSA-SHAKE non-profiled power-analysis preprint and earlier XMSS/SPHINCS DPA work remove the broad novelty claim.
- **Plain KMAC/SHA-3 reduced-round transfer:** no signature forgery follows without the exact construction-level bridge; reduced primitive attacks remain controls only.
- **Uncritical reproduction of the original reuse exponents:** not acceptable. R1 must derive and check them before use.
