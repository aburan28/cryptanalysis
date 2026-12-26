# HQC Mythos report — source review

**Review date:** 2026-12-17. **Reviewed report:** [`MYTHOS_REPORT.md`](MYTHOS_REPORT.md), which is preserved unchanged.  
**Evidence boundary:** this is a source-pack review, not an independent reproduction of any attack, estimate, proof, or implementation result. All literature assessments and lead rankings below remain `[pcc:unverified]`. No experiment was run and no PCC claim is made.

Sources reviewed in full: [`PQ_20261217.md`](../source_packs/PQ_20261217.md), [`HASH_20261217.md`](../source_packs/HASH_20261217.md), [`SOLVERS_20261217.md`](../source_packs/SOLVERS_20261217.md), [`PRIMARY_CHECKS_20261217.md`](../source_packs/PRIMARY_CHECKS_20261217.md), and the common/HQC lane prompts. The rankings below concern residual research novelty and evidence value, not solver performance or attack feasibility.

## 1. Corrections that change the report's conclusions

### 1.1 Freeze HQC v5.1 separately from Round 4 and a future FIPS

The report's parameter and ciphertext discussion describes older HQC versions. It must not be used as the v5.1 manifest.

| Item | Older report target | Current source-pack anchor | Consequence |
|---|---|---|---|
| Names and weights | hqc-128/192/256; `w=66/100/131`, `w_r=w_e=75/114/149` | Team **v5.1, 2026-11-09**: HQC-1/3/5; `n=17669/35851/57637`, **`ω=67/101/132`**, **`ω_r=ω_e=76/114/150`** | All old-parameter ISD exponents, DFR calculations, encodings, and hypotheses need a version label or recomputation. |
| KEM transform | Round-4/2023/2025 discussion with unresolved February-2025 details | Salted \(\mathrm{SFO}^{\not\perp}_m\), fresh 128-bit salt, whole-key/salt derivation, seed-form decapsulation key | Old salt-mutation and multi-target behavior is not automatically current v5.1 behavior. |
| Field representation | Not treated as a version-changing item | v5.1 has a revised field polynomial | Cross-version KATs and replay certificates must include the field polynomial, not only `n`. |
| Standard status | “Pull final 2026 HQC draft standard” and FIPS-number speculation | NIST IR 8547 (October 2026) says an HQC FIPS is under development. The pack found **no public draft FIPS 207**. A FIPS-207 design presentation is not a draft standard. | Say “selected team specification v5.1,” never “FIPS 207 v5.1” or “final 2026 draft.” |

Primary anchors: [HQC v5.1 specification](https://pqc-hqc.org/doc/hqc_specifications_v5.1.pdf), whose checked SHA-256 is `45be0bc16b6a44836a5f6d9f7bafbaf39e368d0bceac6aa1fea64d1320471b2f`; [NIST IR 8547](https://nvlpubs.nist.gov/nistpubs/ir/2026/NIST.IR.8547.pdf); [NIST's HQC-KEM design slides](https://csrc.nist.gov/csrc/media/presentations/2025/fips-207-hqc-kem/fips_207-robinson_2.4.pdf). Every future artifact needs `spec_version`, PDF digest, parameter set, field polynomial, decoder, KEM transform, and implementation commit.

### 1.2 ISD numbers are disputed accounting results, not a single security level

The report's broad `2^(140±10)/2^(205±10)/2^(265±10)` extrapolation is now too imprecise and risks mixing bit operations, RAM time, and logic gates. It also contains inconsistent claimed savings over Prange (`2^20–2^35` in §1.6 versus `2^5–2^15` in the frontier table). Do not average these estimates.

| Result | Exact scope and reported figures | Required interpretation |
|---|---|---|
| Progressive Sieving-ISD, [ePrint 2026/633](https://eprint.iacr.org/2026/633) | **Old** HQC parameters: time `137.9/204.9/266.3`, memory `46/49/51` log2 units | Heuristic binary-sieve/RAM estimate; its advantage was disputed. |
| MAGE-Stern, [ePrint 2026/1498](https://eprint.iacr.org/2026/1498), Tables 6.3–6.4 | **Old** parameters, consistent logic-gate accounting with DOOM: time `139.87/207.28/268.91`, memory `31.12/33.21/34.58` | Attributes much of the earlier sieve advantage to inconsistent RAM charging, double counting, and omitted Stern optimizations. A public response disputes that MAGE-Stern improves prior work, so this is not settled consensus. |
| HQC v5.1 response | Parameter increments above; team 2-DOOM estimates **`141.96/209.38/271.05`** against `143/207/272` targets | Near-category margins in the team's stated model, not measured attack times and not permission to compare gates directly with unrelated RAM estimates. |
| Quantum ISD, [ePrint 2026/1411](https://eprint.iacr.org/2026/1411) | Example HQC-128 circuit estimate around `2^43` physical qubits and `2^53` years at a 1 μs surface-code cycle | Preprint/model result; reinforces that “square root of the exponent” is not a concrete quantum security level. |

The [HQC parameter thread](https://groups.google.com/a/list.nist.gov/g/pqc-forum/c/9CFqM7dvf4g) is part of the dispute record. L1 remains useful only if it reconciles operation, memory, and gate ledgers rather than introducing another headline exponent.

### 1.3 DFR and FO statements need version- and message-scope qualifiers

- **The coordinate-independence model has advanced.** Annechini–Barenghi–Pelosi remove the coordinate-independence approximation and derive a closed-form model. They find the previous approximation **conservative in the cryptographic regime**, not an underestimate of DFR ([ISIT 2026, ePrint 2026/795](https://eprint.iacr.org/2026/795)). L2 must reproduce this model before presenting correlation analysis as an untouched gap.
- **Weak-key transfer remains unjustified.** Mesnard–Tillich–Vasseur's QC syndrome-weight model supports typical HQC DFR well below `2^-λ` and finds problematic weak keys too rare under that analysis ([ePrint 2025/2218](https://eprint.iacr.org/2025/2218)). BIKE Type-I distance-spectrum and Euclidean weak-key attacks target BIKE's iterative QC-MDPC setting, not HQC's deterministic RM/RS decoder.
- **A fixed-message proof-scope question remains.** A December 2026 forum comment argues that v5.1's uniform-random-message DFR step does not itself bound every fixed message because deterministic tie-breaking is message-dependent. It reports **no attack** and no old/new parameter comparison. This is a precise opening for L2/L3, not evidence of a DFR failure.
- **The old reaction attack is obsolete-target evidence.** Guo–Johansson is Africacrypt 2020, not ASIACRYPT 2020 as the report states. It attacked dropped, high-DFR variants using special ciphertexts; the example hqc-256-1 attack used about `2^64` online decapsulations plus very large precomputation ([DOI](https://doi.org/10.1007/978-3-030-64837-4_12)).
- **Separate FO multi-target work from ciphertext DOOM.** Unsalted FO-HQC with a 128-bit message allowed roughly `2^128/Q` multi-target work; at `Q=2^64` this was a real model concern. The salted transform restores classical-ROM multi-target security, with about 62 recovered bits at level 1 ([ePrint 2025/343](https://eprint.iacr.org/2025/343)). This is distinct from one-out-of-many ISD over ciphertext syndromes.
- **Do not present the February-2025 salt issue as v5.1.** That transform admitted a two-query salt-mutation decryption-failure distinguisher. v5.0/v5.1 derive `K,θ` using the whole key and salt and use the salted transform, explicitly addressing it.

### 1.4 “Pre-selection or unprotected implementations only” is no longer accurate

The report correctly separates implementation attacks from QCSD hardness, but its §3 and bottom line are too broad. The source pack includes attacks on protected or official current implementations:

| Target/result | Exact boundary |
|---|---|
| MV-PC/full-decryption oracles, [TCHES 2025(4), ePrint 2025/1608](https://eprint.iacr.org/2025/1608) | Perfect FD oracle: **2 queries for hqc-128, 4 for hqc-192/256**, plus noisy simulation and Cortex-M4 power validation. This also supersedes L7's generic `Q≤2^20` guess with oracle-specific published baselines. |
| Protected Cortex-M4, [EUROCRYPT 2026, ePrint 2025/1987](https://eprint.iacr.org/2025/1987) | Valid- or invalid-ciphertext power plus soft-ISD; **one trace** under evaluated conditions, defeating the tested codeword masking. |
| Official optimized AVX2 HQC-1, [CRYPTO 2026, ePrint 2026/693](https://eprint.iacr.org/2026/693) | Compiler-introduced secret-dependent branches/cache accesses despite constant-time C; co-located Flush+Reload plus Soft-ISD, **<10 s online trace collection**. Constant-time source inspection is insufficient. |
| Faults beyond FO verification, [ePrint 2026/2492](https://eprint.iacr.org/2026/2492) | Valid ciphertexts and laser faults elsewhere in decapsulation: **17,392 HQC decapsulations** on the evaluated setup; TCHES 2027 listing is not yet a peer-reviewed 2026 result. |
| Profiled RM-decoder leakage, [ePrint 2026/2914](https://eprint.iacr.org/2026/2914) | CCA 93.5% at 40,000 traces and 200/200 at 100,000; KCA 200/200 at 1,000,000. |
| Chosen-ciphertext DPA, [TCHES 2026(2)](https://doi.org/10.46586/tches.v2026.i2.928-952) | 50 non-profiled, 20 profiled, and about 3,000 traces against evaluated first-order masking. |
| Sparse-vector load/store leakage, [ePrint 2026/1491](https://eprint.iacr.org/2026/1491) | EM zero-word classifier: about 500/5,000 traces for strong/weak halves; hints leave approximately `2^46` bit operations in the authors' model. |

L6's proposed RM blinding cannot claim novelty merely because it is “codeword masking”: a tested codeword-masking defense has already been defeated. It must name the exact mask, compiled binary, microarchitecture, leakage model, and 2025–2026 attack it stops. These results do **not** contradict black-box IND-CCA or QCSD hardness.

### 1.5 Classic McEliece is a moving conditional structural baseline

The report's “high-rate alternant only” summary and “ISO track [verify]” wording are outdated. According to BSI, Classic McEliece was standardized by ISO/IEC in June 2026. The new results do not transfer directly to HQC, whose public key does not hide a Goppa/GRS code.

- Ghoshal–Ishai–Jain–Sun give an `n^(O(log n))` hold-out Goppa/GRS distinguisher applying to all five submitted Classic McEliece parameter sets; decryption/key-recovery extensions are heuristic ([ePrint 2026/1630](https://eprint.iacr.org/2026/1630)).
- The revised local-jet route estimates `2^90–2^101` bit operations excluding memory access and demonstrates small TII challenges only ([ePrint 2026/1747](https://eprint.iacr.org/2026/1747)). Apon's `>2^1500` lower bound concerns the **August partial-support-guessing draft**, not automatically this revision ([ePrint 2026/1810](https://eprint.iacr.org/2026/1810)).
- Weis v0.5 reports one-run costs `2^89–2^98` with free memory, `2^107–2^117` with square-root memory charging, and `2^117–2^128` under the Classic McEliece full-memory rule. Routes use one or 100–1400 runs and four heuristic assumptions; no full-size run is possible ([ePrint 2026/1984](https://eprint.iacr.org/2026/1984)).
- The alternative quadratic-relation attack recovers small TII/CFS keys but estimates at best about `2^454` for NIST level-1 Classic McEliece ([ASIACRYPT 2026, ePrint 2026/1232](https://eprint.iacr.org/2026/1232)). Higher-order vanishing recovery likewise remains small-challenge evidence with conjectured full costs above target ([ePrint 2026/1339](https://eprint.iacr.org/2026/1339)).
- [BSI's 2026-09-29 assessment](https://www.bsi.bund.de/SharedDocs/Downloads/EN/BSI/Crypto/Notes_Classic_McEliece.pdf?__blob=publicationFile&v=2) advises against new deployments pending review while explicitly saying no practical attack on recommended parameters is available.

Distinguisher, conditional recovery estimate, small TII witness, and full-size recovery must remain four different claim types. No full-size Classic McEliece recovery is established by the pack.

## 2. Ranked residual leads

This ranking reflects what remains distinctive after the 2025–2026 sources. It is not a claim that no other unpublished work exists.

| Rank | Original lead | Residual novelty and required reframing | Disposition |
|---:|---|---|---|
| 1 | **L1 — QC-aware gate-exact ISD** | Independently reproduce Progressive-Sieving and MAGE-Stern ledgers on the **same old parameters**, identify every RAM/double-count/Stern difference, then evaluate v5.1 without changing units. Balanced-block calibration and measured-versus-modeled HQC-shaped instances remain useful; “first QC+DOOM gate model” does not. | Retain, with a dispute-reconciliation stage before new estimator development. |
| 2 | **L6 — Current implementation countermeasures** | Binary-level compiler analysis and evaluation against protected-implementation attacks are now necessary. Residual novelty is a countermeasure demonstrated against the published one-trace, DPA, cache, sparse-load, and beyond-FO fault classes—not another source-level timing pass. | Retain at high priority; drop generic novelty and unsupported `1%`/`2^8` predictions until measured. |
| 3 | **L2 — DFR tails** | The precise opening is fixed-message/tie-breaking scope and key/randomness-conditioned behavior **relative to the 2026 closed-form model**. Salt grinding must use v5.1 derivation and a declared oracle. | Retain in narrowed form; do not imply that coordinate dependence or weak keys are wholly unstudied. |
| 4 | **L3 — CertFail/differential decoder** | A versioned certificate exposing deterministic tie decisions, message dependence, RM margins, and RS behavior directly addresses the remaining fixed-message proof question. Independent clean-room and cross-version differential checks remain valuable infrastructure. | Retain and bind to v5.1; include old versions only as explicitly labeled controls. |
| 5 | **L7 — FO/oracle/multi-target surface** | Novelty is narrowed to a version-split proof/behavior matrix: unsalted versus salted FO, February-2025 versus v5.0/v5.1, fixed-message DFR, and ISD multi-ciphertext DOOM as a separate model. Published FD-oracle query counts are mandatory baselines. | Merge FO proof analysis with L2/L3; keep multi-ciphertext DOOM as the independent empirical component. |
| 6 | **L4 — SAT/PB/CP leakage encodings** | Generic syndrome-decoding encodings are no longer unexplored: FM 2026 compares XNF/PB-derived CNF and partial MaxSAT, while CP 2026 studies large-weight/prime-field decoding. Residual novelty is HQC-shaped **soft leakage and realizability**, compared with Soft-ISD and published hint-recovery attacks. | Retain only with the 2026 code-based baselines and the encoding/proof requirements below. Remove the full-size `<2^50` extrapolation. |
| 7 | **L5 — Hybrid sieve/lattice negative baseline** | Progressive Sieving-ISD and MAGE-Stern already make a generic hybrid comparison less novel. A small, same-ledger Construction-A negative control is still useful to prevent folklore comparisons. | Reduce to a cheap comparator inside L1; do not fund a separate large implementation before that control. |

A separate baseline-watch item, not a new HQC attack lead, should track Classic McEliece revisions with exact draft hashes, heuristic assumptions, run counts, and memory models. It must not be converted into an HQC structural claim.

## 3. Encoding-size and certificate requirements for HQC L4

The original E1/E2 arithmetic is an estimate, not a substitute for emitted-instance receipts. It is also tied to old weights.

### Required size ledger

For every instance, publish exact counts from the generator: original variables, auxiliary variables, CNF clauses and literal occurrences, native XOR equations and XOR arities, PB constraints and coefficient bits, CP integer/Boolean variables and reified constraints, input bytes, and generator/solver digests. Report both the HQC-shaped reduced instance and a projection formula for v5.1 HQC-1; never call an emitted full-size formula a solved instance. [pcc:unverified]

- **E1, native XOR + sequential weights:** retain the report's formulas `n` dense XORs, about `n^2/2` total literal occurrences, and approximately `2nω` auxiliary variables plus `4nω` cardinality clauses for the two weight constraints. At the report's illustrative `n=1021,ω=36`, this gives about 147,024 cardinality clauses. At **v5.1 HQC-1** `n=17669,ω=67`, the same formula gives **2,367,646 auxiliary variables, 4,735,292 cardinality clauses, and 2,402,984 total variables including the original `2n`**, before any XOR-to-CNF conversion. These are formula projections, not measured memory requirements.
- **E2, Tseitin XOR + native PB:** the report's approximately `2n^2` CNF clauses projects to **624,387,122 clauses** at HQC-1, consistent with its warning that emission may be feasible while solving is not. Record actual emitted bytes and avoid treating the earlier “about 30 GB” guess as a fixed requirement.
- **E3, soft decoder leakage:** the original report lacks a complete size model. Require counts for error bits, Hadamard/correlation integer variables, adder/comparator gadgets, likelihood terms, soft clauses or objective coefficients, and all ciphertext/QCSD realizability constraints. Log-likelihood scaling must be exact for CP/PB integer inputs.
- **Baselines:** include FM 2026 XNF2/CNF2-style syndrome encodings, partial MaxSAT low-weight models, GaussMaxHS only as a feature arm (its poor low-weight result is not a universal ranking), partial-key-exposure ISD, and Soft-ISD/hint recovery from the 2025–2026 implementation papers.

### Required proof and replay certificates

1. **SAT/model:** independently recompute `s=x+h·y`, both weights, every leaked sum, and any recovered plaintext/key from the original specification. A solver assignment alone is insufficient.
2. **CNF UNSAT:** use CaDiCaL LRAT with a compatible independent checker; DRAT is an alternative with its checking cost reported. If the formula changes incrementally, use the appropriate incremental proof format rather than treating a final DRAT log as sufficient.
3. **XOR UNSAT:** current CryptoMiniSat 5.18.1 emits **XLRUP**, checked by `cake_xlrup`; the old FRAT writer was removed in 5.17. Do not specify FRAT for new work. VeriPB remains appropriate for native PB reasoning, not an automatic translation of every XOR proof.
4. **CP/optimality:** a CP-SAT `INFEASIBLE` or `OPTIMAL` status is not a complete independent certificate. OR-Tools 9.15 has substantial LRAT work, but feature coverage must be established per model. Use an end-to-end supported LRAT/VeriPB route on controls before relying on a negative or optimal result.
5. **Encoder soundness:** differential-test satisfying assignments against the HQC reference model and certify UNSAT controls whose infeasibility is independently constructed. “Random `s` below the GV bound” does not by itself manufacture a known-UNSAT control.
6. **Proof accounting:** retain proof bytes, checker version, checker time/memory, and all timeouts separately from solving cost. No extrapolated full-HQC security claim may rest on toy runtimes or an unchecked encoding.

## 4. Minimum evidence standard for the other retained leads

- **L1:** pin algorithm and parameter versions; publish operation/gate/RAM equations, memory-charge rule, per-instance found secrets and syndromes, and a separate verifier. Reconciliation of published tables is not independent attack verification.
- **L2/L3:** publish key/message/randomness/salt seeds, v5.1 field and decoder details, exact noise realization, RM tie/margin data, RS transcripts, and replay output. Statistical tail estimates are not proofs of full-parameter DFR.
- **L6:** preserve source and compiled-binary hashes, disassembly evidence, device/trace setup, oracle definition, trace hashes, recovered-secret verification, and countermeasure overhead. Do not generalize one board or compiler to all HQC implementations.
- **L7:** label FO multi-target, ISD multi-ciphertext, PC/MV-PC/FD, timing, and protocol-binding models separately. A salted-ROM proof does not certify an implementation oracle, and an FD query count is not a PCO query count.

**Review bottom line `[pcc:unverified]`:** no full-parameter black-box HQC break is established by these sources. The strongest immediate work is an accounting-faithful v5.1 ISD reconciliation, protected/binary implementation evaluation against the new attacks, and fixed-message/tie-aware DFR certification. Classic McEliece's conditional structural results are a major separate baseline development, not an HQC transfer theorem.
