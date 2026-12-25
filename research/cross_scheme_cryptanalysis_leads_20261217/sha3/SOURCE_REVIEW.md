# SHA-3 / Keccak source review

**Review date:** 2026-12-17  
**Object reviewed:** [`MYTHOS_REPORT.md`](MYTHOS_REPORT.md)  
**Review basis:** the lane prompt and `prompts/COMMON.md`; `source_packs/HASH_20261217.md`, `source_packs/SOLVERS_20261217.md`, and `source_packs/PRIMARY_CHECKS_20261217.md`.

This is a documentation-only reconciliation, not an independent reproduction of any attack. Bibliographic and abstract/table-level statements below follow the supplied source packs. A 2026 ePrint or repository artifact remains an author claim unless a peer-reviewed venue is explicitly stated. No experiment was run and no PCC claim is made.

## 1. Main corrections to the original report

The original report's full-round bottom line remains supported: no collision or preimage attack on full 24-round standardized SHA-3/SHAKE below the applicable generic bound is supplied by the reviewed sources. Its reduced-round frontier is nevertheless substantially stale. In particular:

1. **Five-round preimages now exist in the literature.** The statement in §3.4/§4 that no preimage attack reaches five rounds of a FIPS 202 instance is false as of the cutoff. [pcc:unverified]
2. **The practical SHAKE collision frontier moved.** Six-round SHAKE128 has an executed collision only for **160-bit output**, not 256-bit output. SHAKE256 has executed full 512-bit collisions at four and five rounds.
3. **The trail-bound section missed ToSC 2019 results.** The located 4/5/6-round lower bounds are **56/58/108**, not merely the older 48/50/92 lineage, and the report's description of 4/5-round bounds as open in that sense is outdated.
4. **KMAC prior art is understated.** Reduced-round KMAC256 reaches nine rounds at about \(2^{139}\); L6 cannot present faithful KMAC modeling by itself as a new research direction.
5. **Several 2026 records are preprints or unreviewed artifacts.** Their witnesses and estimates must not be silently promoted to peer-reviewed, independently verified results.

Round count alone is never a sufficient comparison. Capacity, rate, output length, Keccak versus SHA-3 padding, classical versus quantum cost, and collision/preimage/distinguisher goals remain separate axes.

## 2. Reconciled collision frontier

| Exact target and goal | Reconciled record | Publication status and consequence for the original |
|---|---|---|
| **SHA3-224 / SHA3-256 collision, 5/24 rounds** | Executed collisions remain established from Guo et al., J. Cryptology 2020, [ePrint 2019/147](https://eprint.iacr.org/2019/147). A newer theoretical estimate is \(T=2^{96.67}\), \(M=2^{74.17}\), [ePrint 2026/3041](https://eprint.iacr.org/2026/3041), Table 1. | The practical statement in §3.3 is supported. The 2026 estimate is a **preprint** record and does not turn the estimate into an executed attack. |
| **SHA3-384 collision, 4/24 rounds** | A public repository reports five full 384-bit pairs: \(2^{39.9}\) work/13.50 s for a 1660-bit-message case and \(2^{40.4}\)/20.29 s for four 207-byte pairs, with 5.37/21.21 GiB GPU tables. The conservative peer-reviewed estimate is \(T=2^{56.11}\), \(M\approx2^{45.92}\), 0.63 core-year, CT-RSA 2026, [DOI](https://doi.org/10.1007/978-3-032-22931-1_11). | The original practical four-round statement remains directionally right, but its cost table is incomplete. The very fast results are an **unreviewed repository preprint/artifact**, not an independently verified peer-reviewed record. |
| **SHA3-384 collision, 5/24 rounds** | \(T=2^{164.11}\), theoretical, [ePrint 2026/2090](https://eprint.iacr.org/2026/2090), listed in the pack as SAC 2026. | Adds an exact instance/cost omitted or left uncertain in the original. No practical five-round witness is asserted. |
| **SHA3-512 collision, 3/24 and 4/24 rounds** | Three-round practical collisions remain Dinur–Dunkelman–Shamir, [ePrint 2012/672](https://eprint.iacr.org/2012/672). Four-round theoretical result: \(T=2^{225.29}\), \(M=2^{225.29}\), [ePrint 2026/3041](https://eprint.iacr.org/2026/3041). | Preserve the practical/theoretical boundary and the enormous memory in the four-round estimate. The 2026 result is a preprint in the supplied record. |
| **SHAKE128 collision, 6/24 rounds, \(d=160\)** | Executed full 160-bit collisions, \(T=2^{47.82}\) six-round evaluations, 9.5–41.5 h on one NVIDIA A100, [ePrint 2026/2107](https://eprint.iacr.org/2026/2107). | **Strongest practical standard-parameter collision result in the pack, but only for \(d=160\).** The same artifact reports an 8-bit near-collision at \(d=256\), not a full 256-bit collision. Preprint. |
| **SHAKE128 collision, 6/24 rounds, theoretical** | \(T=2^{105.32}\), \(M=2^{87.32}\), [ePrint 2026/3041](https://eprint.iacr.org/2026/3041). | Supersedes the original's emphasis on the older marginal \(2^{123.5}\) estimate. Do not attach this theoretical cost to the executed \(d=160\) experiment. Preprint. |
| **SHAKE256 collision, \(d=512\), 4/24 and 5/24 rounds** | Executed full 512-bit collisions at about \(2^{16}\) (four rounds) and \(2^{36}\) (five rounds), A100-scale, [ePrint 2026/2107](https://eprint.iacr.org/2026/2107). | New practical rows absent from the original. Preprint author/artifact claims, not independent replications. |
| **SHAKE256 collision, \(d=512\), 6/24 rounds** | \(T=2^{194.30}\), \(M=2^{160.29}\), theoretical, [ePrint 2026/3041](https://eprint.iacr.org/2026/3041). | Keep separate from the practical four/five-round rows. Preprint. The source pack also warns against adopting the paper abstract's broad “first” novelty wording. |
| **SHA3-224/256 quantum collision, 6/24 rounds** | Quantum time \(2^{96.15}\) and \(2^{102.65}\), respectively, with the paper's \(1/\sqrt S\) space factor, Guo et al., [ePrint 2022/184](https://eprint.iacr.org/2022/184), ASIACRYPT 2022. | Still a model-specific quantum result. It supplies no classical six-round collision and no full-round quantum break. |

The original §4 statement that six-round results concern SHAKE128 or quantum settings is no longer complete: six-round **SHAKE256** is also in the theoretical frontier. Full-round Keccak examples at **\(c=80\)** in [ePrint 2026/2671](https://eprint.iacr.org/2026/2671) are a preprint result on a nonstandard tiny capacity and do not alter standardized SHA3-256's \(c=512\) boundary.

## 3. Reconciled preimage frontier

| Exact target and goal | Record as of 2026-12-17 | Status / required distinction |
|---|---|---|
| **SHAKE128 preimage, 5 rounds, \(d=256\)** | \(T=2^{100.5}\) Keccak computations. | Theoretical; Zhang–Hou–Liu, [ePrint 2025/439](https://eprint.iacr.org/2025/439), EUROCRYPT 2025. Directly refutes the original “no five-round FIPS-instance preimage” statement. |
| **SHA3-224 preimage, 5 rounds** | \(T=2^{216.03}\) bit operations. | Theoretical, same source. Do not compare the bit-operation number directly with Keccak-computation counts. |
| **SHA3-256 / SHAKE256 preimage, 5 rounds** | \(T=2^{254.33}\) bit operations; SHAKE256 row uses \(d=512\). | Theoretical, same source. These are two distinct instances sharing the reported formula, not one interchangeable target. |
| **Four-round preimages** | SHAKE128 \(2^{81.5}\), SHA3-224 \(2^{135.5}\), SHA3-256/SHAKE256 \(2^{151.5}\), SHA3-384 \(2^{277.8}\) Keccak computations; SHA3-512 about \(2^{500}\) in subsequent MitM work. | All theoretical. Sources: Zhang–Hou–Liu above and Qin et al., ToSC 2025, [DOI](https://doi.org/10.46586/tosc.v2025.i3.633-692). These replace several uncertain original numbers. |
| **Keccak-256 preimage, 3 rounds** | \(T\approx2^{57.2}\), executed example and IACR artifact. | Practical, but **Keccak padding, not SHA3-256**. Lin–He–Yu, [ePrint 2023/101](https://eprint.iacr.org/2023/101), ToSC 2025, [artifact](https://artifacts.iacr.org/fse/2025/a8). |
| **Crunchy preimage, Keccak[\(r=640,c=160\)], 5 rounds** | \(T\approx2^{59.7}\), concrete contest solution. | Practical small-capacity challenge, not a standardized SHA-3 parameter set. Lin et al., ToSC 2026, [DOI](https://doi.org/10.46586/tosc.v2026.i1.189-211). |
| **Keccak-384 preimage, 2 rounds** | \(T\approx2^{39}\), all-zero digest recovered in hours; reported three-round complexities include Keccak-384 \(2^{270}\) and Keccak-512 \(2^{424}\). | Practical two-round Keccak result; He–Lin–Yu, DCC 2026, [ePrint 2022/788](https://eprint.iacr.org/2022/788). Not SHA3-384 padding. |

Accordingly, original L5's two/three-round replay may still be useful engineering, but it is neither a frontier result nor a novel five-round direction. A future cost table must retain each paper's units and charge conversion/verification separately rather than manufacturing a single ranking from unlike quantities.

## 4. Trails, cubes, and solver corrections

### Differential trails

The supplied primary-source pack gives:

- tight minimum weights **2, 8, 32** at one, two, and three rounds; [pcc:unverified]
- newer located lower bounds **56, 58, 108** at four, five, and six rounds from Liu–Qiu–Tu, *New Techniques for Searching Differential Trails in Keccak*, ToSC 2019(4), [DOI](https://doi.org/10.46586/tosc.v2019.i4.407-437);
- an explicit qualification that exhaustiveness for out-of-kernel three-round cores is **experimentally verified**, so the bounds should not be redescribed with broader unqualified exhaustiveness language.

This invalidates original §4 open-question item 1 as written and changes L2's target. A certified four-round experiment should first try to re-derive “no trail of weight at most 55,” not advertise \(48\) as a frontier lower bound. The repository's claimed two-round minimum 8 and three-round weight-32 witness remain **unverified internal claims** until exhaustive enumeration/witness checking is actually performed.

### Keyed and unkeyed cubes

- KMAC256 reduced to **9 rounds** at about \(2^{139}\) is reported by Li et al., ToSC 2019, [DOI](https://doi.org/10.13154/tosc.v2019.i2.94-124). It is not a SHAKE break.
- The unkeyed eight-round Keccak[\(r=1152,c=448\)] cube result at \(T=D=2^{122}\) is a **distinguisher**, not a collision or preimage (Huang et al., IEICE 2019, [DOI](https://doi.org/10.1587/transfun.E102.A.242)).

Original L6's “faithful SP 800-185 model” is a correctness requirement, not enough for novelty. Any new cube experiment must beat or clarify this exact nine-round KMAC256 prior art under the same key placement and query model. [pcc:unverified]

### Solver/proof obligations

Original L2/L3 need these current-tool corrections from `SOLVERS_20261217.md`:

- CryptoMiniSat 5.18.1 supports CNF+XOR and emits **XLRUP**, checkable with `cake_xlrup`; it is no longer accurate to say its XOR reasoning has only an uncertified/DRAT route.
- CaDiCaL 3.1.1 supports native hinted LRAT and incremental proof formats. Kissat 4.0.5 is non-incremental and emits DRAT. Exact versions matter because 4.0.5 fixes a rare incorrect-SAT bug.
- A returned MaxSAT/CP-SAT optimum is not by itself an independently checked optimality certificate. Proof coverage must be established per release and feature.
- ApproxMC is PAC approximate by default; Ganak's default “probabilistic exact” mode is not the same as non-probabilistic exact counting. Projection onto primitive input variables, `epsilon`, `delta`, seed, and counting mode must be stated.
- SAT witnesses validate a candidate only after recomputation with an independent Keccak implementation. UNSAT/optimality claims need checked proofs, and cube-and-conquer additionally needs a checked cover.

## 5. Unsupported or misleading claims flagged

The following should not be cited as established results from the original alone:

1. **“No preimage attack reaches five rounds” (§3.4/§4): contradicted** by the EUROCRYPT 2025 five-round results above.
2. **Four/five-round trail bounds presented as simply open and six-round 92 as current (§3.1/§4/L2): outdated** by the 2019 56/58/108 bounds.
3. **Six-round practical SHAKE128 language without output length (§4): under-specified.** The executed 2026 result is \(d=160\); \(d=256\) has only the stated near-collision in that artifact.
4. **“No published machine-checkable Keccak trail certificates” (§5/L2): bounded absence claim only.** The supplied search found no competing certificate, but this is not evidence of global absence.
5. **All original runtime, clause-count, core-count, success-probability, and CPU-hour predictions (L1–L8): unsupported until measured.** In particular, L2's 200 GB proof/72-hour estimate and L3's cross-core sampling budget are hypotheses, not evidence.
6. **L3's universal “all cores within 3 sigma / differential below 2×” prediction:** an untested statistical hypothesis, not a consensus fact. Multiple trails/cores and multiple-comparison effects must be handled explicitly.
7. **L6's predicted five-round query range and six-round lower bound:** unsupported by an experiment and insufficiently reconciled with nine-round KMAC256 work.
8. **L7's noiseless full-recovery sanity expectation and near-identical leakage curves:** not established by the bijection argument alone; a factor graph can have different finite-SNR behavior even when idealized information is equivalent.
9. **Any novelty based only on rewriting an existing attack in Rust (L1/L4/L5/L8): engineering/replication value, not new cryptanalysis.**

## 6. Ranked leads that survive the novelty screen

“Survive” means potentially novel after this **bounded supplied-source screen**, not a claim of global priority. Pure replays, implementation ports, and generic cost-table updates are excluded. Both leads below require executable experiments and checked artifacts; neither is a claim that a result has already been obtained.

### R1 — Checked certificates for known Keccak trail bounds (reworked L2)

**Novel component.** A machine-checkable proof/encoding-validation chain for known bounds, rather than another heuristic trail finder or an unsupported claim of a new mathematical minimum.

**Experiment.**

1. Implement independent χ row tables, θ/ρ/π wiring, and trail-weight recomputation; exhaustively test the row encoding against all assignments and cross-check permutation witnesses with XKCP.
2. At small widths, compare SAT/CP enumeration with exhaustive enumeration, including projection and z-rotation handling.
3. At width 1600, obtain SAT witnesses at weights 8 and 32 and checked UNSAT proofs for two rounds \(W\le7\) and three rounds \(W\le31\).
4. Only then attempt a checked re-derivation of the known four-round bound via \(W\le55\). Use CaDiCaL/LRAT or CryptoMiniSat/XLRUP with an independent checker; record proof-search and checking costs separately.
5. Negative controls: adding ι as a difference or lane complementing must not change differential trail feasibility. Positive controls: planted valid trails must satisfy the model.

**Support gate.** Independently checked proofs for \(W\le7\) and \(W\le31\), exact agreement with exhaustive small-width cases, and recomputation of every SAT witness.

**Kill criteria.** Stop the certification lead if small-width equality fails after encoder defects are resolved, or if no independently checkable three-round UNSAT proof is produced within a predeclared 400 CPU-hour/1 TiB pilot. A SAT-only witness without a checked proof does **not** meet the novelty gate. Do not scale to four rounds after a failed three-round gate.

**Artifact.** Pinned encoder/source hashes, DIMACS/XNF, solver/build configuration, witnesses, proof and checker logs, and a naive independent weight/compatibility checker.

### R2 — Exact trail-versus-differential probability and clustering study (reworked L3)

**Novel component.** Joint exact small-width counting and fixed-protocol width-1600 sampling for fixed trails **and their endpoint differentials**, with explicit projection and dependence controls. The supplied sources locate no equivalent systematic study; that absence is not a proof of novelty.

**Experiment.**

1. Verify the weight-8 two-round and weight-32 three-round witnesses independently.
2. At widths 200/400, exhaustively count or use non-probabilistic projected counting for the fixed trail and for all trails with the same input/output differences. Report the exact ratio and the number of contributing trails/cores.
3. At width 1600, sample uniformly from the affine round-0 solution space using frozen seeds. Measure residual trail probability and endpoint-differential probability separately, with paired inputs and Wilson or exact intervals. Do not treat 3σ on many cores as a family-wise guarantee.
4. Controls: an incompatible endpoint gives zero; an independently constructed dependent multi-active-row case tests whether the harness detects clustering; a nonuniform affine sampler is rejected by marginal tests.

**Support gate.** Exact small-width counts replay exactly, and width-1600 interval estimates are precise enough to distinguish a factor-of-two differential/trail excess for the selected witnesses.

**Kill criteria.** Stop scaling if exact counters disagree on primitive-input projections, the affine sampler cannot be validated, or the 100 CPU-hour pilot leaves intervals too wide to test the declared factor-of-two effect. A measured deviation is a result to investigate, not automatic support for an attack.

**Artifact.** Exact counts/counting modes, projection sets, seeds, raw pair counts, intervals, independent digest/difference recomputation, and all zero-yield runs.

## 7. Leads not ranked

- **L1:** structured trail enumeration reproduces established KeccakTools/FSE/ToSC methodology; useful baseline engineering, not novel by itself.
- **L4 and L5:** collision/preimage replays and unit normalization are valuable replication, not new attack mechanisms; their frontier tables also require the updates above.
- **L6:** faithful KMAC encoding is necessary but already central to prior KMAC work, including the nine-round KMAC256 result.
- **L7:** the idealized lane-complementing comparison has weak cryptanalytic leverage and unsupported recovery predictions.
- **L8:** SAT algebraic-fault replay is established prior art unless a separately sourced, genuinely new fault bound is specified.
- **Unranked 2026 replication work:** independently checking ePrint 2026/2107, 2026/3041, and the four-round SHA3-384 artifact is important, but replication alone is not advertised here as a novel lead.
