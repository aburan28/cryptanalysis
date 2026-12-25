# SAT protocol review

**Decision: REVISE.** The draft is not yet an experiment-ready protocol, and the Rust example does not discharge its encoding, certificate, baseline, or custody requirements. The example is a useful **planted, toy-only correctness control**, not evidence for any scaling or solver claim. This was a static review; no benchmark or experiment was run.

## Blocking issues

### 1. Target generation does not provide secret target custody

`SAT_PROTOCOL_DRAFT.md:7` derives both the target and `k` from the published string `ecdlp-sat/v1/w/i`. Anyone, including the solving harness or a modified solver, can recompute `k`; `H(k || salt)` does not repair this. “The solving harness never reads `k`” is therefore only a procedural assertion, not evaluator custody. The recipe also omits the deterministic choice of `P`, the custody and generation of `salt` and the offset `R`, output freezing before reveal, and family-disjoint holdouts.

**Required correction:** separate natural targets from planted controls. Natural performance targets must enter solely as validated curve coordinates from an evaluator-held target law, with no scalar available to the generator, encoder, solver, or verifier. Freeze the protocol, seed/PRNG manifest, curve/target commitments, and output root before revealing any planted scalar. Specify `P`, `R`, salts, rejected candidates, and holdouts. Keep low-weight and other planted controls explicitly labelled and out of performance fits.

In `pencils_jets_ribbons_sat_covers_experiment.rs:20-21,336-342`, the hard-coded secret `11` is acceptable only because the program labels itself a planted correctness control. It cannot validate the draft's target-custody design.

### 2. The affine encodings are incomplete, so the proposed UNSAT conclusions are too strong

The draft acknowledges at `:24` that exceptional affine flags are forced false, but later uses conditional `Λ2`/`Λ4` completeness as though it justified general nonexistence statements (`:20,52,58,67,98`). Excluding a chain containing equal abscissae, inverse points, infinity, or exceptional doubling can remove the actual solution. Consequently:

- L1 arm (b) `UNSAT-C` can certify only unsatisfiability of the restricted CNF, not `k >= n/2`.
- L2 `UNSAT-C` cannot be upgraded to “no decomposition” while valid affine chains are excluded.
- An all-cube L5 refutation cannot distinguish a genuine encoding bug from the deliberately excluded exceptional path.

The stated `≈steps/p` exclusion probability neither repairs completeness nor supplies a certificate for an individual instance.

**Required correction:** use complete point formulas covering infinity, doubling, inverse points, repeated abscissae, and 2-torsion, or add a certified fallback showing that every excluded satisfying path is handled. State and prove `[pcc:unverified]` the exact general-width completeness theorem before interpreting any UNSAT row semantically. For QF_NIA, bound every quotient/witness and require canonical residues; for F4, include the finite-field equations or another exact `F_p`-membership mechanism rather than solving only over the algebraic closure.

### 3. PDP relation and factor-base semantics are not pinned

The heuristic and matrix accounting use “approximately `2^l` points,” while E1 uses `l`-bit **x-coordinates** with free y-signs (`:38,61`). An x-interval does not define exactly `2^l` full points: each x has zero, one, or two lifts. Ordering x-coordinates alone does not canonicalize ordered full-point tuples, signs, duplicates, inverse/cancellation rows, or infinity. These choices change relation multiplicities, native matrix columns/rank, success probability, and descent.

**Required correction:** define whether a relation is an ordered full-point tuple, an x-only multiset, or a sign/orbit quotient; define the actual factor-base points and matrix columns before folding; and specify duplicate, unit-scaled, cancellation, infinity, 2-torsion, and target-sign handling. Ground-truth enumeration and every comparison arm must use exactly that relation law. Report common certified rank separately from per-arm native rank.

The toy adds a related counterexample: `:391-393` forces `P` to be affine, although `:395-400` otherwise permits `P = O`. For `Q = H` or `Q = -H`, a valid ordered decomposition using `P = O` is excluded. The alternate sign still permits recovery of the scalar on this particular prime-order toy, but the CNF is **not complete for the claimed ordered two-summand PDP relation**. The test at `:815-820` explicitly skips the Semaev check for that case and does not exhaustively solve the CNF for every target. Either encode infinity in the PDP relation or narrow the claim to scalar recovery and prove `[pcc:unverified]` that narrowed completeness for every target.

### 4. The relation-generation threshold omits success probability and mixes cost units

At `:38`, the draft jumps from

`C_rel ≈ (N_rel / P_success) T_attempt + C_linalg + C_descent`

to `T_attempt <= 2^(w/2-l)`. The latter follows only after assuming `N_rel ≈ 2^l`, `P_success ≈ 1`, negligible other costs, and a common unit for solver time and rho group operations. In general the comparison must retain

`T_attempt < (P_success / N_rel) * (C_rho - C_setup - C_linalg - C_descent - C_verification)`

when all terms are expressed in one cost unit, with a nonnegative residual budget. A wall-clock threshold cannot be equated directly to a group-operation count without a measured conversion on the same workload.

There is also an arithmetic inconsistency: with `P_success ≈ 2^(lm)/(m! 2^w)`, setting `lm = w` gives `P_success ≈ 1/m!`, not approximately one. The L2 choice at `:61` deliberately gives `P_success ≈ 1/2`. This does not change the displayed leading exponents for fixed `m`, but it invalidates the stated derivation and must not disappear from the ledger.

**Required correction:** present the general threshold first, then the `P_success ≈ 1` specialization with the corrected `l`; charge rejected attempts, factor-base construction, setup, matching/memory, linear algebra, descent, and certificate checking. Define the strong enumeration baseline's setup and memory for the claimed `2^(l(m-1))` law. Keep cold and amortized multi-target costs separate.

### 5. UNSAT-core pruning needs a checked cover, not only solver cores

The L5 extension claim is valid only in a precise form: if a checked refutation uses a core `C` of `c` top-bit assumption literals, it refutes exactly those full cubes **containing every literal in `C`**, hence `2^(t-c)` cubes in the original `t`-bit cube family (`:91-99`). “Consistent with a returned core” is not a sufficiently exact skipping rule. Solver-reported failed assumptions and an LRAT file are not by themselves evidence of this cover.

The pruning formula `(#cubes-1)/(#refutations)` also assumes exactly one satisfying cube and a complete encoding. Exceptional-path incompleteness, an encoding bug, or an unexpected second solution invalidates that denominator's interpretation.

**Required correction:** check each core proof against the base CNF plus that core's unit assumptions; maintain and independently check a cover of every non-solution cube; include the SAT cube, uncovered cubes, repeated/overlapping cores, core extraction, proof generation/checking, and fresh-solver setup in total cost. `Λ3` and `Λ6` must prove `[pcc:unverified]` this exact cover theorem. A small core establishes logical extension over the stated assumptions only, not a runtime exponent improvement by itself.

The Rust DPLL solver has no assumptions-core extraction, learned clauses, or proof emission (`:518-677`), so its `Unsat` results are `UNSAT-U` under the draft taxonomy, never `UNSAT-C`.

### 6. The required solver and cryptanalytic baselines are absent

The draft names useful tools, but L2 compares primarily with enumeration and a generic F4 arm. It does not require the strongest direct resultant/quotient-Horner evaluator, the best existing IC implementation, or same-target automorphism-aware rho. Plain r-adding rho is not a sufficient sole generic baseline. L5's count of refutations likewise is not a substitute for end-to-end cost against BSGS/rho.

**Required correction:** freeze the strongest applicable direct PDP evaluators and IC pipeline, plus same-target automorphism-aware rho, before timing. Use identical target laws and charge all phases, memory, and verification. Name solver versions and proof-capable configurations; do not imply that CryptoMiniSat Gauss–Jordan or SMT UNSAT rows have certificates.

The example integrates only its own no-learning DPLL solver and prints that external solvers are blocked (`:557-559,745-746`). It implements no CaDiCaL/Kissat/CryptoMiniSat/SMT arm, LRAT/DRAT checker, rho, BSGS, enumeration baseline, relation matrix, descent, or ledger. None of L1–L5 is presently executable as specified by this file.

### 7. The statistical decision rules are not frozen or decisive

Examples include undefined `real ≈ C0` / `real != C0` (`:54-55`), “exponent ≈ enumeration within CI” (`:65`), unspecified CI construction and clustering, and gaps between support and kill thresholds. “Variance-free full-search timing” at `:51` is incorrect: UNSAT searches also have instance-dependent heavy tails. Treating capped fits automatically as lower-bound slopes (`:17`) is not valid without a defined censoring model, especially for wall-time or memory caps.

**Required correction:** before outcomes, freeze sample sizes and the curve → target → attempt resampling hierarchy, primary endpoint, support/equivalence margins, multiplicity treatment across L1–L5 and arms, censoring rules, zero-rank handling, and inconclusive regions. Do not turn a CI containing the reference value into equivalence. State that these tiny-size slopes are toy-only measurements and do not establish a cryptographic exponent at growing sizes.

C0 also needs an exact construction. At `:46`, random odd moduli and random curve constants do not by themselves define a control with matched SAT/UNSAT prevalence, solution count, exception rate, and circuit size. Specify forward planting and the arm-(b) non-solution law; otherwise the proposed `real ≈ C0` kill test is not interpretable.

### 8. The campaign caps do not fund the stated full designs

The per-instance and total caps are mutually incompatible if every listed cell is mandatory. For example:

- L1 allows up to 1 CPU-h for well over 120 base runs before controls, but has only 120 CPU-h total.
- L2's 26 `(w,m)` cells contain 60 targets each before controls and pipelines; even one 30-minute attempt per target would exceed 200 CPU-h, while the full m=2 pipeline alone calls for roughly `2^l` successful relations plus rejected attempts and proofs.
- L5 has 540 base `(w,t,instance)` cells at up to 2 CPU-h each, versus 150 CPU-h total, before incremental/fresh and C0 arms.
- L3's 720 basic Gauss on/off, field, and instance runs could consume 240 CPU-h at the individual cap, versus 60 CPU-h total.

**Required correction:** provide a run-budget schedule showing that all required sizes and replicates can complete under each total cap, including controls, repeats, proof checking, and full pipelines. If caps can truncate the campaign, predeclare the resulting estimand and inconclusive decision rather than silently reducing cells. The claim that the first experiment “costs tens of CPU-hours” (`:110`) is unsupported until the missing encoders, solvers, Lean obligations, and certificate pipeline exist.

### 9. The proposed independent verification is not implemented by the example

The draft requires a separate crate sharing no code plus Lean agreement (`:11,42`). The example's decoder and verifier share `Curve`, `PrimeField`, `Curve::add`, and `semaev_s3` with encoding (`:335-423,479-509`). Repeated addition instead of double-and-add is a useful cross-check, but it is not independent arithmetic or an independent implementation of the group law. There is no Lean checker.

**Required correction:** keep the current check labelled as same-module semantic replay, and add the promised independent verifier before assigning `SAT-V` under the protocol. Add exhaustive CNF-level correctness checks for all toy targets and assumptions; current all-target tests verify selected witnesses but solve only the target with scalar 11 end to end.

## Non-blocking observations

- The Semaev `S3` polynomial in the draft and at Rust `:173-184` is the standard expression for the stated affine sign-independent relation.
- Exactly-one domain variables and support clauses are appropriate for the tiny finite-domain encoding, and the DPLL conflict cap is correctly exposed as `BOUNDED_UNKNOWN` rather than nonexistence.
- The explicit toy-only scope and refusal to claim external solver results are correct and should remain.

Acceptance requires all nine blockers above to be resolved in the protocol and in the actual harness paths used for the corresponding claim; prose caveats alone do not upgrade UNSAT-U, planted-target results, or same-module replay.
