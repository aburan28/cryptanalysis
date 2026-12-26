# Independent Source Review — RBTREE Mythos Report

**Review date:** 2026-12-17  
**Scope:** `MYTHOS_REPORT.md` checked against `../source_packs/DATABASE_STRUCTURES_20261217.md`, `../prompts/COMMON.md`, and `../prompts/RBTREE.md`.  
**Evidence boundary:** source review only. No benchmarks, proof assistants, model checkers, or implementations were run. This review makes **no PCC claims** and does not verify the report's `[pcc:unverified]` proposals. “Proved” below is accepted only where the stated invariants actually imply the bound; it is not independent formal verification.

## Verdict

**Do not proceed with the report's implementation order.** All seven candidates have a correctness, accounting, or semantics blocker. Four retain a bounded, actionable repair path; three should be rejected as written rather than renamed or benchmarked. The report has useful workload hypotheses and kill criteria, but its repeated use of “proved” overstates what its pseudocode establishes. [pcc:unverified]

The most consequential source-pack omission is **Concurrent Balanced Augmented Trees (PPoPP 2026)**. It is directly relevant to C7 and to the report's concurrency claims, including its query-dependent losses and its mimalloc/DEBRA/NUMA protocol. The report instead treats post-cutoff work only as an unperformed future search. FB+-tree (2025), B<sup>S</sup>-tree (2026), CSB+, OLC/OLFIT/B-link, and the source pack's allocator/reclamation cautions also need to inform the relevant baselines.

The statement that “no binary-node layout can win cold uniform point reads” is too absolute. The source pack records Chilimbi et al.'s static clustered-tree win over B-trees, while explicitly noting the absence of updates. The defensible statement is narrower: ordinary one-key-per-node pointer RB trees face a dependent-load disadvantage against tuned high-fanout B-trees on large cold dynamic workloads. Keep the B-tree comparison as a mandatory falsification test, not a universal theorem.

## Cross-cutting required corrections

1. **Separate a bound on the balance metadata from a bound on the implemented transition system.** C2 and C4 state valid-looking tree lemmas, but their update algorithms do not preserve the premises. C5 contradicts its own worst-case claim by including linear-size reshapes.
2. **Specify actual concurrency semantics.** “Plain loads,” “zero fences,” seqlock validation, snapshot counts, and EBR are not sufficient protocols. State atomic operations, orderings, writer exclusion, reader pins, retirement/reuse rules, linearization points, and behavior under stalled readers. Model-test operation histories; do not infer linearizability from ordered keys alone.
3. **Bound reclamation honestly.** EBR bounds retired memory only under a stated bound on every reader's pin lifetime and allocation rate. Chunked scans can help cooperative scans, but do not bound an arbitrary stalled reader. Allocator reuse, arena growth, retirement-record memory, and cache pollution belong in the cost model.
4. **Use matched strong baselines.** Require a standard-library RB map, an optimized sequential RB/WAVL/AVL implementation, and optimized B-tree implementations with equivalent key/value and iterator semantics. Add CSB+/OLC where layout/concurrency is the claim, a real concurrent augmented-tree baseline for C7, and a same-semantics adaptive baseline for C6. Abseil alone is not the entire optimized B-tree design space.
5. **Control allocator and layout effects without erasing the mechanism.** Pin allocation order policies, node sizes, index width, huge pages, NUMA, ISA, compiler flags, and reclamation. Compare both a common system allocator and each design's intended arena/EBR configuration. The source pack specifically warns that mimalloc/jemalloc, DEBRA/EBR, and allocation order can be the result.
6. **Test the adversarial transitions, not just random maps.** Use exhaustive small-state operation sequences plus long randomized differential tests against a simple ordered-map model. Include sorted/reverse/sawtooth inserts, alternating halves that force shallow rotations, delete/reinsert at rotation loci, flushes exactly at capacity, freeze/thaw alternation, skew drift, memory pressure, and iterator re-seek. Concurrent claims additionally need linearizability/model checking with forced stalls between every publication and validation step.
7. **Define the API domain.** The pseudocode assumes fixed-width unique keys and 8-byte values. Either restrict the claim to that API or specify duplicates, variable-length keys/records, value update semantics, successor-based iteration, and recovery. “In-memory” is an acceptable durability scope, but it does not remove crash/restart or iterator requirements from the prompt.

## Actionable ranking (repair-first, not candidate acceptance)

These are rankings of **next research actions**. None is approved for a performance claim.

### 1. C7 LedgerRank — smallest testable repair, clear augmentation workload

**Why actionable.** Deferring subtree-count maintenance has a specific potential advantage: fewer dirty count fields for update/rank mixes. The ledger cap gives a finite model and the experiment is small. This is more actionable than the concurrency-heavy C1.

**Blocking defect.** R3 is false as written. During a rotation, recomputing a node's count as `left.cnt + right.cnt + 1` fails when the ledger contains an insertion/deletion for that node's own key. The ledger correction for the node key must be handled explicitly; interval preservation of child subtrees alone does not preserve R1. Subsequent rotations, delete/reinsert, and flush partitioning need the same exact rule. The C1 snapshot proposal is not a linearizability protocol: independently loaded counts and a copied ledger can represent different times.

**Bounds to restate.** Sorted ledger insertion is `O(L)`, so updates are `O(log n + L)` plus structural work, not O(1). A flush is a worst-case `O(L log(n/L) + L)` event unless a correct incremental flush is supplied. The claimed “≤6 ledger lines” applies only to the illustrated small `L`, not `L=64`.

**Support gate.** Before timing, exhaustively test every RB/WAVL rotation and two-child deletion with ledger entries on the rotated key, both children, and outside the locus; interleave flush, delete/reinsert, rank, and select at every ledger size through `L+1`. Check exact counts for every node after each step. Restrict the first version to single-threaded/single-writer semantics. Concurrency proceeds only after a versioned `(root, counts, ledger)` protocol passes linearizability tests.

**Kill gate.** Kill on one unresolved R1 counterexample, or if the repaired update rule loses the dirty-path advantage in an operation/write-set model against eager order-statistic RB/WAVL. Any later performance study must include the PPoPP 2026 augmented-tree class and counted optimized B-tree, with equivalent semantics and controlled reclamation.

### 2. C4 FrostRB — real workload hypothesis, but replacement and charging need proof

**Why actionable.** Scan-triggered conversion of cold subtrees to bounded runs has a defensible workload target (hot writes disjoint from repeatedly scanned cold ranges), explicit negative workloads, and a bounded-run route to amortized update cost. It is not merely an RB rename if F1–F5 can be implemented.

**Blocking defects.** Replacing an arbitrary RB subtree by one run is not specified as a balance-preserving operation. `RB-join(left_of_S, r, right_of_S)` does not define those operands for an internal subtree or show restoration of black height in `O(log n)`. F5 is therefore not proved for the actual transition sequence. The global `struct_epoch` re-seek rule can re-seek after every structural update, not merely rare freeze/thaw events. Buffer update/duplicate handling and run splitting are incomplete. [pcc:unverified]

**Bounds to restate.** Freeze and thaw are `O(|S|)`/`O(len)` worst-case events. Only amortized `O(log n)` updates are plausible under `L_max = O(b log n)` and a complete potential that charges every allocation, merge, rebalancing, and re-seek. No constant worst-case update bound follows.

**Support gate.** Supply a local subtree-replacement theorem preserving F1/F2 and a potential covering freeze, thaw, split, buffer operations, RB repair, and iterator re-seeks. Differential tests must include scans and forced `scan -> b writes -> thaw -> scan` cycles, writes inside/outside runs, tombs, and changing `n`/`L_max`. Demonstrate the bound in an operation-count model before measuring throughput.

**Kill gate.** Kill if subtree replacement requires `Θ(|S|)` extra rebalancing beyond the already charged scan/thaw work without a matching charge, or if the adversarial cycle defeats the amortized bound. Retain only the narrow cold-scan/hot-write workload; uniform point operations and uniform writes remain expected losses against RB and optimized B-trees.

### 3. C2 DL-WAVL — mathematical prototype only; exclude deletion initially

**Why actionable.** The path-debt certificate is a concrete invariant and the height induction for an insert-only tree with rank differences in `{0,1,2}` is a useful starting point. It may offer a real burst-write/expensive-rotation trade-off if the repair law closes.

**Blocking defects.** The certificate does not cover the stated deletion algorithm. Once “deletion-slack” and rank differences ≥3 are admitted, I1–I3 and the `2 log n + D` bound no longer apply; the proposed `log_phi m + D` expression is explicitly open and cannot appear as a proved row. On insertion, `resolveShallowest` is assumed to reduce the current search path's zero-edge count by exactly one, but promotions/rotations can alter the path and propagate a zero edge upward. Recompute the path and prove the progress measure. The claimed O(1) amortized repair and “sorted inserts not worse than WAVL” are unsupported; the stated worst case permits `D` full repair chains. [pcc:unverified]

**Support gate.** Freeze an **insert-only** version. Define the state after every resolution, recompute the search path and debt, and prove a terminating progress measure and the cap after attachment. State worst-case insertion as descent plus up to `D` repair chains (`O(D log n)` with the current algorithm), with no amortized claim until a potential proof exists. Deletion must initially be forbidden or implemented by a full rebuild that re-establishes I1–I3. [pcc:unverified]

**Kill gate.** Kill the scheduling law if shallowest-first repair can fail to decrease a bounded global progress measure, or if no closed amortized potential survives arbitrary interleaving of insert and `repay`. Do not use a one-billion-operation height soak as a support gate for a mathematical guarantee; exhaustive small-state checking plus proof is the relevant gate.

### 4. C1 RotCoW-RB — semantics-first research, not the first implementation

**Why actionable.** Local copying at rotations with frozen retired nodes is an exact representation law, and bounded RB rotations give a concrete allocation envelope. The no-retry reader workload is worthwhile if linearizability and reclamation survive.

**Blocking defects.** E5/L2 do not by themselves prove linearizable lookup over successor relinks, frozen retired nodes, and descendants that remain reachable and mutable through other paths. The iterator claim is stronger still and lacks an ordered-traversal invariant. Atomic publication and EBR require a specified memory model; “plain loads,” “zero fences,” and C++/Rust data-race-free execution are not interchangeable. A retired node's fields being frozen does not freeze all nodes reachable from it. The scan rule also cannot give a global bounded-retirement guarantee when arbitrary readers may stall. [pcc:unverified]

**Support gate.** Build a finite transition-system model before optimized code. Force reader stalls around each child load, successor publication/splice, rotation publication, retirement, and allocator reuse. Prove or model-check a per-operation interval invariant and explicit linearization points for insert, delete, value update, and lookup; specify a weaker iterator semantics or prove its traversal invariant. State release/acquire or stronger ordering, EBR pin/unpin fences, and safe reuse. Test bounded memory only with cooperative bounded-pin readers. [pcc:unverified]

**Kill gate.** Kill local-only copying if a counterexample requires path copying or reader validation for the claimed map semantics. Kill the workload case if allocation/retirement remains inherent but no defensible advantage remains over seqlock/latched RB, optimistic AVL, and OLC B-tree under equivalent reader semantics. The report's numerical performance gates remain future experiment criteria, not evidence.

## Rejected as written

### C3 TopCache — reject: cache-layout wrapper with an invalid validation law

T3 does not follow from a single pre-publication epoch increment. A reader can start after the increment and finish after publication with the same observed epoch while the detached cache still describes the old top. A correct protocol needs write-in-progress/odd-even versioning or equivalent pre/post publication validation, atomic cache publication, and safe lifetime rules for cached subtree pointers. Validation cannot make an arbitrary base tree's pointer descent safe without its own reader/reclamation guarantees.

The claimed rarity is heuristic, while the rebuild-frequency law is not enforced by the pseudocode. Replacing `t` pointer levels with `t` Eytzinger probes is a cache-layout/prefetch optimization with no new worst-case advantage; the report itself limits the hoped-for gain to a cold-top workload. Do not proceed unless recast as an engineering experiment with a correct protocol and a genuinely new enforceable cache/coherence invariant. It must not be presented as a novel balanced-tree structure.

### C5 ERB — reject: contradictory bounds and incomplete dynamic layout law

`O(d)` in-node worst-case update is false for the supplied algorithm: reshape and split are `O(2^d)`. B3 does not ensure that `2^{d-2}` insertions precede another reshape. After a balanced reshape at low occupancy, only a few insertions can reach a deep exit; random-BST expected depth is not an adversarial guarantee. The proposed sorted-run detector is an unproved sketch and does not repair arbitrary sequences. Delete omits count maintenance, and the exit/child mapping plus internal split/merge needs a complete model.

This is a dynamic gapped/Eytzinger B-node layout, not a defensible improvement over optimized sorted/gapped B-nodes until it has a closed reshape invariant and honest `O(2^d)` worst-case repair accounting. No prototype should be prioritized. If revisited, B<sup>S</sup>-tree, ALEX/gapped arrays, CSB+, FAST-with-updates, and sorted-node B+-trees are mandatory comparison classes. [pcc:unverified]

### C6 MassScape — reject: adaptation trigger is not implementable as stated

One saturating byte per node cannot represent the required `τ·size(v)` access threshold for subtrees larger than 255, and neither subtree mass nor accesses-since-rebuild is represented by the pseudocode. Comparing a heavy child's mass to its parent's mass requires aggregated mass, not just the counters encountered on one search path. Sampling changes deterministic S4 to an expected statement. Local halving at rebuild is not sufficient aging for arbitrary drifting hot sets. Plain counter increments are data races under concurrent readers and can cause severe cache-line contention even when made atomic.

The size-depth lemma is established scapegoat machinery; the new adaptive component has neither an exact representation nor a proved weighted-depth bound. This is currently a biased/scapegoat-tree composition with counter-based read writes, not an actionable candidate. A future version needs explicit mass aggregates, bounded counter arithmetic, a deterministic aging/trigger law, and a potential including all counter and rebuild traffic before it earns a baseline comparison. [pcc:unverified]

## Required experiment contract after repair

A passing `std::map` random-operation soak is necessary but insufficient. Each surviving candidate needs a frozen manifest with exact operation semantics, fixed seeds, sorted/skewed/adversarial sequences, deletes and update-in-place, iteration, memory pressure, and failure rows. Report offered load, warm-up, throughput and p50/p99/p99.9, allocation and retirement high-water marks, bytes/node and bytes/key, dirty lines, LLC/dTLB effects, and separate algorithmic versus allocator/SIMD/NUMA/background-thread configurations. Avoid min-of-N selection and disclose code/layout variability as required by the source pack.

Most importantly, **support gates must first falsify the invariant or semantics failure modes above**. A height certificate checked only on generated traces, a throughput threshold, or a favorable allocator configuration cannot rescue an invalid transition rule. All performance numbers in the original report remain unexecuted predictions; this review neither repeats them as findings nor assigns any PCC standing.
