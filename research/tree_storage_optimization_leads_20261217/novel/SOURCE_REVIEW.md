# Independent adversarial source review of `MYTHOS_REPORT.md`

**Review date:** 2026-12-17  
**Inputs:** `novel/MYTHOS_REPORT.md`, `source_packs/DATABASE_STRUCTURES_20261217.md`, `prompts/COMMON.md`, and `prompts/NOVEL_STRUCTURES.md`.  
**Scope:** documentary and analytical review only. No literature search, implementation, simulator, benchmark, Lean proof, or PCC verification was performed. “Survives” below means only that a narrowly repaired research question merits a next experiment; it is not a novelty finding or a performance claim.

## 1. Verdict

The report is well organized and unusually explicit about proposed invariants, workloads, and kill criteria, but it does **not yet satisfy the prompt's novelty and coherence bar**. Ten sections exist, but several contain invalid guarantees, unsafe operations, or mechanisms explicitly inherited from prior art. The comparison matrix and ranking overstate what has been established.

- **No candidate is cleared for a public novelty claim.** This is a bounded review against the supplied pack, not a complete prior-art search.
- **Conditional analytical-simulator survivors:** C1 SVL-Map, C3 RSRF, C6 RPDA, C7 EEDC, and C8 BOFI. Each needs the repairs below before its simulator can be considered meaningful.
- **Conditional direct Rust microprototype survivor:** C9 H2B, after correcting its space invariant and shrink protocol. C1 and C7 may advance to Rust only after their simulator gates; C6 and C8 should remain simulator-only until substantially stronger gates pass.
- **Rejected in the submitted form:** C2 SRMS as a novel competitively guaranteed scheduler, C4 SIHC because its GC is unsafe, C5 TFHL because old-snapshot lookup is incorrect and its head bound is not a cap, and C10 DVL because it is principally Myers' known pointer machinery plus engineering details.
- The claim that the batch contains four candidates with adequate provable-worst-case coverage (`MYTHOS_REPORT.md:357`) is not supported. C2's competitive theorem does not cover its stated model, C9's space bound fails under capacity retention and edge deletion, C1's worst-case proof is only an incomplete sketch, and C10's asymptotic bound belongs to Myers' construction.

The appropriate next spend is therefore **small falsification models, not the approximately 45-person-day implementation program** proposed in the report.

## 2. Source-pack and prompt compliance

### 2.1 Important omissions and mismatches

1. **C1 has a direct representation-level prior-art hit in the supplied pack.** B<sup>S</sup>-tree (ICDE 2026) uses gapped nodes encoded by duplicated keys and branchless successor search (`DATABASE_STRUCTURES_20261217.md:158-160`). This directly contradicts the impression that duplicated-sentinel gaps are a distinguishing representation in C1 (`MYTHOS_REPORT.md:65-69`). Only the global velocity-dependent slack-allocation law remains as a possible contribution. B<sup>S</sup>'s keys-only evaluation also means it is a novelty comparator, not automatically a like-for-like KV performance baseline.
2. **The state-of-the-art map omits supplied 2026 work relevant to its strongest claims.** Wild Turkey is a counterexample to equating fewer compactions with lower write amplification; the EDBT learned-index evaluation shows that learning overhead can be substantial; RocksDB's interpolation-search result has undisclosed hardware/repetition details (`DATABASE_STRUCTURES_20261217.md:82-95`). These belong in the baseline and evidence cautions for C1/C8.
3. **C3's analysis ignores the pack's learned-filter warning.** Learned-filter FPR is query-distribution dependent and model memory must be charged (`DATABASE_STRUCTURES_20261217.md:37-38`). A locally uniform-within-bin assumption cannot support a general FPR statement or a robust comparison with Grafite.
4. **The primary-baseline requirement is weakened by the common plan.** The report makes external ALEX, Grafite, SuRF, Aspen, and Teseo merely FFI “sanity” references while using in-house simplified structures as primary arms (`MYTHOS_REPORT.md:367`). The prompt requires strong matched baselines, not only a same-harness strawman. An in-house arm is useful for isolating a mechanism, but it cannot by itself establish dominance over the named state of the art.
5. **The measurement plan does not address all supplied benchmark pitfalls.** It controls allocator/SIMD/NUMA but omits code-layout randomization, steady-state compaction admission, explicit amplification numerators/denominators, peak temporary merge space, and offered-load controls for scheduler tail claims (`DATABASE_STRUCTURES_20261217.md:162-184`).
6. Two bibliography entries marked `[verify]` could already have been reconciled from the pack: ALEX is DOI `10.1145/3318464.3380606`, and PGM-index is `10.14778/3407790.3407835` (`DATABASE_STRUCTURES_20261217.md:49-53`), not the DOI strings printed at `MYTHOS_REPORT.md:440-442`. These are citation defects, not evidence about candidate viability.

### 2.2 Prompt scorecard

| Requirement | Review finding |
|---|---|
| At least ten coherent candidates | **Not met as written.** Ten sections exist, but C4/C5 have correctness failures and C8 lacks a valid global maintenance algorithm. |
| New invariant/decomposition/routing/layout/scheduling law | **Partially met.** C1, C3, C6, C7, C8, and C9 retain a narrowly articulable candidate law. C2 and C10 are direct applications of cited algorithms; C4 is principally memoization unless its unsafe GC coupling is redesigned. |
| At least two provable worst-case designs | **Not demonstrated.** Classical bounds quoted for known components do not prove the proposed adaptive systems. |
| At least two simulator-falsifiable designs | **Met in principle.** C1, C3, C6, C7, and C8 all have inexpensive discriminating models, although C3/C8 need semantic repairs first. |
| Strong baselines and adversarial workloads | **Partially met.** Workload lists are broad; primary baselines and several support gates are too weak or internally inconsistent. |
| Correctness, recovery, iteration, concurrency | **Partially met.** Many obligations are named, but naming a `loom` or Lean check does not repair the algorithms. |
| Information-gain-per-day ranking | **Present but miscalibrated.** C2 and C10 rank too high because inherited/invalid bounds are treated as the main information value. |

## 3. Candidate-by-candidate audit

### C1 — SVL-Map: **conditional simulator survivor; representation novelty rejected**

**What may remain novel.** The sole defensible candidate is a *global, explicitly budgeted* allocation of slack across strata using measured write velocities. The duplicated-key gaps and gapped-array routing are known; B<sup>S</sup>-tree is a particularly close supplied-source hit, while ALEX/PMA already cover adaptive gapped layouts.

**Defects that must be repaired.**

- The optimality derivation covers only the static model \(\sum_i v_i/s_i\) with one exact global constraint. Lazy recomputation of \(\gamma\), per-stratum clamps, and stale EWMAs invalidate both exact budget compliance and the claimed optimum (`MYTHOS_REPORT.md:68-82`). The report must distinguish the static allocation theorem from the dynamic heuristic. [pcc:unverified]
- `v̂_i += 1` is not an EWMA. A decay/update interval, estimator normalization, delete semantics, and drift response are required.
- Splitting when the nearest gap is farther than `B` does not by itself prove the stated worst-case bound. The proof must account for split recursion, routing updates, concurrent readers, and the per-operation slice of incremental re-spacing.
- A 1.3× win over uniform slack is insufficient: a good adaptive per-node density policy may capture most of the benefit without global velocity state.

**Vehicle and gate.** Build a small event-driven allocation simulator first. Compare exact SVL, stale/clamped SVL, uniform slack, local density feedback, and an ALEX-like model-positioned arm at equal total slots. Include inserts/deletes, hotspot drift, estimator lag, and split/respace work. **Support:** the dynamic law retains at least 1.3× lower total elements moved than the best non-SVL arm on the declared stable-skew family, obeys the global budget, and has a bounded degradation under drift. **Kill:** it beats only uniform slack, loses the budget after clamps/lazy updates, or its advantage disappears when split/respace work is charged. Only then build a Rust control experiment with B<sup>S</sup>/ALEX-like mechanisms represented explicitly. [pcc:unverified]

### C2 — SRMS: **rejected as submitted; optional engineering trace study only**

The trigger \(P_u\ge C_u\) is a direct ski-rental mapping, not by itself a new scheduling law. More importantly, the advertised theorem does not cover the system described.

- Classical ski rental assumes a fixed purchase price within an epoch. Here `C_u` changes on writes, while `P_u` accumulates on reads; the threshold can move and merge epochs are not cleanly defined (`MYTHOS_REPORT.md:100-110`).
- Shared bandwidth couples units. A per-unit offline OPT summed across units is not generally feasible for the coupled problem, and largest-`P/C`-first has no stated competitive guarantee.
- LSM cascades and read-cost interactions are acknowledged, but they are exclusions from the theorem rather than minor caveats. The asserted \(2(1+\delta)\) estimation-error bound is not derived.
- SILK and production compaction scheduling are relevant to bandwidth/tail behavior (`DATABASE_STRUCTURES_20261217.md:21-26`), not merely size/age thresholds.

A trace simulator could still be useful **as an engineering comparison**, but only with fixed-cost epochs, a feasible coupled offline optimum or a clearly labeled hindsight heuristic, and cost-based/size/age/SILK-like arms. It should not occupy the novelty batch's top rank or carry a 2-competitive claim. No Rust prototype is justified on the current text.

### C3 — RSRF: **conditional simulator survivor, held behind prior-art and semantics gates**

The report itself identifies Oasis/Oasis+ as potentially close prior art (`MYTHOS_REPORT.md:126`). Until that boundary is checked, rank-space binning plus extremal offsets cannot be called new. The static structure is nevertheless cheap enough to model if repaired.

- A PGM error certificate on stored keys is not automatically a rank certificate for arbitrary query endpoints. The “certified nonempty” derivation needs a theorem over predecessor/successor insertion ranks for all query keys. Returning `MAYBE` is safe but does not validate the claimed definite-nonempty shortcut.
- Quantization rounding is unspecified. Boundary tests must round outward or they risk false negatives.
- The claimed worst-case FPR of `2/c` is not implied by the invariants; a filter can return `MAYBE` for every empty query, so 1 is the only general bound without additional assumptions. The \(2^{1-q}\) expression is a local-distribution model, not a robust FPR guarantee.
- Model segments, rank directory, inverse-mapping metadata, and nonempty-bin storage all belong in equal-bits comparisons. The source pack expressly requires query-distribution-aware learned-filter evaluation.
- The dynamic variant is incoherent: counting bins do not maintain exact min/max extrema after deletion, and local model refinement requires precise reindexing of affected bits/extrema. Restrict the survivor to immutable runs.

**Vehicle and gate.** First resolve Oasis/Oasis+; then implement an exhaustive small-key analytical simulator with outward rounding and exact enumeration of all stored sets/ranges at small sizes. Compare against Grafite, SuRF/Rosetta, and the closest learned-segment construction at equal *total* bits, under empty/nonempty, clustered, and query-adaptive traces. **Support:** zero false negatives exhaustively and at least 2× FPR improvement over the strongest available comparator on a predeclared sparse-key family without an unacceptable robustness collapse. **Kill:** direct prior art subsumes the mechanism, the endpoint certificate fails, or the win exists only under locally uniform query assumptions. No dynamic Rust variant is warranted. [pcc:unverified]

### C4 — SIHC: **rejected for unsafe GC; no prototype until redesigned**

The memo as a read cache is coherent in principle, but the GC coupling is wrong. An active snapshot with no memo entry still needs a visible version. Reclaiming everything outside memo targets and the newest version can delete exactly that version (`MYTHOS_REPORT.md:166-168`). Evicting the oldest entry when the memo is full can recreate the bug even for a previously memoized active snapshot. Computing “newest ≤ s” from a memo that lacks an entry for `s` is impossible without additional chain information.

Other omissions include transaction-status visibility (not just timestamp comparison), concurrent sorted-array insertion/resizing, and a strong baseline such as a shared-snapshot materialized visibility cache. If GC simply falls back to Steam for keys/snapshots missing entries, the remaining mechanism is mostly lazy memoization, so novelty must be re-argued.

**Disposition:** do not build the proposed micro-engine as a novelty candidate. A redesign must provide a complete active-snapshot GC proof for hits, misses, evictions, and chains created after snapshot registration. Only then would a Rust history-checker prototype be appropriate.

### C5 — TFHL: **rejected in the submitted form**

For `s < T_f`, `get` searches only a segment, but a version with `end_ts > T_f` resides in the head and may be visible at old snapshot `s` (for example, a still-live version begun before `s`). The scan algorithm merges head and segment; point lookup must do the equivalent (`MYTHOS_REPORT.md:184-195`).

The claimed head bound is not a worst-case cap: a long-lived snapshot plus sustained updates can require unbounded retained versions. An overflow page changes physical placement, not that logical growth, so “bounded by H” is unsupported. Split/merge behavior for time-segment indexes and crash-atomic fence/segment publication also need fuller algorithms.

The decomposition may be revisited after C4-style visibility semantics are fixed, but its high implementation cost and proximity to MVBT plus cold-history compaction make it a poor information-per-day choice now. No Rust prototype should precede a corrected operational model.

### C6 — RPDA: **conditional analytical-simulator survivor**

Cross-vertex reference compression with pinned immutable referenced versions and a one-old-version migration rule is a genuine candidate decomposition, rather than just PMA/CSR renaming. It remains a combination of WebGraph-like references and version CoW, so the novelty case rests specifically on the retention/migration invariant.

- The algorithm does not show how reference cycles are prevented while preserving forest depth `D`, nor all unpin/migrate/refcount transitions.
- “At most two versions” is not automatically “at most 2× total space”: masks, extras, sketches, and reference-choice state are additional.
- Similarity candidate generation and MinHash maintenance must be charged to updates. Recovery cannot simultaneously assume references are a deterministic function of the edge set and require a reference-choice log without specifying which is authoritative.
- Synthetic RMAT/copying graphs are useful controls, but compression claims also need real similar-neighborhood datasets and an explicit ER negative control.

**Vehicle and gate.** Simulator only: exact decode on small graphs, then bits/edge, reference depth, pinned bytes, extras growth, CoW bytes, and reference-selection work under churn. Compare explicit CSR+log, static reference compression rebuilt at epochs, and a functional/compressed dynamic-adjacency model. **Support:** at least 2× total-space reduction on the declared copying/web-like family at no more than 10× CoW-plus-selection bytes per inserted edge, with depth/refcount invariants always restored. **Kill:** gains depend on uncharged sketch/reference work, high-churn migration cannot enforce one-old-version retention, or static epoch rebuilds dominate at the same query/update envelope. Rust is premature before those results.

### C7 — EEDC: **best first analytical simulator; Rust only after model support**

The query-aware code-assignment objective is a specific layout law and therefore survives the initial novelty screen, subject to a later literature check. It is not merely a renamed BitWeaving kernel.

The optimization procedure is not yet justified by the objective. Sorting by `q/f`, trying prefix cuts, and greedily minimizing a local expression is not shown to minimize total expected surviving slices. A full binary prefix tree can yield variable-length codes, whereas the fixed-slice scan needs an explicit fixed-width/padding definition. The word-survival formula assumes independent tuple membership; exact block calculations may require without-replacement distributions. The pseudocode's `sign(c_i)` mask also needs a precise bit-vector definition.

**Vehicle and gate.** A half-to-one-day simulator should enumerate small dictionaries exactly, compare greedy assignment with exhaustive optimal assignment, and model fixed-width MSB-first codes. Baselines must include order-preserving, data-frequency/Huffman-like, random, and query-optimal codes, with training and evaluation predicate mixes disjoint. **Support:** at least 1.3× fewer slice words than the best practical baseline on held-out skewed equality/IN mixes, near-optimal greedy behavior on exhaustive small cases, and no material uniform-query regression after code-build cost is charged. **Kill:** greedy is frequently far from optimal, gains vanish under fixed-width semantics, or wins rely on the independence approximation. A scalar Rust kernel is justified only after this gate; SIMD remains a separate arm.

### C8 — BOFI: **conditional geometry simulator survivor; current maintenance lemma is false**

Point-bounded overlap with local repair is a plausible geometry law, but PebblesDB guards and Fluid/Lazy Leveling must be primary comparators, not generic tiered/leveled strawmen (`DATABASE_STRUCTURES_20261217.md:15-19`).

Merging only `S = stab(x)` at one deepest point does not prove global depth restoration. Another point `y` can already have depth `k+1`, share only a proper subset of `S`, and remain above `k` after `S` is replaced. The algorithm needs a repair loop with termination/work bounds or a different merge selection rule. Space `≤ 1 + tombstone slack` is also false for `k > 1`: overlapping fragments can retain multiple versions/distinct copies of keys. Finally, the write-amplification conjecture has no level-creation argument and should not appear beside proved bounds without much stronger separation. [pcc:unverified]

**Vehicle and gate.** An interval/event simulator should adversarially search for depth violations, count all repairs, and track live-space and temporary merge space. It should compare BOFI with guard-based fragmentation, tiering, leveling, and lazy leveling at matched point-read depth/filter budgets. **Support:** a terminating repair rule restores depth after every seal, no adversarial interval sequence causes unbounded local cascades, and BOFI occupies a nonempty Pareto region after charging all merges. **Kill:** any finite counterexample defeats the proposed repair rule, or the Pareto region vanishes once guard-based baselines and peak space are included. Do not start a Rust LSM before the geometry survives.

### C9 — H2B: **conditional direct Rust microprototype after invariant repair**

The persistent heavy-ID bitmap plane and degree hysteresis are specific enough to test, although the idea is close to the classical heavy/light decomposition plus known bitmap layouts. Its novelty is therefore modest and rests on dynamic maintenance with a rigorous total-space law.

The current space proof is invalid. `h` is a high-water capacity with a freelist, not the current heavy count; no shrink protocol maintains `h ≤ 2√(2m)` after edge deletions and repeated `m_ref` resets. The section also says `≤4m` bits in one place and `≤8m` in another (`MYTHOS_REPORT.md:292-308`). Hysteresis alone does not repair either issue. A correct law needs generation-based shrinking/repacking and amortized reclassification accounting.

**Vehicle and gate.** After specifying shrink/repack and exact mixed heavy/light intersection semantics, a small Rust microprototype is more informative than a elaborate analytical simulator because the core operations are simple. Use galloping lists and EmptyHeaded-style per-set adaptive bitmaps as strong arms. **Support:** at least 1.5× lower intersection time on a predeclared heavy-heavy pattern family, no more than 5% update-throughput regression, and measured total bytes within the repaired bound through growth *and shrink* traces. **Kill:** repacking/churn consumes the query gain, the space bound fails, or adaptive per-set layouts match it at lower memory. BFS-only and threshold-oscillation traces are mandatory negative controls.

### C10 — DVL: **rejected as a novel candidate**

The report concedes that the pointer rule and logarithmic bound are Myers' (`MYTHOS_REPORT.md:320-338`). Copying a timestamp into the pointer header, constructing only above a threshold, and using epochs are implementation optimizations, not a sufficiently new invariant or decomposition for this lane.

The proposed side-array baseline is also mischaracterized: a dynamic `(ts,ptr)` array has amortized O(1) append via doubling, not O(L) rebuild on every append. It is likely a particularly strong locality baseline. A microbenchmark could inform an MVCC implementation, but it should not consume a novelty-candidate slot or rank fifth in this batch.

## 4. Revised information-gain-per-day program

These are proposed research actions only; no ratios below are measured results. Days are rough caps for deciding whether to stop, not schedules or execution receipts.

| Revised rank | Candidate | Cheapest useful vehicle | Why it earns the next day | Advance condition | Immediate stop condition |
|---:|---|---|---|---|---|
| 1 | C7 EEDC | Exact analytical simulator, 0.5–1 day | Small exhaustive cases can invalidate the greedy objective and fixed-width semantics before kernel work. | Greedy tracks exhaustive optima and beats all practical code-assignment arms on held-out target mixes. | Objective/algorithm mismatch or no advantage under exact enumeration. |
| 2 | C1 SVL-Map | Event-driven slack simulator, 1 day | One model isolates the only remaining possible contribution: global velocity-weighted slack. | Beats local adaptive density, not just uniform, with respace/split work charged. | B<sup>S</sup>/ALEX-like adaptive controls capture the gain or the dynamic law breaks its budget. |
| 3 | C8 BOFI | Adversarial interval simulator, 1–2 days | A tiny counterexample generator can settle depth restoration and expose cascade/space failures. | Terminating global repair plus a nonempty Pareto region against guards/lazy leveling. | Any unrepaired depth violation or no Pareto region. |
| 4 | C6 RPDA | Compression/update simulator, 1–2 days | Avoids a large graph-system build if pinning/reference selection is uneconomic. | Total-space win survives churn, sketches, extras, and reference-selection charges. | Static reference rebuilds dominate or invariants cannot be maintained cheaply. |
| 5 | C3 RSRF | Prior-art gate, then exhaustive filter simulator, 1 day | Cheap, but only after Oasis/Oasis+ and endpoint semantics are resolved. | Exact no-false-negative checks and a robust equal-total-bits target-family win. | Subsumption by prior art, failed endpoint proof, or distribution-only advantage. |
| 6 | C9 H2B | Small Rust microprototype, 2–3 days, after specification repair | Intersection/update code is small enough to answer the layout question directly. | Query/update/space gates all pass on growth and shrink traces. | Repack overhead or adaptive bitmaps erase the benefit. |

**Later Rust prototypes:** C7 first, then C1, conditional on their simulator gates. C8 and C6 require the stronger simulator outcomes above before any systems implementation. C3 remains static and simulator-only until its prior-art and correctness gates clear. C2, C4, C5, and C10 receive no prototype allocation under the current designs.

## 5. Minimum cross-cutting experiment contract

Any surviving prototype should retain the report's useful anti-goals while adding the following:

1. **One mechanism per primary comparison.** Same key/value semantics, durability, allocator, concurrency, memory budget, and maintenance bandwidth. External state-of-the-art implementations are primary comparators where available; simplified in-house arms isolate mechanisms but do not establish state-of-the-art dominance.
2. **Explicit accounting.** Define read/write/space amplification numerators and denominators; include WAL, filters/models, sketches, old versions, reference metadata, temporary merge space, retraining/re-encoding, and failed/timed-out work. Never infer write amplification from compaction counts.
3. **Correctness before timing.** Differential traces, exhaustive small-state filter/interval cases, snapshot histories including memo misses/evictions, recovery with torn publication, and shrink/delete-heavy traces. A proof sketch is not a proof; inherited bounds must be labeled with their actual owner.
4. **Adversarial and negative workloads.** Moving hotspots, query adaptation, dense/clustered keys, long-prefix strings, duplicates, threshold oscillation, graph shrink, high churn, uniform operations, and pinned snapshots. Keep declared worst workloads even when a candidate is expected to lose.
5. **Measurement hygiene for any eventual prototype.** Multiple independent layouts/builds, repeated paired runs, steady-state admission, offered load and tail reporting, CPU/memory/background-thread controls, and hardware/source manifests. This review does not assert that any such measurement has occurred.

## 6. Bottom line

The report has useful raw material, but its current ranking rewards classical bounds and optimistic proof sketches too heavily. The highest-value action is to falsify the narrow surviving laws cheaply: **C7, C1, C8, C6, and C3 by analytical simulators; C9 by a small corrected Rust microprototype.** C2 and C10 should leave the novelty batch, and C4/C5 must be redesigned for correctness before reconsideration. No candidate currently supports a benchmark, superiority, verified-novelty, or PCC claim. [pcc:unverified]
