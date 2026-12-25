# Independent source review: B-tree Mythos leads

**Date:** 2026-12-17  
**Scope:** `btree/MYTHOS_REPORT.md`, checked against `source_packs/DATABASE_STRUCTURES_20261217.md`, `prompts/COMMON.md`, and `prompts/BTREE.md`.  
**Evidence status:** This is a design and source review only. No experiment was run, no performance result is asserted, and no verification standing is assigned to any proposal.

## Executive verdict

The report is a useful design inventory, not yet an implementation-ready research plan. It satisfies the prompt's numerical and structural requirements: seven candidates, separate I/O and cache models, explicit invariants, negative predictions, and proposed support/kill gates. It also avoids presenting unrun designs as measurements. Its strongest feature is that most candidates attempt a real invariant rather than merely renaming a B+-tree.

Advancement should nevertheless be conditional:

1. **No novelty claim is established.** The report's own post-cutoff queue is incomplete relative to the supplied source pack. FB+-tree (2025), B<sup>S</sup>-tree (2026), concurrent balanced augmented trees (2026), and RocksDB SST interpolation search (2026) must enter the relevant prior-art boundaries.
2. **Several stated bounds or correctness arguments are incomplete.** In particular, C1 lacks the writer/re-range-delete synchronization needed by FRESH; C3's recovery and report-rate arguments need repair; C4 has a lost-update interleaving and does not establish its chain bound; C7's append separator is not defined for arbitrary ordered keys.
3. **The proposed experiments are too large for first contact.** Each lead needs a small correctness/model experiment before the reported 10<sup>8</sup>-key, crash-heavy, or 128-thread study.
4. **External structures are not automatically strong matched baselines.** Static layouts, rebuild-based FAST, keys-only B<sup>S</sup>, and dynamic transactional B+-trees answer different questions. Comparisons must first equate mutation, payload, duplicate, scan, isolation, and recovery semantics.

### Novelty screen

A renamed B+, B*, Bε, Bw-tree, ART, Masstree, or learned index is not actionable without a new layout, routing, split, compression, or concurrency invariant. Under that rule:

- **Worth retaining for falsification:** C1's cover/freshness/amputation rules, C2's key-contiguous extent occupancy layer, C3's absolute-report drift law, C5's capped-separator ambiguity routing, and C6's fence-derived error-gated child-group speculation. These propose identifiable invariants, although their novelty remains unchecked. [pcc:unverified]
- **Narrow but not automatically disqualified:** C7 states a queue-lag/headroom scheduling law. It must beat top-down and rightmost preemptive splitting, not merely a naive 50/50 split.
- **Reject as currently specified:** C4 has new concurrency machinery, so it is not rejected as a renamed Bw-tree; it is rejected because the given protocol is unsafe and its claimed chain bound does not follow. A corrected protocol would be a new revision requiring fresh review.

## Source and prompt fidelity

### What the report does well

- It distinguishes DAM, command-cost, cache-line, and concurrency models rather than mixing page I/O with nanoseconds (report §1.1).
- It names established comparison classes and gives losing regimes and adversarial examples for most candidates.
- C5 and C6 address worst-case path behavior rather than relying only on average key distributions.
- C1, C2, and C7 recognize that deletion, structural modification, background work, reclamation, and recovery are part of the design.
- The experiments generally request matched allocators, NUMA placement, SIMD controls, and background-thread accounting, consistent with `COMMON.md`.

### Required source corrections and additions

| Report area | Source-based review action |
|---|---|
| Foundational citation | The Bayer–McCreight DOI in report §1.2 differs from the source pack. Reconcile it against the primary record before reuse; the pack gives `10.1007/BF00269252`. |
| Prefix/routing leads C5/C6 | Add PostgreSQL 19 suffix truncation and bottom-up deletion details, not only an older version-dependent recollection. Add FB+-tree's prefix/feature comparisons and string workloads. |
| SIMD/layout baselines C5/C6 | Add B<sup>S</sup>-tree's gapped nodes, duplicated-key encoding, AVX-512 successor search, and optional compression. Its keys-only API makes it a layout reference, not a like-for-like dynamic KV baseline. |
| Approximate augmentation C3 | Review *Concurrent Balanced Augmented Trees* (PPoPP 2026). Its query-dependent losses and NUMA/reclamation protocol are directly relevant; the current baseline list is incomplete without it. |
| Interpolation C6 | Add RocksDB's 2026 SST interpolation-search documentation to the novelty screen. Its disclosed narrow, near-uniform regime is also a warning against extrapolating from dense keys. |
| Static/dynamic comparisons | Apply source-pack pitfall 5 explicitly: Chilimbi clustering had no updates, FAST uses buffering/rebuilds, and B<sup>S</sup> stores keys only. A bulk-loaded upper bound is a separate static experiment. |
| Measurement protocol | Add code/link-layout variation and forbid min-of-N selection. The source pack cites Mytkowicz et al. and Stabilizer; repeated runs of one binary do not remove layout bias. |

The report's statement that no browsing or tools were used is consistent with the original generation prompt. This review relies only on the supplied files and does not convert the source pack's bibliographic records into independent novelty verification.

## Cross-cutting model and experimental corrections

### 1. Path length, I/O, and cache costs

- Keep **logical path length**, **nodes visited**, **dependent cache misses**, **I/O commands**, and **bytes transferred** as separate observables. C5's sideways hop increases nodes visited without necessarily increasing tree height; C6 may reduce dependent latency while increasing fanout-related height and bandwidth; C2 may reduce commands while increasing bytes. [pcc:unverified]
- A `c + βs` command model is a local approximation, not a general cloud/NVMe law. Queue depth, device parallelism, readahead, maximum request size, IOPS/throughput caps, and page-cache state must be fixed. Emulated delay is a model control and must not be reported as physical-device evidence.
- Cache estimates must include node lines actually searched, TLB entries, allocator layout, huge pages, memory-level parallelism, and bandwidth consumed by useless prefetches. Hot-root/cached-upper-level and cold-cache cases should be reported separately.
- Prove bounds under the actual variable occupancy and mutation rules. Full-capacity `f^hB` arguments do not by themselves give relative error on sparse or skewed subtrees.

### 2. Mutation, isolation, and recovery semantics

Before timing, each candidate needs one explicit state machine covering lookup, point insert/update/delete, range delete where applicable, ordered scan, split/merge, and concurrent structural modification. It must specify:

- linearization or isolation points and path-version validation;
- duplicate and variable-length-key behavior;
- cursor behavior when nodes move, merge, or are amputated;
- WAL/commit ordering, page-LSN idempotence, undo/redo, and reusable-space rules;
- snapshot/MVCC visibility where claimed;
- background-thread failure and crash recovery.

A proof sketch over an abstract ordered map is useful but does not discharge these protocol obligations.

### 3. Strong, comparable baselines

Use the same code, page/node size, key and payload representation, allocator, buffer manager, durability mode, and worker count wherever possible. At minimum:

- **Dynamic general baseline:** a production-strength B+-tree with B-link/OLC-style reads, shortest/suffix-truncated separators, deliberate split policy, and the same scan and mutation API.
- **Lead-specific ablation:** the identical candidate with only the new invariant disabled. This is essential for C2 extent placement, C3 counts, C4 deltas, C5 capped separators, C6 speculation, and C7 split-ahead.
- **External references:** PostgreSQL nbtree, OpenBw-tree, ART/Masstree, Bε implementations, FB+, B<sup>S</sup>, or learned indexes only where their semantics match. Otherwise label them as context or static/layout references.

### 4. Mandatory workload and measurement contract

Every eventual performance experiment should include sorted/append, uniform, Zipf, delete/reinsert churn, short and long scans, duplicates, long-common-prefix strings, variable-length records where relevant, and buffer/memory pressure. Use a specified offered-load model, steady-state warm-up, foreground plus background CPU/I/O, and p50/p99/p99.9 rather than throughput alone.

Fix ISA, compiler flags, key width, batching, allocator, allocation order, huge pages, NUMA first-touch, thread placement, and reclamation. Then vary allocator or NUMA placement as explicit secondary factors. Use multiple independently linked/layout-varied builds, paired repetitions, and uncertainty intervals; do not select the minimum or best run.

## Actionable ranking

The ranking is by **smallest useful falsification cost after correctness repair**, not by predicted impact.

| Rank | Lead | Disposition | First gate |
|---:|---|---|---|
| 1 | C5 LCS-split | Revise routing, then prototype | Exact routing through adversarial splits/merges, duplicates, and one-hop checks |
| 2 | C3 DBC-tree | Proof/semantics gate, then concurrency prototype | Correct drift bound and recovery semantics on a small dynamic-tree model |
| 3 | C6 GAD | Prior-art screen plus focused ablation | Exact error bound and isolation of speculation from CSB+ and full-node prefetch |
| 4 | C1 Bδ-tree | Correctness redesign before performance | Serialized reference model, then crash/MVCC/concurrent range-delete tests |
| 5 | C2 XC-tree | Allocation/model prototype only | Extent invariant and crash model; realistic command/byte/tail trade-off |
| 6 | C7 SAL | Narrow scheduling experiment after generalization | General rightmost separator and arrival/headroom assumptions |
| 7 | C4 CDN | Reject current protocol | A revised, model-checked version/mode/CAS protocol is required before code |

## Lead-by-lead findings and smallest discriminating experiments

### 1. C5 — LCS-split

**Why actionable.** CAP plus AMBIG is a concrete routing invariant with a cheap implementation surface and a meaningful adversarial regime. It is not merely prefix compression: the proposed cap decouples interior fanout from separator length. The novelty is limited precisely to that cap, its exact-fence routing rule, and its mutation behavior; shortest separators and suffix truncation are established in the source pack.

**Required corrections.**

- Rewrite `route` with explicit child/separator indexing. The current `upper_bound`, “equal goes left,” `child_i`, and `child_{i+1}` combination is ambiguous.
- State how exact high fences are read and validated during OLC, and how splits, merges, bottom-up deletion, and rightmost-link movement update them. A validated parent alone does not validate a moved child.
- Define equal-key handling. A shortest strict separator need not exist between duplicates; leaf posting lists or another duplicate rule must be part of the semantics.
- Bound the two full fences' space or define an overflow representation. CAP does not help if adversarially long fences consume the node.
- Compare against PostgreSQL-style suffix truncation and FB+-style prefix/feature routing. B<sup>S</sup> is a secondary layout reference unless the same dynamic KV semantics are implemented.

**Smallest experiment.** Implement a single-threaded, in-memory B+-tree with pluggable split/separator policy and an ordered-map oracle. Exhaustively check every routed key and between-key probe after each operation on small randomized trees. Use fixed-width keys, duplicates, URL-like strings, the report's long-prefix family, and adversarial insert/delete orders. Record fanout, height, exact node visits, hops, utilization, and separator/fence bytes before measuring latency.

**Support gate.** No misrouting or cursor divergence; at most one hop per AMBIG level under all checked mutations; CAP fanout floor holds; on the adversarial family, height and dependent-node visits beat uncapped shortest-separator and PostgreSQL-like policies without exceeding the declared utilization budget. Uniform fixed-width behavior must remain within a predeclared noise/regression band. [pcc:unverified]

**Kill gate.** Correct routing requires more than one sideways hop, unbounded per-slot full keys, global revalidation, or a new root-to-leaf retry on ordinary splits; or the utilization/fence-space cost removes the fanout advantage on realistic string families.

### 2. C3 — DBC-tree

**Why actionable.** Absolute-value self-healing reports are a specific augmentation invariant, and a small model can falsify the error/report analysis before a multicore implementation. It should not advance as “just approximate counts”: DRIFT, ABS, split/merge behavior, and consumer semantics must remain explicit.

**Required corrections.**

- Recheck the root-report bound. The threshold at the highest non-root level contains fanout and utilization factors that are absent from the reported `O(H·updates/(εN))` expression. Report a bound using actual minimum occupancy and integral thresholds.
- Define whether approximate ranks/counts may be non-monotone or negative at range endpoints. If consumers require non-negativity and monotonicity, add invariants or explicit clamping semantics rather than silently assuming them.
- Repair recovery. If both `S_u` and parent counts are unlogged, ABS does not guarantee that the next report writes a true value. Specify which local counts are logged or reconstructed, and prohibit use of error-bounded answers until the required recount finishes.
- Cover parent changes, split/merge report races, net-drift cancellation, monotone churn, highly unequal child occupancies, and integer thresholds that make leaf reports nearly per-update.
- Add the 2026 concurrent augmented-tree work and sampled/statistical estimator baselines. Exact ancestor-count updates alone are not the full strong-baseline set.

**Smallest experiment.** Build an abstract dynamic-tree simulator with fixed capacity but variable occupancy. Run monotone inserts, alternating insert/delete, one-subtree skew, splits, merges, and simulated crash/restart. Compare stored and exact counts at every node and calculate report counts at every level. Only after this passes should a plain/OLC, exact-counted, sampled-estimate, and DBC implementation be compared under controlled NUMA placement.

**Support gate.** The measured model error never exceeds the corrected bound, including after declared recovery states; report counts match the corrected level-by-level bound; all advertised count/rank consumer semantics hold. In the subsequent concurrency test, root/ancestor writes fall relative to exact counting and throughput remains within the original plain-tree regression budget at fixed error.

**Kill gate.** The bound needs global exact recounts after ordinary crashes, error is materially worse on sparse/skewed children, or reduced root traffic is offset by leaf/parent reports and added height. A violation on the small model stops implementation work.

### 3. C6 — GAD

**Why actionable.** FENCE-INTERP and ERR-EXACT are testable layout/routing metadata invariants, and speculation can be ablated without changing answers. The idea is not accepted merely because interpolation is fence-derived: existing interpolation search, learned positioning, CSB+, and full-node prefetch bound the novelty.

**Required corrections.**

- Prove the interpolation error bound with integer rounding and separator endpoint conventions, then recompute it under child splits, merges, and non-uniform fanout. [pcc:unverified]
- Separate four effects: contiguous child groups, prefetching the current child, guessing grandchildren, and enlarged per-child metadata. The current `+11 B/entry` fanout loss may itself add a level.
- Replace the approximate “half the dependent misses” language with a conditional model tied to error, cache state, MLP, and node size. Include useless-prefetch bandwidth and TLB pressure.
- Specify safe address lifetime and canonical-address rules for speculative prefetches. Epoch-retained slabs must be part of the measured configuration.
- Add RocksDB SST interpolation to prior art and use dynamic, payload-carrying baselines. ART/HOT and B<sup>S</sup> results cannot substitute for matched B+-tree ablations.

**Smallest experiment.** One single-threaded in-memory implementation with four configurations: plain CSB+, CSB+ plus ordinary full-child prefetch, GAD without metadata expansion where feasible, and full GAD. Use dense, uniform, clustered, and lognormal keys; existing-key and absent-key lookups; cold and warm cache; fixed SIMD search, allocator, huge pages, and allocation order. Validate ERR-EXACT exhaustively on every changed node.

**Support gate.** No result changes; the stored error always covers observed error; speculation reduces dependent latency after subtracting the effect of ordinary prefetch, with bandwidth and added-height costs inside the declared budget. Clustered/non-interpolable inputs must gracefully disable speculation.

**Kill gate.** The original uniform-key minimum is not met, gains disappear against CSB+ plus ordinary prefetch, or metadata-induced fanout/height and bandwidth erase the win. Do not proceed directly to 32 threads if the single-thread ablation fails.

### 4. C1 — Bδ-tree

**Why potentially valuable, but not yet safe.** COVER/FRESH/AMPUTATE is a real deletion/compression-style invariant and has a clear retention workload. However, deferred deletion is only useful if concurrent insertion, snapshots, cursor movement, and space reuse preserve exactly the same logical map.

**Required corrections.**

- Close the insert race: an inserter can observe no covering tombstone, a range delete can then record/commit one, and the inserter can subsequently write a younger covered leaf entry. FRESH requires path-version revalidation, held coupling, or another stated serialization rule at the leaf write.
- Clarify whether a partial child both records a tombstone at the parent and receives a recursive tombstone. Avoid duplicate covers and specify how a child's own per-slot lists are redistributed when that child splits or merges.
- Specify transaction commit versus node modification order. The unlink, persistent reclaim-queue entry, WAL commit, and reusable-space state must be crash atomic; FRESH alone does not make redo/undo idempotent.
- Replace the MVCC “logically deleted iff” wording with snapshot-dependent visibility. Retention must cover both reader epochs and snapshot horizons, including descendants not yet visited by reclaim.
- Add cursor isolation semantics and dead-lock/latch-order rules for two-node pushes and amputations.

**Smallest experiment.** First write a single-threaded ordered-map differential harness and a crash-state model for record/push/amputate/reclaim. Then add two-thread interleavings of range delete versus insert, snapshots opened around commit, and cursor movement across amputated subtrees. Only after these pass, prototype the retention loop at modest scale against eager deletion and leaf-level marking; Bε range messages and partition/drop are secondary architectural references.

**Support gate.** All model, crash, MVCC, and concurrency checks pass with bounded tombstone lists and no unsafe page reuse. On large retention ranges, the prospective latency/write gates in the original report are then evaluated with reclaim and snapshot retention fully charged, and with small-range gating exercised.

**Kill gate.** FRESH requires root/global serialization, correctness needs per-entry timestamps or eager traversal, amputated-space recovery cannot be made idempotent, or lookup/reinsert overhead exceeds the original kill budget. No large benchmark should precede this gate.

### 5. C2 — XC-tree

**Why lower priority.** Key-contiguous extents with occupancy and reuse-after-flush rules form a genuine layout invariant, but the implementation and recovery surface is much larger than C5/C3/C6, and foreground tail risk is intrinsic to multi-page moves.

**Required corrections.**

- Qualify the scan command bound by the actual read policy. Per-page fallback does not have the same command count as full-extent reads, and partial first/last extents need explicit accounting.
- State that moved source slots are immutable from copy until safe reuse; X4's flush condition alone does not prevent later in-place modification of the source.
- Define latch order, parent-update atomicity, sibling-link consistency, rollback of partially published moves, and maximum foreground latch hold time. “Copies are extra” is insufficient undo semantics if parent entries can expose them.
- Treat a freshly bulk-loaded tree as a static reference, not proof of a dynamic upper bound. Add sequential allocation, sibling-local allocation, ordinary readahead/extent reads, and same-code non-key-contiguous extent controls.
- Measure queue depth and cold page cache explicitly. Artificial `c/β` delay and physical cloud/NVMe runs are separate evidence classes.

**Smallest experiment.** Build an extent allocator and trace simulator before a full tree. Apply leaf split/merge traces, check X1–X4 after every operation, enumerate move/crash states, and calculate commands, bytes, copied pages, and latch-set cardinality. Then implement a single-threaded scan/readahead prototype on small fragmented trees before any cloud test.

**Support gate.** Invariant and crash-model checks pass; the corrected analytic command/byte bounds hold by construction; insert write amplification and worst foreground move cost fit predeclared budgets. Physical-device testing is justified only if the model shows a regime where reduced commands survive byte and tail costs.

**Kill gate.** Safe moves require unbounded multi-parent latching, source immutability/undo defeats the write bound, gains exist only under artificial command delay, or p99.9 insertion/scan interference remains outside the declared SLO with background splitting enabled.

### 6. C7 — SAL

**Novelty and scope.** The lag law keeps this from being only a renamed B*/rightmost split, but it is a narrow scheduling optimization. It must be compared with top-down preemptive splitting, conventional 90/10 or 100/0 append splits, and existing background split/reconciliation policies.

**Required corrections.**

- Restrict the lag theorem to fixed-size slots or replace fill counts with byte headroom; bound batch inserts and changes in per-leaf arrival share. An enqueue threshold alone does not guarantee `(1−θ)B` remaining operations.
- Replace `max + δ` with a separator construction valid for the full ordered key domain, including strings, duplicates, maximum values, and no successor. Otherwise restrict the design explicitly to a bounded numeric key type.
- Account for queue starvation, splitter crashes, transaction WAL ordering, and a splitter that cannot keep up at sustained offered load. Moving work to a background thread is not a zero-cost write-amplification result.

**Smallest experiment.** A single-leaf/append simulation followed by one background-split implementation. Sweep arrival rate, threshold, service delay, fixed and variable record sizes, duplicates, and hot-range Zipf inserts. Compare identical inline 50/50, top-down preemptive, and rightmost 90/100 splits at the same offered load and utilization.

**Support gate.** No foreground split occurs exactly when the corrected assumptions hold; fallback remains correct when they do not; p99.9 improves against both top-down and rightmost baselines after charging background CPU and space. [pcc:unverified]

**Kill gate.** The advantage appears only against naive 50/50 splitting, a general separator cannot preserve routing, sustained load forces continual inline fallback, or utilization/background costs exceed the original limits.

### 7. C4 — CDN

**Reject the current protocol.** The anchored chain and contention-triggered mode are candidate concurrency invariants, but the pseudocode does not preserve them.

**Concrete blockers.**

1. A writer can read `mode = delta`; a consolidator can then drain the chain, switch to `place`, and unlock; the writer can subsequently CAS its delta onto `head`. Place-mode readers ignore that head, so the write is lost. The write needs an atomic mode/version/head validation protocol.
2. `try_consolidate` returning because the version lock is busy does not imply that another consolidation is active. The lock may belong to an ordinary writer or SMO. Therefore CHAIN `≤ k + W` is not established; stalled consolidation and epoch retention also invalidate the transient-memory claim.
3. Version validation, conflict-counter updates, WAL order, transaction commit, and mode transitions need one unified linearization state machine. Logical WAL “as standard” is not enough when CAS success and durable commit differ.

**Smallest discriminating step.** No performance implementation. Model read, prepend, ordinary place write, consolidate, mode flip, and SMO in TLA+ or an equivalent exhaustive state model, including the interleaving above and stalled reclaimers. Require a corrected algorithm to prove linearizability and a real chain/retirement bound. [pcc:unverified]

**Support gate for a future revision.** The model rejects the old interleaving and accepts the revised one with bounded chain progress under the stated scheduler assumptions. Only then compare against same-code OLC and a semantically matched latch-free/delta reference, with allocator, epoch reclamation, NUMA, and hot-key read amplification controlled.

**Kill gate.** Any lost update, stale-place read, unbounded chain without an allowed stalled-writer assumption, or required global mode lock. The current version should not reach benchmark work.

## Recommended execution order

1. Repair C5 routing and C3 mathematics/recovery in writing; run their small model oracles.
2. Screen C6 against interpolation and FB+/B<sup>S</sup> sources and run the four-way prefetch ablation.
3. Rewrite C1's transaction/concurrent mutation state machine before implementing its retention workload.
4. Keep C2 at allocator/trace level until move recovery and tail behavior are credible.
5. Attempt C7 only if a domain-general append separator and strong preemptive-split baselines are available.
6. Do not implement C4 as written; return only with a model-checked protocol revision.

This ordering preserves the report's useful ideas while making correctness and comparability, rather than headline throughput, the admission condition.
