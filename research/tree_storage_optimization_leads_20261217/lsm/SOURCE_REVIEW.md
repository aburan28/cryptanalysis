# Independent source review of the LSM candidate report

**Review date:** 2026-12-17  
**Reviewed:** `MYTHOS_REPORT.md` against `../source_packs/DATABASE_STRUCTURES_20261217.md`, `../prompts/COMMON.md`, and `../prompts/LSM.md`.  
**Scope:** design and experimental-plan review only. No benchmarks were run, no simulator was executed, no external novelty search is claimed, and no PCC claims are created or endorsed.

## Verdict

The report is unusually strong in its explicit prior-art queue, negative controls, crash-testing obligations, and insistence on matched accounting. It does **not**, however, establish that its seven candidates are novel or correct as written. Several “proved” statements are only statements about a simplified logical model, not about device I/O, physical space, concurrency, or an engine implementation. [pcc:unverified]

**No candidate survives unchanged.** Four leads merit cheap discriminating work after revision: **C1 ROM, C6 LIN, C7 ISB, and C2 RES**. C2 is blocked first on a snapshot-correctness bug. **C3 XSR** is downgraded to a trace-only engineering screen. **C5 FLL** is rejected as a standalone novelty claim unless a new global scheduling law replaces per-range application of known geometry tuning. **C4 PDV** is rejected in its current form because its stable-position and delete-ordering protocol is incomplete; a corrected Rust model could reopen it.

This is not a finding that the ideas are useless. It is a finding that renamed LSM partitioning, positional deletes, filter reuse, extent reuse, and debt throttling do not become new research structures merely by composition. The surviving research unit must be the stated invariant or scheduling law, with its assumptions and failure modes intact.

## Ranked disposition

| Rank | Candidate | Disposition | Surviving research question | First discriminating artifact |
|---:|---|---|---|---|
| 1 | C1 ROM | **Revise; simulate** | Can marginal, causally attributable rent select compactions better than strong geometry and cost-based policies under fixed read/space/debt caps? | Closed-loop Rust discrete-event simulator with exact visibility and paired policies |
| 2 | C6 LIN | **Revise; test cheaply** | Can bounded filter covers reduce *total charged* derived-structure work without exceeding global memory and negative-lookup budgets? | Rust immutable-run/filter-cover model plus trace-driven cost ledger |
| 3 | C7 ISB | **Revise; keep as a controller sublead** | Does a discrete, burst-aware per-interval admission law isolate tails without merely rejecting offered load or violating shared-resource limits? | Discrete-time Rust controller and shared-queue simulator |
| 4 | C2 RES | **Correctness-blocked; then simulate** | Can snapshot-only versions and deletion gaps be represented out of main runs with lower head cost and bounded snapshot amplification? | Exhaustive/differential Rust MVCC compaction model |
| 5 | C3 XSR | **Downgrade to trace screen; no novelty claim yet** | Do real block-hit distributions leave enough untouched blocks to repay extent metadata, defragmentation, and filesystem costs? | Rust per-block merge/fragmentation simulator over frozen traces |
| 6 | C5 FLL | **Reject as standalone novelty** | Is there any law beyond known per-range LSMs, guards/shards, local Dostoevsky tuning, and filter rebudgeting? | Stop pending a new global cap/allocation theorem; otherwise engineering simulator only |
| 7 | C4 PDV | **Reject current protocol** | Can deletes be linearized against writes/compactions while retaining stable row identity and snapshot semantics? | Corrected Rust model; no performance work before it passes |

## Cross-report corrections

### 1. Novelty boundaries are queries, not results

The V1–V10 queue is appropriate, but it cannot support the report’s medium/high novelty confidence by itself. The supplied source pack adds important 2026 context that the report does not incorporate: BlobDB direct-write/partitioning, FIFO KV-ratio compaction, SST interpolation search, Prism, Wild Turkey, and Kirin. Those items do not automatically disclose C1–C7, but they make a frozen “state-of-the-art” map premature.

The strongest novelty risks are:

- **C5:** PebblesDB guards, per-range LSM engines, UCS/ICS-style sharding, and Dostoevsky/Fluid tuning already supply most of the proposed mechanism.
- **C3:** trivial moves, partition-aligned compaction, virtual SSTs, immutable-file referencing, reflink, and value-log hole punching make the composition primarily an engineering design unless the fragmentation/reclamation law is genuinely new.
- **C4:** positional deletion vectors are established; the only plausible new element is filter-certified omission under a complete MVCC/concurrency protocol.
- **C6:** filter union, partitioned-filter inheritance, and deferred maintenance are known mechanisms. A *global, bounded-cover scheduling invariant* could be a narrow contribution; lazy filter construction alone is not one.
- **C1/C7:** the explicit scheduling laws are the best candidates, but their competitiveness and debt claims must be scoped to a model that includes interactions and discrete control accurately.

### 2. The simulator calibration is too narrow

Reproducing Dostoevsky leveling/tiering/lazy-leveling formulas within ±10% is a useful parser and cost-model check. It does not validate snapshot visibility, range deletes, cache behavior, compaction queues, filesystem extent behavior, side-file durability, tail latency, or device write accounting. It also cannot validate a CPU prediction from arbitrary “CPU units.”

The blanket rule “win by 15% on one workload while losing no more than 10% on every metric on every other workload” is not a sound universal research gate. It can reject a deliberately specialized structure and invites workload overfitting. Use a frozen target regime, mandatory negative controls, explicit guardrails, and Pareto comparisons. Keep special-purpose regimes such as FIFO/TTL and KV-separated large values separate from general-purpose claims.

### 3. Logical-byte inequalities are not device-WA or peak-SA proofs

C2’s `WA <= baseline`, C3’s shared-extent space argument, C4’s “8–16 bytes written once,” and C6’s memory inequality all omit physical effects: block rounding, file and block metadata, WAL and manifest records, side-file append/update strategy, fsync batching, filter/index rebuilding, filesystem journals, reflink metadata, temporary outputs, defragmentation, and allocator behavior. These may be modeled, but are not proved by the listed invariants. [pcc:unverified]

Likewise, C6’s comparison with *pre-merge* ancestor memory is the wrong steady-state baseline. A normal merge can release the ancestors after building one output filter; a cover can pin many extents across many runs. A per-run depth bound is not a global memory bound.

## Candidate reviews

### C1 — ROM: retain the scheduling lead, retract the global competitiveness implication

**What survives.** Accumulating marginal read/space cost and buying a merge when rent crosses its estimated cost is an explicit scheduling law rather than a new name for leveling. It is cheap enough to test before engine work.

**Defects in the current argument.**

1. The per-file ski-rental bound does not extend to the LSM. A merge creates new files, changes overlap sets and future merge costs, and may not eliminate the metered rent. `OPT_f` is therefore not the optimum of the actual coupled scheduling problem. Report the classical bound only for an isolated, fixed-cost rent/buy abstraction.
2. Restarting at `cost_merge/2` does not by itself bound regret; that assertion needs a horizon, an OPT definition, and restart-aware cost accounting.
3. Rent attribution is incomplete. A found lookup is assigned zero even when a separate run still adds iterator, filter-cache, or overlap costs. Scan rent counts only shadowed bytes although live fragmented runs also impose seeks and merge-iteration work. Conversely, charging a full block read to every false-positive file can double-count device reads shared through cache.
4. `ROM-I1` describes normal trigger behavior, not an invariant guaranteeing useful cost balance. Hard caps force buys below the rent threshold, so any bound must include cap-forced merges and backlog.
5. Desynchronized triggers do not imply lower p99/p99.9 under limited bandwidth. A queueing model must include flush priority, compaction parallelism, and offered load.

**Required revision.** Define rent as counterfactual marginal cost that the merge would actually remove, with cache-aware and scan-aware terms. Separate measured-cost feedback from estimated future cost. Use an offline hindsight scheduler only as a diagnostic upper bound, never as an implementable baseline. State a discrete-time bound, if any, for independent decisions and label the coupled LSM policy heuristic.

**Strong baselines and regimes.** Compare tuned RocksDB leveled/dynamic-level and universal compaction, lazy leveling/Fluid-style policies, Spooky-like partitioned picking where relevant, and the online Bigtable merge-policy family. SILK is a complementary bandwidth scheduler and should be paired or controlled, not omitted. Target spatially skewed reads with uniform writes, shifting hotspots, historical cold ranges, and scan-heavy subranges. Include uniform read/write, write-only, adversarial bursts, and sustained overload as negative controls.

**Smallest experiment.** Build a Rust closed-loop discrete-event simulator with exact sorted-run visibility, finite compaction bandwidth, flush priority, a block-cache abstraction, frozen hashed seeds, and identical inputs for every policy. Pre-register cost parameters before outcomes. Charge all compaction reads/writes, WAL/manifest/filter writes, debt, and queueing delay.

- **Support gate:** formula calibration passes; on the frozen skewed-read target cells ROM improves the target WA/read-tail Pareto point by at least the report’s 15% threshold without violating hard RA/SA/debt caps, and the result persists across independent seeds and hotspot phases. [pcc:unverified]
- **Kill gate:** the apparent gain disappears against the strongest tuned policy, comes from additional read/space/debt, or appears only with an undersized cache or unlimited compaction bandwidth. Do not carry a global `2-competitive` claim into engine work.

### C6 — LIN: retain only a globally bounded cover scheduler

**What survives.** A sound cover is a clear correctness invariant, and bounded lazy derived-structure maintenance is inexpensive to falsify. The useful research question is scheduling under **global** FPR, memory, and rebuild-debt budgets, not whether ancestor filters can be ORed.

**Defects in the current argument.**

1. `LIN-I4` compares against ancestors before the merge, not against the matched post-merge baseline. It does not bound total pinned filter memory, duplicate references, rebuild workspace, or recovery-time memory. [pcc:unverified]
2. The per-cover FPR sum is an upper bound under an explicit query model, not a universal measured FPR. Range restriction and skew can change observed positives; the model must not reuse a query-independent learned-filter assumption. Track actual query positives separately.
3. Rebuilding later shifts rather than removes construction work. On a continuously CPU-bound system, total CPU cannot improve merely by deferral. Only inherited filters for unchanged key sets avoid work; the scheduler may improve critical-path interference at the cost of total work and read amplification.
4. `k_lin <= 3` per run does not bound global lineage, cache footprint, or open/refcounted extents. Rebuild debt needs aging so low-read runs cannot remain degraded forever.
5. “Missing filter -> rebuild at open” can make recovery unbounded or unexpectedly expensive. Covers need durable completeness rules and a bounded degraded-read mode.

**Required revision.** Add global invariants for bytes pinned by all covers, rebuild workspace, queued rebuild debt, and per-run probe count. Charge deferred rebuilds to the same end-to-end CPU ledger. Define key-range restriction exactly and test cover replacement/refcount updates under crashes.

**Strong baselines and regimes.** Use the same RocksDB-class engine and filter implementation with eager partitioned Bloom, Ribbon, and the documented Bloom/Ribbon lifetime hybrid; include maplets/filter-run co-design as the research boundary. Target CPU-bound compaction with fast storage, Ribbon-heavy construction, bursty writes followed by idle periods, and many negative lookups. Include I/O-bound compaction, continuous CPU saturation, memory pressure, and read-heavy write bursts as losing regimes.

**Smallest experiment.** Write a Rust model of immutable runs, exact key sets, deterministic hash-filter behavior, cover union/restriction, rebuild scheduling, refcounts, and crash recovery. Replay frozen merge/query traces with separate ledgers for construction work, probe work, negative block reads, pinned bytes, and rebuild debt. An engine profile is justified only after this model demonstrates a regime with real work elimination or a controlled critical-path benefit.

- **Support gate:** exhaustive small-set and randomized differential tests show no false negatives; at least one frozen CPU-bound trace reduces total charged filter-construction work by >=10%, stays within the baseline’s global memory cap, and keeps negative-lookup block reads within 1.5x.
- **Kill gate:** savings vanish when deferred rebuilds and recovery work are charged, global pinned memory exceeds the cap, or the only benefit is moving CPU work to an uncharged background column.

### C7 — ISB: retain after replacing the continuous claim with a discrete protocol

**What survives.** Per-interval debt admission is an explicit controller and naturally composes with C1/C5. Its useful guarantee would be tail isolation for cold writers during a localized storm.

**Defects in the current argument.**

1. The ODE comparison is not an engine guarantee. Real control periods include bursts, in-flight admitted writes, quantized rates, changing `W_I`, delayed bandwidth grants, and compaction work that does not reduce debt linearly. [pcc:unverified]
2. Debt in “bytes to restore invariants” and bandwidth in device bytes/s are not automatically the same unit. Define debt in estimated work seconds or normalized device-write bytes and include read/space repairs if ROM is composed.
3. “Cold ranges never stall” and “global throughput unchanged” are false without scoped assumptions. Shared WAL, memtables, flush queues, cache, compaction threads, and storage remain global bottlenecks.
4. Max-debt-first plus an unspecified minimum grant does not prove liveness. A minimum grant to every interval can exceed total bandwidth; overload cannot simultaneously guarantee full admission, bounded debt, and no starvation.

**Required revision.** Use `d[t+1] = max(0, d[t] + created[t] - service[t])`, reserve admitted-but-not-yet-accounted writes, clamp negative admission, and derive a bound using `W_max`, control interval, maximum burst, and guaranteed service. State stability and overload behavior explicitly. Cold-range isolation should mean *no interval-specific admission stall*, not freedom from shared-queue delay.

**Strong baselines and regimes.** Compare RocksDB L0/pending-compaction slowdown and stop triggers, Pebble compaction-debt rate limiting, and SILK-style bandwidth allocation. UCS/ICS range accounting is part of the prior-art boundary. Test one hot interval plus many cold writers, moving hotspots, all-hot/single-hot negative controls, finite shared memtable/WAL queues, and both stable and deliberately overloaded arrival rates.

**Smallest experiment.** A Rust discrete-time controller simulator should model admission, in-flight debt, finite service, shared memtable/flush capacity, per-interval queues, and aging. Report admitted versus offered throughput and p99/p99.9 in simulation time for each interval; never report only completed-request throughput.

- **Support gate:** the discrete bound holds in adversarial burst traces; during the frozen localized-storm workload, cold-interval p99.9 improves by >=2x at matched admitted load while total admitted throughput loses <=5%, and every interval has a stated starvation bound under stable load. [pcc:unverified]
- **Kill gate:** improvement is produced solely by shedding/reclassifying offered load, the bound fails at control-period boundaries, or global shared queues dominate so interval admission has no material effect.

### C2 — RES: promising systems direction, but the tombstone algorithm is incorrect

**What survives.** Separating snapshot-pinned versions from head runs is a useful physical-layout invariant with an exact visibility test. It is not merely a new compaction priority. Its novelty remains narrow because MVCC version stores and snapshot-aware compaction are established.

**Correctness blocker.** Dropping a bottom-level tombstone whenever older versions move to residue can resurrect values. Consider `put(k,v)` at sequence 10, `delete(k)` at 20, and a live snapshot at 25. The snapshot at 25 must see no value; a snapshot at 15 must see `v`. If compaction drops the tombstone and emits `v` to residue, the proposed `read(k,25)` selects `v` because `10 <= 25`. The live-snapshot list at compaction does not remove this obligation: a snapshot after the delete but before compaction still needs the deletion gap.

Other defects are:

1. RES-I3’s interval test is safe only as over-retention; a file-level `[m,y]` need not describe which entries each snapshot needs. Unlinking all eligible files is not literal O(1) release without an indexed reclamation structure and charged work.
2. “Residue bytes are never recompacted” conflicts with the optional residue-residue merge used to bound snapshot read amplification.
3. Device WA and physical SA need not decrease because of block rounding, additional files, metadata, and simultaneous old/main/residue outputs. Peak temporary space can increase even if logical live bytes do not.
4. Restart deletion is valid only for genuinely nonpersistent snapshots/iterators whose readers cannot survive restart. Checkpoints, backup handles, or persisted snapshot semantics need a separate lifetime protocol.
5. Snapshot creation during compaction requires manifest/sequence reasoning, not only `new snapshot >= input seqs`; range tombstones and partially overlapping levels must be covered.

**Required revision.** Represent visibility as version **and absence intervals**, or retain deletion markers in residue until no live reader needs the gap. Define per-entry snapshot coverage, exact residue selection, FIFO/LIFO release, bounded residue merging, and crash-safe file/manifest ordering. Then revisit WA/SA as measurements rather than invariants.

**Strong baselines and regimes.** Compare the same engine’s ordinary snapshot-pinning compaction, RocksDB/Pebble behavior, and an MVCC/version-store baseline where semantics match. Target long-held snapshots under update/delete-heavy head traffic. Include no snapshots, many snapshots, FIFO and LIFO release, snapshot-heavy reads, range scans, range deletes, and deletion-gap adversarial cases.

**Smallest experiment.** Before any performance simulator, implement a Rust sorted-version reference model and residue compaction transform. Exhaustively test small sequence/snapshot combinations and randomized put/delete/range-delete/snapshot/release/flush/compaction/crash traces, reading every key at head and every live snapshot after every transition.

- **Support gate:** all visibility and recovery tests pass, including the sequence-10/20/25 example; then a trace simulator shows >=15% head-scan byte or compaction-write improvement in the long-snapshot target regime, <=2x snapshot-scan cost, and no peak-space regression beyond the frozen cap. [pcc:unverified]
- **Kill gate:** correcting absence gaps removes the head/space advantage, residue file growth defeats the snapshot-read bound, or the head benefit is <5% across the target hold-time regime. Treat 5–15% as insufficient for an engine prototype rather than silently switching between the report’s inconsistent 5% and 15% gates.

### C3 — XSR: trace-screen only; current reclamation and scan bounds are unsafe

**Novelty assessment.** Block pass-through with a fragmentation policy may be useful engineering, but the report has not separated it sufficiently from trivial moves, partition-aligned compactions, virtual SSTs, and extent/reflink reuse. Do not advance a new-structure claim without a new reclamation or defragmentation law.

**Technical defects.**

1. “No upper entry in the block range” is insufficient unless the pass-through output is exactly equivalent after obsolete-version removal, bottommost tombstone handling, range tombstones, sequence/snapshot rules, and filter/index reconstruction.
2. Marking blocks dead in a new manifest and then punching them can destroy data still referenced by an old pinned manifest/iterator. The report’s statement that pinned extents are not freed contradicts immediate hole punching. Reclamation must wait for all physical references/readers, or use a copy-on-write mechanism with demonstrated semantics.
3. A range tombstone older than the minimum snapshot is not enough to kill a block. Every affected entry must be older than the tombstone, no live reader may need it, and newer overlapping versions must be handled.
4. Mean physical run length `lambda >= Lambda_min` does not bound worst-case scan seeks: a few long extents can hide many tiny ones in the mean. `lambda = infinity` after rewrite is not a portable filesystem guarantee. Track extent count and per-scan distributions directly.
5. Reflink and hole-punch behavior, allocation-unit reclamation, journaling, TRIM/FTL effects, and shared-extent semantics are filesystem/device specific. No ZNS or commodity-NVMe conclusion follows from API availability.

**Baselines and regimes.** Include trivial moves, Spooky/partition-aligned compaction, virtual-SST/sub-file referencing, ordinary full merge, and a no-reflink control. Blob/value-log hole punching is relevant to reclamation accounting but is not the same mechanism. The report’s uniform-key analytical negative case is a useful kill screen. Favor large values, clustered/skewed updates, stragglers, and range expiry; include uniform small records and scan-heavy fragmentation as negative controls.

**Smallest experiment and gates.** Use Rust to replay frozen merge traces at block granularity, computing exact rewritten blocks, logical/physical bytes, extent counts per scan, dead-block eligibility, defragmentation debt, and peak temporary space. No engine prototype is needed for the first screen.

- **Support gate:** a documented novelty boundary plus >=25% predicted end-to-end device-write reduction after defrag/metadata charging on a non-uniform target trace, with a worst-case scan-extent budget that satisfies the frozen read guardrail.
- **Kill gate:** rewritten blocks exceed 70% on the intended target, the gain depends on uncharged filesystem behavior, or safe reader-pinned reclamation removes the space win. The uniform negative control must remain negative if the model predicts it.

### C5 — FLL: reject the standalone novelty claim

Per-key-space lazy leveling, local size ratios/run budgets, dynamic fences, guards/shards, and hysteretic cost-grid tuning are an undifferentiated composition of known partitioning and Dostoevsky-style optimization. Stripes are a physical packing technique, not a new scheduling law. Dividing Monkey bits by point-lookup rate is not derived as an optimal allocation and can starve cold intervals.

The claimed guarantees are also weaker than the prose:

- A per-interval run cap does not bound a scan crossing many intervals.
- FLL-I2 bounds bytes relative to a bottom fragment, not global footprint relative to live data; dead shared stripes and transient outputs are omitted.
- Splitting at the next compaction does not prevent an interval from exceeding its size cap before that compaction.
- A weighted-average WA expression needs common units and assumptions; it is not a general bound against every global geometry.
- Hole punching dead stripes imports C3’s reader-pinning and physical-reclamation problems.
- File count bounded by the number of tasks that create files is tautological, not a baseline comparison.

**Decision.** Stop C5 as a research candidate unless a new global allocation law jointly bounds cross-interval scan cost, physical footprint, filter memory, and compaction debt. If retained as engineering, compare against Vinyl/per-range LSM, PebblesDB, UCS/ICS, global Fluid/Lazy Leveling, and tuned RocksDB on uniform, multi-tenant, moving-hotspot, and single-interval adversarial workloads. A simulator can evaluate the policy, but it should not be used to relabel known per-range adaptation as a new structure.

### C4 — PDV: reject the current delete protocol

Filter-certified absence is potentially interesting, but positional deletion vectors are known, and the proposed protocol lacks the stable identity and serialization needed for an LSM.

1. `locate_newest` followed by sequence allocation/WAL append is not atomic with puts, deletes, flush, or compaction. Checking `r.state == compacting` does not prevent compaction from starting after the check. A row ordinal is stable only while the exact run generation is pinned and the delete is serialized against relevant writes.
2. “Absent: no-op or tombstone per API” leaves semantics undefined. In-flight memtable versions, existing tombstones, range deletes, and concurrent writers must be included in the older-version proof.
3. Side-file/WAL/manifest recovery needs generation IDs and an exact crash matrix. Ignoring PDEL records for an absent run is safe only if every output DV/tombstone is durable before the manifest edit and replay cannot expose an intermediate state.
4. A bitmap avoids decoding/merging some rows but does not avoid reading their data blocks. The claim that deleted rows are “not read” and that scan storms vanish is overstated until whole blocks are elided or compaction physically removes them.
5. DV updates are not necessarily written once at 8–16 physical bytes. WAL, side-file persistence, block rounding, fsync, and compaction copying belong in device WA.
6. `SingleDelete` is a baseline only when its stronger workload semantics match exactly; it is not a general correctness substitute.

**Decision and possible reopening.** First build a Rust MVCC model with immutable run-generation IDs, pinned row identity, explicit delete linearization, snapshots, range deletes, concurrent compaction, and crash replay. Only if that model passes should a simulator compare ordinary tombstones, semantically eligible `SingleDelete`, `CompactOnDeletionCollector`, Lethe-like deletion scheduling, and PDV on queue/delete-recent, cold blind-delete, duplicate/update-heavy, snapshot, and scan workloads. Any performance support gate is secondary; failure to preserve visibility or linearization kills the design immediately.

## Required amplification and benchmark contract

Any later experiment must replace the report’s single `WA` label with separate ledgers. These are definitions for future work, not results.

1. **Engine WA:** state the numerator and denominator exactly. When using RocksDB/BlobDB’s flush-based definition, follow the source pack: flush plus compaction SST/blob writes divided by flush writes. Do not compare it directly with device/FTL WA.
2. **Device WA:** device bytes written divided by explicitly defined user-ingested bytes. Include or separately itemize WAL, memtable flush, SST, blob/value-log GC, residue/DV/filter/index side files, manifest, filesystem metadata/journal, reflink, hole-punch, and defragmentation writes. Distinguish host-observed device writes from FTL-internal WA; neither silently substitutes for the other.
3. **Read amplification:** existing and nonexisting point lookups separately; filter probes and CPU separately; scan seeks, extents, blocks/bytes read, and bytes returned separately. Cache configuration and hit rate are part of the workload.
4. **Space amplification:** current and **peak temporary** space, logical versus physical/live/pinned/dead bytes, shared extents counted once physically, and side files included. Universal/full compaction can temporarily require approximately twice database space. WiscKey actual/logical SA and Universal’s size-amplification estimator are not interchangeable.
5. **KV separation:** vary value size and include blob GC/expiry. Sequential-load WiscKey evidence had no compaction and cannot support compaction-heavy conclusions. FIFO and 2026 KV-ratio compaction belong only to their specified TTL/size-budget/BlobDB regimes. Blob Direct Write v1 must not be treated as fully WAL-recoverable active direct-write state.
6. **Steady state:** sorted insertion may cause no compaction. Compaction claims require random/overwrite/delete phases after the level shape, debt, cache, and GC have reached a declared steady state. Retain warmup and the complete debt timeline.
7. **Offered load and tails:** freeze key count, key/value sizes, distribution, duplicates, load phase, client count, arrival process, request rate, write mix, scan lengths, snapshots, and seeds. “YCSB-A” alone is not a workload definition. Report offered, admitted, and completed throughput plus p50/p99/p99.9, stalls, and whether overload was stable.
8. **Confounds:** keep allocator, huge pages, NUMA, threads, cache, compression, filter implementation, direct I/O, and compaction bandwidth matched. A flag-off A/B in one binary controls code differences but remains one layout sample. Minimum-of-three does not remove measurement/layout bias; disclose ISA, batching, compiler flags, and layout/repetition methodology rather than attributing gains automatically to SIMD or the candidate.
9. **Hardware claims:** real reflink/NVMe behavior is not portable to ZNS/FDP/CXL/PMem. The source pack’s SLM-DB PM result used DRAM emulation with 500 ns added write latency and no added read latency or bandwidth restriction; Prism used a NUMA/uncore-throttled CXL emulation, not physical multi-host CXL 3.0. Kirin used DaisyPlus OpenSSD, not commodity NVMe. Emulation must remain labeled emulation and cannot validate production-device performance.

## Minimum cross-cutting correctness suite

Before performance claims, every applicable candidate should share one Rust reference model with keys mapped to sequence-tagged values, point/range tombstones, snapshots, iterators, flush, compaction, and crash recovery. Required cases are:

- reads at head and every live snapshot after every operation;
- deletion gaps such as `put@10`, `delete@20`, snapshots at 15 and 25;
- range tombstones with entries both older and newer than the tombstone;
- iterator/manifest pinning during residue unlink, extent punch, fence changes, and filter-cover swaps;
- concurrent sequence allocation versus locate/delete/compaction;
- WAL append, data/side-file write, fsync, manifest commit, orphan cleanup, duplicate replay, and run-generation reuse;
- recovery with missing filters, residue/DV files, referenced extents, and pending rebuild/defrag debt.

Small Lean proofs of ski rental, list visibility, cover soundness, or a continuous debt inequality can check narrow mathematical lemmas. They do not discharge these concurrency, filesystem, durability, or accounting obligations.

## Recommended order of work

1. **ROM simulator**, with coupled-cost claims removed and strong cost-based baselines.
2. **LIN Rust cover model**, adding global memory/debt invariants and charging deferred work.
3. **ISB discrete controller**, independently of FLL where possible, with offered-load and shared-queue accounting.
4. **RES Rust visibility model**, stopping immediately if absence intervals cannot be made correct and bounded.
5. **XSR trace screen** only if its engineering novelty is sufficient for the project.
6. Do not prototype **FLL** as a novel structure or **PDV** performance code under the current designs.

This order favors cheap falsification and explicit laws over large engine forks, while preserving negative results and avoiding unsupported benchmark or PCC claims.
