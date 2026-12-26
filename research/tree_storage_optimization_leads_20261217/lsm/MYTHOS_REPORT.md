# Novel LSM-Derived Structures and Scheduling Laws: Research Note

**Assessment date:** 2026-12-17. **Knowledge cutoff:** my training data ends around mid-2025 (exact month uncertain); nothing below reflects publications or releases after that, and no tools or browsing were used. All proposals and predictions marked **[pcc:unverified]** are unexecuted; no benchmarks were run.

---

## 0. Evidence boundary and verification queue

Post-cutoff items that must be checked before any of the claims of novelty or baseline numbers are treated as current:

| # | Query | Why it matters |
|---|---|---|
| V1 | SIGMOD/PACMMOD, VLDB, FAST, OSDI/SOSP 2025–2026 papers on compaction scheduling, delete handling, snapshot-aware compaction, extent/reflink reuse in LSMs | Novelty boundary for C1–C7 |
| V2 | RocksDB release notes 2025–2026 (compaction priority modes, `CompactOnDeletionCollector`, TTL/periodic compaction, filter construction options, "user-defined timestamp" GC) | Baseline features and whether any candidate was shipped |
| V3 | Pebble (CockroachDB) changes: value blocks, columnar blocks, value separation, "virtual sstables" | Virtual sstables overlap with C3's extent-reference idea |
| V4 | Titan (TiKV), BlobDB docs: hole punching, level-merge | Prior art for C3 hole punching |
| V5 | Tarantool Vinyl docs: per-range LSM ("ranges" with their own run sets) | Prior art boundary for C5 |
| V6 | Cassandra UCS (CEP-26) and ScyllaDB ICS documentation status | Per-shard/incremental compaction prior art for C5/C7 |
| V7 | Filter follow-ups: InfiniFilter/Aleph Filter (Dayan et al.), Memento/Grafite/Diva range filters | Filter co-design boundary for C6 |
| V8 | Lakehouse deletion-vector specs (Delta Lake, Iceberg v2/v3) | Conceptual ancestor of C4 |
| V9 | SplinterDB/maplets follow-ups | Filter-returns-run-id prior art |
| V10 | NVMe FDP/ZNS adoption, CXL memory-pool availability | Hardware-regime claims in C3/C6 |

Bibliographic details marked "(verify)" are from memory and may be imprecise.

---

## 1. State-of-the-art and lower-bound map

**Model.** Dictionary of *N* entries, memory buffer of *M_B* entries, block of *B* entries, size ratio *T*, *L* = ⌈log_T(N/M_B)⌉ levels, filter memory *M* bits. Costs are per-operation I/Os in the external-memory (DAM) model; NVMe parallelism is a constant factor on random reads, not on bytes written.

| Structure / result | Insert (amortized I/O) | Zero-result point lookup | Short range scan (seeks) | Space amp | Status | Source |
|---|---|---|---|---|---|---|
| LSM-tree (original) | O(T·L/B) leveled | O(L) runs probed | O(L) | ≈1+1/T | proved (model) | O'Neil, Cheng, Gawlick, O'Neil, *The Log-Structured Merge-Tree*, Acta Informatica 33(4), 1996, doi:10.1007/s002360050048 |
| Leveling + Monkey filters | O(T·L/B) | O(e^{−M/N}) | O(L) | ≈1+1/T | proved (model) | Dayan, Athanassoulis, Idreos, *Monkey: Optimal Navigable Key-Value Store*, SIGMOD 2017, doi:10.1145/3035918.3064054 |
| Tiering + Monkey | O(L/B) | O(T·e^{−M/N}) | O(T·L) | O(T) | proved (model) | same |
| Lazy leveling / Fluid LSM | O((T+L)/B) (tiered upper, leveled last) | O(e^{−M/N}) (asymptotically matches leveling) | O(T·L) | ≈1+1/T | proved (model) | Dayan, Idreos, *Dostoevsky*, SIGMOD 2018, doi:10.1145/3183713.3196927 |
| LSM-Bush / Wacky continuum | continuum between the above with per-level ratios | — | — | — | proved (model) | Dayan, Idreos, SIGMOD 2019, doi:10.1145/3299869.3319903 |
| Bε-tree | O(log_{Bε}N / B^{1−ε}) | O((1/ε)·log_B N) | O((1/ε)log_B N + k/B) | ≈1 | proved; on the Brodal–Fagerberg optimal insert/query trade-off curve for comparison-based EM dictionaries | Brodal, Fagerberg, *Lower Bounds for External Memory Dictionaries*, SODA 2003; Bender et al., *An Introduction to Bε-trees and Write-Optimization*, ;login: 40(5), 2015 |
| Filter space bound | — | f FPR needs ≥ N·log₂(1/f) bits; Bloom uses ≈1.44× that | — | — | proved | Carter, Floyd, Gill, Markowsky, Wegman, STOC 1978; Pagh, Pagh, Rao, SODA 2005 |
| KV separation (WiscKey) | key-only LSM WA; vLog GC adds reads | unchanged | scans pay random value reads | GC-dependent | measured | Lu, Pillai, Arpaci-Dusseau ×2, *WiscKey*, FAST 2016 |
| Delete-aware LSM (Lethe: FADE/KiWi) | TTL-triggered compactions | — | tombstone skipping bounded | bounded by TTL | measured + model | Sarkar, Papon, Staratzis, Athanassoulis, *Lethe*, SIGMOD 2020, doi:10.1145/3318464.3389757 |
| Compaction design space | taxonomy: trigger, granularity, data movement, layout | — | — | — | measured | Sarkar, Staratzis, Zhu, Athanassoulis, PVLDB 14(11), 2021 |
| Compaction granulation | partition-aligned ("Spooky") compactions reduce space amp and stalls | — | — | ≈1+1/T with partial merges | measured + model | Dayan, Weiss, Dashevsky, Pan, Bortnikov, Twitto, *Spooky*, PVLDB 15(11), 2022 |
| Robust tuning | min-max over workload uncertainty | — | — | — | model + measured | Huynh, Chaudhari, Terzi, Athanassoulis, *Endure*, PVLDB 15(8), 2022 |
| Fragmented LSM (guards) | less rewriting at guard boundaries | more runs per guard | — | — | measured | Raju, Kadekodi, Chidambaram, Abraham, *PebblesDB*, SOSP 2017 |
| Cross-run range index | — | — | one seek per scan via run-index | — | measured | Zhong, Chen, Wu, Jiang, *REMIX*, FAST 2021 |
| Size-tiered Bε-tree + maplets | — | one filter probe per level returning branch id | — | — | measured | Conway et al., *SplinterDB*, USENIX ATC 2020; Conway et al., *SplinterDB and Maplets*, PACMMOD/SIGMOD 2023 (verify) |
| Online merge-policy competitiveness | competitive analysis of k-way merge policies in a simplified cost model | — | — | — | proved (model; details to verify) | Mathieu, Staelin, Young, Yousefi, *Bigtable Merge Compaction*, arXiv:1407.3008, 2014 |
| Write-stall scheduling | I/O bandwidth allocation between flushes/L0 compactions and deep compactions | — | — | — | measured | Balmau et al., *SILK*, USENIX ATC 2019 |
| Analytic multi-stage model with key popularity | WA as function of unique-key fraction | — | — | — | model + measured | Lim, Andersen, Kaminsky, FAST 2016 |
| RUM trade-off | read/update/memory overheads cannot all be minimized | — | — | — | conjecture | Athanassoulis et al., *The RUM Conjecture*, EDBT 2016 |

Engine baselines and official documentation: RocksDB wiki (Leveled Compaction, Universal Compaction, DeleteRange, Partitioned Index/Filters, BlobDB, Compaction) at https://github.com/facebook/rocksdb/wiki; RocksDB blog "DeleteRange: A New Native RocksDB Operation" (2018, URL verify); LevelDB (https://github.com/google/leveldb); Pebble (https://github.com/cockroachdb/pebble); Titan (https://github.com/tikv/titan); SplinterDB (https://github.com/vmware/splinterdb); filters: Fan et al., *Cuckoo Filter*, CoNEXT 2014; Bender et al., *Don't Thrash*, PVLDB 5(11), 2012 (quotient filter); Dillinger, Walzer, *Ribbon filter*, arXiv:2103.02515, 2021; Graf, Lemire, *Xor Filters*, ACM JEA 2020; range filters SuRF (Zhang et al., SIGMOD 2018), Rosetta (Luo et al., SIGMOD 2020), Proteus (Knorr et al., SIGMOD 2022), Grafite (Costa, Ferragina, Vinciguerra, PACMMOD 2024); Chucky (Dayan, Twitto, SIGMOD 2021); InfiniFilter (Dayan, Bercea, Reviriego, Pagh, PACMMOD 2023); adaptive filters (Mitzenmacher, Pontarelli, Reviriego, ALENEX 2018); Stacked Filters (Deeds, Hentschel, Idreos, PVLDB 14(4), 2020); TRIAD (Balmau et al., ATC 2017); HashKV (Chan et al., ATC 2018); DiffKV (Li et al., ATC 2021); ZNS (Bjørling et al., ATC 2021); cLSM (Golan-Gueta et al., EuroSys 2015); survey: Luo, Carey, VLDBJ 29, 2020.

**What the map says the open space is.** (i) Geometry (T, policy) is chosen *per level*, never per key-range with worst-case caps; (ii) merge triggers are *size/fullness* thresholds, not online cost-balancing rules with competitive guarantees; (iii) snapshots pin superseded versions and tombstones *inside* main runs; (iv) deletes are logical tombstones that must traverse all levels; (v) a merge rewrites every byte of every overlapping input, even bytes with no overlapping change; (vi) filters and indexes are rebuilt from scratch at every merge. Each candidate below attacks exactly one of these with a new invariant or law.

---

## 2. Accounting conventions and the analytical first test

**Metrics (matched across all comparisons).** WA = device bytes written ÷ user bytes ingested (including WAL, manifest, filters, residue/side files). RA_point = expected device block reads per lookup, reported separately for existing and non-existing keys, plus filter probes as a CPU term. RA_scan = seeks + bytes read ÷ bytes returned. SA = footprint ÷ live bytes (live = newest visible version per key, plus versions pinned by snapshots, reported separately). Debt D(t) = bytes that must be written to restore all invariants. Memory = filter + index + metadata bytes. Compaction CPU seconds reported separately from I/O.

**Matching rules.** Same total filter bits, same memtable size, block size, block cache, compression, background thread count, direct I/O, and the same space cap. Compare Pareto fronts (WA vs RA at fixed SA), not single points. Baseline RocksDB must be tuned (leveled with `level_compaction_dynamic_level_bytes`, 10-bit Bloom/Ribbon partitioned filters, subcompactions) — defaults are not an acceptable baseline.

**First test: LSMSim [pcc:unverified].** A symbolic simulator that models each run/fragment as (bytes, entries, key range, seq range, filter bits, 1/64 key sample, tombstone fraction) and charges I/O and CPU units per operation under a workload generator with explicit seeds (key distribution ∈ {uniform, Zipf θ ∈ {0.6, 0.9, 0.99}, sequential, sequential+1% stragglers, shifting hotspot}; value size ∈ {16 B, 100 B, 1 KB, 16 KB}; op mix over put/get/delete/range-delete/scan(len ∈ {1, 100, 10⁴})/snapshot(hold time)). Calibration gate: must reproduce the Dostoevsky closed forms for leveling, tiering and lazy leveling on uniform workloads within ±10% on WA, RA and SA before any candidate is evaluated. Rejection rule: a candidate is dropped unless, at the simulator level, it beats the best baseline by ≥15% on its target metric on its target workload while losing ≤10% on every other metric on every other listed workload. This rejects bad designs at ≈1 engineer-week cost before any engine work. The simulator counts I/Os independently of allocator, SIMD, NUMA, and thread scheduling, which isolates the algorithmic effect; those effects are then measured separately in the engine prototype with a flag-on/flag-off A/B in the same binary.

---

## 3. Candidates (priority order)

### C1 — ROM: Rent-or-Merge compaction (scheduling law)

**Mechanism.** Every mergeable run fragment *f* carries a rent meter *m(f)* that accumulates the *marginal* cost that *f*'s continued separate existence imposes on reads and space; *f* is merged into its overlap set at the next level exactly when *m(f) ≥ cost_merge(f)*, or earlier only when a hard read-amp or space cap binds. **Prior-art boundary:** fullness/size-ratio triggers (LevelDB/RocksDB leveled and universal), fixed lazy-leveling/Fluid geometries (Dostoevsky), TTL triggers (Lethe FADE, RocksDB periodic compaction), RocksDB compaction priorities (`kMinOverlappingRatio`, `kOldestSmallestSeqFirst`), bandwidth scheduling (SILK), cost tiering (Mutant, SoCC 2018), and ski rental (Karlin, Manasse, Rudolph, Sleator, *Competitive snoopy caching*, Algorithmica 1988). No LSM scheduler I know of triggers merges by an online rent-vs-buy balance with a per-decision competitive bound; verify against V1/V2. **[pcc:unverified]**

**Representation and invariant.** Works on RocksDB-style partitioned leveling (files at level *i* overlapping a set at *i+1*) or on C5. Per file: *m(f)* (seconds of device time), *cost_merge(f)* = (bytes(f) + bytes(overlap_{i+1}(f)))·(1/bw_read + 1/bw_write), a garbage estimate *ĝ(f)* from key samples. New invariant: **ROM-I1** a file is merged only if *m(f) ≥ cost_merge(f)* or a cap binds; **ROM-I2** when a cap binds, the file with the largest *m(f)/cost_merge(f)* is chosen (least regret). Caps: *K_max* runs overlapping any key (RocksDB: L0 file limit + number of levels), *S_max* footprint, *D_max* debt.

**Rent accrual (device-time units).**
```
on point_lookup probing f:          m[f] += c_probe + (filter positive ∧ key absent in f) ? c_blk : 0
on point_lookup found in f:         m[f] += 0            // merged copy would cost the same block read
on range_scan touching f:           m[f] += c_seek + c_byte * shadowed_bytes_read_from_f
                                    // shadowed = entries of f superseded by newer runs or tombstoned; the
                                    // merging iterator knows this exactly when it discards them
on tick Δt:                         m[f] += ρ_space * ĝ[f] * Δt   // optional; ρ_space = 0 in minimal variant
on manifest change below f:         cost_merge[f] = recompute(overlap)
pick_compaction(level i):
   ready = { f ∈ L_i : m[f] ≥ cost_merge[f] }
   if ready ≠ ∅: return argmax_{f∈ready} m[f]
   if any cap binds at level i: return argmax_{f∈L_i} m[f]/cost_merge[f]
   return none
randomized variant: merge when m[f] ≥ x·cost_merge[f], x drawn once per file with density e^x/(e−1) on [0,1]
```
Lookup/insert/scan/delete are unchanged except the O(1) relaxed atomic add; iteration invalidation unchanged (versioned manifest). Recovery: meters are not logged; on restart set *m(f) := cost_merge(f)/2* (bounds added regret to one extra half-merge per file) **[pcc:unverified]**.

**Costs.** Proved (classical): for each file, with rent granularity *r_max* ≪ cost_merge, total cost ≤ 2·OPT_f + r_max where OPT_f = min(cost_merge, total rent over the horizon); the randomized variant achieves e/(e−1) ≈ 1.58 in expectation. Not proved: global optimality — merging *f* changes cost_merge of files below, and the ski-rental argument is per decision. Model-based prediction: for a key range with read rent rate *r* and write rate *w*, ROM converges to the geometry where each level's write cost equals its read rent; cold-read ranges drift toward tiering-like one-to-one merges (as *L_i* grows relative to *L_{i+1}*, overlap bytes per file shrink), hot-read ranges stay leveled. Overhead: one counter per file; CPU ≤ 1% of lookup cost (predicted). Tail latency: triggers are desynchronized by rent accrual (further by randomization), which should reduce simultaneous multi-level merge storms **[pcc:unverified]**.

**Where it dominates / loses.** Dominates: skewed reads with uniform or shifting writes (Zipf θ ≥ 0.9 reads), time-series ingest with rare historical reads, mixed scan workloads where only some ranges are scanned. Predicted WA reduction 20–40% at equal read p99 on Zipf(0.99)-read/uniform-write at 50/50 **[pcc:unverified]**. Loses or neutral: uniform heavy reads (converges to leveling, pure metering overhead), write-only (converges to tiering within caps; a tuned tiering baseline matches it), adversarial read bursts (bounded by the 2× guarantee but never better than the baseline on that file).

**Smallest discriminating experiment.** (1) LSMSim: ROM vs leveled, tiered, lazy-leveled on the 5 key distributions × read/write mix ∈ {10/90, 50/50, 90/10}; accept only if the rejection rule passes. (2) Engine: RocksDB fork replacing `LevelCompactionPicker` file selection and level scoring; baselines in the same binary with flag off; workloads from the manifest with seeds {1..5}; metrics WA, RA, SA, p50/p99/p999 for get/put/scan, stall fraction, debt timeline, compaction CPU. Controls: jemalloc pinned, 1 NUMA node, fixed thread count, direct I/O, identical filter implementation. Support gate: NVMe with ≥200k random-read IOPS so read rent is realistic. Kill: WA reduction <15% at equal read p99 on the target workload, or read p99 +20% at equal WA on any workload, or stall fraction increases. Resource cap: 1 week simulator, 2 weeks engine, one NVMe server.

**Correctness obligations.** ROM changes only *when* merges happen, so data correctness reduces to the baseline's; obligations are (a) invariant ROM-I1/I2 hold in all manifest states (model check over random traces), (b) caps never violated (assertion), (c) Lean: `theorem ski_rental (B r_max : ℕ) (rents : List ℕ) (h : ∀ r ∈ rents, r ≤ r_max) : cost_rom B rents ≤ 2 * cost_opt B rents + r_max`, where `cost_rom` sums rents until the prefix reaches *B* and then adds *B*, and `cost_opt = min B (sum rents)`. Feasible in a few dozen lines.

---

### C2 — RES: Residue runs (snapshot-pinned versions evicted from main runs)

**Mechanism.** During compaction, every version that is *not* the newest but is still needed by a live snapshot is written to a snapshot-bucketed side run ("residue") instead of the main output; main runs hold only head-visible data, and a point tombstone at the bottom level dies regardless of live snapshots because the version it masks goes to residue. **Prior-art boundary:** RocksDB/Pebble keep snapshot-pinned versions and tombstones in the SST until the snapshot is released (RocksDB wiki, Compaction; the "bottommost tombstone pinned by snapshot" behavior); MVCC version stores in SQL Server (tempdb version store), SAP HANA, HyPer/Umbra version chains, and PostgreSQL VACUUM separate old versions from the main structure in non-LSM settings; TiKV encodes versions as separate keys with a GC safepoint. Partitioning *compaction output* by snapshot need with O(1) release is, to my knowledge, new in LSM engines; verify V1. **[pcc:unverified]**

**Representation.** Live snapshots *s₁ < … < s_k* (seq numbers). A residue file RF carries [m_f, y_f]: m_f = smallest snapshot that needs any entry in it, y_f = the youngest snapshot that needs any entry. Residue files are sorted runs (written in key order by the merge) attached to the level and key partition that produced them, listed in the manifest with their [m_f, y_f]. New invariants: **RES-I1** a main run contains, for every key, at most one non-tombstone version and that version is the newest at its level; **RES-I2** every version visible to some live snapshot but not head-visible resides in exactly one residue file whose [m_f, y_f] covers a snapshot that needs it; **RES-I3** a residue file is deleted when no live snapshot lies in [m_f, y_f] — no rewrite, no compaction.

**Algorithms.**
```
compact_key(versions v1(newest)…vn, live_snapshots S, is_bottom):
   emit_main(v1) unless v1 is tombstone ∧ (is_bottom ∨ older runs' filters all reject key)
   for i in 2..n:
       need = { s ∈ S : seq(vi) ≤ s < seq(v(i−1)) }    // snapshots seeing vi
       if need = ∅: drop vi
       else emit_residue(vi, m=min need, y=max need)   // bucket keyed by y, file tracks min m
   // bottom-level tombstone v1 with pinned older vi: tombstone dropped, vi → residue
read(k, s = head):  standard newest-first over main runs; residue never touched
read(k, s < head):  candidates = main runs ∪ { RF : m_RF ≤ s ≤ y_RF } at each level; return max seq ≤ s
scan(range, s):     same candidate set, k-way merge; head scans never open residue
release(s):         for RF with no live snapshot in [m_RF, y_RF]: unlink (manifest edit)
```
Iteration invalidation: an iterator at seq *s* registers as a snapshot; RES-I3 therefore cannot remove a residue file it may read. Recovery: residue files are manifest entries; RocksDB-style snapshots are not persisted, so after restart no snapshot is live and all residue is deletable at open.

**Costs.** WA: ≤ baseline — residue bytes are written once and never recompacted, whereas the baseline rewrites them at every subsequent merge until release (proved by the invariants, given RES-I3). Head RA_point and RA_scan: ≤ baseline (fewer shadowed entries and tombstones in main runs; exact reduction equals the pinned fraction). Snapshot RA: + number of residue files whose interval contains *s* per level (expected small for FIFO snapshot release, e.g., backups; worse for a long-lived oldest snapshot under LIFO release, where files accumulate until the oldest is released — bounded by the number of compactions during the snapshot's life; optional residue-residue merge bounds the count at K_res). SA: footprint = live + pinned (same bytes as baseline) but tombstones no longer pinned, so SA ≤ baseline. Memory: residue needs filters only if snapshot point reads matter; default none (snapshot reads pay block reads). Concurrency: compaction reads the live snapshot list at start; snapshots created during compaction are ≥ all input seqs, so they see v1 — safe. Space-amp argument proved; residue-count bound heuristic. [pcc:unverified]

**Where it dominates / loses.** Dominates: long-lived snapshots (backups, long analytical scans, replication checkpoints) under update/delete-heavy head traffic — the classic "space doubles and scans crawl while a backup runs" problem; predicted head-scan throughput +20–60% and SA −10–30% during a multi-hour snapshot with a 50% update workload **[pcc:unverified]**. Neutral: no snapshots (code path never executes). Loses: snapshot-heavy *reads* (snapshot point lookups pay extra files), LIFO snapshot release with a pinned oldest snapshot (residue proliferation until merged).

**Experiment.** LSMSim with snapshot hold-time distributions; engine prototype in RocksDB's compaction iterator (the place where "pinned by snapshot" is decided), residue files as a new file type in `VersionEdit`. Baseline: same binary, flag off, plus Pebble for reference. Workload: YCSB-like update-heavy (50% update, 1 KB values) with a snapshot opened at t=10 min and released at t=70 min; metrics: head scan throughput, SA timeline, bytes written, snapshot-scan latency. Support gate: engine exposes compaction iterator and manifest extension. Kill: head benefit <5% at any snapshot duration, or snapshot-scan latency >2× baseline. Cap: 3 weeks.

**Correctness obligations.** Differential test against the reference model (§6) over random put/delete/snapshot/release/compaction/crash traces; property: ∀ key, ∀ live snapshot *s* and head, `read_engine(k, s) = read_model(k, s)`. Lean: model the key's version list and the compaction transform; prove `∀ s ∈ S ∪ {head}, visible_after(compact versions S) s = visible_before s` — a list induction on versions; feasible (~200 lines). Crash cases: residue file written but manifest edit not committed (orphan, deleted at open); manifest committed before residue fsync (forbidden by ordering: fsync residue before edit). [pcc:unverified]

---

### C3 — XSR: Extent-shared runs (block-granular copy-on-merge with hole-punch reclamation)

**Mechanism.** A run is an ordered list of *extents* of immutable blocks; a merge writes only blocks whose key range receives at least one upper-level entry or tombstone, and *references* every other block of the lower input by extent sharing (filesystem reflink / `FICLONERANGE`, or an engine-managed extent allocator); whole blocks covered by a range tombstone older than all snapshots are reclaimed by hole-punching plus a manifest block-death record, without rewriting. **Prior-art boundary:** RocksDB trivial move (whole-file, no-overlap only), Spooky's partition-aligned compactions (file granularity), Bε-tree leaf buffers (in-place node rewrite, not immutable runs), Pebble "virtual sstables" (sub-ranges of an existing file exposed as virtual files — overlaps with extent *referencing* but, as far as I know, not with merge outputs that interleave referenced and new blocks; verify V3), WiscKey/Titan hole punching of value logs (verify V4), lakehouse copy-on-write vs merge-on-read. Block-granular pass-through inside a merge output with a fragmentation invariant appears new; verify V1. **[pcc:unverified]**

**Representation and invariants.** Index entry per block: (last_key, extent_id, offset, length, liveness). Manifest tracks extents with refcounts (if the engine manages the extent store) or relies on FS reflink refcounts. New invariants: **XSR-I1** output block set = {referenced unchanged input blocks} ∪ {newly written blocks}; a referenced block is byte-identical to its source and its key range contains no upper-level entry, no tombstone coverage, and no snapshot-pinned drop; **XSR-I2** fragmentation bound: each run's mean physical sequential run length λ(r) ≥ Λ_min (e.g., 1 MB); violation schedules a full rewrite ("defrag"), charged to WA; **XSR-I3** a block is dead iff recorded dead in the manifest; hole-punching is idempotent and performed after the manifest commit.

**Algorithms.**
```
merge(upper U, lower file F):
   out = new_output(); for each block b of F in key order:
       if no entry of U ∈ keyrange(b) ∧ no range-tombstone overlap ∧ no pinned drops in b:
            out.reference(b)                // reflink or extent ref; inherit index entry (offsets by prefix sum)
       else out.rewrite(merge(entries(b), entries of U in keyrange(b)))
   entries of U outside all F blocks → new blocks
   out.filter = LIN cover (C6) or rebuild; if λ(out) < Λ_min: schedule defrag(out)
range_delete_apply(F, tombstone t, seq ≤ min_snapshot):
   dead = blocks of F fully inside t; manifest.commit(dead-block record); punch_holes(dead)
lookup/scan: unchanged except index "dead" check; sequential reads follow extent list
defrag(r): full sequential rewrite; afterwards λ(r) = ∞
recovery: replay manifest; refcount zero → unlink; dead-block records → re-punch (idempotent)
```
Iteration invalidation: iterators pin a manifest version; extents referenced by any pinned version are not freed.

**Costs (analytic, proved in the uniform-key model).** Let an upper file of *m* entries merge into a lower partition of *n_b* blocks. Expected rewritten blocks = n_b·(1 − (1 − 1/n_b)^m) ≈ n_b(1 − e^{−m/n_b}) for uniformly random keys. With *e* bytes/entry, block *B* bytes, size ratio *T*: m/n_b = B/(T·e). For B = 4 KB, e = 100 B, T = 10: m/n_b = 4.1 → 98% of blocks rewritten → **no gain** under uniform keys at RocksDB geometry. Gains require either skew (Zipf θ ≥ 0.9: most upper entries hit few blocks; predicted rewritten fraction 10–30%), clustering (sequential-with-stragglers: a straggler forces one block rewrite instead of a whole-file merge), or high *T* (T = 1000: m/n_b = 0.041 → 4% rewritten, enabling 2-level trees with WA ≈ 40 vs ≈ 50 for T = 10 leveling — modest). Under KV separation (e ≈ 32 B) the uniform case is worse. RA_point unchanged; RA_scan worsens by fragmentation: extra seeks ≈ bytes/λ; XSR-I2 bounds it to ≤ 1 seek per Λ_min bytes. SA: shared extents counted once; dead-but-unpunched blocks bounded by the hole-punch latency. Memory: +1 extent id per block (~4–8 B/block). CPU: pass-through blocks skip decompression, re-encoding, recompression — a CPU win even when I/O gain is small. Hardware regime: NVMe with high random-read IOPS (fragmentation cheap), XFS/Btrfs reflink or a raw-device extent allocator; **not** ZNS (zones cannot share extents or punch holes). [pcc:unverified]

**Where it dominates / loses.** Dominates: skewed or clustered writes into large bottom levels, range-delete-heavy workloads (TTL expiry by time-prefixed keys, dropping partitions), sequential ingest with stragglers, large values inline (e ≥ 1 KB makes m/n_b small even at T = 10: m/n_b = 0.4 → 33% rewritten). Loses: uniform small keys (metadata overhead 2–5% with ≈0 gain), scan-heavy workloads after many partial merges before defrag, filesystems without reflink.

**Experiment.** First test is the closed form above applied to the trace's per-block hit histogram (no simulator needed): compute the rewritten-block fraction and defrag frequency; proceed only if predicted WA reduction ≥ 25% on the target workload. Engine: prototype in a small LSM (LevelDB-class) on XFS with reflink; baseline same engine with pass-through disabled; workloads: Zipf(0.99) 100 B, sequential+1% stragglers, range-delete of 1% key space per minute, uniform (negative control). Metrics: WA, bytes rewritten per merge, scan p99 vs λ, SA timeline after range deletes, compaction CPU. Separate FS-level effects by also running with an engine-managed extent file. Support gate: `FICLONERANGE` works on the test FS; `fallocate(PUNCH_HOLE)` reclaims space. Kill: rewritten fraction >70% on target workload, or scan p99 >1.5× baseline at Λ_min = 1 MB. Cap: 4 weeks.

**Correctness obligations.** Block-level equivalence: for each merge, `entries(out) = merge_spec(entries(U), entries(F))` checked by full iteration in tests; manifest refcount invariants model-checked under crash injection (crash between reflink and manifest commit → orphan extents reclaimed by GC at open; crash after dead-block record before punch → re-punch). Lean: `theorem passthrough_sound : (∀ k ∈ keys(b), ¬ hits U k) → merge_block b U = b` — trivial, but the useful theorem is that the per-block decision predicate is exact for range tombstones and pinned versions.

---

### C4 — PDV: Positional deletion vectors with filter-certified absence

**Mechanism.** A delete locates the newest version of the key (one point lookup), records a positional deletion (run id, row ordinal, delete seq) in a per-run deletion vector, and writes a logical tombstone *only if* some older run's filter admits the key; because filters have no false negatives, an all-negative probe certifies that no older version exists and the tombstone is omitted. **Prior-art boundary:** lakehouse positional deletes/deletion vectors (Iceberg v2 spec, Delta Lake; verify V8) in immutable Parquet files without MVCC seqs; RocksDB `SingleDelete` (tombstone dropped when it meets the put, requires the user to guarantee a single write); Lethe (bounds tombstone lifetime by TTL-triggered compactions); RocksDB `CompactOnDeletionCollector` (delete-density-triggered compaction). Filter-certified tombstone omission and snapshot-tagged positional deletes in LSM runs appear new; verify V1/V2. **[pcc:unverified]**

**Representation and invariants.** DV(r) = sorted array of (pos, del_seq) for rows deleted while del_seq > min_live_snapshot, plus a bitmap for rows whose del_seq ≤ min_live_snapshot (invisible to every reader). Persisted as a side file per run version; updates logged in the WAL as ⟨PDEL run, pos, seq⟩. New invariants: **PDV-I1** a logical tombstone exists for key *k* only if at delete time some run older than the located version had a filter-positive for *k* (or the located run was in the "compacting" state, see below); **PDV-I2** DV entries are never lost: WAL before ack, side file before the manifest version that drops the WAL; **PDV-I3** a bitmap bit is set only for del_seq ≤ min(live snapshot seqs, live iterator seqs).

**Algorithms.**
```
delete(k):
   (r, pos) = locate_newest(k)                     // memtable: mark in place; absent: no-op or tombstone per API
   if r is memtable: memtable.tombstone(k); return
   if r.state == compacting: write_tombstone(k); return         // keep simple; compaction output cannot be patched
   older_positive = ∃ run o older than r overlapping k with filter_o(k) = positive
   seq = next_seq(); WAL.append(PDEL r pos seq); DV[r].add(pos, seq)
   if older_positive: write_tombstone(k, seq)       // covers possible older versions
read(k, s): newest-first; a hit at (r,pos) is skipped if (pos, d) ∈ DV[r] with d ≤ s, continue to older runs
scan(range, s): per-run iterator skips positions deleted at seq ≤ s (bitmap or binary search in DV)
compact(inputs): row at (r,pos): if bitmap[pos] ∨ (d ≤ min_snapshot): drop
                 elif (pos,d) ∈ DV[r], d > min_snapshot: copy row, DV[out].add(new_pos, d)   // or → residue (C2)
recovery: rebuild DV from side files + WAL PDEL replay; PDEL for a run absent from the manifest is ignored
          (its effect was folded into the output DV or tombstone before the manifest edit)
```
Iteration invalidation: readers at seq *s* ignore entries with d > s, so DV appends are safe under a seqlock/CoW array; bitmap promotion obeys PDV-I3 (promoted rows are invisible to every live reader).

**Costs.** Delete = 1 point lookup (K filter probes + ≤1 block read if uncached + FPR I/Os) + O(1) in-memory insert + WAL record (~16 B) vs baseline ~0 I/O and a ~(key+8 B) tombstone that is rewritten L times. Proved: under PDV-I1 the number of tombstones written is at most the number of deletes whose older-run probe is positive; for a key written once, expected tombstones = Σ FPR of older runs (≈ e^{−M/N} under Monkey). WA: −(tombstone bytes × L) per avoided tombstone; + DV side-file bytes (~8–16 B per positional delete, written once). RA_scan: deleted rows are skipped by bitmap, not read and discarded; tombstone storms (scans over millions of tombstones, e.g., queue patterns) vanish. SA: dead bytes are known exactly, enabling exact compaction prioritization by garbage. Memory: DV entries 8–16 B each until compaction folds them (≤ deletes since last compaction of the run). Heuristic: fallback rate under update-heavy keys (many versions → older_positive true → tombstone anyway, plus the wasted lookup). [pcc:unverified]

**Where it dominates / loses.** Dominates: delete-after-recent-write patterns (queues, sessions, job tables, TTL caches where the key is in L0–L2 and usually in cache), delete-heavy scans, workloads where tombstone pinning by snapshots dominates SA (with C2). Predicted: queue workload scan p99 −50% or better and tombstone bytes −90% **[pcc:unverified]**. Loses: blind deletes of cold keys (random read per delete: throughput drops to IOPS-bound, 10–50× slower delete op), keys with many live versions (fallback), variable-length keys with poor cache locality.

**Experiment.** LSMSim with delete-pattern generator {queue (delete oldest), random-cold, random-hot, duplicate-heavy}; engine prototype on a LevelDB-class engine (DV side files, WAL record, iterator skip). Baselines: same engine with tombstones; RocksDB with `SingleDelete` where applicable (semantic match for single-write keys); RocksDB + `CompactOnDeletionCollector`. Metrics: delete op latency distribution, scan p99 over deleted ranges, tombstone count, WA, SA accuracy. Controls: same block cache; measure delete lookups' cache hit rate. Support gate: workload declares delete locality. Kill: on the queue workload, scan p99 improvement <30%, or delete throughput <50% of baseline when ≥90% of deleted keys are block-cache hits. Cap: 3 weeks. [pcc:unverified]

**Correctness obligations.** Reference-model differential test including snapshots and crashes at WAL/side-file/manifest boundaries; linearizability of delete-then-get at seq granularity (same as RocksDB: seq assigned under the write lock). Lean: `theorem no_hidden_version : filters_sound → (∀ o older, ¬ positive o k) → ∀ v ∈ versions k, run v = r`; and visibility preservation of the compaction fold (same template as C2).

---

### C5 — FLL: Fence-Lattice LSM with per-interval geometry and global caps

**Mechanism.** The key space is cut by a dynamic fence set into intervals; each interval runs its own lazy-leveling instance whose size ratio *T(I)* and tiered-run budget *K(I)* are chosen from the interval's measured write/point/scan rates by a closed-form cost minimization, subject to global hard caps on runs-per-key and footprint; physical files are shared across intervals as "stripes" so small intervals do not create small files. **Prior-art boundary:** PebblesDB guards (fragmented levels, global policy), Tarantool Vinyl's per-range LSM (verify V5; if confirmed, the structure itself is prior art and FLL's novelty narrows to the adaptive local geometry with caps, stripe sharing, and the ISB law of C7), Cassandra UCS sharding and ScyllaDB ICS (verify V6), Dostoevsky/Fluid LSM (global geometry), Endure (robust *global* tuning). **[pcc:unverified]**

**Representation and invariants.** Fence set *F*; interval *I* has run stack R(I) = [upper fragments…, bottom fragment b(I)]; each fragment is (file, byte range) — a stripe; a file is deleted when all its stripes are dead (dead stripes are hole-punched if a file lingers beyond θ_dead fraction). Per-interval counters: w(I), p(I), s(I) (EWMA). New invariants: **FLL-I1** ∀I: |R(I)| ≤ K_max; **FLL-I2** ∀I: bytes(R(I)) ≤ (1 + 1/T_min)·bytes(b(I)) + K(I)·U_max(I) (space bound by construction, where U_max(I) is the upper-fragment size cap); **FLL-I3** fence splits when live(I) > S_max, merges adjacent intervals when both < S_min/2; **FLL-I4** geometry (T(I), K(I)) is recomputed only with hysteresis (≥ 2× change in the cost ratio) and never outside [T_min, T_max] × [1, K_max − 1].

**Local geometry choice (closed form, per interval).** Using the Dostoevsky cost model per unit of ingest: cost(I) = w·W(T, K) + p·R_p(T, K, bits/key) + s·R_s(K, T) where W ≈ (T + L_I)/B for lazy leveling with L_I = log_T(bytes(b(I))/U(I)); minimize over a small grid (T ∈ {2,4,8,16,32,64}, K ∈ {1,…,K_max−1}); Monkey allocation of filter bits is applied *within* each interval (bits ∝ run position), with the total filter memory divided across intervals by point-lookup rate p(I) (a Monkey-in-key-space law; hysteresis-limited).

**Algorithms.**
```
flush(memtable):  cut sorted entries at fences; write one file with fence-aligned block boundaries;
                  register one stripe per touched interval (file, [off, len)) as the newest upper fragment
lookup(k):        I = fence_search(k); probe R(I) newest-first (filters), stop at first hit
scan([a,b)):      for each I in [a,b): k-way merge over R(I); iterators switch interval at fences
compact(I):       trigger if |upper(I)| ≥ K(I) or bytes(upper(I)) ≥ bytes(b(I))/T(I) or ROM says so (C1);
                  merge upper into b(I) (lazy-leveling) or upper-only (tiered step); output stripes grouped
                  per task into a new file (one task may cover many intervals)
split(I):         at next compaction of I, emit two bottom fragments at the median key; register fence
merge(I,J):       at next compaction of either, emit one bottom fragment; remove fence
rebalance_geometry: every Δ: recompute (T(I),K(I)) with hysteresis; takes effect at the next compaction
recovery:         manifest holds fence set versions and stripe tables; stripes are immutable byte ranges
```
Iteration invalidation: iterators pin a manifest version; fence changes do not affect pinned versions (the pinned version's fences are used).

**Costs.** Per interval the Dostoevsky bounds hold with local (T, K), so globally: RA_point ≤ K_max probes + Σ FPR (proved from FLL-I1), RA_scan ≤ K_max seeks per interval touched (proved), SA ≤ max over intervals of the FLL-I2 bound (proved), WA(I) ≤ W(T(I), K(I)) and overall WA = Σ_I w(I)·W(T(I),K(I)) / Σ w(I) ≤ W(T_max, 1) (worst case equals leveling at T_max; proved under the model). Expected: under skew, hot-write/cold-read intervals adopt K(I) → K_max−1 (tiering-like, WA ≈ L_I/B) and hot-read intervals adopt K(I) = 1 (leveling). Memory: fence array (S_max-sized intervals → N·e/S_max fences, e.g., 64 MB intervals → 16 K fences per TB), per-interval counters. Cache/TLB: fence search is a binary search over an in-memory array (L2-resident); per-interval filters are partitioned filters by design, which improves block-cache locality for hot intervals. Stripe sharing avoids file-count blow-up (proved: number of files ≤ number of flushes + compaction tasks). [pcc:unverified]

**Where it dominates / loses.** Dominates: mixed workloads with spatially varying read/write ratios (multi-tenant keyspaces, time-partitioned data with hot recent reads, hot-spot shifting); predicted WA −25–50% on uniform-write/Zipf-read at equal RA, and read p99 lower than global lazy leveling on hot intervals **[pcc:unverified]**. Loses: uniform workloads (equivalent to global lazy leveling plus stripe/fence overhead, predicted 2–5%); adversarial writes concentrated into one interval (splitting works but the split costs a compaction; bounded); very small databases (fences meaningless).

**Experiment.** LSMSim with per-interval traffic rates; engine prototype as a new engine or by generalizing PebblesDB's guards; baselines: RocksDB leveled/universal, PebblesDB, global lazy leveling in LSMSim, Vinyl if V5 confirms. Workloads: hotspot shifting every 10 min, multi-tenant (10 tenants with distinct mixes), uniform (negative control). Metrics: per-interval WA/RA, global WA/RA/SA, file count, manifest size, fence churn. Support gate: V5/V6 review of prior art completed; otherwise narrow the claim. Kill: no ≥20% WA gain on the multi-tenant workload at equal RA, or file count >3× baseline. Cap: 6 weeks (largest candidate).

**Correctness obligations.** Interval ownership: ∀ key exactly one interval at any manifest version (model check); fence split/merge atomicity with concurrent iterators; differential test as in §6 with fence changes injected. Lean: `theorem read_amp_cap : scheduler_maintains FLL_I1 → ∀ k, probes k ≤ K_max` under the assumption that compaction bandwidth suffices (otherwise C7's admission law supplies the assumption).

---

### C6 — LIN: Lineage filters and deferred derived structures

**Mechanism.** A merge output does not build its filter (or inherits partitioned filter blocks and index entries for pass-through blocks); instead the manifest records a *filter cover* — a bounded multiset of ancestor filters whose key sets cover the output — and the real filter is built later under a CPU-slack scheduler or when the cover's summed FPR exceeds the Monkey target. **Prior-art boundary:** Bloom filter union by OR of equal-size filters (folklore), partitioned filters (RocksDB wiki), Monkey allocation, maplets (rebuilt per compaction). Decoupling derived-structure construction from data merging with a correctness-preserving cover invariant and a bounded lineage depth appears new; verify V7. **[pcc:unverified]**

**Representation and invariants.** Filters are stored as reference-counted filter extents separate from data (or retained filter blocks of deleted runs). Cover(r) = list of (filter, key-range restriction). New invariants: **LIN-I1** keys(r) ⊆ ∪_{F ∈ Cover(r)} keys(F) ("no false negatives"), **LIN-I2** |Cover(r)| ≤ k_lin (e.g., 3), **LIN-I3** FPR_cover(r) ≤ Σ_F FPR(F) ≤ Monkey target(r) × slack, otherwise a rebuild is enqueued with priority ∝ lookup rate on *r*; **LIN-I4** memory(Cover(r)) ≤ memory(ancestors' filters) — no net growth versus the pre-merge state.

**Algorithms.**
```
merge(A, B) → C:  Cover(C) = restrict(Cover(A) ∪ Cover(B), keyrange(C)); if |Cover(C)| > k_lin: build_filter(C) inline
                  partitioned variant: for interval blocks with no drops, copy the ancestor's partition filter bitwise
probe(C, k):      ∨ over F ∈ Cover(C) of F.contains(k)             // positive if any says yes
rebuild(C):       build filter from C's keys in the background; swap atomically; drop references to ancestors
scheduler:        run rebuild tasks only when compaction CPU utilization < u_lo, or when LIN-I3 is violated
recovery:         covers are manifest entries; filter extents are refcounted; missing filter → rebuild at open
```
Lookup/insert/scan/delete semantics unchanged; iteration unaffected.

**Costs.** CPU: skips per-key hashing/ribbon solving for the merge output — the saving is the filter-construction share of compaction CPU, which I estimate at 10–30% for Bloom and more for Ribbon (unverified; measure). I/O: none. RA_point: FPR temporarily ≤ k_lin × target (proved by LIN-I1/I3), so expected extra block reads per negative lookup ≤ (k_lin − 1)·target FPR (e.g., 2×0.01 = 0.02 I/O). Memory: ≤ pre-merge filter memory (proved by LIN-I4). Heuristic: rebuild scheduler fairness. [pcc:unverified]

**Where it dominates / loses.** Dominates: CPU-bound compaction (fast NVMe, compressed blocks, Ribbon filters, large keys), bursty ingest with idle periods (rebuilds free). Loses: I/O-bound compaction (no effect), read-heavy negative lookups during long write bursts (FPR slack bites), memory-constrained deployments where ancestors' filter extents are not already resident (the cover may hold more *distinct* extents than one combined filter would, hurting cache locality).

**Experiment.** No simulator needed: measure compaction CPU breakdown in RocksDB via its built-in perf context and compute the upper bound of savings; proceed if filter build ≥ 10% of compaction CPU. Engine: RocksDB fork keeping ancestor filter blocks alive with a cover; baseline same binary, flag off. Workloads: write-heavy 100 B/1 KB values with 10% negative lookups, Ribbon vs Bloom. Metrics: compaction CPU seconds, ingest throughput when CPU-bound (pin compaction threads to 2 cores to create the regime), negative-lookup block reads, filter memory. Kill: <10% compaction-CPU reduction or negative-lookup I/Os >1.5× baseline at k_lin = 2. Cap: 2 weeks.

**Correctness obligations.** Lean: `theorem cover_sound : sound (Cover A) → sound (Cover B) → keys C ⊆ keys A ∪ keys B → sound (restrict (Cover A ++ Cover B) (range C))` where `sound c = ∀ k ∈ keys r, ∃ F ∈ c, F.contains k = true` — trivial induction, worth having as a machine-checked invariant for the manifest refcount logic (filter extent freed only when no cover references it).

---

### C7 — ISB: Interval-scoped backpressure with a debt-bounded admission law

**Mechanism.** Writes are throttled per fence interval (or per RocksDB key-range partition) according to that interval's compaction debt, not by a global L0/pending-bytes trigger; the throttle is a proportional controller whose rate guarantees a maximum debt per interval given a bandwidth share. **Prior-art boundary:** RocksDB write stalls (`level0_slowdown_writes_trigger`, `soft_pending_compaction_bytes_limit`), Pebble's compaction-debt-based rate limiting, SILK's bandwidth allocation — all global. Per-key-range backpressure with a stated bound appears new; verify V2/V6. **[pcc:unverified]**

**Law.** Let d_I(t) be interval debt (bytes to restore FLL/ROM invariants), W_I the current marginal write amplification of *I*, C_I(t) the compaction bandwidth granted to *I* (max-debt-first allocation of total bandwidth C). Admission rate a_I(t) = min(a_req, (C_I + κ(D_max − d_I))/W_I). Since d_I' = W_I·a_I − C_I ≤ κ(D_max − d_I), d_I(t) ≤ D_max for all t if d_I(0) ≤ D_max (proved, first-order ODE comparison, assuming W_I is bounded and the bandwidth grant is honored within the control period). Invariant **ISB-I1**: ∀I: d_I ≤ D_max; writers to an interval with d_I ≪ D_max never stall because of another interval's backlog (cold ranges are unaffected by a hot-range storm). [pcc:unverified]

**Costs and regime.** Memory: one float per interval. Expected effect: put p99 for cold-range writers insulated from hot-range compaction storms; global throughput unchanged (same bandwidth). Loses: single-hot-range workloads (degenerates to a global throttle) and the memtable being shared (an interval-throttled writer still occupies memtable space; the throttle is applied at write admission, so hot-interval writes are delayed, not dropped).

**Experiment.** Simulator timeline of d_I under a hotspot storm; engine A/B on FLL or on RocksDB with range-partitioned L0 accounting; metrics put p99/p999 by interval, stall fraction, max d_I. Kill: cold-interval put p99 not improved ≥2× during storms or throughput loss >5%. Cap: 1 week on top of C5. [pcc:unverified]

**Correctness.** Pure scheduling; obligation is ISB-I1 under a model-checked discrete-time controller and a liveness argument (no interval starves: max-debt-first plus a minimum grant).

---

## 4. Comparison matrix

| ID | New invariant / law | WA | RA point | RA scan | SA | Mem/CPU | Best regime | Worst regime | Effort | Confidence (novelty / win) | First test |
|---|---|---|---|---|---|---|---|---|---|---|---|
| C1 ROM | merge iff rent ≥ merge cost; 2-competitive per decision | −20–40% (skew) | = (caps) | = | = (cap) | +1 counter/file | skewed reads, uniform writes | uniform reads; write-only | low | med-high / medium | LSMSim |
| C2 RES | head runs hold only head-visible data; residue freed O(1) | ≤ base | head ≤ base; snapshot + | head < base | ≤ base | ~0 | long snapshots + updates/deletes | snapshot-heavy reads, LIFO release | medium | high / medium-high | LSMSim + trace |
| C3 XSR | output = referenced ∪ rewritten blocks; λ ≥ Λ_min | −25–80% (skew/clustered); ≈0 (uniform) | = | worse until defrag | ≤ base (hole punch) | +extent ids; −CPU | skew, stragglers, range deletes, large values | uniform small keys, ZNS | high | medium / medium (regime-limited) | closed form on trace |
| C4 PDV | tombstone only if an older filter is positive | −tombstone×L | ≈ = | ≪ base on deleted ranges | exact accounting | +DV until fold | delete-recent, queues | blind cold deletes | medium | medium-high / medium | LSMSim |
| C5 FLL | per-interval (T,K) with global caps; stripes | −25–50% (spatially skewed) | ≤ K_max | ≤ K_max/interval | bounded | fences | multi-tenant, shifting hotspots | uniform; tiny DB | high | medium (Vinyl?) / medium | LSMSim |
| C6 LIN | filter cover soundness, bounded lineage | = | ≤ k_lin×FPR temporarily | = | = | −CPU, = memory | CPU-bound compaction | I/O-bound | low | medium / medium | perf-context measurement |
| C7 ISB | per-interval debt ≤ D_max | = | = | = | = | ~0 | hotspot storms | single hot range | low (on C5) | medium / medium | controller sim |

Composition: C1+C5+C7 form a coherent engine ("rent-driven fence lattice"); C2+C4 compose (positional deletes with pinned rows go to residue); C3+C6 compose (pass-through blocks inherit filter partitions and index entries).

---

## 5. Negative predictions and anti-goals

**Negative predictions [pcc:unverified] — each is a falsification target, not a hedge.**
1. ROM yields no WA gain (±5%) on uniform-key 50/50 YCSB-A; any apparent gain there is a tuning artifact of the baseline.
2. XSR rewrites ≥95% of blocks on uniform 100 B entries at T = 10 and therefore loses by its metadata overhead (predicted 2–5% throughput).
3. RES is bitwise-identical in behavior to the baseline when no snapshot is ever taken; any difference indicates a bug.
4. PDV delete throughput collapses to the device's random-read IOPS on cold blind deletes; it must not be presented on hot-key deletes only.
5. LIN shows no gain when compaction is I/O-bound (direct I/O on a SATA-class device).
6. FLL on a uniform workload equals global lazy leveling within model error; the stripe mechanism must not add >3% file-count or manifest overhead.
7. ISB cannot reduce stalls when a single interval receives >80% of writes.

**Anti-goals.** No candidate may be justified by re-tuning *T*, bits/key, memtable size, or thread counts; the baseline gets the same knobs. No learned models anywhere (the cost models are closed forms). No PMEM-specific candidates: byte-addressable WAL/memtable designs (NoveLSM, ATC 2018; ListDB, OSDI 2022) are valuable but add no run-geometry invariant, and Optane's discontinuation makes the hardware regime uncertain; CXL memory is treated only as a larger filter/index tier whose use requires no new invariant. No wins from SIMD filter probing, allocator choice, or NUMA pinning may be attributed to a candidate; A/B in the same binary with the same filter implementation is mandatory. Benchmarks must include the negative-control workload for each candidate, and the Pareto comparison must be reported even when the single-point number looks good. A candidate whose benefit appears only when the baseline's block cache is undersized is rejected.

---

## 6. Correctness obligations (cross-cutting)

**Reference model.** A sorted map key → list of (seq, value | tombstone | range-tombstone-span), with operations put/get/delete/range-delete/scan/snapshot/release/flush/compaction-step/crash-recover. Semantics: single-writer sequence allocation (RocksDB-style linearizability for single-key operations at seq granularity), snapshot isolation for iterators at a fixed seq. Differential testing: random traces with seeds, every engine state transition (including each candidate's new steps: residue emission, positional delete, extent reference, filter cover restriction, fence split/merge, rent-triggered merge) interleaved with reads at head and at every live snapshot; property `read_engine = read_model` after every step and after every injected crash (crash points: WAL append, side-file fsync, manifest commit, reflink/punch). Crash cases must cover orphan files/extents, duplicate replay (idempotence), and manifest edits applied without their data files (forbidden by fsync ordering, asserted).

**Lean obligations (feasible, small).** C1: ski-rental bound. C2/C4: visibility preservation of the compaction transform for all live snapshots and head. C3: pass-through predicate exactness for range tombstones and pinned versions. C5: read-amp cap under the scheduler assumption. C6: cover soundness under merge/restrict. C7: debt bound as a discrete-time inequality. These are invariant-level theorems on functional models, not full-engine verification.

**Isolation claims.** None of the candidates strengthens isolation beyond RocksDB-style snapshot isolation; C2 and C4 must *preserve* it and the obligations above are the proof burden. No linearizability claim is made for multi-key operations.

---

## 7. Next-action table

| Order | Action | Gate to proceed | Effort / cap |
|---|---|---|---|
| 1 | Build LSMSim; calibrate against Dostoevsky closed forms (±10%) | calibration passes | 1 week |
| 2 | Run C1 ROM in LSMSim on the workload manifest | rejection rule (≥15% / ≤10%) passes | 2 days |
| 3 | Prior-art check V1, V2, V5, V6 for C1/C5/C7; narrow claims accordingly | documented boundary | 2 days |
| 4 | C2 RES in LSMSim with snapshot hold-time distributions | head benefit ≥15% at ≥1 h snapshots | 3 days |
| 5 | C3 XSR closed-form evaluation on per-block hit histograms of target traces; check reflink/punch support | predicted WA −25% on a non-uniform workload | 2 days |
| 6 | C6 LIN: measure RocksDB compaction CPU breakdown (perf context) | filter build ≥10% CPU | 2 days |
| 7 | Engine prototype of C1 in a RocksDB fork (file picking only), A/B same binary | kill criteria in §C1 | 2 weeks |
| 8 | Engine prototype of C2 (compaction iterator + residue file type) | kill criteria in §C2 | 3 weeks |
| 9 | C4 PDV in LSMSim; prototype only if queue-workload gain ≥30% | §C4 kill | 1 week sim + 3 weeks |
| 10 | C5+C7 only after C1 and the Vinyl/UCS boundary review; build on PebblesDB guards or a new engine | §C5 kill | 6 weeks |
| 11 | C3 prototype in a LevelDB-class engine on XFS; engine-managed extent variant as control | §C3 kill | 4 weeks |
| 12 | Formalize the six Lean invariants (functional models) | all proofs close | 2 weeks, parallel |

**Resource envelope for the whole batch:** one NVMe server (≥200k random-read IOPS), one engineer-quarter of simulation plus two engineer-quarters of prototyping, with every stage gated by the simulator rejection rule so that no engine work starts on a design the model already rejects.
