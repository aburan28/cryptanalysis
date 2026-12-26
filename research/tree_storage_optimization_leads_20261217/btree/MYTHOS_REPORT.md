# Research Note — Novel B-tree-Derived Structures and Optimizations (Lane: B-tree / B+-tree)

**Assessment date:** 2026-12-17. **Author knowledge cutoff:** training data ends approximately early-to-mid 2025 (exact boundary uncertain). Nothing dated after that boundary is known to me; no browsing or tools were used. All proposals below are *unexecuted designs*; every new mechanism, bound, and prediction is labeled **[pcc:unverified]**. Published results are cited as such; bibliographic details I am unsure of are marked (?).

---

## 0. Evidence boundary and verification queue

**Post-cutoff items that must be verified before any of this is acted on** (I cannot confirm their existence or content): [pcc:unverified]

| Query | Why it matters |
|---|---|
| "B-Trees Are Back: Engineering Fast and Pageable Node Layouts" (Haas, Leis; venue/year uncertain, 2024–2025?) — exact heads/hints/dense-leaf layouts and numbers | Baseline for in-memory/pageable node layout (C5, C6) |
| VLDB/SIGMOD/CIDR 2025–2026 proceedings: "range tombstone" or "range delete" in B+-trees; "contention-adaptive" or "hybrid latch/lock-free" synchronization; "lazy/approximate subtree counts"; "extent-" or "cloud-storage-aware" B-tree layouts | Direct prior-art checks for C1–C4 |
| LeanStore / Umbra follow-ups (2025–2026), especially variable-size pages, eviction, and any extent allocation | Baselines for C2, C6 |
| WiredTiger documentation for *fast-truncate* semantics in current releases (page-level deleted markers) | Exact prior-art boundary for C1 |
| PerconaFT / TokuDB / BetrFS range-delete ("rangecast"?) message semantics (Yuan et al., FAST 2016?) | Bε-tree prior art for C1 |
| PostgreSQL nbtree `nbtsplitloc.c` (v12+) split-point selection and suffix truncation rules; v13+ deduplication | Prior art for C5 |
| Current NVMe / cloud-volume cost models (IOPS caps vs. throughput caps, 2026 instance classes) | Hardware regime for C2 |

No 2026 results are claimed anywhere in this note.

---

## 1. State-of-the-art map and lower-bound/baseline map

### 1.1 Cost models used throughout (stated separately)

- **DAM / external-memory model:** page size P (bytes) or B records; cost = number of page transfers. Used for disk-resident variants.
- **SSD/cloud command model [pcc:unverified as a model, but standard-form]:** cost of one I/O of s bytes = c + β·s, where c is per-command cost (latency/IOPS budget) and β per-byte cost. On IOPS-capped cloud block volumes the "free size per command" is (throughput cap)/(IOPS cap) — e.g., 1 GB/s ÷ 16k IOPS ≈ 64 KB. Below that size, I/Os are IOPS-bound and cost ≈ c regardless of size.
- **Cache-line model:** a root-to-leaf descent costs D dependent DRAM latencies (one per level that misses) plus bandwidth for lines touched; a node of ℓ lines that is fully prefetched costs ≈ L + ℓ·b (L ≈ 80–100 ns, b ≈ 2–6 ns/line, memory-level parallelism window ≈ 10–20 outstanding misses per core). TLB: each 4 KB node = one potential TLB miss per level unless huge pages are used.
- **Concurrency model:** multicore shared memory; OLC version-latches (even/odd), epoch-based reclamation; durability via ARIES-style physiological WAL unless stated.

### 1.2 Baselines (established; cited)

| Structure | Key published facts (measured/proved) | Primary source |
|---|---|---|
| B-tree / B+-tree | Search/insert/delete O(log_B N) page I/Os; nodes ≥ half full | Bayer & McCreight 1972, *Acta Informatica* 1(3), doi:10.1007/BF00288683; Comer 1979, *ACM Comput. Surv.* 11(2), doi:10.1145/356770.356776 |
| Random-insert utilization | ≈ ln 2 ≈ 69% expected under random insertions (proved for 2–3 trees; empirically general) | Yao 1978, *Acta Informatica* 9 "On random 2–3 trees" (doi uncertain) |
| Delete policies | Free-at-empty vs merge-at-half utilization analysis | Johnson & Shasha 1989, *JCSS* 39(1) (doi uncertain) |
| B\*-tree | ≥ 2/3 utilization via sibling redistribution before split | Knuth, *TAOCP* vol. 3 §6.2.4 |
| Prefix B-tree | Shortest-separator (suffix truncation) and node prefix truncation | Bayer & Unterauer 1977, *TODS* 2(1), doi:10.1145/320521.320530 |
| B-link tree | High fences + sibling pointers → readers never latch-couple | Lehman & Yao 1981, *TODS* 6(4), doi:10.1145/319628.319663 |
| Foster B-tree | Fence keys make pages self-identifying; foster relationships for SMOs; single-page repair | Graefe, Kimura, Kuno 2012, *TODS* 37(3), doi:10.1145/2338626.2338630 |
| Survey of B-tree engineering | Split-point choice, separator selection, logging of SMOs, etc. | Graefe 2011, *FnT Databases* 3(4), doi:10.1561/1900000028 |
| Write-optimized / partitioned B-trees | Log-structured page placement; partition-id prefix for bulk loads | Graefe 2004 (VLDB); Graefe 2003 (CIDR) |
| Bε-tree | Insert O(log_B N / (εB^{1−ε})) amortized, query O(log_B N / ε); this trade-off is optimal in the comparison-based external model | Brodal & Fagerberg 2003 (SODA) "Lower bounds for external memory dictionaries"; Bender et al. 2015, *;login:* 40(5) "An Introduction to Bε-trees and Write-Optimization" |
| Cache-oblivious B-tree / PMA | Leaves in a packed-memory array; O(log²N/B) amortized moves per insert | Bender, Demaine, Farach-Colton 2000 (FOCS); Itai, Konheim, Rodeh 1981 (ICALP) |
| CSB+-tree | Child nodes contiguous; one child pointer per node | Rao & Ross 2000 (SIGMOD), doi:10.1145/342009.335449 |
| pB+-tree | Wide nodes + prefetch all lines; jump-pointer arrays for scans | Chen, Gibbons, Mowry 2001 (SIGMOD), doi:10.1145/375663.375688 |
| FAST / k-ary SIMD search / Eytzinger | Hierarchical blocking, SIMD k-ary search, implicit layouts | Kim et al. 2010 (SIGMOD), doi:10.1145/1807167.1807206; Schlegel, Gemulla, Lehner 2009 (DaMoN); Khuong & Morin 2017, *ACM JEA* 22, doi:10.1145/3053370 |
| Bw-tree | Mapping-table indirection, delta chains, lock-free; later shown to lose to OLC B-trees in many settings | Levandoski, Lomet, Sengupta 2013 (ICDE), doi:10.1109/ICDE.2013.6544834; Wang et al. 2018 (SIGMOD), doi:10.1145/3183713.3196895 |
| OLC | Optimistic lock coupling; restart on version mismatch | Leis, Scheibner, Kemper, Neumann 2016 (DaMoN), doi:10.1145/2933349.2933352; Leis, Haubenschild, Neumann 2019, *IEEE Data Eng. Bull.* 42(1) |
| LeanStore / Umbra | Pointer swizzling, cooling stage, variable-size pages | Leis et al. 2018 (ICDE), doi:10.1109/ICDE.2018.00026; Neumann & Freitag 2020 (CIDR) |
| Masstree / ART / HOT | Trie-of-B-trees; adaptive radix; height-optimized trie with discriminative bits | Mao, Kohler, Morris 2012 (EuroSys); Leis, Kemper, Neumann 2013 (ICDE); Binna et al. 2018 (SIGMOD), doi:10.1145/3183713.3196896 |
| Learned indexes | RMI, ALEX gapped arrays, PGM-index with proved error bound | Kraska et al. 2018 (SIGMOD); Ding et al. 2020 (SIGMOD); Ferragina & Vinciguerra 2020 (PVLDB 13(8)) |
| Biased trees | Depth proportional to −log(weight) with worst-case bounds | Bent, Sleator, Tarjan 1985 (SICOMP); Feigenbaum & Tarjan 1983 |
| ARIES / ARIES-IM | Physiological logging, nested top actions for SMOs | Mohan et al. 1992, *TODS* 17(1), doi:10.1145/128765.128770; Mohan & Levine 1992 (SIGMOD) |
| PostgreSQL nbtree | Suffix truncation + split-point choice (v12+), deduplication (v13+) | PostgreSQL docs / `src/backend/access/nbtree/README` |
| WiredTiger | Fast truncate: mark pages deleted without reading them (details to verify) | WiredTiger documentation (`WT_SESSION::truncate`) |
| RocksDB | Range tombstones (DeleteRange) in LSM | RocksDB blog "DeleteRange: A New Native RocksDB Operation" (2018) |
| FD-tree | Flash-aware deamortized merges | Li et al. 2010 (PVLDB 3(1)) |

### 1.3 Lower bounds and non-negotiables

1. Comparison-based external search needs Ω(log_B N) page transfers; the insert/query trade-off of Bε-trees is tight (Brodal–Fagerberg 2003). No candidate below claims to beat these; all claims are about constants, locality, contention, or amortization structure. [pcc:unverified]
2. In the cache-line model, a comparison-based tree with max fanout f has ≥ ⌈log_f N⌉ *dependent* misses unless structure beyond the current node is predicted (that is exactly the lever C6 uses, with fence-derived interpolation rather than a learned model).
3. Any count/rank augmentation that is exact and in-place costs a write on every ancestor per update — root contention is inherent (motivates C3).
4. Range deletion of m leaves costs Ω(m) page writes if performed eagerly (motivates C1).

---

## 2. Novel candidates (prioritized)

Priority ordering reflects (novelty of invariant) × (size of regime where it should win) × (cheapness of a discriminating test).

---

### C1 — Bδ-tree: Amputating B+-tree with Bounded Tombstone Cover **[pcc:unverified]**

**Mechanism (one sentence):** Range deletes are recorded as *per-child-slot* interior tombstones with a *freshness invariant* (no entry under a pending tombstone is younger than it), fully covered children are *amputated* in O(1) and reclaimed in the background, so a range delete costs O(height·f) CPU and O(height) page writes instead of O(#leaves).

**Prior-art boundary.** Bε-trees carry range-delete messages in buffers (BetrFS/PerconaFT, details to verify); LSMs carry range tombstones (RocksDB DeleteRange); WiredTiger fast-truncate marks *leaf* pages deleted when a truncate covers them (requires walking the leaf-parent level; no interior-resident tombstones, no cover-based amputation, details to verify); "drop partition" needs partitioned tables. Bδ is an *in-place* B+-tree (inserts/point deletes unbuffered) in which the *only* buffered message type is a range tombstone, plus a cover invariant enabling subtree amputation and a pushdown rule that preserves correctness without per-entry timestamps.

**Logical/physical representation.**
- Standard B+-tree with fence keys per node (low, high).
- Each interior node v stores, per child slot i, a small list T_v[i] of ranges [lo,hi) clipped to child i's fence interval, |T_v[i]| ≤ r (r = 2..4), plus a per-node `tomb_count` so lookups can skip the tombstone path when zero.
- A persisted *reclaim queue* R of (subtree root page-id, epoch) entries.

**Invariants.**
- **(COVER)** k ∈ subtree(child i of v) is logically deleted iff some range in T_u[j] on the root-to-leaf path (for the ancestor slot that leads to k) contains k.
- **(FRESH)** No entry physically present under child i of v and covered by a range in T_v[i] was inserted after that range was recorded. (Maintained because inserts push covering tombstones down before inserting.)
- **(AMPUTATE)** A range that covers child i's whole fence interval is never stored: the child is unlinked and queued instead.
- **(BOUND)** |T_v[i]| ≤ r; overflow forces pushdown.

Why new/useful: FRESH is what lets an in-place tree (no buffer ordering) use message-style deletion without timestamps; COVER+AMPUTATE turn a range delete into an O(height) structural operation while keeping point lookups within +O(r·height) compares and +0 I/O.

**Algorithms (pseudocode-level).**

```
lookup(k):
  path = descend(root, k)                      // OLC/latch as usual
  for (v,i) in path: if tomb_count(v)>0 and k ∈ some range in T_v[i]: return NOTFOUND
  return leaf.search(k)

range_delete([lo,hi)):
  v = root
  loop:
    for each child slot i of v with fences [a_i,a_{i+1}):
      if [a_i,a_{i+1}) ⊆ [lo,hi): amputate(v,i)             // unlink, enqueue (page,epoch) to R
      else if [a_i,a_{i+1}) ∩ [lo,hi) ≠ ∅: record(v,i,clip)   // append to T_v[i]; if |T_v[i]|>r: push(v,i)
    // at most two partially covered children per level; recurse into them (two paths)
  (leaf level) record = apply directly to the leaf.

push(v,i):                                   // system transaction: X-latch v and child c
  c = child(v,i)
  if c is leaf: for each range in T_v[i]: c.delete_range(range)
  else: for each range: for each slot j of c: if covers slot j: amputate(c,j) else if intersects: record(c,j,clip)
  T_v[i] = ∅

insert(k,val):
  path = descend(root,k)
  for (v,i) in path (top-down): if k ∈ range in T_v[i]: push(v,i) then re-descend from v
  leaf.insert(k,val)        // standard; split propagates T_v[i] to both halves (clip to new fences)

split(child i of v → i, i'):  T_v[i'] = clip(T_v[i], fences(i')); T_v[i] = clip(T_v[i], fences(i))
merge(i, i+1):               T_v[i] = T_v[i] ∪ T_v[i+1]; if |T_v[i]|>r: push(v,i)

scan(lo,hi): stack-based cursor keeps (v,i) path; a leaf's effective contents = leaf ∖ ⋃ ranges on its path.
  Moving to the next leaf pops/pushes the stack (parent-driven iteration), so tombstone sets stay known.

reclaim (background): pop (p,epoch) from R when epoch < global_min_reader_epoch; DFS free pages, logging frees.
```

**Recovery.** Tombstone record/push/amputate are node modifications logged physiologically; push and amputate are nested top actions (ARIES/IM style) spanning two pages. Re-applying an already-applied push after a crash is idempotent *because of FRESH*: no insert covered by the leftover tombstone can have happened in between without first pushing it. R is a persistent system page; frees are logged; pages in amputated subtrees are not reused until their R entry is processed.

**Iteration invalidation.** A cursor positioned inside an amputated subtree detects it via per-node generation stamps (bumped on unlink) on the next step and re-seeks by last key. Cursors must carry their path stack (LMDB-style), not rely only on sibling pointers, because tombstone sets live on paths.

**Costs.** [pcc:unverified]
- Range delete covering m leaves: O(H·f) CPU, ≤ 2H page writes (+ R append), vs Θ(m) page writes eager. *Proved by construction* (at most two partially covered nodes per level).
- Lookup: +O(r·H) comparisons; +0 I/O. Insert: occasionally pays push (O(B) at leaf, O(f) interior), chargeable to the original range delete; total deferred work ≤ eager work (*proved*: each tombstone is pushed to a node at most once per node it covers).
- Space: deleted-but-unpurged data persists until reclaim/push; bounded by background rate (heuristic). Interior overhead: r·(2 keys)·f per node — reserve as node slack; with r = 2 and 8 B keys ≈ 32 B/slot worst case → ~25% fanout loss *only if all slots carry tombstones*; expected ≪ 1%.
- Concurrency: OLC reads of T_v[i] validated by node version; push/amputate take X-latches on two nodes (same as a split); orphaned subtrees freed only after epoch drain.
- MVCC: tombstone carries commit timestamp; pushes to *leaves* are gated behind the snapshot horizon (a tombstone remains interior-resident until no snapshot older than it exists), otherwise old snapshots lose visibility. Interior recording and amputation are themselves fine under MVCC only if amputated pages are retained until the horizon passes (R gates on both epoch and horizon).

**Regime where it dominates:** retention/TTL workloads (time-series, logs, message queues) deleting large key-contiguous ranges while appending; "DELETE … WHERE k BETWEEN" over ≥ ~100 leaves; multi-tenant drops of key-prefixed ranges. **Loses:** tiny range deletes (< 1 leaf): pure overhead; workloads that immediately re-insert into deleted ranges (pushes degenerate to eager cost + extra latching); lookup-heavy workloads with many tiny pending tombstones (compare overhead); strict space-reclamation SLOs.

**Negative prediction [pcc:unverified]:** for uniform random point deletes, Bδ is strictly worse than baseline (r-list checks on every lookup); the design should disable tombstone recording for ranges spanning < 2 leaves.

**Discriminating experiment.**
- Baselines: (a) eager leaf-level range delete in the same codebase; (b) WiredTiger-style leaf-marking (walk leaf parents, set deleted flags, no leaf reads); (c) a Bε-tree with range messages if an implementation is available (PerconaFT-class, external).
- Workload manifest: N = 10⁸ 16 B keys; retention loop: every 10⁶ inserts (sequential-ish keys, 5% random), delete the oldest 1% range; 50% point lookups (Zipf 0.8 over live keys), 10% short scans (100 keys). Seeds 1..5. Buffer pool = 25% of data; also run fully cached.
- Metrics: p50/p99/p99.9 of range delete, insert, lookup; pages written per deleted key; space reclamation lag (bytes dead vs time); total CPU including background reclaim thread (accounted separately).
- Controls: same allocator, same page size, background threads pinned and measured; run with reclaim disabled to isolate algorithmic cost.
- Support gate: range delete p99 ≤ 0.05× eager at ≥ 1000-leaf ranges; lookup throughput loss ≤ 3% with r = 2.
- Kill criterion: lookup loss > 5% or write amplification of the mixed workload not reduced by ≥ 30% vs (a) and (b). Cap: 3 person-weeks, one machine.

**Correctness obligations.** Differential test vs. an ordered-map model with interleaved range deletes; crash injection at every log-record boundary of push/amputate/reclaim with redo-only and redo+undo recovery; MVCC visibility tests with snapshots straddling tombstone commit; linearizability check (tree is linearizable under OLC with X-latched two-node SMOs, same argument as splits). **Lean sketch:** model `Tree := node (slots : List (Range-list × Tree)) | leaf (keys : Finset K)`; define `logical t := keys(t) \ cover(path)`; prove `lookup`, `insert` (with push), `range_delete`, `split` preserve `logical t = spec_map` and FRESH; amputation lemma: removing a fully covered slot leaves `logical` unchanged. These are finite-map lemmas with structural induction — feasible. [pcc:unverified]

---

### C2 — XC-tree: Extent-Clustered B+-tree with a Two-Level Allocation Invariant **[pcc:unverified]**

**Mechanism:** Leaf pages live in fixed-size extents (E page slots, 128–256 KB); every extent holds a *key-contiguous run* of leaves with occupancy in [E/4, E]; leaf splits allocate within the extent, extent overflow splits the extent (move upper half of leaves by key order), giving a proved bound of ≤ 4m/E + 2 I/O commands for any scan over m leaves and ≤ +1 amortized page write per leaf split. [pcc:unverified]

**Prior-art boundary.** CO B-trees/PMAs keep leaves ordered in one array (memory-centric, O(log²N/B) moves); systems allocate "near the sibling" heuristically (no guarantee); Bε/LSM sorted runs give perfect sequentiality at high write amplification; SQL Server extents are allocation units without key-order semantics. The XC invariant is a B-tree-style (min-occupancy, split/merge) invariant *on extents of pages*, i.e., a second B-tree layer whose "records" are leaf pages, with an SSD-command-model bound.

**Representation.**
- Parent entries point to leaves by physical (extent-id, slot). Extent header page: occupancy bitmap, generation, per-slot (low-fence head) for self-identification. Unordered-within-extent (primary variant): slot order is arbitrary; a scan reads the whole extent with one command when ≥ γ·E of its leaves are needed, else per-page reads. Ordered variant (optional): slots in key order with gaps; PMA-style rebalancing; sharper byte bound, higher move cost.
- Leaves are self-identifying (fences + generation) so readers that reach a moved slot detect it.

**Invariants.**
- **(X1 contiguity)** leaves in an extent form a contiguous interval of the leaf key order.
- **(X2 occupancy)** every extent except the last has between E/4 and E leaves.
- **(X3 split/merge)** a full extent splits into two of E/2 (upper half moved); two adjacent extents merge when their sum ≤ E/2 (smaller side moved).
- **(X4 reuse-after-flush)** a slot vacated by a move is not reallocated until the moved copy's page is flushed (dirty-page-table check), so moves are logged as "copy slot→slot" without page images.

**Algorithms.**

```
leaf_split(L in extent X):
  if X has a free slot s: allocate L' at s; standard split; parent entry += (X,s)          // +0 extra pages
  else: extent_split(X); retry

extent_split(X):                                       // system transaction (nested top action)
  Y = new extent; leaves U = upper ⌈occ/2⌉ leaves of X by key order
  X-latch parents(U) (≤ ⌈|U|/f_min⌉+1 pages), the two boundary leaves adjacent to U, and leaves in U
  copy each leaf in U to Y (rewrite sibling pointers while copying); update parent entries; update two neighbor sibling pointers
  mark U's slots free-pending (X4); log: {move records, parent/neighbor updates}; bump X.gen, Y.gen

extent_merge(X, X'):  symmetric; move the smaller side.

scan(lo,hi):
  descend to first leaf; per extent: count needed leaves n_X (from parent entries, which are in memory);
  if n_X ≥ γE: read extent X in one command and iterate its needed slots in key order (parent order) else read pages individually

lookup: unchanged. delete: free-at-empty for leaves; extent occupancy drop triggers merge per X3.
```

**Recovery.** Extent split/merge = nested top action; redo of a move record copies old→new slot only if new page LSN < record LSN; X4 guarantees the source content is still intact at redo time because the source slot cannot have been reused before the destination was flushed (which makes the redo a no-op). Undo of an incomplete extent split: nothing to undo physically (copies are extra); only parent/neighbor updates are undone, which is standard.

**Iteration invalidation.** Cursors hold (extent, slot, gen); after an extent split, a cursor whose leaf moved detects `gen` mismatch or fence mismatch and re-seeks by key (same rule as B-link readers after a split).

**Costs.** [pcc:unverified]
- Scan over m consecutive leaves: **≤ ⌊4m/E⌋ + 2 extent reads** (*proved*: all but the first/last touched extents are fully inside the range and have ≥ E/4 leaves). Bytes read ≤ (4m/E+2)·E·P, i.e., byte amplification ≤ 4 + 2E/m (tighter with min occupancy E/2: ≤ 2m/E+2 commands, at higher move cost). Command-model cost: (4m/E+2)·(c + βEP) vs m·(c + βP) for per-page reads — dominates whenever c > βP·(E−4)/… i.e., on IOPS-bound storage.
- Write amplification: amortized extra page writes per leaf split ≤ 1 + 2/(E/2) + (1/f_min) (*proved* by potential argument: ≥ E/2 leaf-level structural ops between consecutive split/merge events of an extent); per *insert* this is ≤ 2/B of a page → negligible against eviction writes.
- Memory: parent entries unchanged in size (physical ids are already 8 B); extent headers 1 page per E pages (≤ 1.6% at E = 64).
- Lookup: unchanged I/O; +0 dependent misses.
- Concurrency: moves hold X-latches on O(E/f + 2) interior/leaf pages for O(E) page copies — a tail-latency event; schedule extent splits in the background at occupancy ≥ 3E/4 (same lag law as C7) so foreground splits rarely trigger them.

**Regime where it dominates:** IOPS-capped cloud volumes, HDD, network storage; range-scan-heavy OLTP/HTAP over indexes that receive random inserts over time (fragmentation); clustered primary indexes with secondary-key scans. **Loses:** in-memory or fully cached trees (no benefit, +code); local NVMe at high queue depth where c is tiny (byte amplification up to 4× can lose to per-page reads unless the ordered variant is used); write-heavy workloads with negligible scans (+ extent-split latency spikes); very small scans (m < E/4; policy falls back to per-page reads so loss is bounded to policy overhead).

**Negative prediction [pcc:unverified]:** on local NVMe with QD ≥ 32 and 4 KB pages, XC unordered will *not* beat per-page scanning by more than ~1.3× in throughput; the win is in command count/CPU and in IOPS-capped settings, where I predict 3–10× scan throughput for fragmented trees.

**Discriminating experiment.** [pcc:unverified]
- Baselines: same B+-tree with (a) first-fit page allocation, (b) "allocate near sibling" heuristic, (c) freshly bulk-loaded (perfectly sequential) tree as the upper bound.
- Manifest: 10⁸ keys bulk-loaded then 2×10⁸ random inserts/deletes (fragmentation phase, seeds 1..5); then scan phases with range lengths {10², 10³, 10⁴, 10⁵} keys; storage: (i) cloud gp3-class volume with IOPS cap, (ii) local NVMe, (iii) emulated c/β via io_uring with artificial per-command delay (control).
- Metrics: I/O commands and bytes per scan; p99 scan latency; p99.9 insert latency (extent-split spikes) with and without background extent splitting; write bytes per insert.
- Separation: allocator and SIMD irrelevant; isolate the background thread by measuring with it disabled (foreground extent splits) and enabled.
- Support gate: commands per scan within 1.2× of the proved bound; insert WA increase ≤ 5%.
- Kill criterion: on the IOPS-capped volume, scan throughput gain < 2× over (b) at 10⁴-key ranges after fragmentation. Cap: 4 person-weeks.

**Correctness obligations.** Differential test vs. model; invariant checker (X1–X4) after every structural op; crash injection within extent split (every record boundary), verifying X4 by forcing eviction orderings; concurrent readers during moves must observe only fence-consistent pages (test with page-fence assertions). **Lean sketch:** sequence partition lemma: for a list of blocks each of size ≥ q (except last), the number of blocks intersecting any window of length m is ≤ m/q + 2 — direct arithmetic induction, feasible in Lean 4 in a day.

---

### C3 — DBC-tree: Drift-Bounded Counted B+-tree **[pcc:unverified]**

**Mechanism:** Interior entries carry *approximate* subtree counts maintained by a level-dependent reporting threshold τ_h = ε·cap(h)/H (absolute-value, self-healing reports), which provably bounds count error to ε·cap(v) per node and bounds the number of root updates to O(H·updates/(εN)) — approximate order statistics without ancestor contention.

**Prior-art boundary.** Order-statistic/counted B-trees are exact and write every ancestor per update (fine for single-threaded disk trees; fatal for OLC root contention); PostgreSQL keeps table-level estimates (`reltuples`) refreshed by ANALYZE; sampling from B+-trees (Olken & Rotem 1989, VLDB) assumes exact or acceptance-rejection. The drift law with a proved error-vs-contention trade-off and absolute self-healing reports is the novel invariant. [pcc:unverified]

**Representation.** Each interior entry i stores `cnt_i` (4–8 B). Each node v stores `S_v = Σ_i cnt_i` (maintained incrementally) and `R_v` = last value reported to its parent. Leaves store `n` (exact) and `R_leaf`.

**Invariants.**
- **(DRIFT)** for every non-root node u of height h: |S_u − R_u| ≤ τ_h (leaves: |n − R| ≤ τ_0), with τ_h = ⌈ε·f^h·B / H⌉.
- **(ABS)** reports write the absolute value S_u into the parent's `cnt_i` (never a delta).

**Algorithms.**

```
after leaf insert/delete at leaf L:  n ± 1; if |n − R_L| > τ_0: report(L)
report(u):  p = parent(u) (X-latch p, or CAS on the 8-byte field under OLC with version bump);
            p.S += (S_u − p.cnt[u]); p.cnt[u] = S_u; R_u = S_u; if |p.S − R_p| > τ_h(p): report(p)
approx_rank(k): r = 0; v = root; while interior: i = slot(k); r += Σ_{j<i} cnt_j; v = child_i;  return r + leaf.pos(k)
approx_count([a,b)): descend both boundary paths; sum cnt of fully contained children + exact leaf counts at the two ends
partition_scan(p ways): p−1 approx ranks at N/p multiples → split keys via descent
exact fallback: recount a subtree on demand (O(subtree)), or exact leaf-level correction for the boundary leaves only.
split(u → u,u'): cnt entries recomputed exactly from the halves (both halves are in hand); R_u, R_u' set to the new exact values.
```

**Recovery.** Counts are *hints*: not logged. After a crash, DRIFT may be violated transiently; ABS guarantees each node's `cnt` is overwritten with the true S_u at that node's next report; a background "recount sweep" (O(N/B) I/O) restores DRIFT eagerly if required. Iteration: no invalidation (counts never affect routing).

**Costs (proved bounds in the model).** [pcc:unverified]
- Error at node v of height h: |true(v) − cnt_stored(v)| ≤ Σ_{j<h} f^{h−j}·τ_j ≤ h·ε·f^h·B/H ≤ ε·cap(v). *Proof:* subtree(v) contains ≤ f^{h−j} nodes of height j, each with drift ≤ τ_j; telescoping sum.
- Range-count relative error ≤ ε·(f/(f−1))/u, where u = minimum node utilization (fully contained children have ≥ u·cap entries; error ≤ ε·cap each). For root-level partitioning, absolute error ≤ ε·N·f/(f−1).
- Reports: a node of height h reports at most once per τ_h net updates in its subtree → root receives ≤ updates·H/(εN) reports; amortized extra parent writes per update Σ_h 1/τ_h = O(H²/(εB)) — e.g., ε = 0.05, B = 100, H = 4: ≈ 3 extra parent-field writes per 1000 updates.
- Space: 4–8 B per interior entry → fanout −8..15% for 8 B keys (+0..1 level only near fanout thresholds). Hot interior nodes stay cache-resident; a report dirties one line.
- Concurrency: reports are single-field writes under X-latch/CAS; contention probability at height h ∝ 1/τ_h.
- Adversarial: alternating insert/delete in one leaf never triggers reports (net drift bounded) — correct and cheap; monotone inserts into one leaf trigger a leaf report every τ_0 inserts (≈ ε·B/H ≈ 1–2 inserts if ε small!) — set τ_0 ≥ 1 and note that leaf→parent reports are cheap (parent is already latched on splits anyway); alternatively exempt leaves (report at split only) at the cost of error +B per leaf-parent.

**Regime:** parallel index scans (balanced partitions), optimizer selectivity for range predicates (fresh, local), progress estimation, approximate percentiles, LIMIT/OFFSET pre-positioning with exact leaf-level correction — on multi-core in-memory and disk trees alike. **Loses:** workloads requiring exact ranks per query (use exact subtree recount, O(cap)); tiny trees; when the 8 B/entry fanout loss adds a level for the given N.

**Negative prediction [pcc:unverified]:** exact counted B+-tree under 64-thread uniform inserts loses ≥ 30% throughput to the plain tree due to root/ancestor writes; DBC with ε = 0.01 should be within 2% of the plain tree.

**Experiment.** Baselines: plain OLC B+-tree; exact counted B+-tree (ancestor increments under the same OLC). Manifest: 10⁸ 8 B keys; YCSB-A/C-like mixes; 1/16/64 threads; ε ∈ {0.1, 0.01, 0.001}. Metrics: insert throughput, p99; error of approx_count on 10⁴ random ranges vs ground truth (histogram of relative error, max must respect the bound); number of root-field writes (counter). Controls: NUMA-pinned threads; allocator fixed; no background threads. Support gate: measured max error ≤ proved bound; throughput within 3% of plain at ε = 0.01. Kill: error bound violated (bug) or throughput loss > 5%. Cap: 1.5 person-weeks. **Lean theorem (feasible, ~1–2 days):** `inductive T | leaf (n r : Nat) | node (cs : List (Nat × T))`, predicate `Drift τ t`, lemma `|true t − stored t| ≤ Σ_{j<h} f^{h−j} τ_j` by structural induction. [pcc:unverified]

---

### C4 — CDN: Contention-Dilated Nodes (hybrid in-place OLC / anchored delta mode) **[pcc:unverified]**

**Mechanism:** Each node is in *place mode* (OLC in-place writes) unless it has recently experienced latch conflicts, in which case it enters *delta mode*: writers prepend immutable deltas to a chain anchored in the node header via CAS (no mapping table), readers validate with the node version, and a consolidation law bounds chain length by k + (#concurrent writers); the mode transition law is "delta iff contended in the current or previous epoch".

**Prior-art boundary.** Bw-tree: all nodes always delta/mapping-table-based, consolidation at a fixed chain length. OLC: all nodes latched in place. HTM hybrids fall back from transactional to latched. CDN's new invariants are (i) chain anchored in-node (pointers to the node remain stable; no mapping table), (ii) the contention-triggered mode law (zero cost when uncontended), and (iii) a reader validation protocol that tolerates concurrent prepends.

**Representation.** Node header: `version` (OLC word: lock bit, mode bit, counter), `head` (pointer to newest delta or null), `conflicts` (saturating 8-bit counter, epoch-tagged). Deltas: {insert(k,v), delete(k), update(k,v)}, immutable, epoch-reclaimed.

**Invariants.**
- **(MODE)** mode = delta ⇒ conflicts > 0 in current or previous epoch at the time the mode was set.
- **(CHAIN)** length(head chain) ≤ k + W, where W = number of writers concurrently active on the node.
- **(BASE-STABLE)** in delta mode the base array is modified only by consolidation, which holds the exclusive version lock; deltas are never modified after publication.
- **(ORDER)** chain order = linearization order of the writes it contains (CAS success order).

**Algorithms.**

```
read(node, k):
  v = version.load(); if locked(v): spin/restart
  if mode(v)==place: r = base.search(k); if version != v restart; return r
  else: h = head.load(acquire); r = chain_lookup(h,k) ?? base.search(k); if version != v restart; return r
  // linearization point: load of head (place mode: validation of version)

write(node, op):
  v = version.load()
  if mode(v)==place:
     if try_lock(v) fails: conflicts++ (sampled); spin; (lock holder flips mode on unlock if conflicts>c)
     else: apply in place; unlock  (bump version)
  else: d = new delta(op); loop: h = head; d.next = h; if CAS(head, h, d) succeed; 
        if length_estimate(d) ≥ k: try_consolidate(node)

try_consolidate(node):
  if try_lock(version) fails: return            // someone else consolidates; chain grows ≤ +W meanwhile
  h = head.exchange(null); apply chain (oldest→newest) into base; if conflicts(current,prev epoch)==0: mode=place
  unlock (bump version); retire deltas via epoch
SMOs (split/merge): consolidate first (taking the lock), then proceed exactly as OLC splits; parent updates in place under its lock
   (a delta-mode parent is consolidated by the splitter first — SMOs are latched, never lock-free).
range scan: in delta mode, materialize sorted view = merge(base, sorted chain) per node; validation as read().
```

**Recovery/durability.** In-memory structure; durability by logical WAL of operations (standard). Deltas/consolidation are not logged. For a disk-resident variant, delta mode applies only to the in-memory image; page eviction consolidates first.

**Iteration invalidation.** Iterators snapshot (version, head) per node; a version change (consolidation/SMO) forces re-seek by key; new deltas prepended after the snapshot are simply "later" writes (linearizable).

**Costs.**
- Uncontended: identical to OLC (*by MODE*). Contended writers: no latch wait; one CAS per write (serialized at the line) + allocation of a delta (allocator effect — isolate). Readers of a delta-mode node: +O(chain) ≤ k + W pointer chases (likely cached, as hot nodes are cached). Consolidation: O(B + chain).
- Linearizability: reads linearize at the head load with version validation; writes at CAS success; consolidation preserves order because it applies the chain oldest→newest under the lock while readers validate the version. Proof obligation stated below.
- Memory: deltas transient (≤ (k+W) per contended node); header +16 B per node.
- Worst case: pathological alternation of mode (flapping) — damped by requiring conflicts > c and a two-epoch memory.

**Regime:** skewed writes (Zipf ≥ 0.9 updates on ≤ 1k hot keys, sequential append to the rightmost leaf) with ≥ 32 writer threads where OLC serializes on the hot leaf latch. **Loses/neutral:** uniform workloads (by construction neutral), read-heavy on hot nodes with chains near k (reads +chain), single-socket low thread counts (CAS contention ≈ latch contention).

**Negative prediction [pcc:unverified]:** gain on contended hot leaves will be bounded (≈1.5–3×) because the CAS cache line is still a serialization point; CDN will not approach the per-core throughput of uncontended inserts. If measured gain < 1.3× at 64 threads, the candidate is dead.

**Experiment.** Baselines: OLC B+-tree (same code, delta disabled), OpenBw-tree (external, Wang et al. 2018 artifact if available). Manifest: 10⁸ keys; (a) Zipf 0.99 updates 100% write, (b) sequential append, (c) uniform, (d) 90/10 read/write Zipf; 8/32/64/128 threads; k ∈ {4, 8, 16}. Metrics: throughput, p99/p99.9 latency, chain-length histogram, mode-flap count, allocator time (jemalloc vs. per-thread slab for deltas — report both). Controls: NUMA pinning both local and cross-socket; epoch reclamation cost measured separately. Support gate: neutral (±2%) on (c); ≥1.5× on (a) at 64 threads. Kill: as in the negative prediction. Cap: 3 person-weeks. **Correctness:** linearizability checking (Knossos/Porcupine-style histories) over hot-node stress; TLA+ model of {read, CAS-prepend, consolidate, mode-flip} with version validation; model-check CHAIN and ORDER; invariant checker verifying MODE in test builds. Lean is inappropriate here; a TLA+/Apalache model is the proof artifact.

---

### C5 — LCS-split: Length-Capped Separators with Ambiguity Hops **[pcc:unverified]**

**Mechanism:** Interior separators are capped at ℓ_max bytes (after node prefix truncation): the split point is chosen within a utilization window to minimize separator length (and, as tiebreak, maximize the common prefixes of both halves); if no separator ≤ ℓ_max exists in the window, the separator is truncated and flagged AMBIG, and lookups that match the truncated prefix descend left and hop right once if the left child's exact high fence says so — guaranteeing a fanout floor and O(log_{f_min} N) height for any key distribution.

**Prior-art boundary.** Bayer–Unterauer shortest separators and Graefe's split-point selection; PostgreSQL 12+ picks split points to shorten the high key (to verify in `nbtsplitloc.c`); none caps separator length with a routing fallback, so adversarial long-lcp keys collapse interior fanout. The cap + AMBIG hop invariant (fanout floor independent of keys) and the lcp-maximizing tiebreak (leaf compressibility) are new.

**Representation.** Interior slot: (sep bytes ≤ ℓ_max, flag AMBIG, child ptr). Every node stores its exact fences once (full length, possibly long — one per node, not per slot). Leaves store node-prefix-truncated keys.

**Invariants.**
- **(CAP)** every separator ≤ ℓ_max bytes ⇒ interior fanout ≥ ⌊(P − hdr − fences)/(ℓ_max + 10)⌋ =: f_min.
- **(SOUND)** for AMBIG slot i with truncated separator t: keys with prefix < t are in children ≤ i−… (standard); keys with prefix > t are to the right; keys with prefix == t may be in child i−1 or i; child i−1's exact high fence s_full (prefix t) decides.
- **(HOP ≤ 1)** at most one sideways hop per AMBIG level.

**Algorithms.**

```
choose_split(leaf keys k_0..k_{n−1}, window [⌊0.4n⌋, ⌈0.6n⌉]):
  for s in window: sep_s = shortest prefix of k_s greater than k_{s−1} (Bayer–Unterauer)
  pick s minimizing |sep_s|; ties → maximize lcp(k_0..k_{s−1}) + lcp(k_s..k_{n−1})
  if |sep_s| ≤ ℓ_max: emit (sep_s, 0) else emit (sep_s[0:ℓ_max], AMBIG)

route(node, k):
  i = upper_bound over truncated separators on k[0:ℓ_max] (byte compare; equal → treat as "go left", i.e. before)
  c = child_i; if slot i is AMBIG and k[0:ℓ_max] == t_i and k ≥ c.high_fence: c = child_{i+1}   // one hop, parent still validated
  return c
```
Insert/delete/scan unchanged; merges re-derive the separator from the surviving fence (cap applies again).

**Costs.** Height ≤ ⌈log_{f_min}(N/B)⌉ + 1 for *any* keys (*proved by CAP*). Extra node visits per lookup ≤ (#AMBIG levels on the path) ≤ H, and in expectation ≤ Σ_levels Pr[k shares t_i] — for the adversarial family {1 random byte ∥ 1 KB of 'a' ∥ counter} with ≥ 1000 keys per first byte, no window boundary exists, every leaf-parent slot is AMBIG with ℓ_max = 16, and *every* lookup pays exactly one hop at that level (2× leaf-parent visits), versus baseline fanout ≈ 4 per 4 KB node (height ≈ 13 for 10⁸ keys vs 5). Space: separators ≤ ℓ_max; fences stored once per node. Concurrency: the hop re-uses the already-validated parent (OLC) → no new races. Recovery: none special. Iteration: none special. Utilization: window [0.4,0.6] keeps ≥ 40% post-split fill (vs 50%) — expected utilization loss ≤ ~5 percentage points (heuristic). [pcc:unverified]

**Regime:** variable-length string keys with long shared prefixes (URLs, hierarchical names, composite keys with a wide leading column), multi-tenant prefixes, adversarial inputs; also improves CSB/heads-style layouts by keeping heads informative. **Loses:** fixed-width integer keys (no effect; tiebreak irrelevant); random strings (separators are already short). [pcc:unverified]

**Experiment.** Baselines: Bayer–Unterauer separators without cap; PostgreSQL-style windowed shortest separator (no cap). Manifest: key families: (i) uniform 16 B binary, (ii) URL corpus-like synthetic (Zipf path depth), (iii) the adversarial family above, (iv) sorted composite (tenant, ts). ℓ_max ∈ {8, 16, 32}. Metrics: height, interior bytes per key, lookup latency and node visits (count hops), leaf utilization, bytes per leaf key after prefix truncation. Controls: no SIMD; same allocator. Support gate: on (iii) height ≤ 6 with ≤ 1 hop/level; on (i) zero regressions. Kill: utilization drop > 8 points on (ii)/(iv). Cap: 1 person-week. **Correctness:** differential test; routing soundness lemma (SOUND + HOP ≤ 1) is a small Lean proof over byte-string order (`List UInt8` lexicographic order from Mathlib): "if prefix(k) == t and k < s_full then k belongs left of s_full" — feasible.

---

### C6 — GAD: Guess-Ahead Descent with Fence-Derived Interpolation and Child-Group Contiguity **[pcc:unverified]**

**Mechanism:** With CSB+-style contiguous child groups, a node's entry for child c also stores c's child-group base address and c's fanout; while descending through v, the reader computes the exact child c and *simultaneously* a guessed grandchild g = ⌊(k − sep_c)/(sep_{c+1} − sep_c)·fanout_c⌋ from the separators already in v, prefetching both c and g so that two levels of misses overlap; per-node exactness bits computed at split time (max interpolation error over c's separators) gate the speculation deterministically.

**Prior-art boundary.** pB+-trees prefetch all lines of the *current* node and use jump pointers for scans (Chen et al. 2001); CSB+ makes children contiguous (Rao & Ross 2000); FAST uses implicit layouts; learned indexes predict positions with trained models and error bounds. GAD's invariant is new: the speculation parameters are *fence-derived* (zero training, zero maintenance beyond what splits already do) and the gating is a *static, exact* per-node error bound rather than a runtime accuracy counter.

**Representation.** Interior node v (≤ 16 cache lines, fully prefetched on entry): separator heads (4–8 B), per-child (group_base: 8 B, fanout: 2 B, err: 1 B where err = max_i |interp(sep_i) − i| over child's separators, saturating; 255 = disabled). Children of a node allocated contiguously (slab of f_max node slots); a split of a child inside a group inserts into the group if a free slot exists, else the group is reallocated (CSB+ behavior).

**Invariants.** [pcc:unverified]
- **(FENCE-INTERP)** interpolation parameters for child c are exactly (sep_c, sep_{c+1}, fanout_c) — all authoritative in v; a child split updates fanout_c and err_c in the same latched SMO.
- **(ERR-EXACT)** err_c is a true upper bound on |guess − actual slot| for any key in c's range (*proved*: linear interpolation error is maximized at separators for monotone piecewise-linear rank; for keys between separators the guess lies between the guesses at the enclosing separators, so the error is bounded by the max over separators +1; store err+1).

**Algorithms.**

```
descend(k):
  v = root; prefetch_all_lines(v)
  loop:
    i = search(v, k)                                  // in-cache after prefetch
    if v.height == 1: return v.child(i)               // leaf next
    c = v.child(i); prefetch_all_lines(c)
    if v.err[i] ≤ e_max:                               // e.g. e_max = 1 ⇒ prefetch up to 3 grandchildren
       g = interp(k, v.sep[i], v.sep[i+1], v.fanout[i]); for j in [g−err, g+err]: prefetch(v.group_base[i] + j·NODE)
    v = c
```
Insert/delete/split: standard CSB+ group maintenance; on child split, recompute err for the child and its new sibling (O(f) interpolation over separators). Iteration: unaffected (prefetch is hint-only). Recovery: in-memory; for disk trees, group contiguity maps to page ranges (optional).

**Costs (cache-line model, model-based).** Dependent latencies per lookup: baseline H+1; GAD ≈ ⌈(H+1)/2⌉ + 1 when all nodes are interpolable with err ≤ e_max (two levels per latency), degrading gracefully to baseline per non-interpolable level. Bandwidth: +(2e_max+1)·ℓ lines per interpolable level, wasted when the guess is wrong — bounded by (2e_max+1)× node bandwidth; with 16-line nodes and e_max = 1 that is ≤ 48 extra lines per level (~100–300 ns of bandwidth spread across parallel fetches; TLB: guessed nodes are in the same slab → same huge page). Space: +11 B per interior entry → fanout for 8 B heads drops ≈ 85→51 per 1 KB node; height increases only when N crosses f^h thresholds. Concurrency: prefetch of a stale group_base (group reallocated concurrently) is harmless (prefetch never faults on mapped memory; use epoch-retained slabs). Worst case: non-uniform within-node distributions (e.g., exponential gaps) make err = 255 → no speculation, baseline cost + fanout loss.

**Regime:** in-memory or cached read-mostly point lookups over keys that are *locally* near-uniform within each interior node's range (auto-increment IDs, timestamps, hashed keys, dense surrogates) on hardware with high memory latency and sufficient MLP (DRAM, CXL-attached memory). **Loses:** skewed/clustered keys at node scale (speculation disabled, pay fanout loss), tiny trees that fit in L2, write-heavy (err recomputation), scans (no effect).

**Negative prediction [pcc:unverified]:** for ART/HOT-friendly short integer keys, GAD on a B+-tree will not beat ART; its target is B+-tree deployments that cannot switch structures (ordered variable-length keys mixed with integer keys).

**Experiment.** Baselines: same B+-tree with CSB+ groups but no speculation; pB+-style full-node prefetch only; ART (external) as reference. Manifest: 10⁸ keys: dense sequential, uniform random 64-bit, Zipf-clustered (keys from a few dense clusters), lognormal; lookups uniform over existing keys; 1 thread (latency) and 32 threads (bandwidth contention). Metrics: ns/lookup, LLC misses and dependent-miss count (perf counters), DRAM bandwidth used, fraction of levels interpolable, guess hit rate. Controls: huge pages on/off (TLB), hardware prefetchers on/off, SIMD search fixed. Support gate: ≥ 1.4× lower latency single-threaded on dense/uniform keys; ≤ 3% regression on clustered keys. Kill: < 1.2× on uniform random 64-bit keys. Cap: 1.5 person-weeks. **Correctness:** none beyond the baseline tree (speculation never changes results); ERR-EXACT tested exhaustively per node in debug builds; a short Lean lemma for the interpolation error bound (monotone sequences) is feasible.

---

### C7 — SAL: Split-Ahead with a Bounded-Lag Law **[pcc:unverified; lower novelty, tail-latency specific]**

**Mechanism:** Nodes crossing a fill threshold θ are enqueued for background splitting; for the rightmost (append) leaf the background creates the next leaf *in advance* with separator = current max + δ (a 100/0 split at θ); the law "foreground inserts never split while splitter lag ≤ D" converts the split tail into a background cost, with a deterministic condition under which no foreground split can occur.

**Prior-art boundary.** Top-down preemptive splits (textbook), 90/10 rightmost splits (PostgreSQL, InnoDB), WiredTiger background reconciliation splits. New: the explicit lag law tying queue delay to the per-leaf headroom (1−θ)·B and the append-specific pre-created leaf, with a stated condition for zero foreground splits.

**Algorithms (sketch).** `insert` → if `fill ≥ θ ∧ ¬enqueued` → enqueue(node); if `full` → inline split (fallback). Splitter: dequeue, X-latch node+parent, split if fill ≥ θ′, for rightmost leaf allocate empty right sibling with separator = max+δ (keys > max go right; the old leaf keeps fill ≤ θ+small). **Lag law (deterministic, proved in the model):** if the splitter serves any enqueued node within D global inserts of its enqueue and each leaf receives at most a fraction ρ of global inserts, then no foreground split occurs if (1−θ)·B > ρ·D. For pure append ρ ≈ 1, so the standard pre-split cannot keep up — hence the pre-created-leaf rule, which requires only that the splitter act within (1−θ)·B inserts (≈ 10 inserts at θ = 0.9, B = 100: at 1 M inserts/s that is 10 µs — achievable only with θ ≈ 0.5 for the rightmost leaf; so use θ_right = 0.5 and accept 50% fill of the last leaf, bounded to one leaf). [pcc:unverified]

**Costs.** Background CPU ≈ foreground split cost moved; wasted fill ≤ (1−θ)·B per pre-split leaf (utilization −(1−θ)/2 on average for random inserts if θ′ is too low — keep θ ≥ 0.9 except the rightmost). Recovery: background splits are ordinary logged SMOs. Iteration: same as any split (OLC re-seek). **Regime:** latency-SLO OLTP with sequential or hot-range inserts. **Loses:** throughput-bound bulk inserts (extra thread, extra utilization loss); random inserts where splits are already rare and cheap (p99 unaffected). **Experiment:** p99.9 insert latency under append and Zipf inserts vs 90/10 rightmost split baseline, with the background thread's CPU charged; kill if p99.9 improvement < 2× for append or utilization loss > 3 points. Cap: 1 person-week. Correctness: splits unchanged; queue-model invariant (enqueued ⇔ flag) checked. [pcc:unverified]

---

## 3. Comparison matrix

| ID | New invariant / law | Proved vs heuristic | Read amp | Write amp | Space | Concurrency change | Recovery complexity | Predicted win regime | Main risk |
|---|---|---|---|---|---|---|---|---|---|
| C1 Bδ | FRESH + COVER + AMPUTATE + r-bound | O(H) range delete proved; space reclamation lag heuristic | +O(rH) compares, +0 I/O | range delete ≤ 2H pages (vs m) | deferred dead data; ≤ r ranges/slot | 2-node X-latched pushes; epoch-gated reclaim | medium (nested top actions, reclaim queue, MVCC horizon) | TTL/retention, partition-like drops | lookup overhead if many small tombstones; MVCC horizon gating |
| C2 XC | extent contiguity/occupancy B-tree layer; reuse-after-flush | scan ≤ 4m/E+2 commands and +1 page/split proved | +0 | +≤1 page per split amortized | +1 header page per E | extent moves hold O(E/f) latches (background) | medium (move records w/o images) | IOPS-capped cloud/HDD range scans | tail spikes from extent splits; no gain on local NVMe |
| C3 DBC | DRIFT τ_h + ABS self-healing | error ≤ ε·cap proved; report rate proved | +0 | +O(H²/(εB)) field writes | +4–8 B/entry | single-field reports, rare at root | low (unlogged hints) | parallel scan partitioning, fresh stats | fanout loss adds a level at thresholds |
| C4 CDN | MODE (delta iff contended), CHAIN ≤ k+W, in-node anchored chain | linearizability by proof sketch; chain bound proved; gains heuristic | +chain on hot nodes | 0 | +16 B/node + transient deltas | lock-free writes only on contended nodes | n/a (in-memory) | skewed writes, ≥32 threads | modest gain; flapping; allocator effects |
| C5 LCS | CAP fanout floor + AMBIG ≤1 hop | height bound proved; utilization loss heuristic | ≤ +1 node per AMBIG level | 0 | separators ≤ ℓ_max | none | none | long-lcp / adversarial strings | utilization loss from window |
| C6 GAD | FENCE-INTERP + ERR-EXACT static gating | error bound proved; latency model-based | ~half the dependent misses when interpolable | 0 | +11 B/entry | prefetch-only | none | in-memory point lookups, locally uniform keys | fanout loss when disabled; bandwidth waste |
| C7 SAL | lag law (1−θ)B > ρD; pre-created append leaf | condition proved in model; benefit heuristic | 0 | 0 (moved to background) | ≤ (1−θ)B slack per pre-split | background SMOs | low | latency-SLO appends | utilization loss; background CPU |

---

## 4. Negative predictions and anti-goals

**Negative predictions [pcc:unverified]:**
1. No B+-tree layout change (C5, C6) will beat ART/HOT on short dense integer keys in memory; these candidates target ordered, variable-length, pageable trees.
2. Adaptive per-subtree node sizing *without* speculation (hot subtrees get wider nodes) will not reduce dependent misses, because a wider node still needs its own lines before choosing a child; any observed win would come from pB+-style full-node prefetch, which is prior art. This is why no "adaptive fanout" candidate is proposed as such.
3. C4 will not approach uncontended throughput on hot leaves (serialization moves from a latch to a cache line).
4. C2 unordered will lose up to 4× in bytes on small/medium scans on local NVMe; it must not be evaluated only on IOPS-capped storage, and the ordered variant's move cost must be reported if used.
5. C1 is strictly worse than baseline for point deletes and sub-leaf ranges; the gating threshold is part of the design, not a tuning knob.
6. C3 with ε → 0 degenerates to the exact counted tree and inherits its contention; the experiment must sweep ε rather than report the best point.

**Anti-goals:** no learned-model routing inside interior nodes (comparison-exact routing is retained everywhere); no benchmark-specific constants (E, r, k, ℓ_max, θ, ε) chosen by search over the test workloads — each has a model-derived default and the sweep is reported in full; no mixing of allocator/SIMD/NUMA/background-thread effects into algorithmic claims (each experiment lists the control that isolates them); no "combination" candidates whose only novelty is co-deployment (e.g., C2+C7 is an engineering integration, not a result).

---

## 5. Correctness and verification plan (cross-cutting)

- **Differential testing:** every candidate against a reference ordered map with the same operation mix (including range deletes for C1), randomized with seeds 1..1000, shrinking on failure. [pcc:unverified]
- **Linearizability:** C4 (histories + model checking); C1/C2/C3 reuse the OLC linearizability argument (X-latched two-node SMOs, version validation) and add invariant checkers (FRESH, X1–X4, DRIFT) under concurrent stress.
- **Crash/recovery:** C1 and C2 require log-record-boundary crash injection and a redo/undo harness; C3 needs post-crash self-healing tests (DRIFT eventually restored, counts never affect routing); C7 and C5 inherit baseline SMO logging.
- **Isolation:** C1 under MVCC must prove snapshot visibility with the horizon-gated purge; test snapshots opened before/after tombstone commit and before/after amputation.
- **Lean (feasible, days each):** C3 error lemma; C2 partition-count lemma; C5 routing soundness over byte-string lexicographic order; C6 interpolation error bound; C1 logical-contents preservation on an abstract tree (longest, ~1 week). C4 → TLA+/Apalache instead.

---

## 6. Next-action table

| Rank | Candidate | First deliverable | Effort cap | Gate to continue |
|---|---|---|---|---|
| 1 | C3 DBC | Lean error lemma + 64-thread insert benchmark vs exact counted tree | 1.5 pw | error ≤ bound; ≤3% throughput loss at ε = 0.01 |
| 2 | C1 Bδ | Single-threaded prototype + eager/leaf-marking baselines; crash-injection harness | 3 pw | range-delete p99 ≤ 0.05× eager at ≥1000 leaves; lookup loss ≤ 3% |
| 3 | C2 XC | Allocation layer + emulated (c, β) I/O harness; invariant checker | 4 pw | commands/scan ≤ 1.2× bound; insert WA +≤5%; ≥2× scan gain on IOPS-capped volume |
| 4 | C6 GAD | CSB+ groups + speculation on dense/uniform/clustered keys with perf counters | 1.5 pw | ≥1.4× single-thread on dense/uniform; ≤3% regression on clustered |
| 5 | C5 LCS | Split-policy swap + adversarial key families | 1 pw | height ≤ 6 on adversarial family; utilization loss ≤ 8 points |
| 6 | C4 CDN | TLA+ model first; prototype only if model passes | 3 pw | ≥1.5× at 64 threads on Zipf 0.99 writes; neutral on uniform |
| 7 | C7 SAL | p99.9 study for append/Zipf inserts | 1 pw | ≥2× p99.9 improvement on append; utilization loss ≤ 3 points |

All numeric gates are model-derived targets, not results; nothing above has been run.
