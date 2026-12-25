# Novel Database Structures and Optimizations — Research Note (Lane: Blue-Sky, Cross-Workload)

**Assessment date:** 2026-12-17. **Author knowledge cutoff:** my training data ends in approximately early 2025 (exact date uncertain). Everything after that is unknown to me; I have not browsed, run code, or executed any benchmark for this note. Every design, prediction, and cost estimate below is an unexecuted proposal unless it cites a primary paper, and is labeled **[pcc:unverified]**.

---

## 0. Evidence boundary

**Post-cutoff primary sources / queries that must be checked before any claim of novelty is made public** (I cannot know 2025–2026 results and will not invent them):

1. PACMMOD/SIGMOD 2025–2026, PVLDB vols. 18–19, ICDE/EDBT 2025–2026 proceedings for: “range filter”, “learned range filter”, “Oasis+”, “Memento filter”, “Aleph filter”, “rank-space filter”.
2. “gapped array” / “slack allocation” / “ALEX” / “LIPP” / “DILI” / “SALI” follow-ups 2025–2026 (for C1).
3. “competitive compaction” / “online compaction scheduling” / “ski-rental compaction” / “delta merge policy competitive analysis” (for C2).
4. “snapshot cache” / “version chain memoization” / “MVCC long version chains 2025” (for C4); “time-fenced” / “versioned leaf” / “LeanStore MVCC” / “Umbra MVCC pages” (for C5).
5. “dynamic WebGraph” / “reference compression dynamic graph” / “Log(Graph)” follow-ups; “Spruce”, “Sortledton”, “Teseo” successors (for C6, C9).
6. “query-aware dictionary encoding” / “bit-sliced early exit code assignment” (for C7).
7. “overlap-bounded LSM” / “guard-based LSM 2025” / “single-level LSM” (for C8).
8. RocksDB, Pebble, DuckDB, Apache Arrow/DataFusion, SAP HANA official docs (2025–2026) for current compaction/delta-merge heuristics and filter defaults.

Bibliographic details in §9 marked **[verify]** are uncertain (DOI, venue year, or author list).

---

## 1. Compact state-of-the-art and lower-bound / baseline map

Legend: **P** = proved bound, **M** = published measurement, **H** = heuristic/empirical design. [pcc:unverified]

**Ordered dictionaries (comparison / word-RAM / I/O models)**
- Comparison model: Ω(log n) per predecessor query (**P**). Word-RAM predecessor: Pătrașcu–Thorup bounds; practically ART/HOT/Masstree approach O(key length/span) (**P**, **M**).
- I/O model (Aggarwal–Vitter): B-tree O(log_B N) I/Os per op (**P**). Write/read tradeoff (Brodal–Fagerberg 2003): insert O((log_B N)/(εB^{1−ε})) vs query O((log_B N)/ε); Bε-tree meets it (**P**). LSM leveling: write amp O(T·log_T(N/B)), read O(log_T N) runs; Monkey/Dostoevsky optimize filter bits and merge policy (**P** for model, **M**).
- Packed-memory arrays: O(log² N) amortized element moves per insert; O(log N) with adaptive predictors (Bender et al.) (**P**). BP-tree [verify] combines B-tree + PMA leaves (**M**).
- Learned indexes: PGM-index certifies ε-error piecewise-linear routing (**P** for certification); ALEX gapped arrays with model-based positions (**H**, **M**); LIPP exact positions (**H**, **M**). Expected PGM segment counts ≈ n/ε² under random-gap models (Ferragina–Lillo–Vinciguerra 2020) (**P** in model).

**Approximate membership / range filters**
- Membership: lower bound n·log₂(1/ε) bits (Carter et al. 1978) (**P**); Bloom 1.44×; cuckoo ≈(log₂(1/ε)+3)/α; xor 1.23×; binary fuse ≈1.08×; ribbon ≈1.01–1.1× (**P**/**M**). Dynamic + resizable: CQF, InfiniFilter (**M**).
- Range emptiness: lower bound n·log₂(L/ε) − O(n) bits for range length L in key units (Goswami et al. 2015) (**P**). SuRF (**H/M**), Rosetta (**M**), Proteus (**M**), Grafite (near-optimal, robust to adversarial queries) (**P**/**M**); Memento filter [verify, post-cutoff detail].

**Multi-version / temporal**
- MVBT: O(log_B n) update, O(log_B n + k/B) range as-of, O(n/B) space (**P**). DSST node copying: O(1) amortized space per update for partial persistence (**P**). In-memory MVCC: HyPer in-place + undo buffers; Hekaton chains; Steam precise GC (**M**). Timeline index for temporal joins (**M**).

**Graph adjacency**
- PCSR (PMA-based) (**P** amortized), Aspen (functional compressed C-trees, O(log n)) (**P**/**M**), LiveGraph, Teseo, Sortledton (**M**). Static compression: WebGraph reference/gap coding 2–4 bits/edge on web graphs (**M**).

**Columnar / vectorized**
- BitWeaving/ByteSlice early-pruning bit-sliced scans (**M**); Data Blocks positional SMAs (**M**); PDT positional deltas O(log) (**P**/**M**); FSST, BtrBlocks codec selection (**M**); SAP HANA delta merge (**H**, docs).

**Scheduling theory reused here**
- Ski-rental: deterministic 2-competitive, randomized e/(e−1) (Karlin et al. 1988, 1994) (**P**).

---

## 2. Novelty rejection filter (applied to this batch)

Rejected as reducing to known ideas, with the boundary stated:
- *Learned fence pointers for immutable runs* → PGM/Bourbon. *Snapshot-coalesced in-place versioning* → HyPer undo buffers + ordinary GC. *Per-degree-class adjacency with bitmaps* (generic) → Roaring containers / EmptyHeaded layouts. *Read-aware Bε flushing* (considered, rejected): in a Bε-tree the buffer rides inside the node I/O, so the read-side gain is CPU-only; the 2-factor amortization safeguard is sound but the expected gain is too small to earn implementation days. *De-amortized PMA*, *contention split*, *order-preserving extendible hashing*, *dynamic Elias–Fano with buffers*: prior art.

Retained candidates must each exhibit a new invariant, decomposition, routing rule, layout, or scheduling law (stated explicitly per candidate).

---

## 3. Candidates (prioritized)

### C1 — SVL-Map: Slack–Velocity-Law gapped ordered map **[pcc:unverified]**

**1. Mechanism / prior-art boundary.** An ordered map whose key space is partitioned into strata of gapped sorted arrays, where the *gap budget per stratum is set by a closed-form law*: gap count gᵢ ∝ √(v̂ᵢ·nᵢ) (v̂ᵢ = measured insert/delete velocity, nᵢ = key count), which is the unique minimizer of total expected shift work for a fixed total slack budget. Boundary: ALEX/PMA/library-sort use a uniform (or per-node locally tuned) density band; no prior structure I know enforces a *global, workload-measured, provably optimal* slack allocation with a worst-case per-op cap. The invariant is new; the gapped array is not.

**2. Representation and invariants.** Logical: map K→V. Physical: routing index (small B+-tree or PGM over stratum minimum keys); stratum i = contiguous array of capacity cᵢ = nᵢ + gᵢ with gaps materialized as *sentinel copies of the left neighbor key with a gap flag* (so plain binary search works); per-stratum EWMA velocity v̂ᵢ and a version counter.
Invariants: (I1) order + sentinel property; (I2) **SVL**: at every re-space of stratum i, gᵢ := clamp(γ·√(v̂ᵢnᵢ), s_min·nᵢ, s_max·nᵢ), γ = G/Σⱼ√(v̂ⱼnⱼ) for global slack budget G; (I3) **bounded shift**: no single insert shifts more than B elements (else the stratum splits at the insertion point); (I4) density of every stratum within [1/(1+s_max), 1/(1+s_min)].
Why useful: minimizing Σᵢ vᵢ/sᵢ subject to Σᵢ sᵢnᵢ = G gives sᵢ = √(vᵢ/(λnᵢ)); total shift rate = (Σ√(vᵢnᵢ))²/G versus uniform allocation V·N/G; the ratio V·N/(Σ√(vᵢnᵢ))² ≥ 1 by Cauchy–Schwarz, equality iff vᵢ ∝ nᵢ (**P** within the model).

**3. Algorithms.**
```
lookup(k): i = route(k); j = bsearch(stratum[i], k); return (key[j]==k && !gap[j]) ? val[j] : NONE
insert(k,v): i = route(k); j = bsearch(...); if key[j]==k && !gap[j]: update
   d = dist_to_nearest_gap(j) ; if d > B: split_stratum(i, at=j); retry
   shift [j..j+d) by one toward gap (or [j-d..j]); write (k,v); n_i++; v̂_i += 1 (EWMA on op clock)
   if density_i > 1/(1+s_min): schedule_respace(i)
delete(k): find; mark as gap (sentinel = left key); n_i--; v̂_i += 1; if density_i < floor: merge with neighbor or respace
respace(i): c' = n_i + clamp(γ·sqrt(v̂_i·n_i)); build new array with gaps evenly spread; swap; bump version
   (de-amortized: build incrementally over the next g_i/2 ops using a cursor; reads check both halves)
range(a,b): route(a) then linear walk skipping gap flags across strata via stratum next-pointers
rebalance γ: recompute Σ sqrt(v̂_j n_j) lazily (every R ops); strata pick up new γ at their next respace
```
Recovery: in-memory structure; durability via WAL of logical ops + periodic stratum snapshots (copy-on-write arrays); replay re-inserts (velocity state is soft). Iterators carry (stratum id, slot, stratum version); on version mismatch, re-seek by last key.

**4. Costs.** Lookup O(log m + log cᵢ), 1 + O(1) cache misses in the stratum. Insert expected shifts ≤ 1/(2sᵢ) + amortized re-space O(1/sᵢ) (**P** for uniform gap spacing, Bender–Farach-Colton–Mosteiro-style argument); worst case O(B + log N + 1/s_min) per op with incremental re-space (**P** sketch). Space N(1+σ), σ = G/N (0.1–0.5). Write amp (memory bytes moved) ≈ record size/sᵢ. TLB: strata contiguous; hugepage-friendly. Concurrency: one writer per stratum (fine-grained latch), optimistic readers via version check; velocity counters are relaxed atomics.

**5. Where it wins / loses.** Wins: skewed writes with stable or slowly drifting hotspots (Zipf θ ≥ 0.9, moving hotspot slower than re-space cadence), sorted/monotone inserts (the right-edge stratum captures the slack → behaves like an append log), memory-bounded slack. Model prediction (**[pcc:unverified]**): for 1000 equal strata with Zipf(1) write velocities, shift work ≈ 1.9× lower than uniform slack at equal memory; for 90/10 hotspots ≈ 3–4× lower. Loses: uniform random writes (gain ≤ 5%, slight counter overhead); hotspots moving faster than EWMA half-life (misallocation; bounded by s_min); read-only (slack wasted unless s_min→0 compaction); variable-length values (store pointers; shifting cost unchanged, locality worse).

**6. Smallest discriminating experiment.** Day 1: analytical simulator computing shifts under closed-form vs event-driven inserts for synthetic velocity vectors; compare to uniform. Days 2–4: Rust implementation where the *only* difference between arms is the allocation law (uniform vs SVL), same allocator (bump arena), no SIMD, single thread; third arm: 256-byte-node B+-tree; optional ALEX via FFI. Workloads: Zipf θ∈{0.5,0.9,0.99}, moving hotspot (period 10⁵ ops), sorted, uniform, 50% deletes, N=10⁷; 3 seeds. Metrics: elements moved/insert, ns/op p50/p99/p999, LLC misses (perf counters), bytes. Support gate: simulator ratio ≥ 1.3 on the target workload. Kill: measured shift reduction < 70% of the model prediction (r² < 0.8 across seeds) *or* no p99 improvement at equal memory on Zipf 0.99. Cap: 5 person-days. [pcc:unverified]

**7. Correctness.** Differential test vs `BTreeMap` with random op traces; invariant checker (I1–I4) after every k ops; linearizability not claimed (single writer per stratum + epoch readers; check with `loom` for the optimistic read path). Lean: (a) Cauchy–Schwarz optimality lemma over finite real vectors (Mathlib, ~50 lines); (b) “binary search over a sorted list with duplicated-sentinel gaps returns the predecessor” (list lemma, feasible).

*Variant (folded):* **SVL-split B+-tree** — leaf split point chosen so post-split slack ∝ √v̂ per side; generalizes PostgreSQL’s rightmost-leaf split heuristic to arbitrary hotspots. One-day experiment inside the B+-tree baseline.

---

### C2 — SRMS: Ski-Rental Merge Scheduler for deltas, compactions and filter rebuilds **[pcc:unverified]**

**1. Mechanism / boundary.** Per mergeable unit u (column block + positional delta, LSM sorted-run group within a partition, static filter + patch set), maintain accumulated *measured* read penalty Pᵤ (extra cost reads paid because of unmerged deltas) and a merge-cost estimate Cᵤ. Law: merge u at the first moment Pᵤ ≥ Cᵤ (deterministic) or Pᵤ ≥ zᵤCᵤ with zᵤ drawn once per epoch from density eᶻ/(e−1) on [0,1] (randomized). Boundary: ski-rental is classical; HANA delta merge, PDT, RocksDB use size/age thresholds or cost models without a competitive guarantee. The new element is the **penalty-triggered merge invariant with a per-unit competitive bound and a priority law** Pᵤ/Cᵤ under bandwidth caps.

**2. Invariants.** (I1) Unit u is merged exactly at the first read that drives Pᵤ ≥ Cᵤ (or forced by a memory cap). (I2) Between merges, Pᵤ is monotone and reset to 0 at merge. (I3) Under maintenance bandwidth W, units are serviced in decreasing Pᵤ/Cᵤ (largest ratio first). Why useful: for each unit, total cost ≤ 2·OPTᵤ on any read/write sequence (**P**, classical argument), so Σ cost ≤ 2·Σ OPTᵤ — a guarantee no size-threshold policy has.

**3. Algorithms.**
```
on_read(u, bytes_delta_applied): P_u += est_penalty(bytes_delta_applied)   // O(1), measured or modeled
on_write(u, delta_bytes): C_u = est_merge_cost(base_bytes + delta_bytes)   // C_u may grow; bound: C_u ≤ C_max(u)
scheduler tick: for u in heap by P_u/C_u desc: if P_u ≥ z_u·C_u and bandwidth: merge(u); P_u=0; redraw z_u
merge(u): build new immutable base; atomic pointer swap; old base reclaimed by epoch
forced: if Σ delta_bytes > M_cap: merge argmax P_u/C_u regardless (bound no longer applies; log the event)
```
Recovery: scheduler state is soft; merges are idempotent (rebuild from base + delta log). Iterators pin the base version via epoch; a merge during iteration is invisible.

**4. Costs.** O(1) per read/write for accounting; heap O(log U). Proved: ≤ 2·OPT per unit (deterministic), e/(e−1) randomized against oblivious adversaries. Caveats (heuristic): when merge cost depends on history (LSM level cascades), unit independence breaks; apply only to partition-local or leaf-local merges. Penalty estimation error δ degrades the ratio to ≤ 2(1+δ). [pcc:unverified]

**5. Wins / loses.** Wins: non-stationary, heterogeneous access (HTAP: hot blocks scanned often get merged quickly; cold blocks with deltas are never rewritten → lower write amp); bursty read phases. Loses: stationary uniform workloads where a hindsight-tuned threshold ties; workloads where reads stop right after merges (adversarial, still ≤2×); systems whose merge cost shrinks future costs (cascades).

**6. Experiment.** Day 1: trace simulator with bursty/phased read-write traces; compute offline OPT per unit by DP; compare SRMS, randomized SRMS, size thresholds (sweep), age thresholds. Prediction (**[pcc:unverified]**): SRMS ≤ 2·OPT always; best fixed threshold exceeds 2·OPT on ≥ 30% of phased traces. Days 2–3: plug into a tiny columnar block store (own Rust) with positional deltas; measure scan latency and bytes rewritten. Kill: SRMS total cost not ≤ 0.8× any single fixed threshold *across trace families* and not ≥ parity with the hindsight-best threshold per family. Cap: 3 days.

**7. Correctness.** Scheduling cannot change query results; verify base/delta atomic swap with `loom`; Lean: 2-competitiveness for the deterministic rule on a finite trace (induction over merges; feasible).

---

### C3 — RSRF: Rank-Space Range Filter with certified-rank shortcut **[pcc:unverified]**

**1. Mechanism / boundary.** A range-emptiness filter built in *rank space*: a monotone piecewise-linear model F (PGM-style, error ≤ e ranks on the build set) maps keys to bins 0..c·n−1; the filter stores (a) an exact bit per bin, (b) for each nonempty bin, q-bit quantized offsets of the min and max key within the bin’s implied key interval, and (c) uses F’s certified error to answer “definitely nonempty” without probing when F(b)−F(a) > 2e. Boundary: SuRF/Rosetta/Proteus/Grafite work in key space, so FPR or bits grow with the range length L in key units (Goswami et al. lower bound is in L). **Possible close prior art: Oasis / Oasis+ (learned-segment range filters, 2024) [verify]**. Distinguishing elements claimed: global CDF rank bins (not per-segment key bins), per-bin extremal offsets decoupling boundary FPR from bin density, and the zero-probe certified-nonempty shortcut. If Oasis contains (a)+(b), downgrade to a variant.

**2. Representation / invariants.** Static per run (LSM/sealed segment). Arrays: `bits[c·n]` with a rank directory (3% overhead); `ext[nonempty]` of 2q-bit records in bin order; model F (segments: slope, intercept, key_lo; monotone by construction, clamped). Invariants: (I1) F monotone non-decreasing; (I2) every stored key k has bits[F(k)]=1 and ext[rank(F(k))] covers k’s quantized offset; (I3) |rank(k) − F(k)·(1/c)| ≤ e for all stored keys. Why useful: no false negatives follow from (I1)+(I2) alone (**P**, trivial); FPR ≈ 2·2⁻q·(1+η) + collisions from model staleness, independent of L in key units (model-based **[pcc:unverified]**).

**3. Algorithms.**
```
build(keys sorted): fit F (PGM, ε=e), choose c (bins/key), set bits; per nonempty bin store (qmin,qmax) = quantize(min,max within bin's key interval [F⁻¹(b), F⁻¹(b+1)))
query(a,b): ba=F(a), bb=F(b)
   if bb-ba > 2e·c: return MAYBE (certified nonempty, 0 probes)
   if any bit set in bits[ba+1 .. bb-1]: return MAYBE          // word scan ≤ (2e·c)/64 words
   if bits[ba] && ext[rank(ba)].qmax ≥ quant(a,ba): return MAYBE
   if bits[bb] && ext[rank(bb)].qmin ≤ quant(b,bb): return MAYBE
   return NO
point(k): bits[F(k)] && quant(k) ∈ [qmin,qmax]
insert (dynamic variant): set bit; widen ext; if bin load > L_max: refine F locally (insert breakpoint) and rebuild segment via SRMS trigger
```
Deletes: rebuild (static) or counting bins (dynamic). Iteration: n/a.

**4. Costs.** Space ≈ c + 2q + 0.03c bits/key (c=4, q=8 → ≈ 20 bits/key); query O(1 + e·c/64) word ops, ~2–3 cache lines. Predicted FPR ≈ 2^{1−q} for keys locally uniform within bins (**[pcc:unverified]**); heavy clustering within a bin raises boundary FPR up to 2/c (worst case, **P**). Compared with Grafite’s ≈ log₂(L/ε) bits/key: RSRF wins when L ≫ 2^{q}·(key-space density)^{−1}, i.e., sparse key spaces with wide-but-empty query ranges.

**5. Wins / loses.** Wins: sparse composite/timestamp keys where query ranges are wide in key units but contain O(1) keys (e.g., 64-bit μs timestamps, prefixed IDs); LSM level filters for such tables. Loses: dense integer keys (rank ≈ key; Grafite/SuRF equal or better per bit), adversarial clustering inside bins (FPR → 2/c), string keys (F needs a numeric prefix mapping → model error e blows up probes), dynamic workloads with heavy insert skew (bin overload until refinement).

**6. Experiment.** Day 1: simulator: synthetic key sets (uniform, log-normal gaps, clustered), compute analytic vs empirical FPR and bits/key vs Grafite/SuRF/Rosetta models; sweep c,q,e. Day 2–3: Rust static RSRF vs Grafite (C++ FFI) and SuRF (FFI) [verify availability] on 10⁷ keys, range lengths log-uniform in key units, empty-range query rate 100%, then 50%. Metrics: FPR, bits/key, ns/query, cache misses. Kill: at equal bits/key, RSRF FPR not ≤ 0.5× Grafite on the sparse-key family *or* FPR > 2× Grafite on dense keys (unacceptable regression). Cap: 3 days.

**7. Correctness.** Lean: no-false-negative theorem from monotonicity of F and the ext invariant (feasible, small). Property tests: for random sets and ranges, never NO when nonempty. Adversary model: oblivious; for key-chosen adversaries report worst-case 2/c.

---

### C4 — SIHC: Snapshot-Indexed Hot Chains for MVCC **[pcc:unverified]**

**1. Mechanism / boundary.** For keys whose version chain exceeds length L, attach a tiny memo table snapshot_ts → version pointer, filled lazily by readers who walked the chain; the invariant **snapshot-monotonic memoization** (memo(s) is immutable for the lifetime of snapshot s because every later commit has ts > s) makes entries never invalidated by writes. The memo doubles as a precise “needed versions” oracle for GC. Boundary: HyPer/Hekaton/Cicada chains, Steam’s precise GC (which recomputes needed versions by scanning the active-snapshot list during traversal); I know of no per-key snapshot-keyed memo. Novel: invariant + GC coupling.

**2. Representation / invariants.** Record header: {head, chain_len, memo_ptr}. Memo: sorted array of ≤ M (ts, ptr) pairs + fill count; created when chain_len ≥ L. Invariants: (I1) memo(s) = visible version at s, if present; (I2) entries exist only for snapshots that were active when inserted; dead entries are dropped lazily; (I3) commit timestamps are assigned at commit from the same monotonic clock as snapshot timestamps (standard; required for I1).

**3. Algorithms.**
```
read(key, s): if memo && (hit = bsearch(memo, s)): return hit.ptr
   v = walk from head until v.commit_ts ≤ s (skip uncommitted)        // O(chain)
   if chain_len ≥ L: CAS-insert (s, v) into memo (fail = fine); return v
write(key, txn): append new version at head (standard); chain_len++   // memo untouched
gc(key): needed = {memo(s).ptr : s active} ∪ {newest committed}; reclaim versions not needed by any active s
   (precise pruning: a version v is needed iff some active s has memo(s)=v or v is the newest ≤ s — compute from memo for hot keys)
memo compaction: drop entries with s < min_active_snapshot; if full, evict the entry with the oldest s
```
Recovery: memo is soft state. Iteration: scans at snapshot s reuse memo per key.

**4. Costs.** Hot-key reads O(log M) after first miss vs O(chain). Writes +1 counter increment. Memory ≤ M·16 B per hot key. Concurrency: lock-free CAS insert; reclamation via epochs. Not a proved asymptotic gain — expected-cost claim depends on snapshot reuse (**H**). [pcc:unverified]

**5. Wins / loses.** Wins: HTAP with long-running analytical snapshots repeatedly touching hot keys; epoch-based snapshotting where many readers share a snapshot ts (memo hit rate → ~100%); range scans at an old snapshot over hot keys. Loses: pure OLTP with unique snapshots per short transaction and short chains (memo never built; cost ≈ 0 but gain ≈ 0); extreme snapshot churn with long chains (memo thrash; bound M).

**6. Experiment.** Day 1–2: MVCC micro-engine in Rust (HyPer-style chains) with/without SIHC; workload: 1% hot keys updated 10⁴×, one analytical snapshot scanning hot keys every 100 ms, 16 OLTP threads; metrics: analytical scan latency, OLTP throughput, version bytes retained, GC time. Kill: scan latency reduction < 1.5× when chain length ≥ 64, or OLTP throughput regression > 2%. Cap: 3 days.

**7. Correctness.** Snapshot isolation visibility checked by a history checker (serial reconstruction per snapshot); `loom` on memo CAS; Lean: “if all commit timestamps after s’s start exceed s, the visible version at s is fixed” (small lemma).

---

### C5 — TFHL: Time-Fenced Hybrid Leaves for versioned ordered storage **[pcc:unverified]**

**1. Mechanism / boundary.** Each B+-tree leaf owns a mutable row-major head and a chain of immutable columnar epoch segments, separated by a leaf-local time fence T_f that never exceeds the minimum active snapshot timestamp. **Fence-advance law:** when head size > H or dead-version ratio > ρ, set T_f := min(active snapshot min, now) and move versions with end_ts ≤ T_f to a new columnar segment. Boundary: MVBT splits by version counts (weak-version condition); HANA history tables and HyPer cold-chunk compaction move data globally; LeanStore/Umbra MVCC variants [verify] keep versions in pages but without a snapshot-tied per-leaf fence. The invariant “all snapshot-visible versions are in the head; history is leaf-local, columnar, time-bounded” is the new decomposition.

**2. Representation / invariants.** Leaf = {head: slotted page with per-key in-page version chains; segs: [E₁..E_k] each with [t_lo,t_hi], sorted (key, begin_ts) columns (keys delta-coded, ts FOR-coded); T_f}. Invariants: (I1) version v with end_ts > T_f (including ∞) ⇒ v ∈ head; (I2) end_ts ≤ T_f ⇒ v ∈ exactly one segment whose [t_lo,t_hi] ∋ end_ts; (I3) T_f ≤ min active snapshot; (I4) k ≤ k_max (segments merged via SRMS).

**3. Algorithms.**
```
get(k, s): leaf=descend(k); if s ≥ leaf.T_f: in-head chain walk ; else: seg = bsearch(segs by time, s); bsearch(seg.keys,k) then last version with begin ≤ s < end
put(k,v,txn): head insert/append version; if head.size > H or dead_ratio > ρ: advance_fence(leaf)
advance_fence(leaf): T' = min(min_active_snapshot, now); seg = collect versions with end_ts ≤ T'; encode columnar; compact head; T_f=T'
   (if retention policy = none: drop instead of encode)
scan(a,b,s): for each leaf in range: head scan (s ≥ T_f) merged with ≤ 1 segment (s < T_f)
split: by key as usual; segments split by key (cheap: sorted by key) ; merge: concatenate heads, zip segments by time
```
Recovery: head changes WAL-logged; segments are immutable files/pages with checksums; fence advance = atomic page version swap. Iterators pin leaf versions via epochs; a fence advance during a scan is invisible (old head retained by epoch).

**4. Costs.** Current read O(log N + chain-since-T_f); as-of read O(log N + log k + log |seg|); write O(log N) + append; fence advance O(|head|) amortized over ≥ H/2 inserts; space: head slack + compressed history. Bound (**P** sketch): head holds ≤ live keys + versions created after min active snapshot — the structural analogue of Steam’s “needed” set, achieved by layout rather than GC traversal.

**5. Wins / loses.** Wins: HTAP with long snapshots (versions stay scannable in columnar form; current readers untouched); frequent AS-OF queries; range scans at old snapshots. Loses: pure OLTP without time travel and short snapshots (≈ B+-tree with per-leaf GC; small overhead); workloads with a single long-lived snapshot pinning T_f forever (head grows → fallback: spill head versions to an overflow page, bounded by H).

**6. Experiment.** Days 1–6: Rust B+-tree with TFHL leaves vs same tree with HyPer-style chains + Steam-like GC vs chains + naive GC; workload: TPC-C-like updates + periodic 5 s snapshots scanning 10% of keys + AS-OF point queries at random past times. Metrics: current p99, as-of p99, memory, bytes moved. Kill: as-of latency not ≤ 0.5× chain baseline *and* current-read p99 regression > 10%. Cap: 7 days (lowest priority of the provable-ish ones).

**7. Correctness.** Snapshot isolation history checker; invariant checker I1–I4; crash tests (segment write torn → recovered leaf satisfies I1 with T_f rolled back). Lean: I1–I2 partition lemma (versions partitioned by end_ts relative to T_f) — feasible.

---

### C6 — RPDA: Reference-Pinned Dynamic Adjacency **[pcc:unverified]**

**1. Mechanism / boundary.** Dynamic WebGraph-style reference compression: adj(v) = select(adj(r)@ver, mask) ∪ extras, where the referenced list is a *pinned immutable version* of r’s list; updates to r create a new version only if r is referenced, and referrers migrate lazily. Boundary: WebGraph/Log(Graph) are static or snapshot-based; Aspen uses functional C-trees (structural sharing across *versions of the same vertex*, not cross-vertex similarity). New: cross-vertex reference with **version pinning invariant** and a bounded-retention law.

**2. Representation / invariants.** Vertex record: {mode ∈ {EXPLICIT, REF}, list_ptr (versioned, refcount), ref=(r, ver), mask (bitset over r@ver), extras (sorted varint deltas)}. Invariants: (I1) decode(v) is exactly adj(v); (I2) reference graph is a forest with depth ≤ D; (I3) every pinned version has refcount > 0; (I4) **retention law**: a vertex has ≤ 1 old pinned version; creating a second forces referrers of the oldest to migrate or go explicit; (I5) a reference is used only if saving ≥ τ bits.

**3. Algorithms.**
```
neighbors(v): if EXPLICIT: decode list ; else: iterate r@ver with mask (select) merged with extras
add_edge(v,u): if REF: if u ∈ r@ver: set mask bit else insert into extras (sorted) ; else explicit insert (PMA block for high degree)
   if |extras| > ξ·|mask|: re_reference(v)
del_edge(v,u): clear mask bit or remove from extras
update r (any add/del on r): if refcount(r.cur) > 0 (someone pins it): new version = CoW copy; r.cur = new; else in-place
re_reference(v): candidates = top-k by MinHash sketch similarity among neighbors ∪ hash bucket; choose r maximizing saving; set pin; refcount++
background: migrate referrers from old versions to r.cur when saving holds; free versions with refcount 0 (epoch reclamation)
```
Recovery: log edge ops; references/pins are a deterministic function of the edge set plus a reference-choice log (or recomputed lazily; EXPLICIT fallback is always valid). Iterators pin a version via epoch.

**4. Costs.** Decode O(deg(v)) with select over mask (word-at-a-time); add/del O(1) bit flip or O(|extras|); CoW on referenced vertex O(deg(r)); space ≤ explicit + sketches, target 3–6 bits/edge on web/social graphs vs 8–16 B/edge in dynamic systems (prediction, **[pcc:unverified]**); retention ≤ 2× for referenced vertices (**P** from I4).

**5. Wins / loses.** Wins: memory-bound storage of large similar-neighborhood graphs (web, social) with low update rates (≤ 1% edges/day) and scan-style queries (BFS, PageRank, neighbor expansion). Loses: Erdős–Rényi-like graphs (no overlap → EXPLICIT everywhere, overhead ≈ mode bits), high churn (CoW storms; cap by I4), membership tests edge(u,v) (needs a search over compressed lists — bad in all compressed formats).

**6. Experiment.** Day 1: simulator estimating bits/edge and CoW bytes vs update rate on LiveJournal/Twitter-like generators (RMAT + copying model to induce overlap) and ER control. Days 2–5: Rust prototype vs CSR+log, Aspen (FFI), Teseo (FFI) [verify builds]. Metrics: bytes/edge, BFS time, edge-insert p99, CoW bytes. Kill: < 2× space reduction vs Aspen at ≤ 1.5× BFS time, or CoW bytes > 10× inserted bytes at 0.1% churn/hour. Cap: 6 days.

**7. Correctness.** Differential vs `HashMap<V, BTreeSet<V>>`; invariant checks I1–I4; epoch-reclamation stress under `loom` (small). Lean: decode correctness for mask/select composition (list lemma, feasible).

---

### C7 — EEDC: Early-Exit Dictionary Coding for bit-sliced scans **[pcc:unverified]**

**1. Mechanism / boundary.** Dictionary codes are assigned by a *query-aware prefix tree* chosen to minimize the expected number of bit-slices a 64-tuple word survives under equality/IN predicates, i.e., minimize Σ_x q(x)·Σ_d S(prefix_d(x)) where S(p) = P(word contains a tuple whose code shares prefix p) = 1 − (1−m(p))^{64}, m(p) data mass of prefix p. Boundary: BitWeaving/ByteSlice do early pruning with order-preserving codes; order-preserving dictionaries (Binnig et al. 2009) target range predicates. New: the **code-assignment objective and law**, with per-block code trees and SRMS-triggered re-encoding; ranges are served via a separate sorted dictionary mapping to code *sets*.

**2. Representation / invariants.** Column block: bit-sliced vertical layout, code tree id, sorted dictionary (value → code) and inverse. Invariant: (I1) code tree is a full binary prefix tree over distinct values; (I2) **greedy split law**: at each node, partition values into (A,B) minimizing q(A)·S(A)+q(B)·S(B) with q = query mass; (I3) blocks may differ in trees; a block is re-encoded when SRMS penalty (measured extra slices) ≥ re-encode cost.

**3. Algorithms.**
```
assign(values, f_data, q_query): recursive: sort values by q/f ; try prefix cuts; choose cut minimizing objective; recurse
eq_scan(block, x): code=c(x); for word w: alive=~0; for i in 1..bits: alive &= ~(slice_i[w] ^ sign(c_i)); if alive==0: break  // early exit
in_scan(block, X): precompute per-depth masks of X's prefixes; same loop with set membership via mask OR
range_scan(block,[lo,hi]): X = dict_sorted[lo..hi] → in_scan (or fallback to a sibling order-preserving block)
re_encode(block): SRMS-triggered; new tree from updated q (EWMA of predicate constants)
```
Recovery: blocks immutable; tree stored in block header. Iteration: n/a.

**4. Costs.** Expected slices per word = Σ_d S(prefix_d(x)) (model, **[pcc:unverified]**); for rare query constants on skewed data, EEDC can cut S at depth 1–2 by isolating queried values from the bulk; upper bound unchanged (all slices). Space unchanged. Range predicates pay O(|X|) mask setup — the declared loss.

**5. Wins / loses.** Wins: categorical columns with skewed data and selective equality/IN predicates on non-bulk values (status/type/country columns). Loses: range-heavy columns, uniform query constants, predicates on bulk values (output large; pruning irrelevant), tiny dictionaries (≤ 4 bits; little to gain). Prediction: 1.3–2× fewer slice words read on skewed categorical scans; ≤ 1.05× on uniform (**[pcc:unverified]**).

**6. Experiment.** Day 0.5: simulator over (f_data, q_query) pairs computing expected slices for MSB-first vs EEDC vs Huffman-by-data. Days 1–2: Rust BitWeaving/V-style kernel (scalar, then AVX2 as a *separate* arm) with both code trees; TPC-H-like categorical columns, Zipf constants. Metrics: slice words read, ns/tuple, selectivity. Kill: measured slice reduction < 70% of model, or < 1.2× speedup on the target family. Cap: 2.5 days. [pcc:unverified]

**7. Correctness.** Differential vs naive scan for all predicates; prefix-tree validity check; Lean: “early-exit loop returns the same matches as full evaluation” (feasible bitvector lemma).

---

### C8 — BOFI: Bounded-Overlap Fragment Index (single-level B-tree↔LSM dial) **[pcc:unverified]**

**1. Mechanism / boundary.** Immutable sorted fragments of ≤ F keys with a global stab index; **invariant: every key point is covered by ≤ k fragments**; when sealing a fragment breaks the invariant, merge exactly the fragments stabbed at a deepest point into disjoint key-partitioned fragments (local merge, no level cascade); k adapts to the read/write ratio with hysteresis. Boundary: PebblesDB guards bound overlap *within a level* but still cascade levels; Dostoevsky/lazy leveling bound run counts per level; Bε-trees buffer in nodes. New: the point-depth invariant as the *only* geometry law, with local merges and a continuous dial (k=1 ≈ batched B-tree; k large ≈ tiering). [pcc:unverified]

**2. Representation / invariants.** Fragment = {min, max, sorted keys/values (or block list on disk), filter, fences}. Stab index: augmented B-tree over fragment min keys with subtree max; or interval tree. Writers: per-stripe open fragment (skip list). Invariants: (I1) depth(x) ≤ k ∀x; (I2) fragments are immutable; (I3) open fragments excluded from depth until sealed (bounded count).

**3. Algorithms.**
```
get(k): frags = stab(k) (≤ k); for f in frags newest-first: if filter(f,k): bsearch(f); return first hit (newest wins)
put(k,v): open.insert; if |open| ≥ F: seal(open)
seal(f): insert interval into stab index; if max_depth_in([f.min,f.max]) > k: x = argmax-depth point; S = stab(x); merge(S)
merge(S): k-way merge (newest wins per key, tombstones dropped if no older fragment overlaps); emit disjoint fragments of ≤ F keys; replace S atomically
range(a,b): cursor over stab index; maintain heap of ≤ k open fragment cursors; fragments enter/exit as the scan advances
adapt k: every W ops, k ← clamp(k + sign(write_frac − target), 1, k_max) with hysteresis band
```
Recovery: fragments are durable files with manifests; stab index rebuilt from the manifest. Iterators pin a manifest version (epoch); merges are invisible.

**4. Costs.** Read: O(log #frags) + ≤ k probes (filters reduce actual I/O). Write amp: heuristic analysis suggests each merge rewrites ≤ (k+1)F keys and a key is rewritten once per “layer collapse”; I conjecture O((1+1/k)·log_k(N/F)) rewrites per key but this is **unproved** — the simulator exists to test it. Space: ≤ (1 + tombstone slack).

**5. Wins / loses.** Wins: write-heavy with localized hotspots (merges stay local; cold regions never rewritten), mixed workloads needing a smooth read/write tradeoff without level cascades. Loses: uniform writes (behaves like tiering; no better than Dostoevsky), point-read-dominated (k=1 ≈ B-tree with batching but worse constant than a tuned B+-tree), scans with many sealed overlapping fragments (k-way merge overhead).

**6. Experiment.** Days 1–2: simulator (fragments as key intervals) measuring write amp and depth histograms vs size-tiered, leveled, and lazy-leveled models at equal read amp. Days 3–6: Rust in-memory prototype vs own LSM (tiered/leveled) and B+-tree. Kill: no region of the (read amp, write amp) plane where BOFI is below both tiered and leveled curves in the simulator. Cap: 6 days.

**7. Correctness.** Differential vs `BTreeMap`; invariant I1 checked by sweeping endpoints; Lean: “local merge at a deepest point restores depth ≤ k” (interval-depth lemma, feasible but fiddly).

---

### C9 — H2B: Heavy–Heavy Bitmap Adjacency with hysteresis **[pcc:unverified]**

**1. Mechanism / boundary.** Dynamic representation that materializes the classical √m dense/sparse decomposition: vertices with degree ≥ τ (heavy) receive a compact heavy-id and a bitmap over the *heavy id space only*, so heavy–heavy intersections are word-parallel; the heavy set is maintained with a hysteresis band and lazy generation counters. Boundary: Chiba–Nishizeki/Alon–Yuster–Zwick use this statically inside algorithms; EmptyHeaded/Roaring choose bitset vs array *per set over the full id space*. New: a **persistent, dynamically maintained heavy-id bitmap plane with a space invariant ≤ 4m bits** and a degree-hysteresis law.

**2. Representation / invariants.** Vertex: {adj (sorted list / PMA block), heavy_id or NONE, hh_bits (h bits, h = current heavy count capacity)}. Invariants: (I1) heavy ⇔ deg ≥ τ at last reclassification, τ = √m_ref, m_ref updated when m changes by 2×; (I2) hysteresis: promote at deg ≥ τ(1+δ), demote at deg ≤ τ(1−δ); (I3) for heavy u,v: bit(u,v) set ⇔ edge(u,v); (I4) h ≤ 2√(2m) ⇒ total bitmap bits ≤ h² ≤ 8m (**P**: at most 2m/τ vertices have degree ≥ τ).

**3. Algorithms.**
```
add_edge(u,v): list inserts both sides; if heavy(u)&&heavy(v): set bits both; check promotions
promote(v): heavy_id = freelist.pop (or grow h: reallocate bitmaps lazily per generation); for each heavy neighbor w: set bit(w,v), bit(v,w)
demote(v): clear column/row bits over heavy neighbors; free id
intersect(u,v): if both heavy: AND of hh_bits (O(h/64)) ∪ light-neighbor part via galloping on lists
                if one heavy (u): for w in adj(v): heavy(w)? bit(u,w) : bsearch(adj(u),w)
                else: merge/galloping
triangles / pattern joins: standard worst-case-optimal join using intersect()
```
Recovery: bitmaps recomputable from lists; log only edges. Iterators: lists versioned; heavy generation bumps invalidate cached intersections.

**4. Costs.** Heavy–heavy intersection O(√m/64 + light part); promotion/demotion O(#heavy nbrs) amortized by hysteresis; extra space ≤ 8m bits ≈ 1 B/edge (**P**). Triangle enumeration total O(m^{1.5}) preserved (**P**, classical) — the dynamic structure keeps the algorithm’s preconditions.

**5. Wins / loses.** Wins: pattern-matching / triangle / friend-of-friend workloads on power-law graphs under updates. Loses: BFS/expansion-only workloads (bitmaps unused; ≈ 1 B/edge wasted), graphs with degrees oscillating around τ (hysteresis bounds but does not eliminate churn), very large h (h/64 word ANDs exceed small list merges — fallback to galloping when deg ≪ h/64).

**6. Experiment.** Days 1–3: Rust CSR+blocks baseline with/without H2B; triangle counting and (a)-(b)-(c)-(a) pattern queries on RMAT 2²⁴ edges with 1% edge churn; compare to EmptyHeaded-style per-set bitset choice. Metrics: intersection time, promotion overhead, bytes. Kill: < 1.5× speedup on heavy–heavy-dominated pattern queries or > 5% update-throughput regression. Cap: 4 days. [pcc:unverified]

**7. Correctness.** Differential vs reference adjacency; bit/list consistency checker I3; Lean: I4 counting bound (sum-of-degrees argument, feasible).

---

### C10 — DVL: Dyadic Version Ladders for long MVCC chains **[pcc:unverified]**

**1. Mechanism / boundary.** Each version record carries, in addition to `prev`, a `jump` pointer plus a copied `jump_ts`, computed in O(1) at append using Myers’ applicative random-access stack rule, giving O(log L) as-of lookups on chains of length L for arbitrary timestamps (complementing C4, which handles only registered snapshots). Boundary: the pointer scheme is Myers (1983) / level-ancestor jump pointers — not new; new elements are (a) `jump_ts` copying so a lookup never dereferences a GC’d target, (b) GC-safety under tail truncation with epochs, (c) inlining in version headers so a lookup costs ~log L cache misses, (d) construction only for chains ≥ L₀.

**2. Representation / invariants.** Version: {commit_ts, prev, jump, jump_ts, depth}. Invariant (Myers): if depth(prev) − depth(jump(prev)) == depth(jump(prev)) − depth(jump(jump(prev))) then jump(new) = jump(jump(prev)) else jump(new) = prev; this yields jumps of lengths 1,3,7,… and O(log L) traversal (**P**, Myers). (I2) jump_ts == jump.commit_ts at creation (immutable). (I3) GC removes only a suffix (oldest) of the chain, behind the minimum needed version.

**3. Algorithms.**
```
append(key, v): v.prev=head; v.depth=head.depth+1; v.jump = rule(head); v.jump_ts = v.jump.commit_ts (or -∞ if none); CAS head
asof(key, T): v=head; while v.commit_ts > T: if v.jump_ts > T: v=v.jump else v=v.prev ; return v   // O(log L)
gc(key, T_min): cut suffix older than the version needed at T_min; ladder pointers into the cut suffix are never followed because jump_ts < T_min ≤ T implies the target is newer... (no: jump_ts > T is the follow condition; a cut target has commit_ts < T_min ≤ T, so it is never followed)
```
Recovery: ladder recomputed on load (or logged). Iteration: chain walks pin via epoch.

**4. Costs.** Append O(1) worst case (**P**); as-of O(log L) pointer chases (**P**); +16 B per version (jump, jump_ts) +4 B depth. Writes slightly larger; benefit only when L ≫ 8.

**5. Wins / loses.** Wins: time-travel queries at arbitrary past timestamps on hot keys with long chains (audit, debugging, temporal analytics). Loses: short chains (overhead only), snapshot-only reads (C4 better), workloads that GC aggressively (chains never long).

**6. Experiment.** Day 1: implement in the C4 micro-engine; chains of length 10²–10⁶; measure as-of latency vs linear walk and vs a per-key side array of (ts, ptr) (the obvious strong baseline: O(log L) with better locality but O(L) rebuild on append or amortized doubling). Kill: not ≥ 3× faster than linear at L=10³ or slower than the side-array baseline at equal memory. Cap: 1.5 days. [pcc:unverified]

**7. Correctness.** Property test: asof equals linear walk result; Lean: Myers’ O(log) bound (known proof; medium effort) and GC-safety lemma (small).

---

## 4. Comparison matrix

| ID | Name | Class | New invariant / law | Proved bound? | Simulator-falsifiable? | Declared win regime | Declared loss regime | Impl. days |
|---|---|---|---|---|---|---|---|---|
| C1 | SVL-Map | ordered KV | gaps ∝ √(v̂·n); bounded shift B | optimality in model; worst-case O(B+log N+1/s_min) | yes (day 1) | skewed/sorted writes, memory-bounded slack | uniform writes, fast-moving hotspots | 5 |
| C2 | SRMS | scheduling (columnar/LSM/filters) | merge when measured penalty ≥ cost | 2-competitive per unit | yes | non-stationary, heterogeneous units | stationary, cascading merges | 3 |
| C3 | RSRF | range filter | rank-space bins + extremal offsets + certified-rank shortcut | no false negatives; FPR model | yes | sparse key spaces, wide empty ranges | dense keys, clustered bins | 3 |
| C4 | SIHC | MVCC | snapshot-monotonic memo | correctness lemma only | partially | long/shared snapshots on hot keys | short unique snapshots | 3 |
| C5 | TFHL | versioned ordered | leaf-local time fence ≤ min snapshot | head-size bound (sketch) | partially | HTAP + AS-OF | pure OLTP, pinned snapshot | 7 |
| C6 | RPDA | graph | version-pinned cross-vertex references, ≤1 old version | retention ≤ 2× | yes | similar-neighborhood graphs, low churn | ER graphs, high churn | 6 |
| C7 | EEDC | columnar | query-aware prefix-code objective | none (model) | yes (½ day) | skewed categorical equality/IN | ranges, uniform constants | 2.5 |
| C8 | BOFI | mixed R/W | point-depth ≤ k, local merges | invariant restoration (sketch); WA unproved | yes | localized write hotspots | uniform writes, point-read-only | 6 |
| C9 | H2B | graph | heavy-id bitmap plane ≤ 8m bits, hysteresis | space bound; O(m^{1.5}) preserved | partially | pattern/intersection queries | expansion-only | 4 |
| C10 | DVL | MVCC | ts-copied jump ladders | O(1) append, O(log L) as-of | n/a (bounds) | arbitrary-time travel on long chains | short chains | 1.5 |

Provable-worst-case requirement satisfied by C2, C10 (fully), C1, C9 (space/model) — four candidates. Simulator-first requirement satisfied by C1, C2, C3, C7 (plus C6, C8).

---

## 5. Common minimal Rust benchmark and model-checking plan **[pcc:unverified]**

**Workspace layout** (`dbx-lab/`): `sim/` (pure analytical simulators: C1 shift model, C2 trace DP+policies, C3 FPR/bits model, C7 slice-survival model, C8 interval-depth/WA model, C6 compression/CoW model), `structs/` (candidates + matched baselines, `#![forbid(unsafe_code)]` except epoch module), `harness/` (workload generators, seeds, metrics), `check/` (differential + property tests, `loom` for lock-free paths, optional `kani` on bit tricks), `lean/` (lemmas listed per candidate).

**Controls for confounds.** Single global allocator (bump arena with byte accounting) shared by all arms; SIMD only as an explicitly separate arm (feature flag); single NUMA node pinned (`numactl`-equivalent via affinity), background threads disabled unless the candidate *is* a scheduler (C2), in which case the maintenance thread is rate-capped identically across arms. Timings via `std::time::Instant` plus `perf_event` counters (cache misses, dTLB misses) on Linux; HDR histograms (p50/p99/p999/max); memory = arena bytes + RSS; I/O bytes = instrumented block device shim (for C5/C8 disk modes).

**Baseline roster (matched, same harness):** tuned B+-tree (256 B nodes, fence keys), uniform-gap PMA/ALEX-like gapped array (control for C1), own tiered/leveled LSM (C8), HyPer-style chain MVCC with Steam-like GC (C4/C5/C10), CSR+log and EmptyHeaded-style per-set layouts (C6/C9), BitWeaving/V scalar kernel with order-preserving codes (C7), size/age-threshold merge policies (C2). External references via FFI only for sanity: ALEX, PGM, Grafite, SuRF, Aspen, Teseo [verify build status].

**Workload/seed manifest.** Seeds {17, 1009, 65537}; N ∈ {10⁶, 10⁷}; key families: uniform u64, sorted/reverse-sorted, Zipf θ∈{0.5,0.9,0.99,1.2} with moving hotspot (period 10⁵ ops), anti-model keys (exponentially spaced), duplicates (10% keys × 100 copies, secondary-index mode), variable-length strings (URL-like, 8–1000 B, long shared prefixes), delete-heavy (50%), memory pressure (working set 2× LLC; 1.5× DRAM via `mmap` + `madvise`), range lengths log-uniform [1, 10⁶]; filters: empty-range rate {100%, 50%}, adversary modes {oblivious, known-seed}; MVCC: 1% hot keys × 10⁴ updates, snapshot durations {1 ms, 5 s}; graphs: RMAT 2²⁴ edges, copying-model (high overlap), ER control, churn 0.1–1%/hour with deletes.

**Correctness semantics.** Single-threaded: map/set/graph semantics via differential testing against `std` collections (random traces ≥ 10⁷ ops, shrinkable with `proptest`). Concurrent arms: linearizability for KV ops (trace recording + WGL-style checker on ≤ 8 threads × 10⁴ ops); snapshot isolation for C4/C5/C10 (per-snapshot serial reconstruction); filters: zero false negatives on all traces. Crash/recovery: block shim with reordering + torn writes; property “recovered state equals the state after some prefix of committed ops”. Lean obligations as listed per candidate; the Lean work is optional for the simulator-only phase.

**Support gates (per candidate):** simulator predicts ≥ 1.3× on the declared workload *and* no predicted regression > 10% on the declared loss workload before implementation starts.

---

## 6. Ranking by expected information gained per implementation day **[pcc:unverified]**

| Rank | ID | Why high information density | First-day artifact |
|---|---|---|---|
| 1 | C2 SRMS | closed-form bound; tiny simulator decides competitiveness vs thresholds; applies to three subsystems | trace simulator + DP OPT |
| 2 | C1 SVL-Map | closed-form law; a single-variable control experiment (allocation law only) | simulator + control-arm diff |
| 3 | C7 EEDC | half-day model; kernel is 200 lines; clear kill | slice-survival model |
| 4 | C3 RSRF | one-day FPR model decides viability vs Grafite; prior-art check needed first | FPR/bits model |
| 5 | C10 DVL | 1.5 days; definitive bounds; informs whether C4/C5 need it | asof micro-bench |
| 6 | C4 SIHC | reuses C10 engine; targeted HTAP scenario | memo hit-rate study |
| 7 | C9 H2B | bounded space; well-understood theory, moderate code | intersection micro-bench |
| 8 | C8 BOFI | high upside, unproved WA; simulator first | interval-depth WA model |
| 9 | C6 RPDA | high engineering cost; compression model first | bits/edge vs churn model |
| 10 | C5 TFHL | most code; measure only after C4/C10 results | head-size model |

---

## 7. Next-action table

| Action | Owner lane | Days | Gate to proceed | Kill criterion |
|---|---|---|---|---|
| Prior-art sweep for C3 (Oasis/Oasis+, Memento), C2 (competitive compaction), C4 (snapshot memo), C8 (single-level LSM) | lit | 1 | none | if direct prior art found, demote to variant and record boundary |
| Build `sim/` for C1, C2, C3, C7, C8 | sim | 3 | — | model gain < 1.3× on declared regime |
| Implement harness + matched baselines (B+-tree, gapped array, LSM, chain MVCC) | infra | 4 | — | — |
| C2 integration into columnar delta prototype | impl | 2 | sim ratio vs best fixed threshold ≥ 1.3× on ≥ 1 family | fails §C2.6 |
| C1 control experiment | impl | 4 | sim ratio ≥ 1.3× on Zipf 0.99 | fails §C1.6 |
| C7 kernel | impl | 2 | model slice reduction ≥ 1.3× | fails §C7.6 |
| C3 static filter vs Grafite/SuRF | impl | 3 | model FPR ≤ 0.5× Grafite on sparse family | fails §C3.6 |
| C10 + C4 in MVCC micro-engine | impl | 4 | — | fails §C10.6 / §C4.6 |
| C9, C8, C6, C5 | impl | 4/6/6/7 | respective sims pass | respective kills |

Total resource cap for the batch: ≈ 45 person-days; hard stop per candidate at listed cap.

---

## 8. Negative predictions and anti-goals

**Negative predictions (falsifiable, [pcc:unverified]):**
1. C1 gives ≤ 5% improvement on uniform writes and *regresses* ≤ 3% due to velocity bookkeeping.
2. C2 ties (±5%) with a hindsight-tuned size threshold on stationary traces; its value is only on phased/heterogeneous traces.
3. C3 is worse than Grafite at equal bits/key on dense integer keys and on any workload whose query ranges are short in key units.
4. C4 produces no measurable gain when median chain length < 16 or when snapshots are unique per transaction.
5. C7 yields < 5% on uniform query constants and loses on range predicates.
6. C8 never beats both tiered and leveled LSMs under uniform writes; any win is confined to localized-hotspot writes.
7. C6 provides no space gain on ER-like graphs and should not be deployed above ~1% edge churn per hour.
8. C9 wastes ≈ 1 B/edge on expansion-only workloads with zero query benefit.
9. C10 is dominated by a per-key side array for chains < 64.
10. C5 regresses current-read p99 if a single snapshot pins T_f for hours without the overflow fallback.

**Anti-goals.** No per-dataset parameter tuning (one configuration per candidate across all families; sweeps reported in full); no claim from < 3 seeds; no mixing allocator/SIMD/NUMA/background-thread effects with algorithmic effects (separate arms); no comparing at unequal memory budgets; no learned model trained on the query set used for evaluation (C3, C7); no YCSB-only validation; no asserting bounds for heuristic components (C8 write amp, C4 expected hit rate) without the simulator or a proof; no public novelty claim before the §0 post-cutoff queries are executed.

---

## 9. References (primary; **[verify]** marks uncertain details)

1. O’Neil, Cheng, Gawlick, O’Neil. The log-structured merge-tree (LSM-tree). *Acta Informatica* 33, 1996.
2. Brodal, Fagerberg. Lower bounds for external memory dictionaries. *SODA* 2003.
3. Bender, Demaine, Farach-Colton. Cache-oblivious B-trees. *SIAM J. Comput.* 35(2), 2005. doi:10.1137/S0097539701389956 [verify DOI].
4. Bender, Farach-Colton, Mosteiro. Insertion sort is O(n log n). *Theory Comput. Syst.* 39, 2006 [verify].
5. Dayan, Athanassoulis, Idreos. Monkey: Optimal navigable key-value store. *SIGMOD* 2017. doi:10.1145/3035918.3064054.
6. Dayan, Idreos. Dostoevsky. *SIGMOD* 2018. doi:10.1145/3183713.3196927 [verify DOI].
7. Raju, Kadekodi, Chidambaram, Abraham. PebblesDB. *SOSP* 2017. doi:10.1145/3132747.3132765 [verify DOI].
8. Bender et al. An introduction to Bε-trees and write-optimization. *;login:* 40(5), 2015.
9. Ferragina, Vinciguerra. The PGM-index. *PVLDB* 13(8), 2020. doi:10.14778/3389133.3389135 [verify DOI].
10. Ferragina, Lillo, Vinciguerra. Why are learned indexes so effective? *ICML* 2020.
11. Ding et al. ALEX: An updatable adaptive learned index. *SIGMOD* 2020. doi:10.1145/3318464.3389711 [verify DOI].
12. Wu et al. Updatable learned index with precise positions (LIPP). *PVLDB* 14(8), 2021 [verify].
13. Kraska, Beutel, Chi, Dean, Polyzotis. The case for learned index structures. *SIGMOD* 2018.
14. Xu, Li, Wheatman, Marneni, Pandey. BP-Tree. *PVLDB* 16(11), 2023 [verify authors/DOI].
15. Carter, Floyd, Gill, Markowsky, Wegman. Exact and approximate membership testers. *STOC* 1978.
16. Fan, Andersen, Kaminsky, Mitzenmacher. Cuckoo filter. *CoNEXT* 2014. doi:10.1145/2674005.2674994.
17. Graf, Lemire. Xor filters. *ACM JEA* 25, 2020. arXiv:1912.08258. — Binary fuse filters. *ACM JEA* 27, 2022. arXiv:2201.01174.
18. Dillinger, Walzer. Ribbon filter. arXiv:2103.02515, 2021.
19. Pandey, Bender, Johnson, Patro. A general-purpose counting filter (CQF). *SIGMOD* 2017.
20. Dayan, Bercea, Reviriego, Pagh. InfiniFilter. *SIGMOD/PACMMOD* 2023 [verify].
21. Zhang et al. SuRF. *SIGMOD* 2018. doi:10.1145/3183713.3196931 [verify DOI].
22. Luo et al. Rosetta. *SIGMOD* 2020 [verify DOI].
23. Knorr et al. Proteus. *SIGMOD* 2022 [verify].
24. Costa, Vinciguerra, Ferragina. Grafite: Taming adversarial queries with optimal range filters. *PACMMOD/SIGMOD* 2024 [verify DOI]. — Memento filter (2024/2025) [verify].
25. Oasis: An optimal disjoint segmented learned range filter. *PVLDB* 2024 [verify authors/venue].
26. Goswami, Grønlund, Larsen, Pagh. Approximate range emptiness in constant time and optimal space. *SODA* 2015.
27. Mitzenmacher, Pontarelli, Reviriego. Adaptive cuckoo filters. *ALENEX* 2018. — Lee et al. Telescoping filter. *ESA* 2021 [verify]. — Deeds, Hentschel, Idreos. Stacked filters. *PVLDB* 14(4), 2020 [verify].
28. Becker, Gschwind, Ohler, Seeger, Widmayer. An asymptotically optimal multiversion B-tree. *VLDB J.* 5(4), 1996.
29. Driscoll, Sarnak, Sleator, Tarjan. Making data structures persistent. *JCSS* 38, 1989.
30. Myers. An applicative random-access stack. *Inf. Process. Lett.* 17(5), 1983 [verify].
31. Neumann, Mühlbauer, Kemper. Fast serializable MVCC for main-memory database systems. *SIGMOD* 2015. doi:10.1145/2723372.2749436 [verify DOI].
32. Böttcher, Leis, Neumann, Kemper. Scalable garbage collection for in-memory MVCC systems (Steam). *PVLDB* 13(2), 2019 [verify].
33. Wu, Arulraj, Lin, Xian, Pavlo. An empirical evaluation of in-memory MVCC. *PVLDB* 10(7), 2017.
34. Kaufmann et al. Timeline index. *SIGMOD* 2013 [verify].
35. Funke, Kemper, Neumann. Compacting transactional data in hybrid OLTP&OLAP databases. *PVLDB* 5(11), 2012.
36. Alhomssi, Leis. Contention and space management in B-trees. *CIDR* 2021.
37. Wheatman, Xu. Packed compressed sparse row. *HPEC* 2018 [verify].
38. Dhulipala, Blelloch, Shun. Low-latency graph streaming using compressed purely-functional trees (Aspen). *PLDI* 2019.
39. Zhu et al. LiveGraph. *PVLDB* 13(7), 2020 [verify]. — De Leo, Boncz. Teseo. *PVLDB* 14(6), 2021 [verify]. — Fuchs, Boncz, Ghit. Sortledton. *PVLDB* 15(6), 2022 [verify].
40. Boldi, Vigna. The WebGraph framework I. *WWW* 2004. — Besta et al. Log(Graph). *PACT* 2018 [verify].
41. Chiba, Nishizeki. Arboricity and subgraph listing algorithms. *SIAM J. Comput.* 1985. — Alon, Yuster, Zwick. Finding and counting given length cycles. *Algorithmica* 1997.
42. Aberger et al. EmptyHeaded. *SIGMOD* 2016 [verify]. — Chambi, Lemire, Kaser, Godin. Better bitmap performance with Roaring. *SPE* 46(5), 2016.
43. Li, Patel. BitWeaving. *SIGMOD* 2013. — Feng et al. ByteSlice. *SIGMOD* 2015 [verify].
44. Lang et al. Data Blocks. *SIGMOD* 2016 [verify DOI]. — Kuschewski et al. BtrBlocks. *SIGMOD* 2023 [verify]. — Boncz, Neumann, Leis. FSST. *PVLDB* 13(11), 2020 [verify].
45. Héman, Zukowski, Nes, Sidirourgos, Boncz. Positional update handling in column stores (PDT). *SIGMOD* 2010 [verify].
46. Binnig, Hildenbrand, Färber. Dictionary-based order-preserving string compression. *SIGMOD* 2009.
47. Karlin, Manasse, Rudolph, Sleator. Competitive snoopy caching. *Algorithmica* 3, 1988. — Karlin, Manasse, McGeoch, Owicki. Competitive randomized algorithms for nonuniform problems. *Algorithmica* 11, 1994.
48. Leis, Kemper, Neumann. ART. *ICDE* 2013. — Binna et al. HOT. *SIGMOD* 2018 [verify]. — Mao, Kohler, Morris. Masstree. *EuroSys* 2012. — Levandoski, Lomet, Sengupta. Bw-tree. *ICDE* 2013.
49. Zhang, Andersen, Pavlo, Kaminsky, Ma, Shen. Hybrid indexes. *SIGMOD* 2016 [verify].
50. Pibiri, Venturini. Dynamic Elias–Fano representation. *CPM* 2017 [verify].
51. Aggarwal, Vitter. The input/output complexity of sorting and related problems. *CACM* 31(9), 1988.

*All candidate designs, cost models, and predictions in §3–§8 are the author’s unexecuted proposals: [pcc:unverified].*
