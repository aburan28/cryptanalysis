# Research Note — Novel Red-Black-Derived and General In-Memory Ordered Structures

**Lane:** in-memory ordered maps/sets derived from red-black (RB) / rank-balanced trees and their cache-conscious competitors.
**Assessment date:** 2026-12-17. **Knowledge cutoff:** my training knowledge extends to roughly mid-2025 (exact boundary uncertain). Nothing dated after that is used; see §0.4 for post-cutoff items that must be verified before any claim below is treated as current. I did not browse, run tools, or execute benchmarks. Every new proposal and every prediction is tagged **[pcc:unverified]**.

---

## 0. State of the art, lower bounds, and baseline map

### 0.1 Baseline structures (what must be beaten)

| Structure | Height / depth guarantee | Structural work per update | Balance metadata | Cache behaviour (random keys, cold) | Notes / primary reference |
|---|---|---|---|---|---|
| Red-black tree (incl. `std::map`, Linux `rbtree`) | ≤ 2·log₂(n+1) | insert ≤ 2 rotations, delete ≤ 3; O(1) amortized recolourings | 1 bit (often stolen from a pointer) | ≈ 1.0–1.1·log₂ n dependent cache-line loads | Guibas & Sedgewick, "A Dichromatic Framework for Balanced Trees", FOCS 1978, doi:10.1109/SFCS.1978.3; libstdc++ `bits/stl_tree.h` (`_Rb_tree`); Linux `Documentation/core-api/rbtree.rst`, https://www.kernel.org/doc/html/latest/core-api/rbtree.html |
| AVL | ≤ 1.4405·log₂(n+2) − 0.33 | insert ≤ 1 (double counts 1), delete Θ(log n) worst | 2 bits | shallowest binary tree | Adelson-Velsky & Landis 1962 (Doklady Akad. Nauk SSSR 146) |
| WAVL (rank-balanced) | AVL bound if no deletions; ≤ 2·log₂ n with deletions | ≤ 2 rotations per insert or delete; O(1) amortized rebalancing steps | 2 bits (rank differences, storable in parent) | as AVL/RB | Haeupler, Sen, Tarjan, "Rank-Balanced Trees", ACM TALG 11(4) 2015, doi:10.1145/2689412 |
| RAVL (deletion w/o rebalancing) | rank ≤ log_φ m (m = total inserts); periodic rebuild when n < m/2 | insert as AVL, delete O(1) structural | 2 bits | as above | Sen & Tarjan, "Deletion Without Rebalancing in Balanced Binary Trees", SODA 2010; journal version Sen, Tarjan, Kim, ACM TALG 12(4) 2016 (bibliographic details *uncertain*) |
| Weight-balanced BB[α] | ≤ log_{1/(1−α)} n + O(1) | O(1) amortized rotations for admissible α | subtree size (4–8 B) — gives rank/select for free | as RB | Nievergelt & Reingold, SIAM J. Comput. 1973; Blum & Mehlhorn 1980 |
| Scapegoat / general balanced trees | ≤ log_{1/α} n + 1 | no rotations; O(log n) amortized rebuild | **0 bits** per node (global counters) | as RB | Galperin & Rivest, SODA 1993; Andersson, "General balanced trees", J. Algorithms 30 1999 |
| Treap / zip tree | O(log n) expected, w.h.p. | O(1) expected rotations / zips | priority (≈ log n bits) | as RB | Seidel & Aragon, Algorithmica 1996; Tarjan, Levy, Timmel, "Zip Trees", ACM TALG 2021 |
| Splay | O(n) worst, O(log n) amortized; working-set/static-optimality | restructures on *reads* | 0 bits | poor under concurrency | Sleator & Tarjan, JACM 1985 |
| Tango | O(log log n)-competitive to optimal offline BST | — | — | theoretical | Demaine, Harmon, Iacono, Pătraşcu, SICOMP 2007 |
| Cache-line B+-tree (abseil `btree_map`, Rust `BTreeMap`, CSB+) | ⌈log_{B/2} n⌉ levels | memmove within node + rare splits | per-node count | ≈ log_B n line loads — the strongest in-memory read baseline | Rao & Ross, SIGMOD 2000; https://abseil.io/about/design/btree ; https://doc.rust-lang.org/std/collections/struct.BTreeMap.html |
| T-tree (AVL of sorted arrays) | AVL height over array nodes | array insert + AVL rotations | 2 bits + counts | historically beaten by CSB+ | Lehman & Carey, VLDB 1986 |
| FAST / Eytzinger arrays | static | rebuild | — | best static read layout | Kim et al., SIGMOD 2010; Khuong & Morin, "Array Layouts for Comparison-Based Searching", ACM JEA 22, 2017 |
| ART / HOT / Masstree | key-length-bounded depth | path compression | per-node types | 1 line per level, few levels | Leis, Kemper, Neumann ICDE 2013; Binna et al. SIGMOD 2018; Mao, Kohler, Morris EuroSys 2012 |
| Concurrent BSTs | — | — | — | — | Bronson, Casper, Chafi, Olukotun, PPoPP 2010 (relaxed AVL, optimistic); Drachsler, Vechev, Yahav, PPoPP 2014 (logical ordering); Natarajan & Mittal, PPoPP 2014 (lock-free); Afek, Kaplan, Korenfeld, Morrison, Tarjan, "CBTree", DISC 2012 (self-adjusting by counts); Leis et al., "The ART of practical synchronization", DaMoN 2016 (OLC) |
| Relaxed balance (prior art for deferred balancing) | height unbounded while violations outstanding | eventual local repair | violation marks | — | Nurmi & Soisalon-Soininen, "Chromatic binary search trees", Acta Informatica 33, 1996; Larsen, "AVL trees with relaxed balance", JCSS 61, 2000 |
| Join-based bulk operations | O(m·log(n/m + 1)) union/intersection/difference for RB, AVL, WB, treap | — | — | — | Blelloch, Ferizovic, Sun, "Just Join for Parallel Ordered Sets", SPAA 2016 |
| Memory reclamation | — | — | — | — | Fraser, "Practical lock-freedom", PhD 2004 (EBR); Michael, IEEE TPDS 2004 (hazard pointers); McKenney (RCU); Wen et al., "Interval-Based Memory Reclamation", PPoPP 2018 |

### 0.2 Lower bounds and inherent limits (proved results)
- Comparison model: Ω(log n) comparisons amortized per operation for any ordered dictionary; no structure in this lane escapes it.
- Word-RAM predecessor: Pătraşcu & Thorup, STOC 2006 — bounds of the form Θ(min(log_w n, log(w)/log log w, …)); practical in-memory structures do not approach these because of memory latency, not instruction counts.
- Rotation-based BSTs: Wilber, SICOMP 1989 lower bounds; dynamic optimality open; Tango is O(log log n)-competitive.
- AVL deletion needs Θ(log n) rotations worst-case (Fibonacci trees); WAVL achieves ≤ 2 rotations per update — this is the right rank-balanced baseline for "worst-case rotations".
- Memory-level fact (model, not theorem): a binary pointer tree with one key per node incurs ≥ log₂ n − log₂(cache-resident levels) dependent line loads; a B-node with B keys per 2–4 lines incurs ≈ log_B n. For n = 2²⁴, ~8 B keys, cold: RB ≈ 6–9 DRAM-latency loads (~100 ns each) versus B+-tree ≈ 2–3. **No binary-node layout can win cold uniform point reads against a tuned B+-tree; candidates below therefore target other axes** (stable addresses/intrusiveness, write-set size and concurrency, deferral, augmentation, adaptivity, large-node insert cost).

### 0.3 Transferable mechanisms (used as building blocks, not claimed as novel)
Pointer tagging of colour/rank bits (Linux); 32-bit arena indices (halves pointer footprint, enables 16–32 B nodes); explicit path stacks instead of parent pointers (removes 8 B/node and the parent-pointer write on every relink); storing rank differences in the parent (WAVL); top-down single-pass fixup (Guibas–Sedgewick); in-order threads for O(1) iteration (rotations preserve in-order, so threads are rebalancing-invariant); join/split for bulk operations; optimistic lock coupling; epoch-based reclamation; two-level prefetch of grandchildren (Chen, Gibbons, Mowry, SIGMOD 2001); Eytzinger layout with explicit prefetch (Khuong & Morin); 2 MB huge pages for TLB.

### 0.4 Post-cutoff items requiring verification before use (not assumed)
1. Any 2025–2026 SIGMOD/VLDB/PODS/SPAA/PPoPP results on rank-balanced trees, relaxed balance with height certificates, or wait-free read BSTs (queries: "rank-balanced tree deferred rebalancing", "edge-immutable BST", "copy-on-write rotation").
2. Changes to libstdc++/libc++ `std::map`, abseil `btree`, Rust `BTreeMap`, Linux `rbtree`/maple tree after mid-2025.
3. Status of zip-zip trees (Gila, Goodrich, Tarjan, WADS 2023 — details *uncertain*) and any follow-ups.
4. Hardware regime shifts: availability of CXL-attached memory latency numbers and AVX-10/AVX-512 ubiquity on the test machines.

---

## 1. Candidate C1 — RotCoW-RB: Edge-Immutable Red-Black Tree with Copy-on-Rotate **[pcc:unverified]**

**Mechanism.** Recolourings happen in place; rotations never mutate published edges — they allocate fresh copies of the ≤ 3 nodes whose child pointers change and publish the new subtree root with one atomic pointer store. Readers descend with plain loads, no validation, no retry, no locks.

**Prior-art boundary.** Linux RCU `rbtree` lets readers run concurrently but explicitly documents that lookups may see inconsistent topology during rotations (hence `latch_tree` with two trees + seqcount). Functional/persistent trees (Driscoll, Sarnak, Sleator, Tarjan, JCSS 1989; Blelloch et al.) copy the *whole* root-to-leaf path, O(log n) allocations per update. Bronson/Drachsler validate per node. RotCoW-RB's new law: **copies are confined to the rotation locus, so allocation per update is O(1) amortized by the RB rotation bound, while reads need neither validation nor path copies.**

### 1.1 Representation and invariants
Node (32 B with 32-bit arena indices): `key:8, val:8, left:4, right:4, meta:8` where `meta` packs colour (1 bit), `retired` flag, and a 32-bit allocation epoch. No parent pointer; writers carry an explicit path stack of ≤ 2·log₂(n+1)+2 entries.

- **E1 (edge immutability):** a child field of a *published* node is written in place only as (a) `null → new leaf`, (b) `c → onlyChild(c)` (splice-out of a node with ≤ 1 child), (c) `r → r′` where `r′` is the fresh top node of a rotation/relink at locus `r` with `keys(subtree(r′)) = keys(subtree(r))` at the instant of the store.
- **E2 (key immutability):** `key` is never overwritten; two-child deletion relinks a *copy* of the successor into the deleted node's position (publish copy first, then splice out the original).
- **E3:** colour and `val` are the only in-place mutable fields readers may observe changing; readers ignore colour.
- **E4 (retire freeze):** after a node is unpublished it is never written again; it is handed to EBR and freed after a grace period.
- **E5 (interval soundness):** at every instant, for every node `v` reachable from a published pointer, `keys(subtree(v)) = KEYS ∩ I(v)` where `I(v)` is the open interval determined by `v`'s ancestor keys *on the path by which it was reached*, except that during a successor relink the equality is `⊇` (one key transiently reachable twice).

Why E5 is useful: it is the one property a reader needs; rotations preserve it because they do not change the key set of the locus subtree, and E1(a),(b) preserve it monotonically. Proof obligation in §1.6.

### 1.2 Algorithms
```
lookup(k):                       // wait-free, no validation
  v := root.load()
  while v != NIL:
    if k == v.key: return v.val  // val read is a single 8-byte load
    v := (k < v.key) ? v.left.load() : v.right.load()
  return ABSENT

insert(k, val):                  // writer: single writer or coarse/writer lock
  path := descend(k) (stack of (node, dir))
  if found: v.val.store(val); return
  z := alloc{key=k,val,RED}; parent.child[dir].store(z)   // E1(a)
  fixupInsert(path, z)           // classic RB cases; recolour in place;
                                 // each rotation: copy x,y (3 for double), set children
                                 // in the copies, then grandparent.child.store(top′);  // E1(c)
                                 // retire(x,y)

delete(k):
  path := descend(k); z := found node
  if z has ≤1 child: parent.child.store(onlyChild(z))     // E1(b); retire(z)
  else: s := min(z.right); s′ := copy(s){left=z.left, right=z.right}
        parent.child.store(s′)                            // publish copy (two reachable copies of s)
        spliceOut(s)                                      // E1(b); retire(z, s)
  fixupDelete(path′, colour info)  // ≤3 rotations, each by copy; recolours in place

scan(lo, hi, f):                 // not atomic; per-step consistent
  it := seek(lo) with stack; repeat f(it.key,it.val); it := next(it) until key > hi
  // it.next uses the stack; entries may be retired nodes (frozen, children live) — still ordered
  // rule: after 1024 steps or on epoch pressure, unpin, re-seek(last_key + ε)
```
Writers: either one writer thread, or a global writer mutex, or per-subtree writer locks with lock coupling — readers are unaffected in all cases. Recovery: in-memory; iterator invalidation rule: an iterator holds an EBR pin and a key cursor; it is never invalidated by concurrent updates, only re-seeks when its pin budget expires.

### 1.3 Costs
- Lookup: ≤ 2·log₂(n+1) node loads (proved RB bound), zero fences; identical instruction stream to a sequential RB lookup minus parent-pointer traffic.
- Insert/delete: O(log n) + ≤ 2 (insert) / ≤ 3 (delete) rotations, each costing 2–3 node copies (64–96 B) and 2–3 retire records; amortized O(1) recolourings (proved for RB). Empirical rotation rates on random keys are below one per update (literature folklore ≈ 0.5–0.6 per insert; *verify*) → ≈ 1.2–1.8 allocations/update on average, worst 9 per delete.
- Space: live nodes 32 B; retired nodes add EBR lag (≈ writer rate × grace period × 2.5 nodes). No parent pointer saves 8 B/node vs. Linux-style nodes.
- Cache/TLB: one line per level; copies touch 2–3 fresh lines per rotation; retired nodes still pollute cache until freed. Hugepage arena recommended.
- Concurrency/durability: wait-free reads with no retries; writes serialized or lock-coupled; EBR with bounded pins (scan chunking rule) → bounded unreclaimed memory.

### 1.4 Where it should win / lose
- **Win:** read-mostly intrusive-style ordered maps with concurrent readers (kernel-like registries, schedulers, interval sets), where today readers either lock, use seqlocks with retries, or accept latched duplicate trees; tail latency of reads is the metric (no retry storms under write bursts). Expected: reader p99.9 flat under 100 k writes/s where seqlock readers show retry tails [pcc:unverified].
- **Lose:** write-heavy workloads (allocation + retire per rotation ≈ 2× RB insert cost); cold uniform point reads vs. B+-trees (inherent); workloads needing atomic range snapshots (use path-copying persistence instead); sorted inserts (rotation rate highest along the spine → more copies; still bounded by ≤ 2 rotations per insert, so no asymptotic penalty).

### 1.5 Smallest discriminating experiment
- Implementation: ~700 lines C++/Rust: RotCoW-RB vs. (i) RB with global rwlock, (ii) RB with seqlock readers (Linux `latch_tree`-style, two copies), (iii) Bronson-style optimistic AVL, (iv) OLC B+-tree (16 keys/node).
- Workloads: n ∈ {2¹⁶, 2²⁰, 2²⁴}, u64 keys; 95/5 and 50/50 read/write; 1 writer + {1,7,15,31} readers; key distributions uniform, Zipf 0.99, sequential inserts; seeds `0xC0DE0001..0005`.
- Metrics: reader throughput, reader p50/p99/p999 latency, writer throughput, bytes allocated per update, unreclaimed node count over time, LLC/TLB misses (perf counters), instructions/op.
- Controls: identical arena allocator and EBR implementation across variants; readers pinned to cores; SIMD disabled everywhere; hugepages on and off; no background threads (reclamation inline at writer).
- Support gate: at 1 writer/15 readers, reader p999 ≤ 1.5× single-threaded RB lookup latency while writer throughput ≥ 0.5× sequential RB.
- Kill criterion: writer throughput < 0.3× sequential RB on 50/50 uniform, or reader throughput not ≥ 1.2× seqlock-RB under write bursts of 10⁵/s. Resource cap: 1 engineer-week, 1 machine, ≤ 20 core-hours.

### 1.6 Correctness obligations
- Differential test vs. `std::map` under random op sequences (single-threaded) with invariant checker (RB properties, E1–E4 by instrumenting stores).
- Linearizability of `lookup/insert/delete`: histories with 1 writer + k readers checked by a linearizability checker (e.g., Lowe's or a Knossos-style checker); the claimed linearization point for a lookup is the last load of a pointer to a node that was published at that time.
- Proof sketch (Lean-feasible as a transition-system invariant over a finite abstract tree): state = set of nodes with fields; steps = E1(a)/(b)/(c), recolour, retire. Lemma L1: each step preserves E5 for all published nodes. Lemma L2: a reader's descent, as a sequence of loads at times t₁<…<t_m, maintains "the key k, if present at time t_i, lies in subtree(v_i) at t_i" (uses E5 at each t_i; for retired v_i uses E4 + the fact that children of a retired node were published at retire time). Corollary: lookup returns PRESENT iff k was present at some instant in the read interval, giving linearizability of lookups. Scans: only per-step consistency (no atomicity) is claimed.

---

## 2. Candidate C2 — DL-WAVL: Debt-Ledger Rank-Balanced Tree with Certified Height **[pcc:unverified]**

**Mechanism.** Inserts never rebalance; they leave a WAVL rank-difference-0 edge ("debt") and update a per-node saturating `debt` byte = maximum number of 0-edges on any downward path. A path-debt cap `D` is enforced at insert time (an insert into a path already carrying `D` zero-edges must first resolve the *shallowest* zero-edge on that path), so **height ≤ 2·log₂(n+1) + D + 2 at all times** without any background process. Deletions follow Sen–Tarjan "deletion without rebalancing" plus a periodic rebuild. Repair work is a separately schedulable budget (next writer, idle time, or explicit `repay(budget)`).

**Prior-art boundary.** Chromatic/relaxed trees (Nurmi & Soisalon-Soininen; Larsen) permit arbitrary accumulations and give no height certificate until repairs complete; Bronson's relaxed AVL likewise relies on eventual rebalancing. WAVL/RAVL rebalance immediately at insert (RAVL defers only deletes). The new invariant is the **path-debt certificate (I3)** plus the **shallowest-first resolution law**, which makes deferral *and* a deterministic height bound coexist.

### 2.1 Representation and invariants
Node: `key, val, left, right, rd:2 bits (rank diff to parent ∈{0,1,2}), debt:6 bits` (fits in the `meta` byte). Ranks are implicit (differences stored, as in WAVL); missing children have rank −1.
- **I1 (rank rule, relaxed):** every edge has rank difference ∈ {0,1,2}; every node with a missing child has rank ≤ 1 (as WAVL); leaves have rank 0.
- **I2 (rank–size):** rank(root) ≤ 2·log₂(n+1). Proof: I1 implies both children of a rank-r node have rank ≥ r−2 (a 0-edge child has rank r ≥ r−2), so minimum size M(r) ≥ 1 + 2·M(r−2) ⇒ M(r) ≥ 2^{⌊r/2⌋+1} − 1. **Proved** (one-line induction, independent of how many 0-edges exist).
- **I3 (debt ledger):** `debt(v)` = max over downward paths from v of the number of 0-edges; every root-to-leaf path has ≤ D zero-edges.
- **Height certificate:** height ≤ rank(root) + 1 + D ≤ 2·log₂(n+1) + D + 1 (each non-zero edge drops rank by ≥ 1). **Proved** given I1–I3. With D = ⌈log₂ n⌉ this is 3·log₂ n + O(1); with D = 4 it is RB-like.
- **Deletion:** no demotion/rotation; a deleted node with two children is replaced by its successor (relink); rank differences of 3+ may appear below only through the Sen–Tarjan rule set — concretely we adopt their invariant and bound (rank ≤ log_φ m, m = inserts since last rebuild) and rebuild when n < m/2, so height ≤ min(…) — I1 is relaxed to "diff ∈ {0,1,2} or edge marked *deletion-slack*" and the certificate becomes height ≤ log_φ m + 1 + D [sketch; this part needs the Sen–Tarjan potential argument re-done with 0-edges present — **open**].

### 2.2 Algorithms
```
insert(k):
  path := descend(k); z := count of 0-edges on path (sum rd==0 along path)
  while z >= D:  resolveShallowest(path); z := z-1       // bounded by D iterations
  attach leaf ℓ (rank 0) under p
  if p was a leaf (rank 0): rd(ℓ) := 0; propagate debt:
      for u on path from p upward: nd := max(debt(u), debt(child)+[rd(child)==0]);
         if nd == debt(u) break; debt(u) := nd                     // stops early
  else (p rank 1, missing child): rd(ℓ) := 1   // no violation

resolveShallowest(path):   // exactly one full WAVL insertion-fixup chain starting at the
  q := highest node on path whose edge to its path-child p has rd==0     // no 0-edges above q
  loop:                                            // standard WAVL cases on q with 0-child p
    if other child of q has rd==0:  promote(q) → both rd:=1; parent edge rd-=1; if ==0 continue at parent else stop
    if other child rd==1: promote(q) → p.rd:=1, other:=2; parent rd-=1; if parent rd==0: (q,p):=(parent,q) continue else stop
    if other child rd==2: rotate (single/double) at q as WAVL; stop          // terminal
  recompute debt bottom-up along affected path (O(path) stops early)

repay(budget):  // explicit scheduler entry; also invoked by writers after their own op
  repeat budget times: pick next node from a small worklist of nodes with debt>0 (root first);
     descend along child with max debt to the shallowest 0-edge; resolveShallowest.

lookup/scan: plain WAVL descent / in-order; readers never write (keeps C1-style reader freedom)
delete(k): RAVL-style splice/relink, no rebalancing; m-counter and n maintained; rebuild if n < m/2
```
Promotion of q is always legal because the chain starts at the shallowest 0-edge: there is no 0-edge above q, so the parent edge has rd ≥ 1 before the decrement.

### 2.3 Costs
- Lookup: ≤ 2·log₂(n+1) + D + 1 loads, **proved** by the certificate; expected ≈ WAVL + (expected zero-edge count on the path), which is small for random inserts because deferred violations are uniformly spread (heuristic; measure).
- Insert: descent + O(1) in-place byte writes + debt propagation (O(path) worst, O(1) expected; it is the same stopping behaviour as AVL height propagation) + at most D resolutions, each O(log n) worst. Resolution work is **O(1) amortized per insertion in the standard WAVL analysis**; for deferred, interleaved resolution the potential argument must be redone (**open**; relaxed-balance literature suggests it holds — Larsen 2000 proves O(1) amortized for relaxed AVL — *verify applicability*).
- Delete: O(log n) descent + O(1) structural.
- Space: 1 byte per node (rd + debt); no parent pointers (path stack).
- Write amplification / dirty lines per insert: 1 new node line + the path lines touched by debt propagation (usually ≤ 2) versus WAVL/RB's rotation locus (2–3 lines rewritten) — the gain is modest single-threaded; the gain is large when rotations are expensive: persistent memory (each rotation = several ordered 8-byte persists; a leaf attach = one), or C1-style copy-on-rotate (rotation = allocation).
- Adversarial: sorted inserts create a right-spine chain of 0-edges; the cap D forces one resolution per insert once the spine carries D zero-edges, so behaviour degrades to WAVL (not worse). **Proved** bound: never more than D resolutions per insert.

### 2.4 Where it should win / lose
- **Win:** bursty write phases followed by read phases (bulk-ingest then query), where `repay()` runs between phases; PM/CXL-persistent variants where structural writes are the cost; combination with C1 (fewer rotations ⇒ fewer copies). Prediction: on "insert 10⁶ random keys then 10⁷ lookups", insert phase ≥ 1.3× WAVL throughput with D = 8, lookup phase within 5% of WAVL after `repay` [pcc:unverified].
- **Lose:** steady mixed workloads (same amortized work, extra bytes); strictly sorted inserts with small D (equals WAVL); lookups immediately after bursts with large D (height penalty up to +D).

### 2.5 Experiment
Baselines: WAVL (same node layout), RB, AVL, scapegoat (α = 0.6), all with the same arena and path-stack discipline. Workloads: random/sorted/sawtooth (alternating ascending runs of length 1000) inserts, then lookups; mixed 50/50 with deletes; n = 2²⁰, 2²⁴; D ∈ {2, 8, log n}. Metrics: ops/s per phase, path length histogram (max/mean), rotations+promotions per op, dirty cache lines per op (instrumented), p99 insert latency. Model check: after every op in debug builds, verify I1–I3 and the height certificate. Support gate: measured max height ≤ certificate for 10⁹ ops across seeds. Kill: insert-phase gain < 10% versus WAVL on random inserts *and* no PM/C1 synergy > 20%. Cap: 1 engineer-week, ≤ 15 core-hours.

### 2.6 Correctness
Differential test vs. `std::map`; invariant checker; Lean theorem (feasible): `height ≤ rank_root + 1 + pathDebt` and `rank_root ≤ 2·log₂(n+1)` over an inductive tree type with rank differences in {0,1,2} — both are structural inductions. Amortization is not a Lean target (potential argument on paper).

---

## 3. Candidate C3 — TopCache: Seqlock-Guarded Eytzinger Routing Cache for Intrusive Trees **[pcc:unverified]**

**Mechanism.** Keep any intrusive RB/AVL/WAVL tree unchanged (stable node addresses, O(1) erase-by-handle), but add a detached, rebuildable Eytzinger array of the top `t` levels (2^t − 1 separator keys + 2^t subtree-root pointers, e.g., t = 10 → 8 KB + 4 KB, two hugepage-resident lines per descent step). A tree-wide `top_epoch` counter is incremented by any structural change (rotation, relink, splice, root change) whose locus is at depth ≤ t+1. Readers: read `top_epoch`, descend the cache, land on a subtree root, continue in the pointer tree, re-read `top_epoch`; on mismatch, restart from the real root. The cache is rebuilt (O(2^t)) lazily when stale.

**Prior-art boundary.** Two-level / hybrid indexes, FAST's hierarchical blocking, Bw-tree mapping tables, and learned top-level models all *own* the top of the structure or require the structure to be array-based. TopCache's new element is the **depth-indexed epoch law**: correctness is guaranteed solely by the seqlock-style validation, while cost is bounded by the (provably) rare rate of structural changes at depth ≤ t+1, with a hard support gate that disables the cache if that rate exceeds 2^{−t}·(update rate). The tree's own invariants and intrusive API are untouched.

### 3.1 Invariants
- **T1:** every cache entry (`sep[i]`, `child[j]`) was correct at the instant `cache_epoch` was taken; `top_epoch ≥ cache_epoch`.
- **T2 (locus–depth law):** every structural step at depth ≤ t+1 increments `top_epoch` *before* publishing the step; steps deeper than t+1 do not change the key intervals of depth-t subtree roots and need no increment.
- **T3:** a descent that observes `top_epoch` unchanged before and after landing has followed pointers that were valid throughout.
- Rebuild law: rebuild only when a reader observes staleness (lazy) and at most once per `2^t` updates unless a reader is stuck (then eager); if more than one rebuild per `2^{t-2}` updates is needed over a window, set `t := t−2` (down to 0 = disabled) — **support gate as mechanism**.

### 3.2 Algorithms
```
lookup(k):
  e1 := top_epoch.load(acquire)
  if e1 == cache_epoch:
     i := 1; for level in 1..t: i := 2*i + (k > sep[i])      // Eytzinger, prefetch sep[4i..4i+3]
     v := child[i - 2^t]
  else v := root; mark_stale()
  r := descendFrom(v, k)             // ordinary tree descent
  if top_epoch.load(acquire) != e1: return lookup_from_root(k)   // rare retry
  return r
writer structural step at depth d:
  if d <= t+1: top_epoch.fetch_add(1, release)   // before the first in-place/publish store
  perform step
rebuild(): take writer lock or snapshot via C1 semantics; BFS top t levels; cache_epoch := top_epoch
```
Depth of a locus is known to the writer from its path stack length. Iterators and erase-by-handle are unchanged. Rank/select augmentations are unaffected (the cache stores no counts).

### 3.3 Costs
- Lookup: t cache-array steps (Eytzinger with prefetch, ≈ 2–3 L1/L2 hits for t ≤ 10, resident in one hugepage) + (h − t) pointer-tree steps. Model: for n = 2²⁴, RB height ≈ 26, hot top ≈ 16 levels in L2/L3 normally; TopCache removes ~10 dependent loads and up to 10 TLB lookups per read when the top is *not* hot (cache-thrashing multi-tenant or large-working-set regimes). Prediction: 15–35% lower read latency on cold-top regimes, ≤ 3% overhead on hot-top regimes [pcc:unverified].
- Writes: one atomic increment when the locus is shallow. Rate of shallow structural changes: for random insertions into RB/WAVL trees, the probability that an update's rebalancing reaches depth ≤ t+1 is O(2^t/n) per update (heuristic from the geometric decay of fixup propagation; **not proved for arbitrary sequences** — sorted inserts rotate along the spine, but the spine node at depth t rotates only when its subtree of Θ(n/2^t) keys re-balances, i.e., ≈ every n/2^t inserts; adversarial sequences that alternate between two halves of the key space can force root-adjacent rotations more often — hence the gate).
- Space: (8+4)·2^t bytes (12 KB for t = 10). Rebuild O(2^t) ≈ microseconds.
- Concurrency: readers wait-free except retries during shallow steps; compatible with C1 (then readers need no validation on the pointer-tree part at all) and with any locking scheme on the tree.

### 3.4 Win / lose
- **Win:** large intrusive trees (n ≥ 2²²) with read-mostly traffic and a *cold* top (many trees per process, memory pressure, 4 KB pages, NUMA remote top); kernels/runtimes that cannot switch to B-trees because of handle stability.
- **Lose:** small trees (top already in L1/L2), write-heavy sorted/adversarial streams (gate disables it, cost = one failed experiment), B+-trees (they already have a flat top).

### 3.5 Experiment
Baseline: same RB tree without cache; abseil `btree_map`; RB with 2 MB hugepages (to separate TLB from cache effects). Workloads: 95/5 uniform and Zipf, n = 2²⁰, 2²⁴, 2²⁷; "cold-top" variant: 64 independent trees of 2²⁰ touched round-robin with a 1 GB streaming cache-polluter between ops (documented control). Metrics: read latency distribution, dTLB and LLC misses per op, rebuild count and epoch-increment rate, retry rate. Controls: cache disabled (t = 0) with the same code path; hugepages on/off. Support gate: epoch-increment rate ≤ 2^{−t}·updates on random inserts. Kill: no ≥ 10% latency gain on the cold-top workload at n = 2²⁴. Cap: 3 engineer-days, ≤ 10 core-hours.

### 3.6 Correctness
Differential vs. model; a trace checker that replays writer steps with recorded depths and verifies T2 (an unincremented shallow step is a bug); linearizability of lookups follows from T3 plus the base tree's reader guarantees (lock or C1). Lean target: T3 as a lemma over a seqlock transition system is standard (small).

---

## 4. Candidate C4 — FrostRB: Scan-Triggered Freezing of Cold Subtrees into Sorted Runs **[pcc:unverified]**

**Mechanism.** An RB/WAVL tree whose "nodes" are either single keys or **frozen runs** — immutable sorted arrays (with a tombstone bitmap and a small append buffer) that count as one node for balance. A range scan that traverses a subtree `S` whose write-epoch is older than the tree's `freeze_horizon` converts `S` into one frozen run (cost O(|S|), charged to the scan that already touched every node). A write into a frozen run goes to its buffer; when the buffer or tombstones exceed thresholds, the run is **thawed** (split back into balanced nodes, cost O(|run|), charged to the writes that filled the buffer).

**Prior-art boundary.** Database cracking / adaptive merging (Idreos, Kersten, Manegold, CIDR 2007) adapt *arrays* toward trees; ALEX (Ding et al., SIGMOD 2020) uses learned, gapped arrays; T-trees and chunked skip lists fix node arity statically; LSM memtables freeze whole structures. FrostRB's new invariant is a **tree-level balance invariant that is oblivious to run sizes** (certified height ≤ 2·log₂(n_segments + 1)) combined with a **freeze/thaw hysteresis law driven by scan mass versus write mass**, giving sorted-array scan speed on cold ranges and binary-tree update cost on hot ranges, with amortized O(log n) per op and no learned component.

### 4.1 Representation and invariants
Segment node: `{kind: KEY | RUN, key (min key of segment), left, right, colour, write_epoch, ptr}`; for RUN: `ptr → {len, keys[], vals[], tomb bitmap, buf[≤ b], buf_len}` stored in one contiguous allocation (hugepage-friendly).
- **F1:** the in-order sequence of segments, each expanded to its live sorted contents (keys ∪ buffer − tombstones), is the sorted key set; segments' key ranges are disjoint.
- **F2:** the segment tree satisfies RB/WAVL invariants with segments as nodes ⇒ height ≤ 2·log₂(n_seg + 1).
- **F3 (run health):** for every run, `buf_len ≤ b` and `tombstones ≤ len/2` and `len ≤ L_max` (e.g., b = 16, L_max = 4096); violating F3 triggers thaw or split.
- **F4 (freeze law):** a scan freezes a maximal subtree `S` only if every node of `S` has `write_epoch < freeze_horizon` and 32 ≤ |S| ≤ L_max; `freeze_horizon := current_epoch − W` where `W` is a window of recent writes (hysteresis: a subtree must have been untouched for W writes).
- **F5 (charging):** freeze cost O(|S|) ≤ c·(scan work on S); thaw cost O(len) ≤ c′·(b + tombstones) · (len / threshold) … i.e., amortized O(len/b) per buffered write; choosing b = Θ(log n) or b = 16 bounds amortized thaw cost per write by O(len/b) — *this is the one amortization that is not O(log n) unless L_max/b = O(log n)*. Set L_max = b·⌈log₂ n⌉ (e.g., 16·24 = 384) to keep writes O(log n) amortized, or accept larger runs for scan-dominant tenants under an explicit policy.

### 4.2 Algorithms
```
lookup(k): descend segment tree by segment.key (predecessor-style: go left if k < key, else right
           but remember last node with key ≤ k); at segment s: KEY → compare; RUN → branchless
           binary/Eytzinger search in keys[] (prefetch), then check buf[] (≤ b linear), then tomb bit.
insert(k): find segment s as above
  if s is KEY and k == s.key: update
  if s is RUN and k in [s.min, s.max]: if k in keys: clear tomb / update val; else append to buf;
        if buf_len > b or tombs > len/2: thaw(s)
  else: standard RB insert of a KEY segment (C1/C2 fixups apply unchanged)
  set write_epoch of every node on the path := ++current_epoch   // path is already in cache
delete(k): KEY → RB delete; RUN → set tomb bit (or remove from buf); thaw on F3 violation
scan(lo, hi, f): in-order over segments; RUN → merge keys[] with sorted buf[] skipping tombs
  on exiting a maximal subtree S fully inside [lo,hi] with all write_epoch < horizon and 32 ≤ |S| ≤ L_max:
      freeze(S): r := new RUN from in-order(S) (already produced by the scan: emit into r while scanning);
                 replace S by a single RUN segment node (rebalance: delete |S|−1 segments — do it as
                 a join-based subtree replacement: RB-join(left_of_S, r, right_of_S), O(log n))
thaw(s): build balanced RB subtree of len′ KEY nodes from live contents (O(len)); replace via join; 
         optionally re-freeze halves > 2·32 immediately as two RUNs if write mass is low (policy)
```
Iteration invalidation: iterators hold `(segment key, offset)`; a freeze/thaw during iteration (single-threaded) invalidates only iterators inside the affected subtree; rule: iterators carry `tree.struct_epoch` and re-seek by key when it changes (O(log n), amortized by the rarity of freeze/thaw).

### 4.3 Costs
- Lookup: O(log n_seg) pointer steps + O(log len) within a run; worst case ≤ 2·log₂(n+1) + log₂ L_max + b (**proved** from F2, F3).
- Insert/delete: O(log n) + amortized thaw cost O(len/b) ≤ O(log n) with L_max = b·log n (**proved** by F5 charging; the charge is to buffered writes into the same run).
- Scan: on frozen ranges ≈ sequential memory bandwidth (8–16 B per key, prefetchable); on unfrozen ranges = pointer chasing (RB in-order ≈ 1 line per key).
- Space: runs are dense (no per-key pointers: 16 B/key vs 32–40 B/node); buffers and tombstones add ≤ b·16 B + len/8 B per run; RB segment nodes unchanged.
- Adversarial: an adversary alternating scans and writes on the same range forces freeze→thaw cycles; the hysteresis window W ensures a subtree is frozen only after W writes elsewhere, and thaw requires b writes into the run, so the cycle costs O(|S|) per (scan over S + b writes), i.e., amortized O(|S|/b) per write and O(1) per scanned key — **bounded, but degrades scan throughput to RB levels**; the gate measures freeze/thaw ratio.

### 4.4 Win / lose
- **Win:** mixed OLTP/OLAP-ish in-memory ordered maps with hot write ranges and cold scanned ranges (time-series with recent-append and historical scans, secondary indexes with skewed updates). Prediction: scan throughput on cold ranges 3–6× RB, ≥ 1.5× B+-tree with 16-key leaves (fewer pointer hops, longer sequential runs); point ops within ±10% of RB on hot ranges [pcc:unverified].
- **Lose:** uniformly random writes over the whole key space (nothing stays cold → no freezing; cost = epoch stamping on the path, ≈ 2–5%); pure point-lookup workloads vs. B+-trees; small maps.

### 4.5 Experiment
Baselines: RB (same code, freezing disabled), abseil `btree_map` (and a 64-key-leaf B+-tree), ALEX if a maintained implementation is available (optional). Workloads: (a) 80% scans of length 10³–10⁵ over uniformly random ranges + 20% point writes concentrated on 5% of the key space (Zipf 1.2); (b) time-series append + historical scans; (c) uniform random 50/50 (expected loss); n = 2²⁰–2²⁶; keys u64 and 16-B strings. Metrics: scan bytes/s, point op latencies, freeze/thaw counts, bytes/key resident. Controls: W ∈ {10³, 10⁵}, b ∈ {8, 16, 64}; L_max fixed = b·log n (no per-workload tuning beyond the manifest). Support gate: on workload (a), ≥ 50% of scanned keys are served from runs after warm-up. Kill: < 1.5× scan gain vs RB or > 15% point-op loss on (c). Cap: 1.5 engineer-weeks, ≤ 30 core-hours.

### 4.6 Correctness
Differential vs. `std::map` including scans and iterator re-seek semantics; invariant checker for F1–F3 after each op; Lean: F2 height bound is the RB theorem over segment nodes; F5 amortization on paper (potential = Σ_runs (buf_len + tombs)·len/b + Σ_cold_subtrees |S|).

---

## 5. Candidate C5 — ERB: Occupancy-Masked Eytzinger Nodes for Large-Fanout Blocks **[pcc:unverified]**

**Mechanism.** A B-tree-like node holds up to 2^d − 1 keys in Eytzinger (heap-indexed) slots with an occupancy bitmask; keys are inserted into the first empty slot reached by BST descent (no memmove), searched by d branchless steps with next-level prefetch, and the node is **reshaped** (re-embedded as a balanced implicit tree) only when a descent exits below depth d or occupancy drops below a floor. Inter-node structure is a standard B+-tree (or a WAVL over blocks); leaves store key/value pairs.

**Prior-art boundary.** Eytzinger arrays (Khuong & Morin) and FAST are static; ALEX's gapped arrays place keys by a learned model and shift within gaps; sorted B-nodes memmove. ERB's new law is **"occupancy closed under parent + exit-slot child mapping"**: a dynamically valid BST embedded in a fixed implicit tree, with worst-case O(d) insert/delete inside a node regardless of node size, and **no model**. The honest limit: for 2-line nodes the memmove it saves is negligible; the candidate targets 1–4 KB nodes (d = 7–8, 127–255 keys) where memmove averages 0.5–2 KB per insert.

### 5.1 Representation and invariants
Node of depth d: `keys[1..2^d−1]`, `occ: bitmask`, `child[1..2^{d+1}−1]` (only exit slots meaningful; stored sparsely for leaves), `count`.
- **B1:** `occ` is closed under parent (slot i occupied ⇒ slot ⌊i/2⌋ occupied or i = 1); occupied slots form a valid BST under the implicit tree order.
- **B2 (exit map):** an empty slot whose parent is occupied (or slot 1 when empty) is an *exit*; exits ↔ gaps between occupied keys in in-order, exactly `count + 1` of them; `child[exit]` holds the subtree for that gap.
- **B3 (capacity law):** `count ≥ 2^{d−2}` after a reshape (a balanced embedding of count keys uses depth ⌈log₂(count+1)⌉ ≤ d−1 when count ≤ 2^{d−1}−1, leaving one spare level for inserts); the node splits when count = 2^d − 1 (full).
- **B4:** a descent exiting at depth d+1 (below the array) with count < 2^d − 1 triggers reshape instead of split.

### 5.2 Algorithms
```
searchNode(k): i := 1
  for step in 1..d:                                        // branchless
     prefetch(keys[4i .. 4i+3]); occupied := (occ >> i) & 1
     eq |= occupied & (keys[i] == k); go := (k > keys[i])
     i := occupied ? 2*i + go : i                          // stop at first empty slot (exit)
  return (eq ? FOUND : EXIT i)
insertLeaf(node, k, v): (res, i) := searchNode; if FOUND: update
  if i <= 2^d − 1: keys[i] := k; vals[i] := v; occ |= 1<<i; count++           // O(d), no shifting
  elif count < 2^d − 1: reshape(node); retry                                    // O(2^d)
  else split(node): sort via in-order walk (O(2^d)), two balanced embeddings, promote median
insertInternal(node, sep, cL, cR) at exit slot i: keys[i] := sep; occ |= bit i; child[2i] := cL; child[2i+1] := cR
deleteSlot(node, i): if slot i has no occupied children: occ &= ~bit i
   else: j := in-order successor slot (leftmost occupied in right subtree, O(d)); keys[i] := keys[j]; recurse delete j
   if count < 2^{d−2}: merge/rebalance with sibling per B+-tree rules (rebuild both as balanced embeddings)
rangeScan: in-order walk of the implicit tree (stack of ≤ d), or reshape-on-scan to make slots sorted
            by level for sequential emission (policy)
```

### 5.3 Costs
- Search within node: d dependent compares, but Eytzinger children are adjacent so each step is one line and the next level is prefetched; Khuong–Morin report Eytzinger+prefetch beating branchy/branchless binary search on static arrays (published measurement; their setting is static). Tree depth = log_{fanout} n where fanout = count+1 ∈ [2^{d−2}, 2^d] — **worse than sorted B-nodes of the same byte size by up to 2–4× in fanout at the low end**, which is the main risk.
- Insert/delete in node: O(d) worst, **proved**; amortized reshape O(2^d / 2^{d−2}) = O(4) per insert (each reshape or split is preceded by ≥ 2^{d−2} insertions since the last reshape only if B3 holds after reshape — **needs the "random BST of m keys has expected depth ≈ 2 ln m" fact to show that reshapes are rare for random order; for sorted order the exit depth grows by one per insert so reshapes happen every d−⌈log count⌉ inserts: amortized O(2^d/d) per insert — a real adversarial cost** → mitigate by "sorted-run detection": if the last 8 inserts entered the node's rightmost exit, place the key at the next balanced slot computed from count (deterministic layout), which restores O(1) amortized for monotone inserts (sketch).
- Space: up to 4× slack at the floor (count ≥ 2^{d−2}) — worse than B+-tree's 2×; memory-pressure workloads lose.
- SIMD: comparison masks for all slots at a level can be computed with one 8/16-lane compare; treated as an orthogonal micro-optimization in experiments (disabled in the algorithmic comparison).

### 5.4 Win / lose
- **Win:** large nodes (1–4 KB) with insert-heavy random keys and values of pointer size, where B+-tree memmove dominates; moderate memory slack acceptable. Prediction: ≥ 1.3× insert throughput vs. a sorted-node B+-tree with 255-key nodes, within ±10% on lookups when fanout stays ≥ 2^{d−1} [pcc:unverified].
- **Lose:** sorted inserts (without the run-detection rule), memory-constrained regimes, small nodes (≤ 128 B) where memmove is free, read-only workloads (fanout loss).

### 5.5 Experiment
Baselines: B+-tree with sorted 15-, 63-, 255-key nodes (SIMD off), abseil `btree_map`, ART. Workloads: uniform random inserts then lookups; 50/50; sorted inserts; Zipf lookups; n = 2²⁰–2²⁶. Metrics: insert/lookup ops/s, cache misses, bytes resident per key, reshape/split counts, fanout histogram. Support gate: mean fanout ≥ 0.6·(2^d) on random inserts. Kill: insert gain < 15% at d = 8 vs. the 255-key sorted node, or lookup loss > 15%. Cap: 1 engineer-week, ≤ 20 core-hours.

### 5.6 Correctness
Differential vs. model; checker for B1–B3 per node; Lean lemma (feasible): closure-under-parent + BST order ⇒ exit count = count + 1 (induction on the implicit tree).

---

## 6. Candidate C6 — MassScape: Mass-Balanced Scapegoat Tree with Certified Depth **[pcc:unverified]**

**Mechanism.** A scapegoat-style tree (no rotations, no per-node balance bits) with one saturating, exponentially-aged access counter per node. Partial rebuilding is triggered by either size-imbalance (classic) or **access-mass imbalance** (a child carrying > 1−β of its parent's decayed mass for ≥ τ·mass accesses since the last rebuild). The rebuild constructs a tree that is simultaneously **size-α-balanced (certified depth ≤ log_{1/(1−α)} n + O(1)) and mass-near-optimal within that constraint** (clamped weighted median at each level, Mehlhorn-style with uniform smoothing).

**Prior-art boundary.** Splay trees adapt on every access with O(n) worst-case and write-on-read; CBTree (Afek et al., DISC 2012) adapts by count-driven *rotations* and targets concurrency; biased search trees (Bent, Sleator, Tarjan 1985) require known weights; scapegoat trees rebuild by size only. MassScape's new law: **rebuild-only adaptivity with a hard worst-case depth certificate and read-side cost limited to one saturating byte increment on the path (no structural writes on reads)**, with aging that makes rebuilds self-limiting under nonstationary access.

### 6.1 Invariants
- **S1 (size balance):** for every node v, size(child) ≤ α·size(v) + 1 (α ∈ (1/2, 1)), maintained as in scapegoat trees (rebuild the highest violating ancestor; depth ≤ log_{1/α} n + 1 — **proved**, Galperin–Rivest).
- **S2 (mass shape at rebuild time):** a rebuilt subtree with keys 1..m and smoothed weights w′_i = w_i + W/m is built by `choose root i ∈ [⌈(1−α)m⌉, ⌊αm⌋] minimizing |Σ_{j<i} w′_j − Σ_{j>i} w′_j|`, recursively. Depth of key i ≤ min(log_{1/α} m + 1, ~log₂(2W/w′_i) + c) when the clamp does not bind (heuristic bound; the clamp only tightens the size bound).
- **S3 (trigger law):** rebuild subtree(v) if mass(heavy child) > (1−β)·mass(v) and accesses(v) since last rebuild ≥ τ·size(v); mass decays by halving all counters in subtree(v) at its rebuild and by saturating arithmetic elsewhere (aging without background work).
- **S4 (amortization):** a mass-triggered rebuild of v costs O(size(v)) and requires ≥ τ·size(v) accesses through v since its last rebuild ⇒ amortized O(1/τ) per access, plus the classic O(log n) amortized per update for size rebuilds (**proved** given S3).

### 6.2 Algorithms
```
lookup(k): v := root; while v: v.cnt := sat_inc(v.cnt); if k == v.key return v.val
                       v := k < v.key ? v.left : v.right
           // mass-trigger check only at the landing node's ancestors sampled 1/64 of accesses (no extra reads)
insert/delete: classic scapegoat (depth check / size counters at root), then run S3 on the path
rebuild(v): keys, vals, cnt := in-order(v) (O(m)); halve cnt; build per S2 (O(m) with prefix sums and
            a two-pointer weighted-median search over the clamped window); replace subtree
```
Memory: 1 byte counter per node; no colour/rank; no parent pointers (path stack). Iteration: in-order; a rebuild invalidates iterators inside the rebuilt subtree (rule: iterators carry `tree.rebuild_epoch` and re-seek by key).

### 6.3 Costs
Lookup ≤ log_{1/α} n + 1 (**proved**); expected depth for a heavy key ≈ log₂(2W/w_i) + c (heuristic). Reads write one byte on each path node (dirtying lines — a concurrency and NUMA cost; mitigate by probabilistic counting with p = 1/16, which preserves S4 in expectation). Updates O(log n) amortized. Space: smallest of all candidates (key, val, 2 children, 1 byte).

### 6.4 Win / lose
- **Win:** heavily skewed, slowly drifting read workloads (Zipf ≥ 1.0 over ≥ 2²⁰ keys) on single-socket machines where splay's write-on-read and CBTree's rotations hurt; prediction: lookup latency 1.5–2× better than RB on Zipf 1.2 (hot keys at depth ≈ 3–6 instead of ≈ 20), within 10% of RB on uniform [pcc:unverified].
- **Lose:** uniform or rapidly changing hot sets (rebuilds chase noise — bounded by S4 but wasted), write-heavy workloads (scapegoat rebuilds + mass rebuilds), multi-threaded readers (counter writes cause line ping-pong; with sampling p = 1/16 the penalty shrinks but is not zero).

### 6.5 Experiment
Baselines: RB, scapegoat (same code, mass trigger off), splay, CBTree (reimplemented single-threaded), B+-tree. Workloads: Zipf θ ∈ {0.8, 0.99, 1.2} static; drifting hot set (shift by 1% of keys every 10⁵ ops); uniform; n = 2²⁰, 2²⁴. Parameters fixed: α = 0.7, β = 0.25, τ = 8, sampling p = 1/16. Metrics: mean/p99 lookup latency, depth histogram of accessed keys, rebuild bytes per access, dirty lines per lookup. Support gate: mass rebuild bytes ≤ 2 B per access on static Zipf. Kill: < 25% latency gain vs RB on Zipf 0.99 or > 15% loss on uniform. Cap: 4 engineer-days, ≤ 10 core-hours.

### 6.6 Correctness
Differential vs. model; S1 checker; the depth certificate is the scapegoat theorem (Lean-feasible: α-weight-balance ⇒ depth bound by induction); S4 charging on paper.

---

## 7. Candidate C7 — LedgerRank: Buffered Rank/Select Augmentation with Bounded Ledger **[pcc:unverified]**

**Mechanism.** Order-statistic augmentation (`rank(k)`, `select(i)`) on any of the trees above, where inserts/deletes do **not** update subtree counts along the path; instead each update appends `(key, ±1)` to a small sorted ledger. `rank(k)` = stale tree rank + (signed count of ledger entries with key < k); `select(i)` descends with on-the-fly correction. When the ledger exceeds `L = ⌈log₂ n⌉` entries it is flushed in **one merged top-down pass** that applies all corrections with O(L·log(n/L) + L) node touches. Structural operations (rotations/relinks) keep counts exact for the nodes they touch (they read children's stale counts, which are consistent with the ledger definition).

**Prior-art boundary.** Counted B-trees and order-statistic RB trees update every path node (O(log n) dirty lines, full-path write set — the principal obstacle to concurrent rank queries); buffer trees/Bε-trees (Arge 1995; Brodal & Fagerberg 2003) buffer *keys* for I/O; segment-tree lazy propagation defers *range* updates. LedgerRank's new law is a **count-only ledger with a logarithmic size cap and a merged flush**, giving O(1) count-field writes per update (one 16-B ledger append), exact ranks, and an O(log n) worst-case bound for rank/select including the ledger scan.

### 7.1 Invariants
- **R1 (ledger semantics):** for every node v, `v.cnt` = |subtree(v)| − Σ_{(key,δ) ∈ ledger, key ∈ I(v) at the time of entry} δ′, where corrections apply to the subtree that contains the key's position; equivalently, `true_size(v) = v.cnt + ledgerDelta(I(v))`.
- **R2:** `|ledger| ≤ L = ⌈log₂ n⌉`; the ledger is a sorted array (insert O(L) by shifting ≤ L·16 B — one cache line pair).
- **R3:** rotations preserve R1 by computing new counts from children's `cnt` plus 1, because the ledger corrections attach to key intervals, which rotations preserve.
- **R4 (flush):** after flush, ledger = ∅ and `v.cnt = |subtree(v)|` for all v.

### 7.2 Algorithms
```
insert(k): tree insert (structural fixups recompute cnt of touched nodes from children only);
           ledger.insertSorted((k,+1)); if |ledger| > L: flush()
delete(k): symmetric with (k,−1)
rank(k):   r := 0; v := root
   while v: if k <= v.key: v := v.left else: r += (v.left? v.left.cnt : 0) + 1; v := v.right
   return r + Σ_{(key,δ)∈ledger, key<k} δ            // binary search in ledger, O(log L)
select(i): v := root; j := i
   while v: lsz := (v.left? v.left.cnt : 0) + ledgerDelta(I(v.left))   // I(v.left) known from path bounds;
            // ledgerDelta over an interval = two binary searches in the ledger (prefix sums kept)
            if j <= lsz: v := v.left elif j == lsz+1: return v.key else: j -= lsz+1; v := v.right
flush(): single top-down pass: at node v with ledger slice S (sorted keys in I(v)):
   v.cnt += Σ_{S} δ; partition S by v.key into S_left, S_right; recurse into children that have nonempty slices
   // touches O(L·log(n/L) + L) nodes (join-tree of L paths)
```
Iteration: unaffected. Recovery: in-memory. Concurrency: with a single writer, readers compute rank from a snapshot of `(ledger, counts)` — the ledger is small enough to be copied under a seqlock; with C1 readers the count fields are plain loads and the ledger is a versioned small array.

### 7.3 Costs
- Insert/delete: O(log n) descent + O(1) count writes at the structural locus + O(L) ledger shift (≈ 24 entries × 16 B = 384 B, 6 lines, sequential) + amortized flush O((L·log(n/L))/L) = O(log(n/L)) node touches per update — **proved** O(log n) amortized; worst-case per op O(L·log(n/L)) at a flush (deamortizable by flushing one path per update instead: flush the smallest-key ledger entry's path when |ledger| = L — then worst case O(log n) per op and ledger ≤ L always; the merged pass is a cache optimization, not required for the bound).
- rank: O(log n) + O(log L); select: O(log n · log L) with prefix-sum ledger (two binary searches per level) or O(log n + L) with a linear merge along the path — pick the latter for L ≤ 32 (≤ 1 line pair).
- Dirty lines per update: 1 (node) + 1–2 (structural locus) + ≤ 6 (ledger) versus path length (≈ 20–50) for eager counts.

### 7.4 Win / lose
- **Win:** rank/select-heavy maps with concurrent readers or persistent-memory backing (eager counts dirty the whole path; with CoW/C1 they would force path copies); prediction: update throughput ≥ 2× eager order-statistic RB at n = 2²⁴ with ≤ 10% rank-query slowdown [pcc:unverified].
- **Lose:** rank-light workloads (the ledger costs more than nothing), select-heavy workloads (per-level correction), tiny trees.

### 7.5 Experiment
Baselines: eager order-statistic RB/WAVL; counted B+-tree (node-level counts). Workloads: 50/50 update/rank; 80/20; select-heavy; n = 2²⁰, 2²⁴; L ∈ {8, log n, 64}. Metrics: ops/s, dirty lines per update (instrumented), rank/select latency distributions, flush counts. Support gate: dirty lines per update ≤ 10. Kill: update gain < 1.5× or rank slowdown > 20%. Cap: 3 engineer-days, ≤ 8 core-hours.

### 7.6 Correctness
Differential vs. a sorted-vector model for rank/select after every op; R1 checker (recompute true sizes); Lean target: R1 preservation by a rotation (pure function on finite trees with interval-indexed ledger) — moderate effort.

---

## 8. Comparison matrix (all candidate properties [pcc:unverified] except items marked proved)

| ID | Name | Lookup worst | Update structural work | Height/depth certificate | Metadata per node | Readers | Target regime | Primary risk |
|---|---|---|---|---|---|---|---|---|
| C1 | RotCoW-RB | 2·log₂(n+1) (proved RB) | ≤3 rotations ⇒ ≤9 node copies worst; O(1) amortized | RB bound (proved) | 1 bit + epoch | wait-free, no validation | read-mostly concurrent, intrusive-like | allocation/retire cost on write-heavy |
| C2 | DL-WAVL | 2·log₂(n+1)+D+1 (proved) | 0 rotations until cap; ≤D resolutions | yes, parametric in D (proved) | 1 byte | plain (no reader writes) | bursty writes, PM/CoW synergy | amortization of interleaved repairs unproven; modest ST gain |
| C3 | TopCache | h − t + t array steps | +1 atomic on shallow loci | base tree's | 0 (12 KB side array) | seqlock-validated, rare retries | large cold-top intrusive trees | adversarial shallow churn (gated) |
| C4 | FrostRB | 2·log₂(n_seg+1)+log L_max+b (proved) | RB + amortized thaw O(len/b) | yes (proved) | +epoch | single-writer or locked | cold-range scans + hot writes | freeze/thaw thrash under adversary (bounded, gated) |
| C5 | ERB | d per node, log_{fanout} n levels | O(d) in-node (proved); reshape amortized | B+-tree | occupancy mask | OLC-compatible | large nodes, insert-heavy | fanout loss vs sorted nodes |
| C6 | MassScape | log_{1/α} n+1 (proved) | rebuilds only; O(1/τ) amortized per access | yes (proved) | 1 byte, no balance bits | counter writes on reads | skewed, drifting read workloads | dirty lines on reads; chasing noise |
| C7 | LedgerRank | O(log n + L) rank | O(1) count writes + ledger | base tree's | +4 B count | snapshot ledger | rank/select with concurrency/PM | select overhead; rank-light waste |

Combinability: C1+C2 (copy-on-rotate with deferral is the strongest pairing), C1+C3, C1+C7, C4+C3. Not combinable: C6 with C1 (reads write counters), C5 with intrusive requirements.

---

## 9. Negative predictions and anti-goals

Negative predictions (falsifiable, [pcc:unverified]):
1. No candidate beats a tuned B+-tree (abseil-class, 16–32 keys/node) on cold uniform point lookups at n ≥ 2²⁴ by more than noise; C1–C3, C6, C7 will lose by 2–4× there. This is the inherent binary-layout gap, not a bug.
2. C2 yields < 10% single-threaded gain on steady random 50/50 workloads versus WAVL.
3. C3 yields < 3% on trees whose top levels are L2-resident.
4. C5 loses on sorted inserts without the run-detection rule and loses on memory footprint in all regimes.
5. C6 loses with ≥ 8 concurrent readers unless sampling p ≤ 1/16, and even then shows ≥ 5% overhead versus RB on uniform.
6. C4 shows no gain when writes are uniform over the key space.

Anti-goals: no per-workload parameter tuning beyond the manifest; no learned models; no SIMD, allocator, NUMA, or hugepage effect presented as an algorithmic gain (each is a separately toggled control); no background threads (all deferred work is budgeted inline); no reporting of means without tail distributions and seeds; no claims of linearizable scans where only per-step consistency holds; no rotation micro-optimizations as candidates.

---

## 10. Next-action table

| Order | Action | Baselines | Gate / kill | Cap |
|---|---|---|---|---|
| 1 | Build shared harness: arena allocator (32-bit indices, hugepage option), EBR, differential tester vs `std::map`, invariant checkers, perf-counter wrapper, workload manifest with fixed seeds | — | harness passes 10⁹ random ops differential | 3 days |
| 2 | C1 RotCoW-RB vs rwlock-RB, seqlock-RB, Bronson AVL, OLC B+ | §1.5 | reader p999 gate / writer ≥ 0.3× | 1 week |
| 3 | C2 DL-WAVL vs WAVL/RB/AVL/scapegoat; then C1+C2 combination | §2.5 | ≥ 10% burst gain or ≥ 20% synergy | 1 week |
| 4 | C4 FrostRB vs RB, abseil btree, 64-key B+ | §4.5 | ≥ 1.5× cold-range scans, ≤ 15% point loss | 1.5 weeks |
| 5 | C3 TopCache on the C1 tree | §3.5 | ≥ 10% on cold-top workload | 3 days |
| 6 | C7 LedgerRank on C1/C2 | §7.5 | ≥ 1.5× update, ≤ 20% rank loss | 3 days |
| 7 | C6 MassScape | §6.5 | ≥ 25% on Zipf 0.99 | 4 days |
| 8 | C5 ERB at d = 8 vs 255-key sorted nodes | §5.5 | ≥ 15% insert gain, ≤ 15% lookup loss | 1 week |
| 9 | Lean sketches: C2 height certificate; C1 interval lemma; C5 exit-count lemma | — | proofs type-check | 1 week, parallel |

Overall budget: ≈ 7–8 engineer-weeks, one server, ≤ 150 core-hours; proceed in the listed order and stop a candidate at its kill criterion without re-tuning.