# Mythos 5.1 max review — compact source pack

**Assessment date:** 2026-12-17. Primary papers and maintainer documentation are prioritized. Performance numbers below are **author-reported results for the stated protocol**, not portable rankings. Recent 2026 results should be treated as not yet independently replicated unless explicitly noted.

## 1. LSM-trees, filters, KV separation, learned structures

### Compaction and amplification fundamentals

- **O’Neil et al., “The Log-Structured Merge-Tree (LSM-tree)” (1996)** — original C0/C1 merge structure and I/O batching model. Its disk-based cost model predates flash, PMem, and modern filters.  
  https://doi.org/10.1007/BF00269268

- **Dayan et al., “Monkey: Optimal Navigable Key-Value Store” (SIGMOD 2017)** — formalizes lookup/update/memory trade-offs; allocates filter false-positive rates nonuniformly by level to minimize their sum. Particularly relevant to zero-result point lookups and worst-case I/O models.  
  https://doi.org/10.1145/3035918.3064054

- **Dayan & Idreos, “Dostoevsky” (SIGMOD 2018)** — Lazy Leveling and Fluid LSM-tree; primary source for jointly reasoning about update cost, point/range lookup cost, and space amplification.  
  https://doi.org/10.1145/3183713.3196927

- **Raju et al., “PebblesDB” (SOSP 2017)** — fragmented LSM-tree and guards, aimed at reducing compaction write amplification while controlling read cost.  
  https://doi.org/10.1145/3132747.3132765

- **Official RocksDB compaction semantics:**  
  [Leveled](https://github.com/meta/rocksdb/wiki/Leveled-Compaction), [Universal/tiered](https://github.com/meta/rocksdb/wiki/Universal-Compaction), [FIFO](https://github.com/meta/rocksdb/wiki/FIFO-compaction-style).  
  Universal explicitly targets lower write amplification at read/space cost; full compaction can temporarily require approximately twice the database space. Dynamic level sizing has been the leveled default since 8.4. FIFO reclaims whole files and is appropriate only for particular expiry/size-budget workloads.

- **Balmau et al., “SILK” (ATC 2019)** — I/O scheduling for flush/compaction interference and tail latency. The often-quoted “up to two orders of magnitude” result concerns **99th-percentile latency** under its Nutanix/synthetic protocols, not a universal throughput improvement.  
  https://www.usenix.org/conference/atc19/presentation/balmau

### Bloom and related filters

- **Original and major alternatives:**  
  [Bloom, 1970](https://doi.org/10.1145/362686.362692); [Cuckoo filters, CoNEXT 2014](https://doi.org/10.1145/2674005.2674994); [Xor filters, JEA 2020](https://doi.org/10.1145/3376122); [Ribbon preprint, 2021](https://arxiv.org/abs/2103.02515), with the expanded **JACM version published in 2026**: https://doi.org/10.1145/3785417.  
  Cuckoo supports deletion; ordinary Xor/Ribbon constructions target static sets and fit naturally with immutable SSTs. Construction cost, memory, query cost, and false-positive rate must be compared together.

- **Official RocksDB filter documentation:** [Bloom/full/partitioned filters](https://github.com/meta/rocksdb/wiki/RocksDB-Bloom-Filter) and [Ribbon engineering rationale](https://rocksdb.org/blog/2021/12/29/ribbon-filter.html).  
  RocksDB reports roughly 30% space savings for 3–4× filter CPU for its Ribbon implementation and recommends a Bloom/Ribbon hybrid by data lifetime. These are implementation-specific figures, not asymptotic guarantees.

- **Mitzenmacher, “A Model for Learned Bloom Filters, and Optimizing by Sandwiching” (NeurIPS 2018)** — model size must be included, and learned-filter false-positive rate is **query-distribution dependent**, unlike the usual random-hash Bloom analysis.  
  https://proceedings.neurips.cc/paper/2018/hash/0f49c89d1e7298bb9930789c8ed59d48-Abstract.html

### KV separation

- **Lu et al., “WiscKey” (FAST 2016)** — original SSD-conscious key/value separation paper, including garbage collection, recovery, range-query parallelism, and read/write/space amplification trade-offs.  
  https://www.usenix.org/conference/fast16/technical-sessions/presentation/lu  
  **Protocol:** two Xeon E5-2667 v2 CPUs, 64 GB RAM, 500 GB Samsung 840 EVO, Linux 3.14/ext4; 100 GB loads, 16-byte keys, varying value sizes. Crucially, its **sequential load caused no compaction**, so it cannot substantiate compaction-heavy conclusions.

- **Official integrated BlobDB documentation** — production API, consistency model, blob GC, and RocksDB’s write-amplification definition: flush+compaction SST/blob writes divided by flush writes.  
  https://rocksdb.org/blog/2021/05/26/integrated-blob-db.html

### Learned indexes

- **Foundational papers:**  
  [Kraska et al., “The Case for Learned Index Structures”](https://doi.org/10.1145/3183713.3196909); [ALEX](https://doi.org/10.1145/3318464.3380606); [PGM-index](https://doi.org/10.14778/3407790.3407835).  
  These establish model-based positioning, updatable gapped layouts, and provable-error dynamic indexes respectively; none alone establishes superiority for every update-heavy or concurrent workload.

- **Dai et al., “From WiscKey to Bourbon” (OSDI 2020)** — per-SST greedy PLR with cost-benefit decisions about when learning is worthwhile.  
  https://www.usenix.org/conference/osdi20/presentation/dai  
  **Protocol:** 20-core Xeon E5-2660, 160 GB RAM, 480 GB SATA SSD; 16-byte keys, 64-byte values, normally 10M operations. The headline 1.23–1.78× lookup result uses **prebuilt models and no writes**; YCSB mixed-workload results are reported separately.

- **Wongkham et al., “Are Updatable Learned Indexes Ready?” (PVLDB 2022)** — strong comparison/benchmark source, including concurrency and data-hardness effects.  
  https://doi.org/10.14778/3551793.3551848  
  **Protocol:** usually 200M 8-byte keys plus 8-byte payloads; read-only through write-only mixes; three repetitions; four 24-core Xeon Platinum 8268 CPUs, 768 GB RAM, hyperthreading disabled by default.

### NVMe and persistent memory

- **Chen et al., “SpanDB” (FAST 2021)** — SPDK parallel WAL and placement of upper LSM levels on a small fast NVMe device, with bulk data on cheaper storage.  
  https://www.usenix.org/conference/fast21/presentation/chen-hao  
  **Protocol:** dual 20-core Xeon Gold 6248, 256 GB RAM; Intel S4510 SATA, P4510/P4610 NVMe, and Optane P4800X; 512 GB database, 1 KB KV items, 20M requests after 30% warmup. Baseline was RocksDB 6.5.1 with the same device pairs; results should not be transferred to unrelated single-device configurations.

- **Yao et al., “MatrixKV” (ATC 2020)** — fine-grained L0→L1 column compaction and a matrix container in PMem.  
  https://www.usenix.org/conference/atc20/presentation/yao  
  **Protocol:** two 24-core 2.2 GHz processors, 32 GB RAM, two 128 GB Intel Optane DC PMMs, 800 GB Intel SSD; normally 80 GB data, 16-byte keys, 4 KB values. This is **real Optane DC PMM evidence**.

- **SLM-DB (FAST 2019)** is frequently cited as PMem evidence, but its PM was **DRAM-emulated**, with 500 ns added write latency and no extra read latency or bandwidth restriction. Use MatrixKV or another real-device study for hardware claims.  
  https://www.usenix.org/conference/fast19/presentation/kaiyrakhmet

## 2. Notable 2026 LSM updates

- **Hombal et al., “Disk-Based LSMs: An Unexpectedly Good Index for Partly Coherent CXL Memory” / Prism (SOSP 2026)** — three-tier LSM-like index designed to limit the updatable/coherence surface. It deliberately omits Bloom filters because SST ART-index accesses and filter probes have comparable memory costs in that setting.  
  https://doi.org/10.1145/3830418.3843886  
  **Important uncertainty:** this was **not a physical multi-host CXL 3.0 test**. A four-socket Xeon Gold 6418H machine emulated shared CXL memory with one 64 GB NUMA node; three other nodes supplied 24 physical cores each, and uncore throttling emulated latency. YCSB and Twitter traces were evaluated; skew and write ratio materially changed results.

- **Zhao et al., “Rethinking Learned Index and LSM-tree Integration” / Wild Turkey (PVLDB 2026)** — level-aware SST sizing plus RL-tuned model error bounds.  
  https://doi.org/10.14778/3836663.3836671  
  **Protocol:** i7-12700K, 64 GB DDR4; Samsung 860 PRO SATA, 980 PRO NVMe, and Optane 900P; 50M-pair load then 10M YCSB operations; microbenchmarks used 64M pairs with 16-byte keys/100-byte values. A useful counterexample to “fewer compactions means lower WA”: the paper reports **78.4% fewer compactions but WA increasing from 6.03 to 6.64** in one OSM comparison.

- **“Evaluating Learned Indexes in LSM-tree Systems” (EDBT 2026)** — unified LevelDB comparison of ten learned-index designs, useful as a benchmark rather than a new optimization claim.  
  https://www.openproceedings.org/2026/conf/edbt/paper-111.pdf  
  **Protocol:** i9-13900K, 128 GB RAM, 2 TB NVMe; leveling, size ratio 10, 10 bits/key Bloom filter; YCSB-generated 24-byte keys/1000-byte values and datasets exceeding 100M entries/100 GiB. Learning overhead reached 80% for data-unclustered indexes on small entries—materially qualifying claims that model training is negligible.

- **Wang et al., “Kirin” (PVLDB 2026)** — learned compaction with host/computational-storage cooperation, evaluated on **DaisyPlus OpenSSD**, not commodity NVMe.  
  https://doi.org/10.14778/3819518.3819529

- **Official RocksDB 11.0-era changes:**  
  [Blob Direct Write/partitioning](https://rocksdb.org/blog/2026/06/20/blob-direct-write-partitioned-blob-files.html), [FIFO KV-ratio compaction](https://rocksdb.org/blog/2026/06/20/fifo-kv-ratio-compaction.html), and [SST interpolation search](https://rocksdb.org/blog/2026/05/04/interpolation-search.html).  
  **Caveats:** Blob Direct Write v1 cannot recover active direct-write state through WAL replay alone; KV-ratio compaction is specifically for BlobDB-heavy FIFO/TTL workloads. The interpolation-search post reports +9.2% for a forced single-level, near-uniform workload but **does not disclose hardware or repetition count**, so that number is uncertain outside its setup.

## 3. Red-black trees and related balanced BSTs

- **Foundations:**  
  [Guibas & Sedgewick, “A Dichromatic Framework for Balanced Trees”](https://doi.org/10.1109/SFCS.1978.3); [Adelson-Velsky & Landis original AVL record](https://www.mathnet.ru/php/archive.phtml?jrnid=dan&option_lang=eng&paperid=26964&wshow=paper); [Haeupler, Sen & Tarjan, “Rank-Balanced Trees”](https://doi.org/10.1145/2689412).  
  The last is the best primary comparison of AVL, red-black, and WAVL invariants: WAVL deletion needs at most two rotations, and its height bound is never worse than red-black’s. These are theoretical guarantees, not evidence that one implementation always wins in wall time.

- **Cache/layout:** Chilimbi, Hill & Larus, **“Cache-Conscious Structure Layout” (PLDI 1999)** — subtree clustering, cache coloring, `ccmorph`, and `ccmalloc`.  
  https://doi.org/10.1145/301618.301633  
  **Protocol:** 2,097,151 keys occupying 40 MB, 40× L2 size, random searches. It explicitly had **no insertions/deletions**. Static clustered trees outperformed B-trees by about 1.5× in that experiment, but the authors expected B-trees to fare better under updates; this is not a general RB-vs-B-tree verdict.

- **Allocator sources:** [Evans, jemalloc](https://people.freebsd.org/~jasone/jemalloc/bsdcan2006/jemalloc.pdf) and [Microsoft, mimalloc](https://www.microsoft.com/en-us/research/publication/mimalloc-free-list-sharding-in-action/).  
  These substantiate allocator layout/scalability issues, not an intrinsic RB-tree optimization. Allocation order, size classes, and concurrent reclamation must be controlled in RB benchmarks.

- **Concurrency:** Nurmi & Soisalon-Soininen, **“Chromatic Binary Search Trees”** — relaxed red-black balance with updating separated from gradual rebalancing.  
  https://doi.org/10.1007/BF03036462  
  Adjacent but not interchangeable references are [Bronson et al.’s concurrent relaxed AVL](https://doi.org/10.1145/1693453.1693488) and [Ellen et al.’s nonblocking **unbalanced** BST](https://doi.org/10.1145/1835698.1835736). The latter does not supply red-black balance guarantees.

- **Augmentation:** CLRS’s augmenting-data-structures chapter is the standard order-statistic/interval-tree reference:  
  https://mitpress.mit.edu/9780262046305/introduction-to-algorithms/  
  For current concurrent evidence, **“Concurrent Balanced Augmented Trees” (PPoPP 2026)** presents a lock-free generically augmented balanced tree based on a chromatic implementation:  
  https://doi.org/10.1145/3774934.3786437  
  **Protocol:** four Xeon Platinum 8260 CPUs, 96 cores/192 hyperthreads, 3.7 TB RAM; interleaved NUMA allocation, mimalloc, DEBRA reclamation; 3-second runs averaged over five trials. Results were strongly query-dependent: the augmented tree lost badly on eight-key ranges—about **15× slower than VerlibBtree** in one case—despite large wins for sufficiently large ranges/rank-query mixes.

## 4. B-tree/B+-tree optimization

- **Foundations and broad survey:**  
  [Bayer & McCreight, 1972](https://doi.org/10.1007/BF00269252); [Graefe, “Modern B-Tree Techniques”](https://doi.org/10.1561/1900000028).  
  Graefe is the compact map for page layout, key normalization/truncation, bulk operations, and concurrency.

- **Prefix compression:** Bayer & Unterauer, **“Prefix B-trees” (1977)** — shortest separators and reconstructed prefixes.  
  https://doi.org/10.1145/320521.320530  
  For current engine behavior, [PostgreSQL 19 B-tree documentation](https://www.postgresql.org/docs/current/btree.html) covers suffix truncation, posting-list deduplication, bottom-up deletion, and bulk index construction. Deduplication is lazy on insertion and eager during `CREATE INDEX`/`REINDEX`; unique-index and low-duplicate workloads have different costs.

- **Cache-conscious node layout:** Rao & Ross, **CSB+-trees (SIGMOD 2000)** — child groups reduce pointers and raise fanout while retaining updates.  
  https://doi.org/10.1145/342009.335449  
  **Protocol:** four-byte keys/pointers, 64-byte nodes, 200K-operation tests on UltraSPARC II 296 MHz and Pentium II 333 MHz; a stabilized tree was built from 0.4M bulk-loaded plus 3.6M inserted entries. CSB+ search improvements coexist with higher split/copy costs; the paper explicitly warns that results are compiler/architecture dependent.

- **SIMD and architecture-sensitive layout:** Kim et al., **FAST (SIGMOD 2010)**.  
  https://doi.org/10.1145/1807167.1807206  
  **Protocol:** random 32-bit `(key,RID)` pairs, 64K–64M tuples, quad-core Core i7 and GTX 280. FAST supports updates through buffering and rebuilds, not ordinary inexpensive per-key mutation. The paper shows SIMD helping only after page/cache blocking and software pipelining reduced latency constraints—do not attribute the entire result to SIMD.

- **Bulk loading:** [West, “Postorder B-tree construction”](https://doi.org/10.1145/503720.503785) and [Kim & Won, “Batch-construction of B+-trees”](https://doi.org/10.1145/372202.372329). Rao & Ross also gives a level-by-level contiguous CSB+ bulk build. Sorted-input construction and repeated insertion are distinct workloads.

- **Optimistic/latch-free concurrency:**  
  [Lehman & Yao B-link tree](https://doi.org/10.1145/319628.319663); [Cha et al., OLFIT](https://15721.courses.cs.cmu.edu/spring2016/papers/cha-vldb2001.pdf); [Böttcher et al., Optimistic Lock Coupling](https://sites.computer.org/debull/A19mar/p73.pdf).  
  B-link supplies high keys/right links and constant lock counts; OLFIT adds versioned optimistic node reads; OLC generalizes the optimistic-version technique. Their structural-modification and node-merge assumptions differ.

- **Bw-tree:** Levandoski et al., mapping table, CAS-installed state, delta updates, and cooperative structural modifications.  
  https://doi.org/10.1109/ICDE.2013.6544834  
  The reported Xbox/deduplication/synthetic comparisons against BerkeleyDB are application- and implementation-specific, not a blanket latch-free speedup theorem.

- **Bε-tree:** Brodal & Fagerberg’s original buffered external-memory dictionary establishes the update/query trade-off and matching bounds over substantial parameter ranges.  
  https://cs.au.dk/~gerth/papers/soda03.pdf  
  The later [Bender et al. introduction](https://www3.cs.stonybrook.edu/~bender/newpub/2015-BenderFaJa-login-wods.pdf) is useful for practical message buffers and B-tree/LSM comparisons. Reduced fanout/taller trees and buffered-message handling belong in any point-query comparison.

- **Adjacent alternatives:** [Masstree](https://www.usenix.org/conference/osdi12/technical-sessions/presentation/mao) and [ART](https://db.in.tum.de/~leis/papers/ART.pdf) are primary trie/B+-hybrid and radix alternatives; learned-index sources above provide the learned comparison class.

- **FB+-tree (PVLDB 2025)** — prefix/feature comparison plus optimistic/latch-free updates.  
  https://doi.org/10.14778/3725688.3725691  
  **Protocol:** 100M random 64-bit lookups on a dual-socket 48-core/96-hyperthread server, plus YCSB and string/real-world key sets. The 2.3–3.7× figure is against selected B+-tree baselines at 96 threads, not against ART/Masstree or every B-tree.

- **B<sup>S</sup>-tree (ICDE 2026)** — gapped nodes encoded by duplicated keys, branchless AVX-512 successor search, optional frame-of-reference compression.  
  https://doi.org/10.1109/ICDE65706.2026.00040  
  **Protocol:** i7-11700K, eight cores, 128 GB RAM, AVX-512, Ubuntu 22.04, GCC 13 `-O3 -march=native`. The evaluated index stores **keys only, no record IDs or values**, an important comparability limit.

## 5. Repeated benchmark pitfalls to flag in review

1. **Sequential-load write amplification:** sorted insertion may produce no compaction; WiscKey explicitly notes this. Random/overwrite steady-state results are required for compaction claims.

2. **Incompatible amplification definitions:** RocksDB flush-based WA, device/FTL WA, WiscKey actual/logical space amplification, and Universal’s size-amplification estimator are not interchangeable. Report numerators, denominators, WAL/blob inclusion, and peak temporary space.

3. **Ignoring value size and expiry/GC:** KV-separation gains depend strongly on value size; blob GC changes read/write/space costs. FIFO and 2026 KV-ratio behavior applies only to specific TTL/size-budget workloads.

4. **Throughput without offered load/tails:** SILK, MatrixKV, and Prism are especially sensitive to request rate, skew, and writes. Report p99/p99.9, warmup, arrival process, and whether compaction had reached steady state.

5. **Static versus dynamic tree comparisons:** Chilimbi’s clustered tree had no updates; FAST rebuilds; B<sup>S</sup> stores keys only; ordinary B+/RB implementations support different mutation semantics. These are not like-for-like KV benchmarks.

6. **Learned-index dataset/test leakage:** include model construction/retraining, model memory, inserts, duplicates, and concurrency. For learned filters, do not quote a query-independent FP rate—Mitzenmacher explicitly shows why that is invalid.

7. **Allocator/reclamation confounding:** mimalloc/jemalloc, huge pages, NUMA placement, DEBRA/epoch reclamation, and allocation order can change both throughput and cache layout. They are part of the candidate configuration, not incidental details.

8. **“SIMD speedup” attribution:** disclose ISA, key width, batching, compiler flags, and whether the workload was latency- or compute-bound. FAST shows why SIMD alone is an incomplete explanation.

9. **Emulated hardware presented as measured hardware:** SLM-DB used DRAM-emulated PM; Prism used NUMA/uncore-throttled CXL emulation. Neither establishes performance on physical production PMem/CXL devices.

10. **Measurement/layout bias and min-of-N reporting:** code, stack, heap, and link layout can reverse conclusions even with repeated runs. Primary methodology sources:  
    [Mytkowicz et al., ASPLOS 2009](https://doi.org/10.1145/1508244.1508275) and [Stabilizer, ASPLOS 2013](https://doi.org/10.1145/2451116.2451141).  
    A single binary remains one layout sample; minimum-of-three does not remove that bias. Also pin the workload definition using [YCSB’s original paper](https://doi.org/10.1145/1807128.1807152), since “YCSB-A” alone omits key count, value size, distribution, load phase, and client configuration.

**Currentness caveat:** the 2026 peer-reviewed sources above are real DOI/PVLDB/ACM records, but their performance claims remain recent and largely unreplicated. No production multi-host CXL validation was located in this search; that is a bounded-search statement, not evidence that none exists.
