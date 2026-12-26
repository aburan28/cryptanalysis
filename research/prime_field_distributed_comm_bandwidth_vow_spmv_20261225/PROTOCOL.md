# Protocol: Distributed Prime-Field `E(F_p)` Communication Bandwidth, RAM Footprint & `M * T` Cost — `vOW` vs Sharded `BSGS` vs `m = 2` Index Calculus `SpMV` (`PRIME-DISTRIBUTED-COMMUNICATION-BANDWIDTH-VOW-SPMV-20261225`)

- **Study ID:** `PRIME-DISTRIBUTED-COMMUNICATION-BANDWIDTH-VOW-SPMV-20261225`
- **Expspec ID:** `EXP-PDCB-001`
- **Branch:** `research/prime-distributed-comm-bandwidth-vow-spmv-20261225`
- **Base Commit:** `0f676a3436`
- **Status:** Pre-registered before implementation or measurement.
- **Seed Manifest:** `SEEDS.json` (immutable after Commit 1; PRNG `splitmix64-v1`).
- **Evidence Hygiene:** Every empirical count, ratio, exponent, or finding in prose is tagged `[pcc:unverified]`. Zero `PCC-*` claims are minted.
- **Implementation Policy:** Zero-dependency `#![forbid(unsafe_code)]` Rust crate (`native/`) and zero-dependency core Lean 4 (`lean/`, `leanprover/lean4:v4.34.1`, `0 sorry`, `0` custom axioms), public synthetic prime-order curves only.

## 1. Core Scientific Question

Real-world prime-field $E(\mathbb{F}_p)$ discrete-logarithm cryptanalysis executes across $P$ distributed hardware nodes where **inter-node communication bandwidth $B_{\text{net}}$, aggregate DRAM/SRAM footprint $M_{\text{agg}}$, and Bernstein–Wiener $M \cdot T$ / $P \cdot T$ cost** dominate over raw single-core flops. We quantify via an exact zero-dependency $P$-node distributed execution and network-accounting simulator ($P \in \{1, 4, 16, 64\}$ on live verified cold prime-order $E(\mathbb{F}_p)$ solves across `12..20b`):

- **Q1 (Panel 1 — Exact $P$-Node Simulator Calibration):** Across $P \in \{1, 4, 16, 64\}$, do `dist_vow_dp` (`14..20b`), `dist_bsgs` (`14..20b`), and `dist_ic_m2_spmv` (`12..18b`) achieve `100%` exact verified `[k_rec]G == Q` key recovery while reproducing exact parallel work conservation ($P \cdot T_{\text{par}}(P) \ge \Omega(\sqrt{N})$), near-linear `vOW` parallel latency speedup ($T(P) \sim T(1)/P$, slope $\approx -1.00$ in $\log_2 P$), `O(\theta \sqrt{N})` `vOW` network bytes (`>> 10x..100x` less than `BSGS`), and exact $(P - 1)/P$ remote-shard traffic fractions for sharded `BSGS` and `P`-shard Wiedemann `SpMV` `[pcc:unverified]`?
- **Q2 (Panel 2 — Head-to-Head 4-Metric Dominance Audit across `12..20b`):** Comparing `dist_vow_dp`, `dist_bsgs`, and `dist_ic_m2_spmv` at $P \in \{16, 64\}$ across `12..18b` (and `dist_vow_dp` vs `dist_bsgs` through `20b`), what are the exact OLS scaling exponents in $\log_2 N$ (with `95%` CIs) for (a) total work $P \cdot T(P)$, (b) aggregate peak RAM $M_{\text{agg}}$, (c) cross-node network bytes $B_{\text{net}}$, and (d) Bernstein–Wiener $M \cdot T$ cost? Does `dist_vow_dp` dominate `dist_bsgs` by `>> 10x..1,000x` in BOTH $M_{\text{agg}}$ and $B_{\text{net}}$ (while matching $O(\sqrt{N})$ work) and dominate `dist_ic_m2_spmv` by `>> 50x..10,000x` across ALL FOUR axes simultaneously as `dist_ic_m2_spmv` $B_{\text{net}}$ explodes as $\Omega(|B|^2) = \Omega(N^{2/3..1.0})$ `[pcc:unverified]`?
- **Q3 (Panel 3 — Cryptographic-Scale `64..256b`, $P = 2^{20}$ Extrapolation & $\mathbb{F}_p^*$ $L_p[1/2]$ Contrast + Lean 4 Formalization):** Extrapolating Panel 2's calibrated constants to `64..256b` at $P = 2^{20}$ nodes, why does $\mathbb{F}_p^*$ distributed $L_p[1/2]$ `SpMV` keep communication strictly below $\sqrt{p}$ at cryptographic scale while prime-order $E(\mathbb{F}_p)$ `m = 2` IC blows past `vOW`'s bandwidth by `> 2^{40}..2^{80}x` at `256b` even under an idealized 2D-mesh $O(|B|^2/\sqrt{P})$ topology? And can we prove `>= 65` constructive theorems (`0 sorry`, `0` custom axioms) in zero-dep core Lean 4 (`v4.34.1`) certifying work conservation, DP bandwidth reduction, $(P - 1)/P$ remote sharding, Wiedemann $\Omega(|B|^2)$ communication floor, $M \cdot T$ dominance ($O(\sqrt{N})$ vs $O(N)$ vs $\Omega(N^{4/3})$), and `256b` numerical separation witnesses `[pcc:unverified]`?

## 2. Shared Cost, Memory, and Network Accounting Model

Every solver executes inside the exact same deterministic zero-dependency $P$-node simulator (`#![forbid(unsafe_code)]`) over prime-order short-Weierstrass curves $E/\mathbb{F}_p: y^2 = x^3 + A x + B$ ($N = \#E(\mathbb{F}_p)$ strictly prime, $4A^3 + 27B^2 \not\equiv 0 \pmod p$, $j(E) \notin \{0, 1728\}$, cold targets $Q = [k_{\text{secret}}]G$ with $k_{\text{secret}} \in [2, N-2]$).

- **Operation Cost (`ops30`):** Affine $\mathbb{F}_p$ group addition/doubling costs exact counted `fmul + 30 * finv` (standard $I = 30 M$ prime-field metric); scalar $\mathbb{F}_N$ `SpMV` multiply-accumulate costs `1 ops30` (1 modular multiplication). Both raw `ec_ops`, `spmv_ops`, and unified `ops30` are recorded.
- **Parallel Critical-Path Latency $T_{\text{par}}(P)$ & Total Work $W_{\text{total}}$:** Per-node work $w_0, \dots, w_{P-1}$ is tracked exactly for every simulated parallel phase. Critical-path latency is $T_{\text{par}}(P) = \sum_{\text{phases}} \max_{p < P} w_{p,\text{phase}}$, and total work is $W_{\text{total}} = P \cdot T_{\text{par}}(P)$ (accounting for synchronous barriers, matching strict work conservation $P \cdot T_{\text{par}}(P) \ge \sum_p w_p$).
- **Aggregate Peak RAM $M_{\text{agg}}$:** Uniform `24 B/entry` for all hash-table records (`vOW` DP entries `(x, a, b)`, `BSGS` baby-step entries `(x, j)`, `IC` factor-base index entries), plus exact working-set storage for `IC` factor-base coordinates (`16 B/pt`), raw relation buffer (`32 B/rel`), CSR sparse matrix (`16 B/nnz + 8 B/row`), and Wiedemann Krylov / Berlekamp–Massey vectors (`8 B/scalar`).
- **Cross-Node Network Traffic $B_{\text{net}}$:** Uniform `24 B/msg` for every inter-node packet where destination shard `shard(dst) != src_node`. Local accesses (`shard(dst) == src_node`) incur `0 B`.
- **Bernstein–Wiener $M \cdot T$ Cost:** $M \cdot T = M_{\text{agg}} \cdot T_{\text{par}}(P)$ (in `byte * ops30`), plus $M_{\text{agg}} \cdot W_{\text{total}}$ recorded in JSON.

## 3. Three Distributed Solvers Evaluated

1. **`dist_vow_dp` ($P$-Node `<-1>`-Quotient `W = 16` `vOW` with DP Density $\theta = 2^{-d}$):**
   - Runs $P$ concurrent cycle-free `<-1>`-quotient `W = 16` adding walks (canonical $y \le (p-1)/2$, deterministic 2-cycle avoidance via step-index perturbation/doubling fallback depending strictly on $x(P)$).
   - DP predicate: `x & ((1 << d) - 1) == 0`, with bitmask width $d(b, P) = \max(2, \min(\lfloor b/2 \rfloor - 1, \lfloor b/2 \rfloor - \log_2 P))$ so that $\theta = 2^{-d} \approx P / \sqrt{N}$ (and `1/\theta <= sqrt(N)/2` at $P = 1$ to prevent DP-less loops).
   - Non-DP steps emit **zero** network messages (`0 B`). Only DP hits are routed to shard `hash(x) % P` (`1` packet = `24 B` iff `shard != node`).
   - On collision between distinct linear combinations $(a_1, b_1)$ and $(a_2, b_2)$ at the same canonical abscissa, recover $k_{\text{rec}} = (a_1 - a_2)(b_2 - b_1)^{-1} \bmod N$ (checking both $\pm$ signs on the `<-1>` quotient) and verify `[k_rec]G == Q`.
2. **`dist_bsgs` ($P$-Node Sharded `BSGS`):**
   - $B = \lceil \sqrt{N} \rceil$, $M = \lceil N / B \rceil$.
   - Phase 1: Each node computes $B/P$ baby steps $[j]G$ and sends `(x([j]G), j)` to owning shard `hash(x) % P` (`1` packet = `24 B` if remote).
   - Phase 2: Each node advances its disjoint giant-step stride $Q - [i B]G$ in lockstep rounds, querying owning shard `hash(x) % P` (`2` packets = `48 B` for synchronous request+reply RPC if remote; one-way `24 B` lower bound also logged), stopping globally on first verified match `[k_rec]G == Q`.
3. **`dist_ic_m2_spmv` ($P$-Node `m = 2` Prime-Field Index Calculus + `P`-Shard Distributed Sparse Wiedemann `SpMV mod N`):**
   - Factor base $\mathcal{F} = \{P_0, \dots, P_{|B|-1}\}$ of size $|B| = \max(32, \lceil 4.0 \cdot N^{1/3} \rceil)$ consisting of the smallest $|B|$ canonical abscissas on $E(\mathbb{F}_p)$.
   - Phase 1 (Parallel Relation Harvesting): All $P$ nodes hold $\mathcal{F}$ locally and independently sample random $R = [a]G + [b]Q$, probing $R \pm P_i \in \mathcal{F}$ (using batched Montgomery inversion for fast live execution while counting exact `ops30` per curve addition). Found weight-2 relations $aG + bQ = s_1 P_i + s_2 P_j$ are sent (`24 B/msg`) to coordinator shard `0` until a signed-graphic matroid basis of size $n$ (spanning unicyclic forest with unbalanced cycles, guaranteed nonsingular over $\mathbb{F}_N$ for odd prime $N$) plus a closing relation $r_*$ on those $n$ active columns is obtained.
   - Phase 2 (Distributed `P`-Shard Sparse Wiedemann `SpMV mod N`): Distribute the left-preconditioned $n \times n$ sparse matrix $M = D A^T$ across $P$ shards (`row % P`). Run Pass 1 (`2n` iterations of `y_{t+1} = M y_t mod N`, counting exact `(P - 1)/P` cross-shard halo messages at `24 B/msg` per cross-shard nonzero entry per iteration plus `P - 1` dot-product reduce messages), Berlekamp–Massey over $\mathbb{F}_N$ for the minimal polynomial $f(X)$, and Pass 2 (`d - 1` Horner `SpMV` iterations) to recover $u = (A^T)^{-1} c \pmod N$, verify $A^T u \equiv c \pmod N$, compute $k_{\text{rec}}$, and verify `[k_rec]G == Q`.

## 4. Panels & Statistical Methods

- **Panel 1:** `8` prime-order curves (`14..20b`, 2 per bit-length `14, 16, 18, 20`) for `dist_vow_dp` (`4` cold targets/curve/P = `128` solves) and `dist_bsgs` (`1` target/curve/P = `32` solves), plus `8` prime-order curves (`12..18b`, 2 per bit-length `12, 14, 16, 18`) for `dist_ic_m2_spmv` (`32` solves), all across $P \in \{1, 4, 16, 64\}$. Fit OLS $\log_2 T_{\text{par}}(P)$ vs $\log_2 P$ and check exact remote-shard fraction against $(P-1)/P$.
- **Panel 2:** `18` fresh prime-order curves (`12..20b`, 2 per bit-length `12..20`) at $P \in \{16, 64\}$: `dist_vow_dp` (`144` solves across `12..20b`), `dist_bsgs` (`36` solves across `12..20b`), and `dist_ic_m2_spmv` (`28` solves across `12..18b`). Fit exact OLS log-log scaling slopes in $\log_2 N$ with `95%` Student-$t$ CIs for `Work`, `RAM`, `B_net`, and `M * T`, and compute head-to-head dominance ratios at `18b` and `20b`.
- **Panel 3:** Calibrated cryptographic-scale (`64, 96, 128, 160, 192, 224, 256` bits, $P = 2^{20}$ nodes) extrapolation comparing `E(F_p)` `dist_vow_dp`, `E(F_p)` `dist_bsgs`, `E(F_p)` `dist_ic_m2_spmv` (random-shard `O(|B|^2)` and 2D-mesh `O(|B|^2/\sqrt{P})`), and $\mathbb{F}_p^*$ distributed $L_p[1/2]$ `SpMV`.
- **Lean 4 Formalization:** `lean/DistributedCommBandwidthVowSpmv.lean` (`leanprover/lean4:v4.34.1`, zero deps, `>= 65` constructive proved theorems, `0 sorry`, `0` custom axioms, `lake build < 15 s`).

## 5. Invalidating & Censoring Conditions

- Any failed `[k_rec]G == Q` verification across any solver or panel invalidates the run.
- Any Wiedemann solution failing $A^T u \equiv c \pmod N$ or any curve failing prime-order verification invalidates the run.
- Any `sorry`, custom `axiom`, or `native_decide` in `lean/DistributedCommBandwidthVowSpmv.lean` invalidates the formalization.
- Clean-tree `benchrec` wall time must remain strictly `< 20 s`.
