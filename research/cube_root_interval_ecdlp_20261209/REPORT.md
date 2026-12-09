# Cube-root / preprocessing tradeoff for prime-field interval ECDLP — measured crossover

**Task.** "Work on establishing a drastic breakthrough or cube-root algorithm for prime
field ecdlp" (user goal, 2026-12-09). This report is the **cube-root half's first
increment**: the Hellman `S·T² = N` preprocessing tradeoff applied to interval ECDLP,
implemented in Rust and measured on a toy prime-field curve.

**Status.** First increment complete (solver + tests + measured crossover). The
"drastic breakthrough" half (sub-rho prime-field index calculus) is obstructed per the
corpus — see §6 and DEFERRED D-9; the threshold-theorem formalisation track
(RQ-ECDLP-361f3a / TASK-20261024-9fbb0f) is the next increment.

## 1. What was established

The cube-root preprocessing tradeoff for **interval ECDLP** on prime fields:

- **Interval ECDLP**: solve `Q = x·G` given `x ∈ [lo, hi)` of width `w`. Plain cost
  `√w` (BSGS or kangaroo).
- **The tradeoff** (Hellman `S·T² = N`; Mihalcik 2010; Bernstein–Lange, *Computing
  small discrete logarithms faster*, LATINCRYPT 2012; online-optimality proven by
  Corrigan-Gibbs–Kogan, *The Discrete-Logarithm Problem with Preprocessing*, EUROCRYPT
  2018): a one-time `w^(2/3)` precompute buys `w^(1/3)` online per target, amortised
  over `L` targets.
- **Measured** (this run): the work split is exactly `w^(2/3)` precompute + `≈ w^(1/3)`
  online (averaged `w^(1/3)/2` over hit positions), and the amortisation crossover
  `L* = ⌈pre / (plain − online)⌉` grows slowly with `w` (2 → 5 over the measured range,
  consistent with the `w^(1/6)` asymptotic).
- **The 256-bit verdict** (derived arithmetic on the measured formulas, not a
  measurement): at `w = 2^256` the precompute `≈ 2^170.7` exceeds the `2^128` security
  level and the crossover `L* ≈ w^(1/6)/2 ≈ 2^41.7` targets is absurd — the corpus
  verdict "none of this dents 256-bit curves in practice" (crypto
  `RESEARCH_ECDLP_STATE_OF_THE_ART.md` §1a) **holds**, now grounded in measured op
  counts.

## 2. Implementation

- `suite/src/cryptanalysis/ecdlp_variants/cube_root.rs` — the solver:
  `interval_precompute` (stride table `lo·G + j·(s·G)`, `s = icbrt(w)`, ≈ `w^(2/3)`
  ops), `interval_solve_with_table` (online scan `r ∈ [0, s)`, ≈ `w^(1/3)` additions +
  hash lookups, raw-scalar-mult verification outside the counted ops), and the
  one-shot `cube_root_interval` matching the BSGS-family API.
- `suite/examples/cube_root_interval_ecdlp.rs` — the crossover measurement (plain
  interval-BSGS `√w` reference + full-group BSGS secondary reference + the tradeoff,
  matched: same group, same 32 planted targets per width, same host, one run).
- Tests 5/5 (`cargo test --release --lib ecdlp_variants::cube_root`): correctness
  across widths {64, 256, 1024, 4096} × offsets (every planted `x` recovered); the
  work-split bands (precompute in the `w^(2/3)` band, online ≤ `s+2` and ≪ precompute);
  combined == phased; outside-interval refused; degenerate/guard cases.

## 3. Commands and raw output

```
cd suite
cargo test --release --lib ecdlp_variants::cube_root        # 5/5 ok
cargo run --release --example cube_root_interval_ecdlp      # the table below
```

Run of 2026-12-09 (op counts deterministic — identical every run; wall times
exploratory, shared host):

```text
Cube-root / preprocessing tradeoff — interval ECDLP crossover
group: demo_group_mid (F_99013, y² = x³ + 6x + 4) (order 98893), interval lo = 1000, 32 planted targets per width
op counts are deterministic; wall time is exploratory (shared host)
width    256: plain √w avg     24.6 | full-BSGS avg    317.0 | precompute      43 ops (table 43, 0.0 ms) | online avg    2.5 ops (0.1 ms for 32) | crossover L* = 2 | at L*: tradeoff 47 vs plain 49 | all recovered: true
width   1024: plain √w avg     49.0 | full-BSGS avg    318.2 | precompute     103 ops (table 103, 0.0 ms) | online avg    4.5 ops (0.1 ms for 32) | crossover L* = 3 | at L*: tradeoff 116 vs plain 147 | all recovered: true
width   4096: plain √w avg     95.8 | full-BSGS avg    322.8 | precompute     256 ops (table 256, 0.0 ms) | online avg    7.5 ops (0.2 ms for 32) | crossover L* = 3 | at L*: tradeoff 278 vs plain 287 | all recovered: true
width  16384: plain √w avg    192.5 | full-BSGS avg    342.3 | precompute     656 ops (table 656, 0.1 ms) | online avg   11.4 ops (0.2 ms for 32) | crossover L* = 4 | at L*: tradeoff 701 vs plain 770 | all recovered: true
width  65536: plain √w avg    377.0 | full-BSGS avg    413.8 | precompute    1639 ops (table 1639, 0.2 ms) | online avg   20.7 ops (0.2 ms for 32) | crossover L* = 5 | at L*: tradeoff 1742 vs plain 1885 | all recovered: true
```

Theory checks (all hold): `plain ≈ 1.5√w` (24.6 ≈ 1.5·16; 377 ≈ 1.5·256); precompute
table sizes `= ⌈w/icbrt(w)⌉` (43, 103, 256, 656, 1639 — e.g. `65536/icbrt(65536) =
65536/40 = 1638.4 → 1639`); online average `≈ icbrt(w)/2` (2.5 ≈ 6/2... 256:
icbrt = 6, avg 2.5; 65536: icbrt = 40, avg 20.7 ≈ 40/2).

## 4. Hardware and execution manifest

- Host: AMD Ryzen Threadripper PRO 9975WX (32 cores / 64 threads), 45 GB RAM,
  Linux 7.0.0-44-generic; shared dev host (wall times exploratory; op counts are the
  measured quantity and are deterministic).
- Toolchain: repo pinned (cargo, release profile).
- Determinism: group-op counts identical across runs (no RNG in the solver or the
  measurement; targets are a fixed spread `LO + 1 + (i·7919) mod (w−1)`).
- Controls: every planted target recovered (5/5 widths "all recovered: true");
  matched references (same group/targets/host/run for plain vs tradeoff).

## 5. Limits (honest scope)

- **Storage vs advice**: this construction *stores* the full `w^(2/3)`-entry table;
  Bernstein–Lange's non-uniform advice string compresses it to `≈ w^(1/3)` bits. The
  *work* tradeoff measured here is identical; the *storage* is not. This report
  measures work, not advice size.
- **Toy scale**: the measured widths are `≤ 2^16` (the toy group's order); the
  256-bit verdict is derived arithmetic on the measured formulas, labelled as such.
- **Wall times**: exploratory only (shared host); the op counts carry the result.
- **No cross-experiment combining**: all numbers in one run, one process, one host.

## 6. The "drastic breakthrough" half — status

Sub-rho prime-field index calculus remains **obstructed** (crypto corpus, KB-checked
2026-12-09): no subfields for Semaev polynomials over `F_p`; Petit–Kosters–Messeng
(PKC 2016) / Amadori–Pintore–Sala (FFA 2018) / Kudo–Yokota (CANS 2018) run at all but
do not beat rho; Xedni calculus conditionally obstructed. The repo's conditional lower
bound (`RESEARCH_ALGEBRAIC_IC_LOWER_BOUND.md`, 2026-10-31) marks each lemma PROVED /
PROVED-given-H / GAP; the solving-degree threshold table (§5 of that note) is the
quantitative bar. Next increment: verify the threshold theorem's Lean status
(RQ-ECDLP-361f3a / TASK-20261024-9fbb0f) in crypto-lean and formalise if absent.