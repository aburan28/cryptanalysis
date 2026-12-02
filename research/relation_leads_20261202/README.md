# Three relation-finding leads for prime-field ECDLP (REL-LEADS-20261202)

**Date:** 2026-12-02.

**Standing:** every number here is `[pcc:unverified]` and comes from toy or
synthetic parameters. There is no speed claim and no claim about rho.

**Where things are:**
- Frozen protocol, with amendment A1 filed before any measurement:
  [`PROTOCOL.md`](PROTOCOL.md).
- Seeds: [`seed_manifest.json`](seed_manifest.json), policy
  `isogeny-labs/experiment-seeds/v1`, sha256 `da714a77…`.
- PRs: tracking isogeny-labs/cryptanalysis#2226; work #2227; L1 results #2231, #2232 and #2233, plus the PR that adds this section. All but the last are merged.

The owner asked to chase three ideas for index calculus on elliptic curves
over prime fields:

1. relations as **principal divisors**;
2. **lifting points** to another object (Xedni-style) to *find relations*,
   not to solve the ECDLP outright;
3. a **parallel, Pollard-rho-like** process that finds relations.

All three were taken from the lab's prior art to the piece that had never
been measured. Each was decided at a gate frozen before its data.

## Result

| lead | what was new here | verdict | the number | obstruction named |
|---|---|---|---|---|
| L1 principal divisors | The Riemann–Roch norm parametrisation as a *presentation* of the PKM tower system (`rr`, and `rrsub` with E^(0) eliminated). It replaces Semaev's S̃_{m+1}, of degree 2^{m−1}, with m quadrics in the m − 1 coefficients of f ∈ L((m+1)O). | **FAIL** at the frozen gate, for both `rr` and `rrsub`. Each lost rows that raw completed, to a resource limit (gate-reading question in §2). | Paired raw/presentation `max_cols` at m = 2, 3, 4:<br>• rr: 1.57, 1.32, 0.64.<br>• rrsub: 1.83 [1.71, 1.96], 2.42, 1.37.<br>No row is completed at m ≥ 5 in any arm, and neither presentation reaches a larger N than raw.<br>Against the lab's existing sym: rrsub is within 10% (sym/rrsub 1.03–1.09); rr is wider (sym/rr 0.95, 0.58, 0.48). | The width that limits reach is probably not the summation polynomial's. At the largest N reached (m = 2, N = 16), every presentation, sym included, is wider than raw on Kummer and Dickson towers (0.70–0.87). On isogeny towers they are narrower (1.20–1.24). Suspected cause: the shared Graeffe tower levels. rrsub's lost m = 2 rows finish with more memory (diagnostic, §2). Record: [`problems/rr-presentation-narrows-but-does-not-reach.md`](../../problems/rr-presentation-narrows-but-does-not-reach.md). |
| L2 lift for relations | Factor-base-only relations harvested across 12,000 two-point Weierstrass lifts. This is the gap in Theorem X remark (b). | **FAIL as predicted** | Every relation found is a line over Q, i.e. a mod-p line relation. Lifts gave 2 distinct factor-base relations at b ≤ 14 and none at b ≥ 16, against mod-p line ranks of 7–114. Non-collinear relations: 0 (95% upper bound 1.5e-3 per lift). | Theorem X′: lifts only *decode* short relations that already hold mod q. |
| L3 rho for relations | A walk whose steps are factor-base points of *unknown* log, so each collision is a relation among factor-base logs. | **FAIL as predicted** | 576 solves, all verified. Cost over plain rho in the same code is 0.78–0.94·√(r+1). The slope in log(r+1) is 0.46–0.56; the birthday bound predicts 0.5. No r ≥ 1 arm is cheaper than rho at any size. | Generic birthday bound: c relations by collision need √(2cq) points. |

## 1. Prior art read first (three lab surveys, 2026-12-02)

**L1, principal divisors.** The lab had tested this lead's direct forms at
toy size:
- crypto `research/primefield_ic_elliptic_normal_*_20261130`: L(5O) through
  −R with V = μ_n (series 004–017), and the geometric decoder;
- crypto `research/prime31_rr5_quartic_20261122` and
  `research/prime31_rr9_and_closures_20261119`: 9.9·10^8 × rho at M31.

Two background results frame it:
- **The yield identity** (crypto `research/lever2_closure_20261031`). For
  any factor base, the expected number of decompositions of a uniform target
  is #(m-multisets)/|G|. A principal-divisor or algebraic base can lower only
  the *search* cost.
- **No prime-field Gröbner run of this encoding existed.** The `det`
  presentation (workspace `husemoller-lead-assessment-20261128`, KT-002) uses
  the same criterion with per-point unknowns, and is exactness-only. The crypto
  `nagao_relations` work is binary-field and SAT-based. The `remainder_ideal`
  arm (006) never finished.

**L2, lifting.**
- cryptanalysis `research/xedni_*` (nine studies) and crypto
  `research/exotic_ecdlp_20261021/xedni_*`: lift-for-relations was measured
  three times, at about 1.2/p per trial; 83% of successes are lines, and
  66 of 67 plane-cubic relations were collinear before lifting.
- crypto `research/prime_leads_chase_20261113/L4-lifting/PROOF.md`
  (Theorems X and F) bounds relations that involve a masked point.

**L3, rho for relations.** Each of these lands on the generic collision
bound:
- crypto `RESEARCH_RESIDUAL_WALKS.md`: residual walks;
- `fp31` large-prime graphs: 2LP saves 3.5–4.5% with no exponent change;
- multi-log, batch and precomputed rho;
- per-step m = 2 decomposition (`ic bench --targets walk`).

**Sources not reached.** research-kb (no MCP server in this session) and the
lead atlas (crypto-autoresearcher not cloned). These are recorded as gaps.

## 2. L1: the Riemann–Roch presentation of the PKM tower system

**Construction.** A decomposition ΣP_i = −Q is the zero divisor of one
f = φ_top + Σ_{j=1}^{m−1} u_j φ_j + a_0 ∈ L((m+1)O) with f(Q) = 0, where
φ is the Weierstrass basis 1, x, y, x², xy, … and a_0 is linear in u. Write
f = A(X) + B(X)y and take the norm N(f) = A² − B²(X³ + aX + b), which equals
±(X − x_R)·Π(X − x_i). So the elementary symmetric functions e^(0) of the
abscissae are **quadratic** in u, and no summation polynomial is built.

Two presentations use this, both with the symmetrised Graeffe tower of
`sym`:
- `rr` (`rr_system`) keeps the variables E^(0) and imposes the m quadrics;
- `rrsub` (`rrsub_system`, amendment A1) eliminates E^(0), so the first
  level has degree 4 in u.

Exactness tests, all passing:
- planted solutions satisfy every equation, for Kummer, Dickson and
  degree-2 Vélu towers at m = 2..5;
- on 12 small cells, the F_p solution set projected to abscissa multisets
  equals sym's.

### Phase-1 lead sweeps

**Setup.**
- The workspace runner `tools/lead_sweep.py`, registry sha256 `e840213a…`.
- p = 786433, seed 1347112276; Kummer, Dickson and isogeny towers;
  3 planted and 3 random targets per (kind, t); m = 2..9.
- A 60 s budget per row and 3600 s per cell; 2 cells side by side, each
  with a memory ceiling of about 5.9 GiB.
- Pilot binary sha256 `755926f1…`, the same in all three runs.

The gate metric is the paired geometric mean of raw/presentation
`max_cols`, the widest F4 matrix. Above 1 means the presentation is
narrower.

**Verdicts.** These are the runner's `verdict.json` outputs, copied without
re-gating.

| arm | verdict | runner's reason | run |
|---|---|---|---|
| `rr` | **FAIL** | lost 3 m = 3 isogeny t = 4 random rows. Each hit the 60 s row budget; raw completed them. | `runs/LEAD-pkm-rr-presentation-20261202/20261202T055451Z-phase1/` |
| `rrsub` | **FAIL** | lost 3 m = 2 isogeny t = 8 random rows and 3 m = 3 isogeny t = 4 random rows. Both cells were OOM-killed at the per-job ceiling. | `runs/LEAD-pkm-rrsub-presentation-20261202/20261202T090559Z-phase1/` |
| `sym` (reference, not a lead under test) | PASS | narrower than raw at m = 2, 3, 4 with no cell lost; reach gain at m = 4 (N = 12 against raw's 8); m_max = 4 | `runs/LEAD-pkm-sym-reference-20261202/20261202T124117Z-phase1/` |

**Paired `max_cols` ratios, all kinds pooled** (geomean [95% bootstrap],
pairs). From [`l1_rr_presentation/summary_phase1.json`](l1_rr_presentation/summary_phase1.json);
the per-kind table is
[`l1_rr_presentation/table_phase1.md`](l1_rr_presentation/table_phase1.md).
The intervals come from the analysis's own bootstrap stream (`l1-bootstrap`).
The runner's gate intervals in each `verdict.json` and bench record use the
gate seed, so they differ in the second decimal place. Example: raw/rrsub at
m = 2 is [1.712, 1.953] there.

| m | raw/rr | raw/rrsub | raw/sym | sym/rr | sym/rrsub | largest N: raw / rr / rrsub / sym |
|--:|---|---|---|---|---|---|
| 2 | 1.57 [1.44, 1.73] (134) | 1.83 [1.71, 1.96] (131) | 1.66 [1.53, 1.81] (134) | 0.95 [0.93, 0.97] | 1.09 [1.02, 1.17] | 16 / 16 / 16 / 16 |
| 3 | 1.32 [1.18, 1.48] (42) | 2.42 [2.19, 2.71] (42) | 2.17 [1.85, 2.54] (45) | 0.58 [0.54, 0.63] | 1.08 [0.96, 1.20] | 12 / 12 / 12 / 12 |
| 4 | 0.64 [0.50, 0.79] (18) | 1.37 [1.21, 1.58] (18) | 1.34 [0.81, 2.15] (18) | 0.48 [0.30, 0.80] | 1.03 [0.71, 1.54] | 8 / 8 / 8 / 12 |
| 5–9 | no row completed by raw, rr or rrsub | | sym unsupported | | | – |

**Replay.** Each run has its own raw baseline arm. All three agree on
`max_cols`, `solving_degree_max`, `n_vars`, `x_r` and `planted_ok`: 591
common rows, 0 mismatches.

**Figures.** In
[`l1_rr_presentation/figures/`](l1_rr_presentation/figures/):
`l1_ratio_phase1` (the pooled ratios above) and `l1_max_cols_phase1` (the
widest matrix against N, per kind and m). The report PDF is
`l1_report_phase1.pdf`.

**Against the H-L1 predictions** (rr; rrsub under amendment A1):

| prediction | rr | rrsub |
|---|---|---|
| m = 2 lower bound above 1 | met (1.44) | met (1.71) |
| no cell lost | **missed** (m = 3) | **missed** (m = 2, 3) |
| raw/x above 1 at m = 2, 3, 4 | met at m = 2, 3; **missed** at m = 4 (0.64) | met |
| within 2× of sym at m = 2..4 | met at m = 2, 3; **missed** at m = 4 (sym/rr 0.48, interval [0.30, 0.80]) | met (sym/rrsub 1.03–1.09) |
| larger N than raw at some m ≥ 4 | **missed** | **missed** |
| completes cells at m ≥ 5 | **missed** (0 rows) | **missed** (0 rows) |

**Reading** (descriptive, after the gate).

- **rrsub against sym.** rrsub's matrices are as narrow as sym's: 9%
  narrower at m = 2, and indistinguishable at m = 3 and 4. It does not reach
  further. sym completes m = 4, t = 3 (N = 12); rrsub stops at N = 8, as raw
  does.
- **rr against sym.** rr is wider than sym at every m, and the gap grows
  with m: sym/rr is 0.95, 0.58 and 0.48. Those are the m redundant
  variables E^(0) that amendment A1 removed.
- **All presentations at the frontier.** Paired raw/x by t at m = 2 (from
  the cells' `jsonl`, keyed as the runner keys them):

  | N | 2 | 4 | 6 | 8 | 10 | 12 | 14 | 16 |
  |---|--:|--:|--:|--:|--:|--:|--:|--:|
  | raw/rr | 0.80 | 1.25 | 1.94 | 1.39 | 1.58 | 3.06 | 2.38 | 0.87 |
  | raw/rrsub | 1.80 | 1.60 | 1.75 | 1.48 | 1.90 | 3.43 | 1.74 | 0.85 |
  | raw/sym | 1.04 | 1.37 | 1.97 | 1.42 | 1.62 | 2.95 | 2.40 | 0.88 |

  Every presentation, sym included, is narrower than raw at mid N. At N = 16,
  the largest N any arm completes at m = 2, the picture splits by tower:

  | N = 16 pairs | raw/rr | raw/rrsub | raw/sym |
  |---|--:|--:|--:|
  | Kummer (2 pairs) | 0.73 | 0.87 | 0.74 |
  | Dickson (3 pairs) | 0.70 | 0.84 | 0.70 |
  | isogeny (3 pairs) | 1.20 | 1.24 (diagnostic below) | 1.23 |

  - **The rows.** These are the random targets that finished. The planted
    targets, and one Kummer random target, time out in every arm.
  - **Selection.** They are a selected subset: raw's widest matrix on these
    Kummer and Dickson rows, 9,427 columns, is below its mean at N = 14.
  - **Suspected explanation:** the narrowing comes from the first level,
    the summation polynomial or its norm replacement. On Kummer and Dickson
    towers, the width at the frontier comes from the Graeffe tower levels,
    which all presentations share. This is a hypothesis, not a measurement.
    The isogeny rows do not fit it.
- **What L1 changed.** The norm parametrisation does replace Semaev's
  S̃_{m+1} with quadrics. On the measured cells, that buys about what sym's
  symmetrisation already buys, and no reach.

**Gate-reading question for the owner.** The two FAILs come from lost rows
that hit a resource limit: rr's per-row time budget; rrsub's per-job memory
ceiling. The runner has no INCOMPLETE path for PKM cells: it counts every
lost row against the lead. The lead-testing protocol (§5/§6.4) calls kills
resource limits and gives INCOMPLETE when a limit stopped a cell that could
still have passed. Read per row, the runner's FAIL stands; read per cell,
the text gives INCOMPLETE. This study reports the runner's verdict and does
not re-gate. Neither reading changes the H-L1 predictions missed above.

**Post-hoc memory diagnostic** (not a gate input):
[`l1_rr_presentation/diag_rrsub_m2_isogeny_t8/`](l1_rr_presentation/diag_rrsub_m2_isogeny_t8/).
The phase-1 rrsub m = 2 cell was OOM-killed before any isogeny t = 8 row
finished. This diagnostic reruns those 6 rows (3 planted, 3 random) with the
same seed and per-cell seed derivation, one job at a time, with an 11 GiB
ceiling. It ran under bench record
`20261202T1440Z-pkm-rrsub-m2-isogeny-t8-memory-diagnostic`.

| arm | status | wall | peak RSS | planted rows (all time out) | random rows |
|---|---|--:|--:|---|---|
| raw | ok | 226 s | 2.41 GiB | widest 15,720–15,753 cols | 3/3 complete, 14,138 cols |
| rrsub | ok | 215 s | 7.31 GiB | widest 35,480 cols | 3/3 complete, 11,438 cols |

- **Replay.** The raw arm replays the phase-1 raw rows exactly: 6 rows,
  0 mismatches in `max_cols`, `n_vars`, `solving_degree_max`, `x_r` and
  `planted_ok`.
- **What rrsub does with enough memory.** It completes the three random rows
  it lost, at raw/rrsub 1.24, the same as sym's 1.23.
- **Where the memory goes.** The 7.31 GiB peak comes from the planted rows.
  Every arm times them out, and there rrsub's widest matrix is 2.3× raw's.
  The planted rows run first in a cell, so in phase 1 the kill landed
  before the random rows.
- **What this means for the gate.** rrsub's m = 2 "lost" rows were lost to
  a memory kill on rows no arm completes. That bears on the gate-reading
  question above. It changes neither the runner's verdict nor the missed
  reach predictions. The m = 3 rows rrsub lost were not rerun.
- `[pcc:unverified]`.

## 3. L2: harvesting factor-base relations across many lifts

**Setup.**
- **Curves.** E/F_p of prime order q.
- **Factor base.** F = points with integer abscissa in [0, ⌈√p⌉).
- **Lifts.** Each lift E~ : y² = x³ + A~x + B~ over Q passes through two
  integer lifts of factor-base points, so A~ ≡ A and B~ ≡ B (mod p).
- **Harvest.** Every rational point of E~ with integral abscissa in
  [0, ⌈√p⌉), found by an exact rational square test.
- **Relations.** Found from the canonical-height Gram matrix by `lindep`
  plus a bounded search (|n_i| ≤ 4). Each one is verified exactly over Q and
  again mod p.
- **Classification.**
  - Per lift: the number of independent relations, k − rank, and how many
    of them the collinear triples over Q span.
  - Across lifts: the rank mod q of the factor-base relations.
- **Reference.** The rank of the mod-p line relations among F.
- **Panel.** 2,000 lifts per p, b = 10, 12, …, 20.

| b | p | factor-base columns | P(3rd point) | independent relations | of which collinear | not collinear | distinct factor-base relations (rank) | mod-p line rank |
|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 10 | 1117 | 20 | 0.0465 | 36 | 36 | 0 | 2 | 7 |
| 12 | 4177 | 34 | 0.0330 | 11 | 11 | 0 | 2 | 7 |
| 14 | 18119 | 74 | 0.0085 | 5 | 5 | 0 | 2 | 21 |
| 16 | 68171 | 122 | 0.0010 | 0 | 0 | 0 | 0 | 16 |
| 18 | 318523 | 288 | 0.0020 | 0 | 0 | 0 | 0 | 39 |
| 20 | 1102537 | 538 | 0.0010 | 0 | 0 | 0 | 0 | 114 |

**Checks.**
- Positive control: two points dependent by construction, −(T_a + T_b) and
  2T_a − T_b, appended on the first 20 lifts per prime. Found 20/20 at every
  b.
- Every relation was verified mod p; none failed.
- Replay of b = 10 and 12: identical.
- Figure: [`l2_lift_harvest/figures/l2_harvest.pdf`](l2_lift_harvest/figures/l2_harvest.pdf).

**Reading.**
- The harvest sees only lines. That is what Theorem X′
  ([`l2_lift_harvest/THEOREM_X_PRIME.md`](l2_lift_harvest/THEOREM_X_PRIME.md))
  allows: every relation a bounded family of lifts can supply lies in the
  span of the short relations that already hold mod q. Lifting can at best
  *decode* them. Rank-1 and rank-2 lifts cannot supply enough of them for an
  index calculus that beats rho, even when the relations cost nothing.
- **The decoding is worse than mod-p line enumeration.** About |F|²/2 point
  additions find every line relation among F. The 2,000 lifts found 2 of the
  7–21 available at b ≤ 14, and none above.
- **Deviation.** The first run's classifier counted multiples of collinear
  relations as "other", and its b = 20 positive control overflowed PARI's
  stack on a spurious `lindep` vector. Both were fixed in the analysis and
  the candidate guard, and the run was repeated. The failed log is kept in
  `l2_lift_harvest/run1_classifier_bug.log`.

## 4. L3: factor-base-step walks ("rho that harvests relations")

**Setup.**
- 16 interleaved walkers with distinguished points (θ = 2^{−⌊log₂q/4⌋}).
- 32 r-adding steps: r factor-base points of unknown log and 32 − r known
  combinations c P + d Q.
- Each collision gives the relation
  Δa + kΔb + ΣΔc_j u_j ≡ 0 (mod q).
- Incremental elimination (u columns first) until k is determined; k is then
  checked by scalar multiplication.
- Trail starts cost one addition each, after 16 initial scalar
  multiplications that are charged.
- r = 0 is plain rho in the same code.
- 24 shared targets per q.

| q | r = 1 | r = 3 | r = 7 | r = 15 | r = 31 | slope vs log(r+1) |
|--:|--:|--:|--:|--:|--:|--:|
| 1131103 (2^20.1) | 1.33 [1.11, 1.56] | 1.72 [1.51, 1.94] | 2.28 [1.95, 2.58] | 3.13 [2.66, 3.62] | 4.76 [4.31, 5.28] | 0.455 |
| 4252799 (2^22.0) | 1.14 [0.96, 1.39] | 1.64 [1.35, 2.01] | 2.20 [1.75, 2.70] | 3.35 [2.91, 3.89] | 4.82 [4.14, 5.61] | 0.518 |
| 16813843 (2^24.0) | 1.15 [0.97, 1.38] | 1.75 [1.47, 2.12] | 2.50 [2.09, 2.97] | 3.44 [2.91, 4.11] | 4.82 [4.13, 5.66] | 0.510 |
| 80879977 (2^26.3) | 1.14 [0.95, 1.35] | 1.68 [1.40, 2.04] | 2.67 [2.35, 3.05] | 3.77 [3.30, 4.35] | 5.23 [4.62, 5.94] | 0.556 |

- **Table entries.** Each is the paired geometric mean of counted group
  operations over r = 0, with a 95% bootstrap interval (10,000 resamples).
- **Plain rho in the same code** has S = 2.32, 2.11, 2.01 and 1.71. That is
  above the ideal 1.25 because of distinguished-point overhead at 16
  walkers.
- **Relations used.** At r = 31 it is 32.0, i.e. k plus all 31
  factor-base logs. At small r it is below r + 1, because some collisions
  involve no factor-base step.
- **Replay.** One target per arm was replayed and was identical.
- **Figure:** [`l3_fb_walk/figures/l3_ratio.pdf`](l3_fb_walk/figures/l3_ratio.pdf).

**Reading.** Collisions harvest relations at exactly the generic rate.
Making the step logs unknown turns rho into Kuhn–Struik multi-log rho over
k and the u_j: it pays √(r+1) for logs nobody asked for. Reusing the
factor-base logs on a second target does not help either, because rho with
known steps costs the same. The lever a prime-order group lacks is the one
that makes generalised-birthday (k-tree) relation search beat collisions: a
cheap homomorphism onto a smaller quotient. E(F_p) of prime order has none.

## 5. What the three have in common

Every relation is a principal divisor (L1's view), and its expected yield
per target is fixed by the factor base's size alone (the yield identity).
So the three leads can differ only in how cheaply they *search*:
- **L3** searches generically, and is bound by birthday.
- **L2** searches through characteristic 0. It finds only what lines mod p
  already show, at a rate that falls with p.
- **L1** searches algebraically. It is the only one whose cost is not fixed
  by a generic bound, which is why it got the instrument and the lead-sweep
  run. It failed its gate too. Its narrowing equals what sym's
  symmetrisation already gives, and the reachable N did not move.

## 6. Reproduction

```sh
# L1 (cryptanalysis checkout, release build of the pilot; workspace checkout for the runner)
cargo build --release --example pkm_tower_pilot --manifest-path suite/Cargo.toml
cargo test  --release --example pkm_tower_pilot -- rr_ tower_presentation
research/relation_leads_20261202/l1_rr_presentation/run_phase1.sh
python3 research/relation_leads_20261202/l1_rr_presentation/analyze.py --phase 1
# raw data of each sweep: runs/<lead>/<stamp>-phase1/cells.tar.xz (deterministic tar, xz -9e)
# L2 and L3 (python3 with cypari2; matplotlib for the figures)
(cd research/relation_leads_20261202/l2_lift_harvest && python3 harvest.py && python3 analyze.py)
(cd research/relation_leads_20261202/l3_fb_walk && python3 fbwalk.py && python3 analyze.py)
```

Hashes of the L2 and L3 raw results: `SHA256SUMS.l2l3`.

**Run conditions.** L2 and L3 ran single-threaded at `nice 10`, on the same
4-vCPU host and during the first minutes of the L1 sweep's raw arm. L1's
gate reads `max_cols`, which is host-independent. Its 60 s per-solve budget
is wall time, so that overlap is recorded here.
