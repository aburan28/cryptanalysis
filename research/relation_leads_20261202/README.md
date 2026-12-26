# Three relation-finding leads for prime-field ECDLP (REL-LEADS-20261202)

**Date:** 2026-12-02.

**Standing:** every number here is `[pcc:unverified]` and comes from toy or
synthetic parameters. There is no speed claim and no claim about rho.

**Corrected 2026-12-03** (§7). The owner asked whether these results were
fabricated. An independent validator replayed them and found no
fabrication. It did find errors, listed and corrected in §7. One is
material: rr's phase-1 FAIL rests on 3 rows that timed out while two cells
shared 4 vCPUs, and those rows finish in about 30 s when run alone. The
lead-testing protocol requires a `--jobs 1` rerun before such a timeout is
read as a limit. That rerun, for rr and rrsub, is amendment A2 in
[`PROTOCOL.md`](PROTOCOL.md), and its verdicts will be added here.

**Where things are:**
- Frozen protocol, with amendment A1 filed before any measurement:
  [`PROTOCOL.md`](PROTOCOL.md).
- Seeds: [`seed_manifest.json`](seed_manifest.json), policy
  `isogeny-labs/experiment-seeds/v1`, sha256 `da714a77…`.
- PRs: tracking isogeny-labs/cryptanalysis#2226; work #2227; L1 results #2231, #2232 and #2233, and #2234 (merged); corrections and the `--jobs 1` rerun: #2254.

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
| L1 principal divisors | The Riemann–Roch norm parametrisation as a *presentation* of the PKM tower system (`rr`, and `rrsub` with E^(0) eliminated). It replaces Semaev's S̃_{m+1}, of degree 2^{m−1}, with m quadrics in the m − 1 coefficients of f ∈ L((m+1)O). | **FAIL** at the frozen gate in the 2026-12-02 runs (`--jobs 2`), for both `rr` and `rrsub`. Each lost rows that raw completed, to a resource limit. rr's lost rows timed out at 60.1–60.4 s, two cells to 4 vCPUs. Alone they finish in about 30 s. **The protocol-required `--jobs 1` rerun is in progress** (amendment A2; §2, §7). | Paired raw/presentation `max_cols` at m = 2, 3, 4:<br>• rr: 1.57, 1.32, 0.64.<br>• rrsub: 1.83 [1.71, 1.96], 2.42, 1.37.<br>No row is completed at m ≥ 5 in any arm, and neither presentation reaches a larger N than raw.<br>Against the lab's existing sym: rrsub is within 10% (sym/rrsub 1.03–1.09); rr is wider (sym/rr 0.95, 0.58, 0.48). | The width that limits reach is probably not the summation polynomial's. At the largest N reached (m = 2, N = 16), every presentation, sym included, is wider than raw on Kummer and Dickson towers (0.70–0.86). On isogeny towers they are narrower (1.20–1.24). Suspected cause: the shared Graeffe tower levels. rrsub's lost m = 2 rows finish with more memory (diagnostic, §2). Record: [`problems/rr-presentation-narrows-but-does-not-reach.md`](../../problems/rr-presentation-narrows-but-does-not-reach.md). |
| L2 lift for relations | Factor-base-only relations harvested across 12,000 draws of two-point Weierstrass lifts (9,728 distinct curves; §7). This is the gap in Theorem X remark (b). | **FAIL as predicted** | Every relation found is a line over Q, i.e. a mod-p line relation. Lifts gave 2 distinct factor-base relations at b ≤ 14 and none at b ≥ 16, against mod-p line-and-tangent ranks of 7–114. Non-collinear relations: 0 (95% upper bound 3.1e-4 per distinct curve, pooled; 1.5e-3 to 4.4e-3 per prime). | Theorem X′: lifts only *decode* short relations that already hold mod q. |
| L3 rho for relations | A walk whose steps are factor-base points of *unknown* log, so each collision is a relation among factor-base logs. | **FAIL as predicted** | 576 solves, all verified. Cost over plain rho in the same code, counting walks and walk starts, is 0.78–0.94·√(r+1). The slope in log(r+1) is 0.46–0.56; the birthday bound predicts 0.5. Charging each arm for building its own known steps, which the first text left out, gives 1.08–4.47 = 0.47–0.85·√(r+1), with slopes 0.29–0.51 rising with q (§4, §7). No r ≥ 1 arm is cheaper than rho at any size under either count; at r = 1 three of four intervals include 1. | Generic birthday bound: c relations by collision need √(2cq) points. |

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
- A 60 s budget per row and 3600 s per cell; 2 cells side by side
  (`--jobs 2`) on 4 vCPUs. Each cell had half the run's ceiling: 5.985,
  5.83 and 5.935 GiB per job for rr, rrsub and sym. The first text said
  "about 5.9 GiB".
- Pilot binary sha256 `755926f1…`, the same in all three runs.

The gate metric is the paired geometric mean of raw/presentation
`max_cols`, the widest F4 matrix. Above 1 means the presentation is
narrower.

**Verdicts.** These are the runner's `verdict.json` outputs, copied without
re-gating.

| arm | verdict | runner's reason | run |
|---|---|---|---|
| `rr` | **FAIL** | lost 3 m = 3 isogeny t = 4 random rows. Each hit the 60 s row budget; raw completed them. *Added 2026-12-03:* they timed out at 60.1–60.4 s. Run alone, they finish in 29.8–30.3 s at 24,915 columns (raw: 13,249), so rr is wider there. This measurement is the validator's, post-hoc, not a gate input. | `runs/LEAD-pkm-rr-presentation-20261202/20261202T055451Z-phase1/` |
| `rrsub` | **FAIL** | lost 3 m = 2 isogeny t = 8 random rows and 3 m = 3 isogeny t = 4 random rows. Both cells were OOM-killed at the per-job ceiling. | `runs/LEAD-pkm-rrsub-presentation-20261202/20261202T090559Z-phase1/` |
| `sym` (reference, not a lead under test) | PASS | runner: "better than the reference at m in [2, 3, 4], with no cell lost". Narrower at m = 2 and 3. At m = 4 the gate interval [0.82, 2.13] includes 1, and "better" there comes from the reach gain (N = 12 against raw's 8). The first text said narrower at m = 4. m_max = 4 | `runs/LEAD-pkm-sym-reference-20261202/20261202T124117Z-phase1/` |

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

**Replay.** Each run has its own raw baseline arm.
- **Completed rows agree.** All three runs agree on `max_cols`,
  `solving_degree_max`, `n_vars`, `x_r` and `planted_ok` on the 197
  completed tower rows they share, with 0 mismatches. The first text said
  "591 common rows"; that counted each row once per pair of runs (3 × 197).
- **Timed-out rows can differ.** On a timed-out row, the widest matrix F4
  reached before the budget depends on the host. Three null-control rows at
  m = 4 (isogeny, t = 3) reach 19,695 columns in two runs and 21,698 in the
  third.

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
  | Kummer (2 pairs) | 0.73 | 0.86 (first text: 0.87) | 0.74 |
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

*Added 2026-12-03:* for rr, the lead-testing protocol already answers this
question. Its rule is: "A cell near its wall budget can time out under
contention: rerun it at `--jobs 1` before reading a `timeout` as a limit."
This study did not run that rerun before reporting. Amendment A2 runs it
for rr and rrsub, and gives each cell the whole memory ceiling.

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
- **Where the memory goes.** The 7.31 GiB peak probably comes from the
  planted rows. Every arm times them out, and there rrsub's widest matrix
  is 2.3× raw's. This is not measured: the watchdog recorded only the
  whole-process peak, not a peak per row (corrected; the first text stated
  it as fact). The planted rows run first in a cell. In phase 1, the kill
  landed before any isogeny t = 8 row finished.
- **What this means for the gate.** rrsub's m = 2 "lost" rows were lost to
  a memory kill that most likely landed while rows no arm completes were
  running. That bears on the gate-reading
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
- **Panel.** 2,000 lift draws per p, b = 10, 12, …, 20.
- **Distinct curves** (corrected 2026-12-03). A lift is fixed by an
  unordered pair of factor-base points and two sign choices, so there are
  4·C(|F|, 2) possible curves (760 at b = 10). The draws repeat. The
  distinct curves are 683, 1,289, 1,831, 1,938, 1,989 and 1,998, which is
  9,728 of the 12,000 draws.

| b | p | factor-base columns | P(3rd point) | independent relations | from distinct curves | of which collinear | not collinear | distinct factor-base relations (rank) | mod-p line rank | with tangents |
|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 10 | 1117 | 20 | 0.0465 | 36 | 4 | 36 | 0 | 2 | 7 | 8 |
| 12 | 4177 | 34 | 0.0330 | 11 | 4 | 11 | 0 | 2 | 7 | 7 |
| 14 | 18119 | 74 | 0.0085 | 5 | 2 | 5 | 0 | 2 | 21 | 23 |
| 16 | 68171 | 122 | 0.0010 | 0 | 0 | 0 | 0 | 0 | 16 | 16 |
| 18 | 318523 | 288 | 0.0020 | 0 | 0 | 0 | 0 | 0 | 39 | 39 |
| 20 | 1102537 | 538 | 0.0010 | 0 | 0 | 0 | 0 | 0 | 114 | 114 |

The columns "from distinct curves" and "with tangents" were added on
2026-12-03. The 36, 11 and 5 independent relations are the same few curves
drawn many times. Tangent relations 2T + U = O are line relations too, and
the first table left them out of the mod-p reference. Both columns are from
the validator's recount, which matches every other column.
`[pcc:unverified]`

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
  additions find every line relation among F. The 2,000 draws found 2 of
  the 7–23 available at b ≤ 14 (lines and tangents; the first text counted
  lines only, 7–21), and none above.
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
- Trail starts cost one addition each, after 34 initial scalar
  multiplications that are charged: two per walker and two for the trail
  offset T. The first text said 16.
- **Not charged (disclosed 2026-12-03).** Building the 32 − r known steps
  c P + d Q costs two scalar multiplications and an addition each. On
  average, all 32 cost 1,844, 2,002, 2,220 and 2,401 group operations at
  the four q. `fbwalk.py`'s docstring says this is charged, but the code
  resets the counter after it. The table below counts walks and walk starts
  only. The second table charges each arm for its own steps.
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

**With each arm charged for its own 32 − r known steps** (added
2026-12-03). This is
[`l3_fb_walk/charge_known_steps.py`](l3_fb_walk/charge_known_steps.py),
written to `summary_charged.json`. It replays the seeded setup and checks
it against every cell's recorded `setup_ops`. Generating Q = kP is not
charged.

| q | r = 1 | r = 3 | r = 7 | r = 15 | r = 31 | slope vs log(r+1) |
|--:|--:|--:|--:|--:|--:|--:|
| 2^20.1 | 1.18 [1.06, 1.29] | 1.37 [1.26, 1.48] | 1.62 [1.46, 1.75] | 2.00 [1.78, 2.21] | 2.68 [2.52, 2.86] | 0.293 |
| 2^22.0 | 1.08 [0.96, 1.24] | 1.38 [1.20, 1.59] | 1.73 [1.47, 1.99] | 2.39 [2.17, 2.63] | 3.19 [2.88, 3.53] | 0.391 |
| 2^24.0 | 1.10 [0.96, 1.26] | 1.55 [1.34, 1.78] | 2.08 [1.81, 2.38] | 2.74 [2.42, 3.13] | 3.69 [3.29, 4.16] | 0.431 |
| 2^26.3 | 1.12 [0.95, 1.29] | 1.57 [1.34, 1.86] | 2.39 [2.15, 2.68] | 3.30 [2.93, 3.71] | 4.47 [4.02, 4.99] | 0.508 |

- **The gate.** Charging the steps leaves the gate's answer unchanged: no
  arm's interval lies below 1.
- **The prediction.** The H-L3 prediction "√(r+1) within ±30%" is
  **missed** under this count at q ≤ 2^24 (ratio/√(r+1) as low as 0.47).
  The step construction is a fixed cost, O(log q) per step, and at
  q = 2^20 it is comparable to the whole r = 0 walk (1,844 against 2,468
  operations). Arm r = 31 builds one step where r = 0 builds 32, so the
  charged ratio falls at small q and approaches the walk-only one as q
  grows (slope 0.29 → 0.51).

- **Plain rho in the same code** has S = 2.32, 2.11, 2.01 and 1.71, above
  the ideal √(π/2) ≈ 1.25. The validator splits this excess into two parts
  (corrected 2026-12-03; the first text put it all down to
  distinguished-point overhead), `[pcc:unverified]`:
  - walk starts (34 scalar multiplications, plus one addition per
    restart): 0.92, 0.52, 0.29 and 0.14;
  - walk steps: 1.35, 1.54, 1.70 and 1.54 (s.e. 0.10–0.15). These are
    above 1.25 because of the distinguished-point tails and the 32-adding
    walk.
- **Relations used** (mean over 24 targets; corrected 2026-12-03):
  - At r = 31: 32.00, 32.00, 31.38 and 32.04, i.e. k plus about all 31
    factor-base logs. Dependent rows can push the count above r + 1.
  - At r ≤ 15: at or below r + 1 (r = 1: 1.58–1.83). It equals r + 1 at
    q = 2^24, r = 15 and at q = 2^26, r = 7. The first text said "below
    r + 1 at small r".
- **Replay.** One target per arm was replayed and was identical. The
  validator reran `fbwalk.py` and reproduced `results.json` byte for byte.
  `results.json` records `k_ok` and `k_matches_planted`, not the recovered
  k. The logarithms are checked by that reproduction, not by a stored
  certificate.
- **Figure:** [`l3_fb_walk/figures/l3_ratio.pdf`](l3_fb_walk/figures/l3_ratio.pdf).

**Reading.** Collisions harvest relations at the generic rate, once the
fixed step-construction cost is amortised.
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
  run. It failed its gate too in the first runs, but rr's FAIL rests on
  rows lost to CPU contention. The protocol-required `--jobs 1` rerun is in
  progress (A2). Its narrowing equals what sym's symmetrisation already
  gives, and the reachable N did not move.

## 6. Reproduction

```sh
# L1 (cryptanalysis checkout, release build of the pilot; workspace checkout for the runner)
cargo build --release --example pkm_tower_pilot --manifest-path suite/Cargo.toml
cargo test  --release --example pkm_tower_pilot -- rr_ tower_presentation
research/relation_leads_20261202/l1_rr_presentation/run_phase1.sh          # 2026-12-02, --jobs 2
research/relation_leads_20261202/l1_rr_presentation/run_phase1_jobs1.sh    # amendment A2, --jobs 1
python3 research/relation_leads_20261202/l1_rr_presentation/analyze_v1_20261202.py   # the 2026-12-02 outputs, exactly (D7 included)
python3 research/relation_leads_20261202/l1_rr_presentation/analyze.py --phase 1 --jobs 2  # within-run pairs -> analysis/phase1_jobs2.*
python3 research/relation_leads_20261202/l1_rr_presentation/analyze.py --phase 1 --jobs 1  # A2 reruns; a lead without one is "pending"
python3 research/relation_leads_20261202/l1_rr_presentation/compare_a2.py                  # A2: --jobs 2 against --jobs 1, row by row
python3 research/relation_leads_20261202/l1_rr_presentation/test_custody.py                # custody checks on synthetic run trees
# raw data of each sweep: runs/<lead>/<stamp>-phase1/cells.tar.xz (deterministic tar, xz -9e)
# L2 and L3 (python3 with cypari2; matplotlib for the figures)
(cd research/relation_leads_20261202/l2_lift_harvest && python3 harvest.py && python3 analyze.py)
(cd research/relation_leads_20261202/l3_fb_walk && python3 fbwalk.py && python3 analyze.py && python3 charge_known_steps.py)
```

Hashes of the L2 and L3 raw results: `SHA256SUMS.l2l3`.

**Run conditions.** L2 and L3 ran single-threaded at `nice 10`, on the same
4-vCPU host and during the first minutes of the L1 sweep's raw arm.

On a completed row, L1's gate metric `max_cols` does not depend on the
host. Which rows complete does:
- the 60 s per-row budget is wall time;
- the 2026-12-02 runs split the CPUs and the memory ceiling between two
  concurrent cells;
- the gate counts every lost row against the lead.

The first text called the gate host-independent; that was wrong for its
lost-row test.

## 7. Corrections (2026-12-03)

The owner asked whether these results were fabricated. An independent
validator checked them, and so did a replay of my own:
- **L1:** 648 of 648 rows replay identically, and all 24 verdict cells
  match.
- **L2:** the table was recomputed from all 12,000 lifts.
- **L3:** 576 of 576 solves verified with PARI, and `results.json`
  reproduced byte for byte.
- **Hashes:** all match.

No fabrication was found. These errors were, and are corrected above:

| # | where | first text | corrected |
|---|---|---|---|
| D1 | §2, N = 16 table; summary row | Kummer raw/rrsub 0.87; range 0.70–0.87 | 0.86 (9,427 / 10,904 = 0.8645); range 0.70–0.86 |
| D2 | §2 replay | "591 common rows" | 197 completed tower rows, compared in 3 pairs of runs; also, timed-out rows can differ by host |
| D3 | §2 verdicts, summary row, §5, run conditions | rr's FAIL reported as a method limit; gate called host-independent | rr's lost rows timed out under `--jobs 2` contention and finish alone in about 30 s. The protocol's `--jobs 1` rerun was skipped and now runs under amendment A2. **Material:** under the runner's own rule, that alone would not have failed rr. |
| D4 | §2 setup | "about 5.9 GiB" per job | 5.985 (rr), 5.83 (rrsub), 5.935 (sym) GiB |
| D5 | §4 | 16 scalar multiplications charged; known-step construction not mentioned; ratios 0.78–0.94·√(r+1); "below r + 1 at small r"; S excess all from distinguished points | 34 charged. Step construction was not charged, contrary to the docstring; charged, the ratios are 1.08–4.47 = 0.47–0.85·√(r+1), and the ±30% prediction is missed at q ≤ 2^24. Relations used equal r + 1 in two cells. Walk starts are part of the S excess. Gate verdict unchanged. |
| D6 | §3 | "12,000 lifts"; 36/11/5 relations; line ranks 7, 7, 21, … | 9,728 distinct curves; the relations come from 4/4/2 distinct curves; with tangents the ranks are 8, 7, 23, 16, 39, 114; the bound per distinct curve is 3.1e-4 |
| — | §2 sym verdict | sym "narrower than raw at m = 4" | its m = 4 interval [0.82, 2.13] includes 1; the PASS there is a reach gain |
| — | §2 diagnostic | the 7.31 GiB peak "comes from the planted rows" | probable, not measured (only the whole-process peak was recorded) |
| D7 | §2 pooled ratios; `analyze.py` | every lead paired with the raw arm of its own sweep | the 2026-12-02 analysis paired each lead with the union of all three sweeps' raw arms (first run wins), with no duplicate, field or input checks. Found by the owner's review of #2254. Recomputed within each run (`analyze.py`, rows authenticated by `custody.py`): **0 of the 582 pooled pairs** used a raw row from another run, so every pooled ratio and pair count in §2 is unchanged (`l1_rr_presentation/analysis/phase1_jobs2.md`, section D7). |

None of D1, D2, D4, D5, D6 or D7 changes a verdict or a number in §2. D3 may change rr's, and
the A2 rerun decides it. Its result goes in §2 when it finishes, beside
the 2026-12-02 verdict, not in place of it. `[pcc:unverified]`

