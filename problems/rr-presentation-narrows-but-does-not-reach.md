# Riemann–Roch presentations narrow PKM F4 matrices but do not extend the reachable N

- **Status:** `open` (measured; the 2026-12-02 phase-1 gate FAILs for both arms. rr's FAIL rests on rows lost to CPU contention, and the protocol-required `--jobs 1` rerun is in progress: amendment A2, PR #2254)
- **Kind:** empirical bottleneck; the suspected cause is unmeasured
- **Affected work:**
  - lead L1 of `research/relation_leads_20261202/`
    (isogeny-labs/cryptanalysis #2227, #2231, #2233, #2234; corrections and rerun #2254);
  - the PKM tower presentations in `suite/examples/pkm_tower_pilot.rs`
    (`--tower-presentation raw|sym|det|rr|rrsub`);
  - workspace lead-sweep leads that change the first tower level.
- **Next action owner:** unassigned
- **Last updated:** 2026-12-03

## Problem

**The presentation.** Write a decomposition ΣP_i = −Q as the zero divisor
of f ∈ L((m+1)O), and take the norm N(f) = A² − B²(X³ + aX + b). This gives
the elementary symmetric functions of the abscissae as quadrics in the m − 1
coefficients of f. So Semaev's S̃_{m+1}, of degree 2^{m−1}, never has to be
built.

**What it gains.**
- As a PKM presentation, `rrsub` (the coefficients E^(0) substituted away)
  has narrower F4 matrices than the raw tower system at m = 2..4.
- `rr` (E^(0) kept) is narrower at m = 2 and 3.

**What it does not gain.**
- Neither completes a larger N than raw at any m.
- Neither completes any row at m ≥ 5.
- Both lose rows that raw completed, to resource limits. The runs had
  2 cells side by side on 4 vCPUs. rr's 3 lost rows timed out at
  60.1–60.4 s and finish in about 30 s alone, wider than raw (24,915
  against 13,249 columns). So rr's loss is contention, not a limit of the
  method, until the `--jobs 1` rerun says otherwise.
- On the same cells, the lab's existing symmetrised presentation `sym` is
  as narrow as rrsub and reaches further at m = 4.

**Instances.**
- Lead-sweep registry sha256 `e840213a…`; p = 786433; seed 1347112276.
- Kummer, Dickson and isogeny Graeffe towers.
- 3 planted and 3 random targets per (kind, t).
- m = 2..9; 60 s per row; `--jobs 2`, with per-job memory ceilings of 5.985 (rr), 5.83 (rrsub) and 5.935 (sym) GiB (the first text said about 5.9).

## Evidence and uncertainty

**Observed:** `research/relation_leads_20261202/README.md` §2 and
`l1_rr_presentation/summary_phase1.json`. The raw data are each run's
`cells.tar.xz`:
- rr: sha256 `8022b923…`
- rrsub: sha256 `ea9dfcc7…`
- sym: sha256 `eae2f114…`

**Paired raw/x `max_cols`** (geomean, 95% bootstrap interval):

| m | raw/rr | raw/rrsub | raw/sym |
|--:|---|---|---|
| 2 | 1.57 [1.44, 1.73] | 1.83 [1.71, 1.96] | 1.66 [1.53, 1.81] |
| 3 | 1.32 [1.18, 1.48] | 2.42 [2.19, 2.71] | 2.17 [1.85, 2.54] |
| 4 | 0.64 [0.50, 0.79] | 1.37 [1.21, 1.58] | 1.34 [0.81, 2.15] |

- **Against sym:** sym/rrsub is 1.09 [1.02, 1.17], 1.08 [0.96, 1.20] and
  1.03 [0.71, 1.54].
- **Largest N completed** (raw / rr / rrsub / sym):
  - m = 2: 16 / 16 / 16 / 16;
  - m = 3: 12 / 12 / 12 / 12;
  - m = 4: 8 / 8 / 8 / 12.
- **Gate:** rr FAIL (3 m = 3 rows lost to the row budget under
  contention; see above); rrsub FAIL (6 rows at m = 2 and 3 lost to the
  per-job memory ceiling).
- **Replay:** the three raw baseline arms agree on all 197 completed tower
  rows they share, 0 mismatches. The first text said 591; that counted
  3 pairwise comparisons per row.

**At the frontier, the result depends on the tower.** At m = 2, N = 16 (the
largest N any arm completes), paired raw/x per tower is:

| tower | rr | rrsub | sym |
|---|--:|--:|--:|
| Kummer | 0.73 | 0.86 | 0.74 |
| Dickson | 0.70 | 0.84 | 0.70 |
| isogeny | 1.20 | 1.24 (diagnostic) | 1.23 |

- So all three presentations are wider than raw on Kummer and Dickson, and
  narrower on isogeny.
- At mid N they are all narrower: about 3× at N = 12.
- The N = 16 rows are a selected subset, the random targets that finish
  within 60 s.

**Suspected explanation** (not measured):
- The narrowing comes from the first level, whose polynomial the
  presentation replaces.
- On Kummer and Dickson towers, the width at the reachable frontier comes
  from the Graeffe tower levels, which raw, sym, rr and rrsub share. The
  isogeny rows do not fit this.
- A per-level decomposition of `max_cols` would confirm or refute this.
  The pilot reports only the widest matrix.

**Post-hoc diagnostic** (not a gate input):
`l1_rr_presentation/diag_rrsub_m2_isogeny_t8/`.
It reruns the 6 m = 2 isogeny t = 8 rows rrsub lost, with an 11 GiB
ceiling:
- **raw:** replays phase 1 exactly (6 rows, 0 mismatches); peak 2.41 GiB.
- **rrsub:** completes all 3 random rows at raw/rrsub 1.24 (sym: 1.23); peak
  7.31 GiB.
- **Where the peak comes from:** probably the planted rows, which time out
  in every arm and where rrsub's widest matrix is 2.3× raw's (35,480
  against 15,720 columns). Not measured: only the whole-process peak was
  recorded.
- So rrsub's m = 2 lost rows were lost to a kill on rows no arm completes.
  The verdict is unchanged. [pcc:unverified]

**What this evidence does not establish:**
- anything at other p;
- anything for other engines (only `f4_fp`);
- anything about the cost of a full index calculus or about rho;
- whether the gate changes at `--jobs 1`, with each cell alone and on the
  whole memory ceiling. The lead-testing protocol requires that rerun
  before a timeout is read as a limit. It was skipped, and amendment A2
  runs it.

## What would unblock it

- [ ] A presentation of the first level that is narrower than raw at the
  largest N raw completes, at every m = 2..4. Acceptance: the paired lower
  bound is above 1 on the frontier rows at m = 2..4.
- [ ] Or a presentation that completes rows at a larger N than raw and sym
  (a reach gain at some m ≥ 4), with no row lost.
- [ ] Or a per-level `max_cols` breakdown in the pilot showing that the
  frontier width is the tower's. That would move this record to the tower
  engine and close it for first-level presentations.

## Next discriminating step

- **Action:** add per-level matrix widths to the pilot's row output. Rerun
  the m = 2, t = 6..8 cells for raw, sym and rrsub.
- **Inputs and controls:** the same registry, seed and targets. The raw arm
  must replay its phase-1 `max_cols` exactly.
- **Outcomes:**
  - If the frontier's widest matrix is a tower level in every arm, no
    first-level presentation can move the frontier, and the record closes.
  - If it is the first level in raw but not in sym or rrsub, look for the
    cause elsewhere.
- **Recheck trigger:** a new tower engine, or a presentation that changes
  more than the first level.

## Resolution and history

- **2026-12-02:** opened with the L1 phase-1 results (rr, rrsub, sym
  reference). Unresolved.
- **2026-12-03:** corrected after an independent validation (README §7).
  - The replay count is 197 rows, not 591.
  - Kummer N = 16 raw/rrsub is 0.86, not 0.87.
  - Per-job ceilings are now exact.
  - The diagnostic's peak attribution is marked unmeasured.
  - rr's lost rows are contention timeouts.
  - Amendment A2 reruns rr and rrsub phase 1 at `--jobs 1`. This record
    is updated with those verdicts.
