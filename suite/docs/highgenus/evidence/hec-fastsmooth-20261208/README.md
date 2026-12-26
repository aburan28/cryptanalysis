# A cheaper per-trial smoothness test (`--fast-smooth`) in genus-3 index calculus: pre-registered fresh-seed A/B (2026-12-09)

Study `hec-fastsmooth-20261208`, **lever 2 of 8** of the parallel Vitse-Joux programme (parent session
`session_01QejjAy9AkPZSfCDyU8LyWR`, owner "All in parallel", 2026-12-08). Pre-registration:
[`PREREG.md`](PREREG.md), frozen 2026-12-08 before any run (code commit `d2c69e3d6`). Predecessor and template:
the `--fast-places` study [`../hec-profile-20261208/`](../hec-profile-20261208/README.md). Every number and
verdict word below is read from `summary.json` (`fastsmooth_summary.py measured`) and `replay.json`
(`fastsmooth_replay_check.py`); nothing is retyped. All ratios are **within-engine measurements on one shared
cloud container**, toy/synthetic public benchmark sizes (`N ≈ 2^40..2^52`), single-thread
(`RAYON_NUM_THREADS=1`). `[pcc:unverified]` throughout; the bench record is
`benchmarks/records/20261209T0008Z-hec-fastsmooth-fastsmooth.json`.

## Verdict (the PREREG outcome wording)

- **E0 identity holds in every one of the 30 measured pairs** (3 seeds × [f14 at 4 sizes + f2 at 4 sizes + walk
  at 2 sizes, nb ≤ 44]; no differing keys anywhere), **and the 20 replay arms reproduce their counters
  bit-identically** pass-to-pass. With the flag on, every `group_ops`,
  `relations.total`, every `c_j` count, `field_ops.factor_base`, the whole `linear_algebra` block, and the
  recovered logarithm are **bit-identical** to the flag off; only the field-operation blocks and timings differ.
  The lever did not change the output. `[pcc:unverified]`
- **Measured improvement of the end-to-end cost by the lever, `f14` decomposition arm, at nb 48 and nb 52**
  (the registered headline sizes): E0 holds, H1 holds, and it is robust (S_8 and S_32 medians also lower).
  At **nb 52**: `total` 0.828, end-to-end seconds 0.808, registered wall 0.762, relation-path products 0.800.
  At **nb 48**: `total` 0.824, end-to-end 0.818, wall 0.780. The same improvement holds at nb 40 and nb 44.
  The output is identical; the saving is a constant-factor reduction of the per-trial smoothness **test**, not an
  algorithmic improvement of the index calculus (the scaling exponent is unchanged, H4). `[pcc:unverified]`
- **The `f2` (±-fold) arm also improves and is robust at every size** (`total` 0.835–0.935). `[pcc:unverified]`
- **Negative for the walk arm (faithful null).** For the Enge–Gaudry walk collector the smoothness test is a tiny
  share of the end-to-end cost (relation seconds are 0.6–7.5 % of its end-to-end), so although the walk's own
  relation-path products do fall (0.80–0.81), its `total` barely moves (0.995 at nb 40, 0.999 at nb 44): **H1
  does not hold for the walk**, not worded as an improvement. Prediction **P7 failed** (0.995, registered range
  `[0.80, 0.95]` — the pre-registered range over-estimated the walk's sensitivity). `[pcc:unverified]`

Predictions **P1–P6 hold, P7 fails** (table below). None is a decision rule.

## Distance remaining to the matched rho models (H3, reported, not a gate)

In the within-engine op-count model the `f14` arm is already below both rho models at these toy sizes, and
`--fast-smooth` widens that margin slightly:

| nb | `f14` arm | `total` / rho-plain | `total` / rho-automorphism |
|---:|:--|---:|---:|
| 40 | fs0 → fs1 | 0.093 → 0.082 | 0.247 → 0.217 |
| 48 | fs0 → fs1 | 0.043 → 0.036 | 0.114 → 0.094 |
| 52 | fs0 → fs1 | 0.030 → 0.025 | 0.081 → 0.067 |

This is a **within-engine modeled op-count ratio on toy curves, not a wall-clock break of Pollard rho at a
cryptographic size.** `--fast-smooth` changes only the per-trial field-op constant; it does not change the number
of trials, the linear algebra, or the asymptotic exponent (H4 slopes overlap: `f14` `total` slope
1.106→1.083). The distance remaining is the gap between this toy within-engine model and a real matched-rho
wall-clock crossover at scale, which this lever does not close. `[pcc:unverified]`

> **These rho ratios are not comparable across `nb`, and a value below 1 is an instance artifact, not a win.**
> Carried over from the findings of levers 5 and 7 of this programme: the figures are confounded by the planted
> subgroup size `N`, because the matched-rho model scales with `√N` while the index calculus is essentially
> `N`-independent. So a cell at one `nb` cannot be set beside a cell at another, the apparent fall of the ratio
> from nb 40 to nb 52 is that confound and not a trend, and no claim here rests on these numbers. **The verdict of
> this study does not depend on them at all**: the lever leaves `S = group operations / √N` unchanged by
> construction (E0), so the only quantity it moves is the per-trial field-operation constant, measured by the
> on/off ratios in T1. The column is kept for continuity with the predecessor studies. `[pcc:unverified]`

## Setup

`ca-ic hec <arm> --model hyperelliptic --genus 3 --source jacobi --n-bits NB,56 --seed SEED --no-fold
--fb-cap 400000 --force --max-seconds 3600 --json`, binary
sha256 `55e8f267233f96605965d7623a4de6352e51df1e53e010f4a824fe9b89b0897d`. Sizes nb ∈ {40, 44, 48, 52}
(walk only at 40, 44), measured seeds `2194512143`, `4148150676`, `4202293286`, each (nb, seed) cell shared by
all arms. Both passes carry `--fast-places`; `fs0` is fast-smooth off, `fs1` adds `--fast-smooth`.

**Aggregation convention (read before the numbers).** Two aggregations appear, both PREREG-sanctioned. The
Verdict, T1 and H3 use **ratio-of-medians** (`median(fs1) / median(fs0)`, the PREREG decision-rule form); H5 and
the Predictions table use **median-of-per-seed-ratios** (`median_s(fs1_s / fs0_s)`). For the deterministic metrics
(`total`, relation products, S_8, S_32) the two agree to rounding. For the noisy timings they can differ: the
`f14` nb52 **registered wall** is **0.762** ratio-of-medians (T1/Verdict) but **0.821** median-of-per-seed-ratios
(H5, and prediction P6); end-to-end is 0.808 vs 0.848 (P5) the same way. Both are correct under their method; the
headline rests on the deterministic `total`/relmul, with the timing reported both ways rather than reconciled.

### T1. Medians over the three seeds, ratio-of-medians (on / off = `fs1` / `fs0`)

| nb | family | total on/off | end-to-end s on/off | registered wall on/off | S8 | S32 | E0 | improves | robust |
|---:|:--|---:|---:|---:|---:|---:|:--|:--|:--|
| 40 | f14 | 0.880 | 0.997 | 0.980 | 0.849 | 0.805 | ✓ | yes | yes |
| 40 | f2  | 0.835 | 0.816 | 0.811 | 0.790 | 0.724 | ✓ | yes | yes |
| 40 | walk| 0.995 | 1.006 | 1.010 | 0.991 | 0.981 | ✓ | **no** | no |
| 44 | f14 | 0.848 | 0.827 | 0.747 | 0.811 | 0.755 | ✓ | yes | yes |
| 44 | f2  | 0.848 | 0.938 | 0.937 | 0.803 | 0.732 | ✓ | yes | yes |
| 44 | walk| 0.999 | 1.005 | 1.005 | 0.999 | 0.998 | ✓ | **no** | no |
| 48 | f14 | 0.824 | 0.818 | 0.780 | 0.785 | 0.728 | ✓ | yes | yes |
| 48 | f2  | 0.911 | 0.886 | 0.884 | 0.877 | 0.809 | ✓ | yes | yes |
| 52 | f14 | 0.828 | 0.808 | 0.762 | 0.784 | 0.717 | ✓ | yes | yes |
| 52 | f2  | 0.935 | 0.882 | 0.881 | 0.906 | 0.842 | ✓ | yes | yes |

## H5 — where the saving comes from (median of per-seed ratios)

The factor-base metrics are unchanged by this lever (FB products and inversions = 1.000 everywhere). The saving
is entirely in the per-trial relation path: at **nb 52, `f14`**, relation products fall to 0.800, relation
inversions to 0.609, relation seconds to 0.767, moving `total` to 0.827 and the registered wall to 0.821. The
relation-seconds share of end-to-end falls from 0.711 (off) to 0.655 (on). For the walk the relation-path
products fall just as much (0.80) but the relation path is only 0.6–7.5 % of its end-to-end, so `total` is flat —
this is why the walk shows no improvement. `[pcc:unverified]`

## H4 — scaling (log-log slope on log q, 95 % seed-bootstrap)

| arm | total slope | end-to-end slope |
|:--|:--|:--|
| f14_fs0 | 1.106 [1.094, 1.119] | 1.143 [1.109, 1.177] |
| f14_fs1 | 1.083 [1.071, 1.097] | 1.090 [1.055, 1.125] |
| f2_fs0  | 1.602 [1.593, 1.612] | 1.309 [1.280, 1.340] |
| f2_fs1  | 1.647 [1.638, 1.659] | 1.323 [1.306, 1.341] |
| rhop / rhopa | 1.498 [1.494, 1.503] | — |

The `f14` `total` slope intervals with and without the flag overlap (1.083–1.097 vs 1.094–1.119): **the lever is
a constant-factor change, not an asymptotic one.** No "grows more slowly" claim is made for the lever.

## Predictions (median of per-seed ratios; not blind at nb 40/48 for `f14`; see PREREG Disclosure; none is a decision rule)

| prediction | value | registered | holds |
|:--|---:|:--|:--|
| P1 every pair passes E0 | True | all pairs | ✓ |
| P2 total `f14` nb52 | 0.827 | [0.74, 0.86] | ✓ |
| P3 total `f14` nb40 | 0.880 | [0.84, 0.90] | ✓ |
| P4 relation-mul `f14` nb52 | 0.800 | [0.75, 0.85] | ✓ |
| P5 end-to-end `f14` nb52 | 0.848 | [0.80, 0.98] | ✓ |
| P6 wall `f14` nb52 | 0.821 | [0.80, 0.98] | ✓ |
| P7 total walk nb40 | 0.995 | [0.80, 0.95] | **✗** |

## Replay (A/A, pass 2 of measured seed 1; repeatability and timing control, not an independent replicate)

Every pass-2 cell reproduced its pass-1 deterministic counters exactly (all 20 arms: counters identical). Wall
p2/p1 over the 20 arms: min 0.869, median 0.983, max 1.137; end-to-end p2/p1: min 0.876, median 0.985,
max 1.119. The deterministic metrics are reproducible; the wall-clock noise band is ±~15 % on this shared
container, which is why the headline rests on the deterministic `total`/`relmul` and E0, with wall and
end-to-end reported beside. `[pcc:unverified]`

## Disclosures

1. **S_w vs wall accounting (parent caveat).** On this engine ~54 % of per-relation inversions are `inv(1)`.
   The fast-smooth path removes some inversions (H5: relation inversions fall to 0.609 at nb 52, faster than the
   products at 0.800), so part of the S_8/S_32 and inversion-count reduction is the removal of cheap `inv(1)`
   calls and is **accounting, not speedup** `[pcc:unverified]`. **But the improvement is not an accounting artifact:** the registered
   wall (0.762 at nb 52) and the plain product count `total` (0.828) fall in step and independently of the
   inversion count, and the wall tracks `total` — real executed work is removed, confirmed end-to-end in seconds.
   The verdict rests on `total`, `relmul` and the wall, not on S_w.
2. **The ACTIVE-line-and-draft-PR-first step was done out of order, and the push block that caused it has since
   cleared.** The project's first-step rule (add the `docs/ACTIVE.md` line, commit it alone, push, open a
   **draft** PR before other work) requires a push, and for a week no push from this session was possible: the
   benchrec pre-push hook refused every one. Measured on this branch's tree before the merges, the gate reported
   `706 problem(s) across 109 record(s)`; **that figure is a property of the tree it was measured on and is not
   stable**, so it is quoted here with its tree and not as a standing fact about the repository. None of those
   records came from this study. The messages were of the form *"raw `<path>` is neither in Git, nor in a
   `.artifacts.json` manifest, nor marked uploaded"*, plus a missing report and one record still open; grepping
   that output for credential-shaped causes (`aws`, `s3`, `token`, `credential`, `denied`, `forbidden`, `expired`)
   returns no credential error, so **the cause was missing raw files, not an invalid S3 credential** — an earlier
   draft of this README asserted an "invalid S3 pointer" cause that the gate output does not support, and that
   claim is withdrawn. The orchestrator directed that it not be worked around (*"no `BENCHREC_SKIP` unless the
   owner allows it, no hook or settings edits, no commits through the REST API, no other transport"*), so the
   `docs/ACTIVE.md` line was committed locally as `2963d7f61` and the work was held on the branch and in the
   checkpoint git ref until the session owner, asked directly, approved a permission rule. The line was then
   pushed alone and the draft PR opened before the rest. **The block has since cleared: on this branch's merged tree the
   gate passes on its own** (`benchrec: OK, 159 record(s), progress report current`, exit 0) and the last pushes of
   this branch carried no skip at all. What cleared it is PR #2562 (`fix/bench-records-evidence-loss-20261210`,
   commit `2b52020fa`), which declared the previously-undeclared raw evidence through digest-pinned
   `.artifacts.json` manifests; `stored_ok` accepts a referenced file either on disk **or** through such a
   manifest, and 1022 of those manifests are tracked at this head.

   That verdict was measured in a **clean detached worktree of this head with zero untracked files and
   `core.sparseCheckout` unset** (150441 of 150504 tracked files materialised), and the same check passes on a
   clean worktree of `main` alone. The condition matters and is the generalisable point: `stored_ok` tests
   `(root / p).is_file()` and `artifact_manifests` globs `.artifacts.json` by `root.rglob`, both against **disk**,
   so a gate count is a property of the commit *and* of how completely that commit is checked out — a sparse or
   partial checkout inflates it without limit by hiding the very manifests that satisfy it. This is not hypothetical: the
   contrary figure that prompted this paragraph was measured in a sparse checkout that had materialised **52 of
   the 1022** tracked manifests, and desparsifying it reproduced the passing gate. Anyone quoting a count should
   confirm where they measured it, with
   `git config core.sparseCheckout` and `find . -name .artifacts.json | wc -l` against
   `git ls-tree -r --name-only HEAD | grep -c '\.artifacts\.json$'`. An earlier version of this disclosure
   reported the passing gate from a live working container before any clean-tree check had been run; the claim
   survived that check, but it should not have been made before it. `[pcc:unverified]`
3. **Where `*_SKIP` was used.** One use for the scratch feasibility profile of PREREG Disclosure 1. For the
   pushes: none was attempted until the session owner approved a permission rule, an initial attempt having been
   left unretried when the auto-mode classifier denied it; after that approval the branch's pushes carried
   `BENCHREC_SKIP` with a reason string stating that the gate failure was in records that are not this study's and
   saying whether the push carried this study's own closed record. The last push carried **no skip**, because by
   then the gate passed unaided. `BENCHREC_SKIP` skips the gate rather than satisfying it, and that is stated on
   each use. No hook, settings file or alternative transport was touched at any point.
4. **No novelty claim.** The `research-kb` MCP server was unreachable from this session; the
   discriminant/Stickelberger-parity classification is textbook. The contribution under test is the measured
   effect on this engine and the bit-identity of its output, nothing more.
5. **Within-engine, one host, noisy timing.** Every ratio is this binary against itself on one shared cloud
   container; `isolation` is unstated in the bench record. The deterministic counters (`total`, `relmul`, E0) are
   noise-free; wall and end-to-end carry the ±~15 % band of the replay.
6. **Predictions were not blind at nb 40/48 for `f14`** (scratch seed 7; PREREG Disclosure 3). They were blind at
   nb 44, nb 52, for `f2`, for the walk, and for every measured seed.

## Files

- [`PREREG.md`](PREREG.md) — frozen pre-registration.
- [`summary.json`](summary.json) / [`tables.md`](tables.md) — summarizer output (and `.frozen` variants).
- [`replay.json`](replay.json) / [`replay.md`](replay.md) — A/A replay check.
- [`fastsmooth-chart.svg`](fastsmooth-chart.svg) / [`report.pdf`](report.pdf) — one-page visuals.
- [`fastsmooth_ab.sh`](fastsmooth_ab.sh), [`fastsmooth_summary.py`](fastsmooth_summary.py),
  [`fastsmooth_replay_check.py`](fastsmooth_replay_check.py), [`make_visuals.py`](make_visuals.py) — runner,
  summarizer, replay check, visuals.
- `fastsmooth-runs.tar.gz` — the 112 raw run JSONs (archived in the bench record; raw data in S3 by SHA-256).

## Reproduce

```
E=suite/docs/highgenus/evidence/hec-fastsmooth-20261208
bash $E/fastsmooth_ab.sh measured /path/to/out      # 112 cells, serial, RAYON_NUM_THREADS=1
python3 -I $E/fastsmooth_summary.py measured /path/to/out --json $E/summary.json --md $E/tables.md
python3 -I $E/fastsmooth_replay_check.py /path/to/out --json $E/replay.json --md $E/replay.md
python3 -I $E/make_visuals.py $E/summary.json $E/replay.json $E/fastsmooth-chart.svg $E/report.pdf
```
