# `ic hec`: plane-quartic supplied targets; local development checks, 2026-12-03

Workspace goal item 21: `--d1/--d2 u:v` on `--model plane-quartic`, with the
base point as part of the target. These are not benchmark records: single
runs on one 4-core x86_64 cloud container, with no isolation; the timings
only give a rough idea. `[pcc:unverified]`

- The binary was built from commit `34839f806`. The reports observe `HEAD`
  `b1c2b5d3e`, which adds only the last control to [`run.sh`](run.sh)
  (`git_dirty: false`). The binary's BLAKE3 is in
  [`BINARY_BLAKE3`](BINARY_BLAKE3), taken from the reports'
  `software.binary_blake3`.
- Commands: [`run.sh`](run.sh). Table: [`table.py`](table.py) on `out/`,
  copied to [`table.md`](table.md). Reports are in `out/*.json`, stderr in
  `out/*.stderr`, and exit codes and wall seconds in `out/summary.tsv`.

## What a target is

On a plane quartic, `u:v` is the class `[D − deg u·P₀]`:

- `D` is the divisor of `(u, y − v)` in the chart `Z = 1` of the curve as
  given, with `u` monic and `u | F(x, v(x), 1)`.
- `P₀` is the base point. A plane quartic has no canonical point at infinity,
  so `P₀` must be stated with the pairs. `instance` prints it as
  `shape.base_point.arg`, and `--base-point` takes it back.

`instance` printed each target's pair and the base point. Each `run` took the
pair as `--d1/--d2` with `--base-point`, and never saw the logarithm
(`planted_k: null`).

## Round trips

| run | field | seed | base point | deg u (d1, d2) | planted k (instance) | recovered | N | exit | s | match |
|:--|:--|:--|:--|:--|--:|--:|--:|--:|--:|:--|
| `f103-custom-run` | F_103 | default | `62:0` (given) | 3, 3 | 98267 | 98267 | 116959 | 0 | 0.6 | yes |
| `f31-random-run` | F_31 | default | `13:0` (given) | 3, 3 | 166 | 166 | 211 | 0 | 0.7 | yes |
| `f2e5-random-run` | F_2^5 | default | `0:13` (given) | 3, 3 | 1220 | 1220 | 8423 | 0 | 2.7 | yes |
| `f3e3-random-run` | F_3^3 | default | `21:0` (given) | 3, 3 | 197 | 197 | 439 | 0 | 3.8 | yes |
| `klein-f23-full-run` | F_23 | default | `1:0:0` (given) | 4, 3 | 4846 | 4846 | 6104 | 0 | 0.3 | yes |
| `f103-custom-seed1-run` | F_103 | 1 | `62:0` (given) | 3, 3 | 98267 | 98267 | 116959 | 0 | 0.7 | yes |
| `f103-custom-seed1-control` | F_103 | 1 | `62:0` | 3, 3 | 98267 | 98267 | 116959 | 0 | 0.7 | yes |
| `f103-custom-seed9-run` | F_103 | 9 | `62:0` (given) | 3, 3 | 98267 | 98267 | 116959 | 0 | 0.8 | yes |
| `f103-custom-seed9-control` | F_103 | 9 | `62:0` | 3, 3 | 98267 | 98267 | 116959 | 0 | 0.8 | yes |
| `f103-given-run` | F_103 | 1 | `62:0` (given) | 3, 3 | 39560 | 39560 | 116959 | 0 | 0.6 | yes |
| `f103-other-base-control` | F_103 | default | `0:28` (given) | 3, 3 | 98267 | 7458 | 116959 | 0 | 0.7 | no (verified True) |

## What the rows show

These are single runs, so each figure is an observation, not a claim.

- **Every run given the instance's base point recovered the planted
  logarithm.** That covers prime fields, `F_{2^5}` and `F_{3^3}`, random and
  custom curves, and the Klein quartic over `F_23`.
- **The Klein quartic exercised two fallbacks.**
  - Its default base point `(1:0:0)` lies on the input line `Z = 0`, so it
    is printed as `X:Y:Z`.
  - `D₁`'s degree-3 divisor was not typical in the input coordinates, so its
    pair is `y + [P − P₀]` with `deg u = 4`.
  - The run solved `D₁`'s order `6104 = 2³·7·109` by Pohlig–Hellman.
- **`f31-random` needed per-draw random streams.** Before `34839f806`, the
  run skipped the draws its targets are not on and so consumed less of the
  shared stream. It then met a different curve from the one `instance` drew,
  and the base point was off the run's first draw (`usage: … the base point
  is not on the quartic`). That earlier output was not kept. Each draw now
  has its own stream.
- **The seed controls do not separate the base points on this curve.** The
  working models differ between seeds (`f.to_input` in the instance
  reports). In both, the working `x′ = 0` maps to the input line `Y = 0`, and
  the engine takes the first working point by `x′`. The only rational point
  of this curve with `Y = 0` is `(62:0)`, so the default `P₀` is the same at
  the default seed and at seeds 1 and 9. The `*-control` rows (no
  `--base-point`) match only because of that.
- **The base point is part of the target.** `f103-other-base-control` reads
  the same pairs at another rational point, `(0:28)`. The run solved that
  problem (logarithm 7458, verified by `[k]D₁ = D₂` in that normalization),
  not the planted one (98267).

The same round trips are CLI test `plane_quartic_targets_at_a_base_point`:
`F_103` at seeds 1 and 9, the Klein quartic and a random `F_31` curve,
plus usage errors for a pair off the curve, a base point off the curve and
`--base-point` on another model. The unit tests `supplied_targets_in_input_coordinates`
and `base_point_moves_targets_consistently` in `quartic.rs` cover the rest:
- rational points against the working model's places, an independent path;
- additivity over 7–8 points through the chunked path above degree 6;
- round trips of random classes;
- consistency of `[D − deg D·Q]` with `[D − deg D·P₀] − deg D·[Q − P₀]`.

Targets on curves whose order comes only from the relation lattice
(`--order-from lattice`, or counting and BSGS above their caps) were added
afterwards (workspace goal item 22):
[`../ic-hec-lattice-targets-20261203/`](../ic-hec-lattice-targets-20261203/).
