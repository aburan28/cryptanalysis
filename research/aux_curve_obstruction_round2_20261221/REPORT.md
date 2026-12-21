# Auxiliary-curve obstruction round 2 (m=4): the two presentations reach equal solving degree, but no plateau is observed at m=4

2026-12-21 · branch `aburan28/gifted-volta-f8oqcl` · continues `RES-aux-curve-isogeny-dickson-conjugacy-20261219` (cryptanalysis#3057, merged)

**All figures `[pcc:unverified]`.** Stage diagnostic of the solver axis. No `S`,
no rho comparison, no sub-rho claim; toy field M31, known-answer systems.

> **Correction (2026-12-21), after a tier-2 review of the first draft.** The
> first draft of this round claimed the `D_max` plateau `m+3` extends to m=4 and
> that this rules out a `t`-growing last-fall-degree bound. **That was wrong and
> is retracted:** at m=4 the two uncensored depths are `D_max = 6` at t=2 and `7`
> at t=3 — the degree *increases* with `t` over the whole clean range, and the
> one discriminating cell (t=4) is censored (`D ≥ 7`, consistent with 8). So m=4
> shows **no plateau**; it is consistent with `D = t + 4`. The plateau and
> last-fall-degree statements belong to round 1's m=2 (flat `D=5` over t=2..9)
> and m=3 data, and are **not** extended by this round. What this round actually
> establishes is narrower (below).

## What this round establishes

**At m=4, the 2-isogeny Vélu presentation and the Dickson `x^2-2` conjugate reach
the same F4 solving degree at every measured depth** — `D_max = 6` at t=2 and `7`
at t=3, gap 0 for both — with the equality holding across 6 distinct source
curves per cell. This extends round 1's finding (the auxiliary presentation is
never cheaper in solving degree) to m=4: there is no auxiliary-curve advantage at
m=4 at the depths reached. It does **not** establish a plateau at m=4.

| m | isogeny `D_max` | torus `D_max` | gap | note |
|--:|:--|:--|:--:|:--|
| 4, t=2 | 6 | 6 | 0 | completed |
| 4, t=3 | 7 | 7 | 0 | completed |
| 4, t=4 | ≥7\* | ≥7\* | 0\* | timed out (120 s), lower read |

(`tower` control, random target; `null` equals `tower` at every cell, as in
round 1.) `D_max` rises `6 → 7` from t=2 to t=3, so at m=4 no plateau is
observed and the data does not bound how `D_max` grows past t=3.

## Instance dependence of `D_max` at m=4

The two arms are built on different source curves (the pilot folds the
presentation kind into the cell seed; e.g. at t=2 the source j-invariants are
`j_iso = 1893700244` vs `j_tor = 597479029` mod `p`), so the comparison is not
instance-paired. To check whether the curve matters, `D_max` was re-measured over
**6 distinct seeds × {planted, random} = 12 runs on 6 curves per cell** (planted
and random within a seed share the same curve, differing only in the target
point):

| cell | isogeny `D_max` | torus `D_max` |
|:--|:--|:--|
| m=4, t=2 | 6 (all 6 curves) | 6 (all 6 curves) |
| m=4, t=3 | 7 (all 6 curves) | 7 (all 6 curves) |

**Caveat on how much this shows.** Not only `D_max` but the entire matrix width
`max_cols_to_solution` is bit-identical across all seeds (959 at t=2, 9453 at
t=3 for isogeny; 1080 / 9451 for torus). That is, the random seed does not
perturb the system's monomial support at all — the system's structure, and hence
`D_max`, is a function of `(m, t, presentation)` on this instrument, not of the
curve or target. So this is **not** evidence that `D_max` is robust to a
perturbation that could have moved it; it shows the seed is not such a
perturbation. The de-confounding reading is therefore weak: the curve cannot
confound the `D_max` comparison because `D_max` does not depend on the curve by
construction, which is a structural fact, not a sampled robustness result.

**Detection power (positive control).** The instrument is not blind to
presentation: in round 1 at m=2, t=2..5 it reported `D_max = 5` for isogeny vs
`4` for torus — a real, repeated `+1` difference between the two presentations.
So where a presentation difference exists at this granularity, the metric sees
it; the gap-0 at m=4 is therefore a genuine null, not an undetectable one.

## Matrix width

Within each arm `D_max` is flat where it plateaus (round-1 m=2) but the matrix
width keeps growing with `|V| = 2^t`. A per-arm slope of
`log2(max_cols_to_solution)` vs `t` (round-1 m=2 cells, all at `D=5` for isogeny)
is ≈ `|V|^1.3`; at m=3 and m=4 the clean cells sit at *different* solving degrees
(e.g. m=4: `D=6` at t=2, `D=7` at t=3), so a single "width at the plateau degree"
exponent is not well defined there and none is fit. No width quantity is
attributed to presentation (the arms use different curves, and width was not
varied over a `D_max`-moving control). The only width point made is within-arm
and qualitative: even where the solving degree is flat, the linear-algebra cost
still grows with `|V|`, so a flat degree does not make the method cheap.

## Protocol deviations (disclosed)

- `PROTOCOL.md` set the outcome condition as "isogeny never below torus at m=4
  **and** the width exponents match." The width-exponent half was **not**
  evaluable at m=4 (only two clean depths, at different degrees), so the
  pre-registered conjunction was not met; only the first conjunct (gap ≥ 0) was
  checked. This report does not claim the pre-registered outcome.
- The 6-seed instance sweep is a **post-hoc addition** (added after the tier-2
  review), not part of the frozen `PROTOCOL.md`.

## Honest scope / limits

- Toy field M31. m=4 reaches only t=2 (`D=6`) and t=3 (`D=7`) cleanly; t=4 times
  out at 120 s (`D_max ≥ 7`, a lower read, not a completed solve). **No plateau
  is observed at m=4**, and the data is consistent with `D` continuing to grow in
  `t` (e.g. `D = t+4`).
- The plateau (`m+3`) and the "no `t`-growing F4 solving degree" reading are from
  round 1's m=2 (flat over t=2..9) and m=3; this round does not extend them, and
  claims no last-fall-degree bound.
- `D_max` is a function of `(m, t, presentation)` on this instrument,
  independent of the curve instance; the 6-curve sweep confirms this but does not
  constitute a sampled robustness result (the seed does not perturb the support).
- No `S`, no rho/BSGS comparison, no benchmark row, no summation-only control.
  Every number `[pcc:unverified]`.

## Reproduce

```sh
cd suite
B=target/release/examples/pkm_tower_pilot
cargo build --release --example pkm_tower_pilot
for kind in isogeny torus; do
  extra=""; [ "$kind" = isogeny ] && extra="--aux-supersingular"
  $B --p 2147483647 --kinds $kind $extra --m 4 --t-min 2 --max-t-m4 4 --max-t 4 \
     --controls tower,null --planted 1 --random 1 --ladder-t none --engine tower \
     --budget 120 --seed 1347112276 \
     --out ../research/aux_curve_obstruction_round2_20261221/data/m4_$kind.jsonl
done
```

(Run from `suite/`; `--out` writes into this study's `data/`.) Data:
`data/m4_*.jsonl`, 6-seed sweep `data/robust/m4_*.jsonl`, synthesis
`data/synthesis.json`. Round-1 m=2,3 data:
`research/aux_curve_isogeny_dickson_conjugacy_20261219/data/`. Figure:
`figures/round2_synthesis.svg` / `.png` (panel B's "plateau = m+3" line reflects
the round-1 plateau values; at m=4 the value 7 is the t=3 reading, not an
observed plateau).
