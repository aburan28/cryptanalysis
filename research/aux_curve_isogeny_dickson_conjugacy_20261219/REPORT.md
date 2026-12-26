# Auxiliary-curve (2-isogeny) index calculus is weakly dominated in solving degree by its Dickson conjugate: one degree worse at small depth, tied after a measured rejoin

2026-12-19 · branch `aburan28/gifted-volta-f8oqcl` · study `research/aux_curve_isogeny_dickson_conjugacy_20261219`

**All figures `[pcc:unverified]`.** Stage diagnostic of the solver axis
(AGENTS.md). It prices no pipeline, reports no `S`, claims no improvement over
matched rho, and decides nothing on its own. Toy field, known-answer systems.
A measured *absence* of an auxiliary-curve advantage is the outcome, as the
honest scope allows.

## Question

The PKM auxiliary-curve factor base (Petit–Kosters–Messeng §3.4) builds
membership on the T2 tower through the rational x-map of a 2-isogeny chain on
the supersingular curve `y^2 = x^3 + x`. The trunk IC thesaurus records this
construction as *being* the T2 tower, closes it as "a constant", and notes that
"solving degree is not presentation-invariant: the rational coordinate costs +1
degree from t=2 and the circle +1 from t=3, rejoining at the largest cells".
The `P-256 aligned auxiliary factor base` entry still names its next
discriminating action as "the original m=2–7 / depth-8 tests" and warns: "Do
not infer complexity from component comparisons."

So the open, testable question is narrow: the 2-isogeny Vélu presentation and
the Dickson `x^2 - 2` (torus) presentation are **conjugate presentations of the
same norm-one T2 Kummer tower** on the x-line. On the sparse tower engine both
reduce to degree-2 square rules of the form `y_j^2 = a·y_j·y_{j+1} + b·y_{j+1} +
c·y_j + d`. They are **not** a one-coefficient edit of each other: the Vélu rule
is `(a,b,c,d) = (1, -xi, xi, -tau)` and the Dickson rule is `(0, 1, 0, 2)`, so
all four coefficients differ. What the Vélu rule adds that the Dickson rule
lacks is the only **new monomial type** — the mixed product `y_j·y_{j+1}` (its
`a=1`) — together with a same-variable linear term (`c=xi != 0`); the `b` and
`d` constants differ too. The `y_j·y_{j+1}` product is the term that can raise a
Macaulay-type bound, so it is the natural suspect, but the arms are not
otherwise identical. The question: does the Vélu presentation cost solving
degree against its Dickson conjugate, and if so does the cost stay fixed, grow,
or close as the tower deepens?

## Metric

Each F4 run records three degree statistics, and they are not interchangeable:

- **`solving_degree_max` (`D_max`)** — the highest step degree at which the basis
  gains an element (or `1` appears). This is *the solving degree* as the engine
  and the IC framework define it (`f4_fp_tower.rs` docs; `docs/ic/FRAMEWORK.md`
  §3): it bounds the largest Macaulay matrix the solve forms, so it is the
  complexity-relevant degree. **All claims here are about `D_max`.**
- **`last_productive_degree`** — the degree of the *last* productive step. It is
  a trailing statistic: for a zero-dimensional solve the final useful reduction
  often sits well below `D_max`. Its arm-to-arm difference is small and
  sign-inconsistent (noise around 0); it does **not** carry the `D_max`
  separation, and is not a solving-degree proxy here.
- **`degree_reached`** — the highest degree F4 *processed*, including a final
  non-productive step; on planted systems it can overshoot `D_max` by one, so
  its arm-to-arm difference is noisier than `D_max`'s.

So the result below is a statement about the framework's solving degree, not a
blanket "cheaper". The raw three-field values per cell are in `data/*.jsonl`
(fields `solving_degree_max`, `last_productive_degree`, `degree_reached`); the
`D_max` separation is the robust one, as the next section shows.

## Answer

Measured on the framework's solving degree `D_max` (defined under *Metric*
below), the auxiliary-curve (Vélu) presentation **never has a lower solving
degree** than its Dickson conjugate, and has a solving degree **one higher at
small depth**; the gap **closes to zero** as `t` grows. The isogeny side is flat
at its plateau from the smallest depth; the Dickson side starts one degree lower
and rises to the same plateau. The separation is in `D_max` specifically (see
*Metric*), and is stable across instances (see *Robustness to instance*).

| m | t | isogeny D_max | torus/Dickson D_max | gap (iso − Dickson) |
|--:|--:|:--:|:--:|:--:|
| 2 | 2 | 5 | 4 | **+1** |
| 2 | 3 | 5 | 4 | **+1** |
| 2 | 4 | 5 | 4 | **+1** |
| 2 | 5 | 5 | 4 | **+1** |
| 2 | 6 | 5 | 5 | 0 |
| 2 | 7 | 5 | 5 | 0 |
| 2 | 8 | 5 | 5 | 0 |
| 2 | 9 | 5 | 5 | 0 |
| 3 | 2 | 6 | 5 | **+1** |
| 3 | 3 | 6 | 6 | 0 |
| 3 | 4 | 6 | 6 | 0 |

(`tower` control, non-timed-out cells, sparse engine `f4_fp_tower`. Each `D_max`
is the single-seed value; planted and random targets agree, and the value is
constant across 16 (m=2) / 12 (m=3) instances per cell — see *Robustness to
instance*.)

The gap is `≤ +1`, always against the auxiliary presentation, and vanishes at
`t ≥ 6` (m=2) / `t ≥ 3` (m=3): both presentations plateau at the same `D_max` —
5 at m=2, 6 at m=3. **The auxiliary (Vélu) presentation never has a lower `D_max`
than its Dickson conjugate at any measured cell.** The Vélu rule's extra
`y_j·y_{j+1}` monomial (and its other coefficient differences, see *Question*)
raise `D_max` by one until the tower is deep enough that the Dickson side catches
up, after which the two agree.

*What the plateau value is not claimed to be.* This study ran only the `tower`
and `null` presentations, not a no-tower summation-only control, so it does
**not** establish that the plateau (5 / 6) equals the solving degree of the bare
Semaev `S_{m+1}` system without any membership tower. Note that `torus` sits one
degree *below* the plateau at small depth and `null` makes the same jump as
`tower` at the rejoin, so the plateau is a property of these tower systems as
measured, not an attribution to the summation part alone. The claim is strictly
the three-way comparison `isogeny` vs `torus` vs `null`. This reproduces and
sharpens the thesaurus's "rejoining at the largest cells" into a measured gap(t)
curve with the rejoin depth pinned (t=6 at m=2 on M31).

## Robustness to instance

The baseline ladder samples one `(target curve, target point)` per arm per cell,
and the two arms do **not** share an instance (the Vélu arm's target curve and
point are drawn independently of the Dickson arm's; the Vélu arm additionally
carries the fixed supersingular auxiliary curve `y^2 = x^3 + x`, recorded in each
row's `info.aux_*`, while the row's `curve` field is the *target* curve, not the
auxiliary one). For a ±1 integer effect that is a real confound. To rule it out,
`D_max` was re-measured over **8 independent seeds × {planted, random} = 16
instances per cell** (m=2) and **6 seeds × 2 = 12 per cell** (m=3), each seed a
fresh target curve and point. `D_max` has **zero variance** across instances:

| m | t | isogeny `D_max` (distinct values : count) | torus `D_max` | gap |
|--:|--:|:--|:--|:--:|
| 2 | 2–5 | 5 : 16/16 (each t) | 4 : 16/16 | **+1** |
| 2 | 6–7 | 5 : 16/16 | 5 : 16/16 | 0 |
| 3 | 2 | 6 : 12/12 | 5 : 12/12 | **+1** |
| 3 | 3–4 | 6 : 12/12 | 6 : 12/12 | 0 |

Every instance in a cell returns the same `D_max`; the `+1` gap and the rejoin
depth do not move with the curve or the target. So the separation is a property
of the presentation, not of the sampled instance. Data: `data/robust/*.jsonl`,
summary `data/robustness.json`.

## Validity control (dense engine)

The dense F4 engine (raw systems, tower equations in the matrix, no rewrite)
reproduces the identical `D_max` at every cross-checked cell — both the `+1` gap
*and the rejoin* — so neither is an artifact of the sparse tower engine:

| engine | m=2 t=2 | t=3 | t=4 | t=5 | **t=6** | m=3 t=2 | **t=3** |
|:--|:-:|:-:|:-:|:-:|:-:|:-:|:-:|
| sparse `f4_fp_tower` | 5/4 | 5/4 | 5/4 | 5/4 | **5/5** | 6/5 | **6/6** |
| dense `f4_fp`        | 5/4 | 5/4 | 5/4 | 5/4 | **5/5** | 6/5 | **6/6** |

(isogeny / torus `D_max`. The dense engine agrees on the `+1` gap at small depth
and on the rejoin at m=2 t=6 and m=3 t=3. Dense matrices are wider — e.g. 42 vs
16 cols at m=2 t=2 — but the solving degree is the same. `degree_reached`
differs between engines on planted targets, as expected for two different F4
realizations; `D_max` does not.)


## Why this closes the lever, not opens it

- The only regime in which the auxiliary-curve presentation could *matter* for
  the solver is one where it **lowers** solving degree versus the plain `x^2-2`
  tower. It never does: the measured gap is `0` or `+1` in its disfavour.
- The `null` negative control equals the `tower` control at every measured cell
  (e.g. m=2 isogeny: both D_max=5 at every t; m=2 torus: both D_max=4 for t=2..5 and both D_max=5 for t=6..9). So the solving
  degree is fixed by the presentation's monomial support under the tower
  rewrite, **not** by the planted decomposition — consistent with a
  presentation artifact, not a structural feature of the curve.
- Neither tower presentation drives `D_max` below the other's plateau at any
  measured cell, so neither is a lever *relative to the other*. (This study did
  not run a no-tower summation-only baseline, so it does not quantify either
  tower against a bare-Semaev system — see *Honest scope*.)

This is an obstruction result: on the T2 auxiliary-curve factor base, the
rational-isogeny presentation is weakly dominated in `D_max` by its Dickson
conjugate — strictly worse by one at small depth, tied after the rejoin, never
lower `[pcc:unverified]`. (At the rejoin the two are tied in `D_max`; the matrix
width `max_cols_to_solution` is close and not systematically ordered — e.g. at
m=2 t=6, torus 1223 vs isogeny 1182 — so neither presentation is cheaper there.)
It gives no route below matched rho and makes no such claim.

## Honest scope / limits

- Toy field M31 only, arities m=2,3, depth to the per-system budget (m=2 to t=9,
  m=3 to t=4 under 20–30 s). Deeper `t` and m≥4 time out on this 4-vCPU
  container and are not measured; the plateau is stable over the measured range
  but not proven to persist.
- D_max is the F4 solving degree, not a proof of the Nullstellensatz / last-fall
  degree. It is an upper read on this instrument.
- Only `tower` and `null` presentations were run; **no no-tower summation-only
  control**, so the plateau value is not attributed to the bare Semaev system,
  and the claim is the `isogeny`/`torus`/`null` comparison only.
- No `S`, no rho/BSGS comparison, no benchmark row. Every number
  `[pcc:unverified]` until a claim record says otherwise.

## Reproduce

```sh
cd suite
B=target/release/examples/pkm_tower_pilot
cargo build --release --example pkm_tower_pilot
# isogeny (auxiliary curve) side, m=2, sparse tower engine (seed as frozen in PROTOCOL.md)
$B --p 2147483647 --kinds isogeny --aux-supersingular --m 2 \
   --t-min 2 --max-t 12 --controls tower,null --planted 1 --random 1 \
   --ladder-t none --engine tower --budget 20 --seed 1347112276
# Dickson / torus conjugate, same cells
$B --p 2147483647 --kinds torus --m 2 \
   --t-min 2 --max-t 12 --controls tower,null --planted 1 --random 1 \
   --ladder-t none --engine tower --budget 20 --seed 1347112276
# m=3 (max-t-m3 caps the m=3 depth; budget 25 as in data/m3_*.jsonl)
$B --p 2147483647 --kinds isogeny --aux-supersingular --m 3 \
   --t-min 2 --max-t-m3 8 --max-t 8 --controls tower,null --planted 1 --random 1 \
   --ladder-t none --engine tower --budget 25 --seed 1347112276
$B --p 2147483647 --kinds torus --m 3 \
   --t-min 2 --max-t-m3 8 --max-t 8 --controls tower,null --planted 1 --random 1 \
   --ladder-t none --engine tower --budget 25 --seed 1347112276
# dense f4 validity control (drop --engine tower): small t and the rejoin cells
$B --p 2147483647 --kinds torus --m 2 --t-min 2 --max-t 6 \
   --controls tower --planted 1 --random 1 --ladder-t none --budget 60 --seed 1347112276
$B --p 2147483647 --kinds isogeny --aux-supersingular --m 3 --t-min 2 --max-t-m3 3 --max-t 3 \
   --controls tower --planted 1 --random 1 --ladder-t none --budget 60 --seed 1347112276
```

**PDF / store note.** `REPORT.pdf` is generated from `REPORT.md` + the SVG figure but is **not committed**: it exceeds the in-Git data threshold (`tools/artifacts`), and the S3 artifact store is unreachable in this environment (no AWS CLI / credentials), so it cannot be pushed to the store either. The committed `figures/solving_degree_vs_depth.svg` (vector) and `.png` (39 KiB) carry the graph; regenerate the PDF with `pandoc REPORT.md` + headless Chrome. Recorded blocker, consistent with prior studies' `await S3 access`.

Instance-robustness
sweep (8 seeds m=2, 6 seeds m=3), each seed a fresh target curve/point:

```sh
for seed in 11 22 33 44 55 66 77 88; do
  $B --p 2147483647 --kinds isogeny --aux-supersingular --m 2 --t-min 2 --max-t 7 \
     --controls tower --planted 1 --random 1 --ladder-t none --engine tower \
     --seed $seed --out data/robust/m2_isogeny_s$seed.jsonl
  $B --p 2147483647 --kinds torus --m 2 --t-min 2 --max-t 7 \
     --controls tower --planted 1 --random 1 --ladder-t none --engine tower \
     --seed $seed --out data/robust/m2_torus_s$seed.jsonl
done
```

Data: `data/*.jsonl`, consolidated in `data/consolidated.json`. Figure:
`figures/solving_degree_vs_depth.svg` / `.png`. Protocol frozen in
`PROTOCOL.md`.
