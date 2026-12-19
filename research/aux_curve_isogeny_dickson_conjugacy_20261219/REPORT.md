# Auxiliary-curve (2-isogeny) index calculus is strictly dominated by its Dickson conjugate: a measured solving-degree gap that closes with depth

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
same norm-one T2 Kummer tower** on the x-line. On the sparse tower engine they
reduce to degree-2 square rules that differ in exactly one coefficient — the
mixed `y_j·y_{j+1}` cross term (Vélu `a=1`, Dickson `a=0`). Does that cross term
cost solving degree, and if so does the cost stay fixed, grow, or close as the
tower deepens?

## Answer

The auxiliary-curve (Vélu) presentation is **never cheaper** than its Dickson
conjugate and is **strictly worse by one solving degree at small depth**; the
penalty **closes to zero** as `t` grows. The isogeny side is flat at its plateau
from the smallest depth; the Dickson side starts one degree lower and rises to
the same plateau.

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

(`tower` control, non-timed-out cells, sparse engine `f4_fp_tower`. Each D_max is
the min over the planted and random target at that cell; they agree.)

The gap is `≤ +1`, always against the auxiliary presentation, and vanishes at
`t ≥ 6` (m=2) / `t ≥ 3` (m=3). Both presentations plateau at the same solving
degree — 5 at m=2, 6 at m=3 — which is the degree the Semaev summation part
reaches on its own. **The auxiliary curve contributes nothing below that
plateau; the rational x-map only adds a cross term that costs one degree until
the tower is deep enough to absorb it.** This reproduces and sharpens the
thesaurus's "rejoining at the largest cells" into a measured gap(t) curve with
the rejoin depth pinned (t=6 at m=2 on M31).

## Validity control (dense engine)

The dense F4 engine (raw systems, tower equations in the matrix, no rewrite)
reproduces the identical gap, so it is a property of the system and not of the
sparse tower engine:

| engine | m | t=2 | t=3 | t=4 |
|:--|--:|:--:|:--:|:--:|
| sparse `f4_fp_tower` | 2 | 5 / 4 | 5 / 4 | 5 / 4 |
| dense `f4_fp`        | 2 | 5 / 4 | 5 / 4 | 5 / 4 |

(isogeny / torus D_max; dense matrices are wider — e.g. 42 vs 16 cols at t=2 —
but the solving degree is the same.)

## Why this closes the lever, not opens it

- The only regime in which the auxiliary-curve presentation could *matter* for
  the solver is one where it **lowers** solving degree versus the plain `x^2-2`
  tower. It never does: the measured gap is `0` or `+1` in its disfavour.
- The `null` negative control equals the `tower` control at every measured cell
  (e.g. m=2 isogeny: both D_max=5; m=2 torus: both D_max=4). So the solving
  degree is fixed by the presentation's monomial support under the tower
  rewrite, **not** by the planted decomposition — consistent with a
  presentation artifact, not a structural feature of the curve.
- The plateau value is the Semaev summation degree reached without any tower
  help, so the tower (either presentation) adds no exponent benefit at these
  arities and depths.

This is an obstruction result: on the T2 auxiliary-curve factor base, the
rational-isogeny presentation is dominated by its Dickson conjugate, and neither
beats the summation-only solving degree `[pcc:unverified]`. It gives no route
below matched rho and makes no such claim.

## Honest scope / limits

- Toy field M31 only, arities m=2,3, depth to the per-system budget (m=2 to t=9,
  m=3 to t=4 under 20–30 s). Deeper `t` and m≥4 time out on this 4-vCPU
  container and are not measured; the plateau is stable over the measured range
  but not proven to persist.
- D_max is the F4 solving degree, not a proof of the Nullstellensatz / last-fall
  degree. It is an upper read on this instrument.
- No `S`, no rho/BSGS comparison, no benchmark row. Every number
  `[pcc:unverified]` until a claim record says otherwise.

## Reproduce

```sh
cd suite
B=target/release/examples/pkm_tower_pilot
cargo build --release --example pkm_tower_pilot
# isogeny (auxiliary curve) side, m=2, sparse tower engine
$B --p 2147483647 --kinds isogeny --aux-supersingular --m 2 \
   --t-min 2 --max-t 12 --controls tower,null --planted 1 --random 1 \
   --ladder-t none --engine tower --budget 20
# Dickson / torus conjugate, same cells
$B --p 2147483647 --kinds torus --m 2 \
   --t-min 2 --max-t 12 --controls tower,null --planted 1 --random 1 \
   --ladder-t none --engine tower --budget 20
```

**PDF / store note.** `REPORT.pdf` is generated from `REPORT.md` + the SVG figure but is **not committed**: it exceeds the in-Git data threshold (`tools/artifacts`), and the S3 artifact store is unreachable in this environment (no AWS CLI / credentials), so it cannot be pushed to the store either. The committed `figures/solving_degree_vs_depth.svg` (vector) and `.png` (39 KiB) carry the graph; regenerate the PDF with `pandoc REPORT.md` + headless Chrome. Recorded blocker, consistent with prior studies' `await S3 access`.

Data: `data/*.jsonl`, consolidated in `data/consolidated.json`. Figure:
`figures/solving_degree_vs_depth.svg` / `.png`. Protocol frozen in
`PROTOCOL.md`.
