# Auxiliary-curve obstruction round 2: the solving-degree plateau is m+3, and the isogeny penalty confines to shallower towers as arity grows

2026-12-21 · branch `aburan28/gifted-volta-f8oqcl` · continues `RES-aux-curve-isogeny-dickson-conjugacy-20261219` (cryptanalysis#3057, merged)

**All figures `[pcc:unverified]`.** Stage diagnostic of the solver axis. No `S`,
no rho comparison, no sub-rho claim; toy field M31, known-answer systems. A
measured persistence of the obstruction is the outcome, not an improvement.

## Question

Round 1 measured, at m=2 and m=3, that the 2-isogeny Vélu presentation of the T2
membership tower has an F4 solving degree one higher than its Dickson `x^2-2`
conjugate at small depth, rejoining at larger depth, with `null` equal to
`tower`. Its *Honest scope* flagged that the plateau was "stable over the
measured range but not proven to persist" and that m≥4 timed out. This round
pushes to **m=4** and asks three questions: does the plateau persist; how do the
plateau value and the rejoin depth move with arity; and at the flat degree, how
does the F4 matrix width grow with `|V| = 2^t`, equally for both presentations?

## Answer

**The observed plateau value is `m+3`, the rejoin depth falls as `m` grows, and
the auxiliary (Vélu) presentation is never below its Dickson conjugate at any
measured cell** (the m=4 gap-0 is instance-robust across 12 curves per cell; see
*Instance robustness at m=4*). `D_max` per `(m, t)` (isogeny / torus, `*` = timed
out, a lower read, not a completed solve):

| m | small `t` | large `t` | plateau `D_max` | rejoin depth (gap→0) |
|--:|:--|:--|:--:|:--:|
| 2 | 5 / 4 (+1), t=2..5 | 5 / 5 (0), t=6..9 | 5 | t=6 |
| 3 | 6 / 5 (+1), t=2 | 6 / 6 (0), t=3..4 | 6 | t=3 |
| 4 | 6 / 6 (0), t=2 | 7 / 7 (0), t=3; t=4 timed out\* | 7 (at t=3) | ≤ 2 |

- **Observed plateau = `m+3`** (5, 6, 7 at m=2,3,4), set by the arity of the
  Semaev chain, not the tower presentation. Caveat on m=4: the value 7 is
  observed at t=3 (across 12 instances, see below), t=2 is one below it (6 =
  m+2), and t=4 times out — so at m=4 the plateau value is established at one
  depth, not shown to persist in `t` (unlike m=2, flat over t=2..9). `m+3` is
  the observed plateau value per arity, not a proof it holds for all `t` or m≥5.
- **Rejoin depth falls with `m`** (t=6 at m=2, t=3 at m=3, and at m=4 the gap is
  already 0 at the smallest measured depth t=2). The Vélu `+1` penalty confines
  to ever-shallower towers as arity grows. At no measured `(m, t)` is the
  auxiliary presentation below its Dickson conjugate.
- **`null` = `tower`** at every m=4 cell too (6, 7, 7), as in round 1: the degree
  is fixed by the presentation's monomial support, not the planted decomposition.

### Instance robustness at m=4

The m=4 ladder above samples one `(target curve, point)` per arm per cell, and —
because the pilot folds the presentation kind into the cell seed — the two arms
are built on **different, geometrically non-isomorphic** target curves (e.g. at
t=2 the source j-invariants are `j_iso = 1893700244` vs `j_tor = 597479029` mod
`p`). So the m=4 comparison is not instance-paired. It is validated instead by
re-measuring `D_max` over **6 seeds × {planted, random} = 12 instances per
cell**, each a fresh curve and point:

| cell | isogeny `D_max` | torus `D_max` | gap |
|:--|:--|:--|:--:|
| m=4, t=2 | 6 : 12/12 | 6 : 12/12 | 0 |
| m=4, t=3 | 7 : 12/12 | 7 : 12/12 | 0 |

Both arms return the *same* `D_max` across 12 independent curves per cell, zero
variance. So `D_max` is curve-independent here, and the non-paired design does
not confound the `D_max` comparison: the gap is 0 at m=4 regardless of the
source curve. Data: `data/robust/m4_*.jsonl`. (This does not make the arms a
matched-instance comparison; it shows the quantity being compared does not
depend on the instance.)

### The flat degree does not mean flat cost

`D_max` plateaus, but the F4 matrix width at that degree keeps growing with
`|V| = 2^t`. Within each arm the width-growth exponent (slope of
`log2(max_cols_to_solution)` vs `t`, non-timed-out `tower`/random cells) is:

| m | isogeny width exponent | torus width exponent |
|--:|:--:|:--:|
| 2 | `|V|^1.32` (8 pts) | `|V|^1.30` (8 pts) |
| 3 | `|V|^2.46` (3 pts) | `|V|^2.47` (3 pts) |
| 4 | 2 clean points, no fit | 2 clean points, no fit |

The exponent grows with `m` (≈1.3 at m=2, ≈2.5 at m=3). The two arms' exponents
are close, but — unlike `D_max`, which was shown curve-independent above — the
width per cell is **not** instance-controlled here (the arms use different source
curves, and width was not re-measured over seeds), so the arm-to-arm width
agreement is descriptive, not a controlled result, and no width difference is
attributed to presentation. The point that survives is within-arm: even where the
solving degree ties, the linear-algebra cost still grows polynomially in `|V|`, so
the flat degree does not make the method cheap.

## Why this hardens the obstruction

Round 1 showed the auxiliary presentation is never cheaper in solving degree at
m=2,3. Round 2 extends that to m=4, where the two arms tie in `D_max` (gap 0) at
t=2 and t=3 with zero variance across 12 curves per cell, and adds the structural
fact that the observed plateau value follows `m+3`. Together they say the Vélu
auxiliary-curve presentation and the plain `x^2-2` tower reach the same solving
degree up to a small-depth penalty that only the auxiliary side pays and that
shrinks as arity grows. There is no measured `(m, t)` where the auxiliary curve
lowers `D_max`. (The method is not cheap regardless: within each arm the width at
the plateau grows polynomially in `|V|`; the arm-to-arm width comparison is not
instance-controlled and no advantage is claimed from it.)

## Bearing on a last-fall-degree lower bound

The thesaurus calls a `t`-growing last-fall-degree lower bound "the single
missing theorem behind the whole PKM question." This data is evidence about its
shape: on these systems the F4 solving degree does **not** grow with `t` at fixed
`m` — it plateaus at `m+3` — so a `t`-growing bound does **not** hold for the F4
solving degree of the chained-S3 + tower system at the measured arities. A bound
that grows in `t` would have to be a statement about a different quantity (e.g. a
Nullstellensatz / last-fall degree that the F4 solving degree does not witness
here), or hold only at arities beyond m=4. This is a negative constraint on where
such a theorem can live, not the theorem.

## Honest scope / limits

- Toy field M31. m=4 reaches only t=2,3 cleanly; t=4 times out at 120 s on 4
  vCPU and reads as `D_max ≥ 7`. The plateau is bounded over the measured range,
  not proven to persist for all `t` or for m≥5.
- `D_max` is the F4 solving degree on this instrument, not a last-fall-degree
  proof; no bound on the last-fall degree is established. The `m+3` plateau value
  and the width exponents are fits over few points (m=4 width has only 2 clean
  points, no fit).
- The two arms are built on different source curves (the pilot folds the
  presentation kind into the seed), so the comparison is not instance-paired. The
  `D_max` comparison is validated by its zero variance across instances (m=4
  shown explicitly; m=2,3 in round 1); width per cell is **not** instance-
  controlled, so no width difference is attributed to presentation, and t=4
  widths are partial (timed out, not widths to a completed solution).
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

(Run from `suite/`; the `--out` path writes into this study's `data/` directory.
The multi-seed robustness and dense-f4 cross-check snippets in round 1's REPORT
apply unchanged with `--m 4`.)

Data: `data/m4_*.jsonl`, synthesis in `data/synthesis.json` (round-1 m=2,3 data
lives in `research/aux_curve_isogeny_dickson_conjugacy_20261219/data/`). Figure:
`figures/round2_synthesis.svg` / `.png`. Protocol frozen in `PROTOCOL.md`.
