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

**The plateau value is exactly `m+3`, the rejoin depth falls as `m` grows, and
the auxiliary (Vélu) presentation is never below its Dickson conjugate at any
measured cell.** `D_max` per `(m, t)` (isogeny / torus, `*` = timed out, a lower
read):

| m | small `t` | large `t` | plateau `D_max` | rejoin depth (gap→0) |
|--:|:--|:--|:--:|:--:|
| 2 | 5 / 4 (+1), t=2..5 | 5 / 5 (0), t=6..9 | 5 | t=6 |
| 3 | 6 / 5 (+1), t=2 | 6 / 6 (0), t=3..4 | 6 | t=3 |
| 4 | — | 6 / 6 (0) t=2; 7 / 7 (0) t=3,4\* | 7 | ≤ 2 |

- **Plateau = `m+3`** (5, 6, 7 at m=2,3,4). The plateau is set by the arity of
  the Semaev chain, not by the tower presentation.
- **Rejoin depth falls with `m`** (t=6, 3, 2). The Vélu `+1` penalty is confined
  to ever-shallower towers as arity grows, and at m=4 it is already absent at the
  smallest measured depth. At no `(m, t)` is the auxiliary presentation below its
  Dickson conjugate.
- **`null` = `tower`** at every m=4 cell too (6, 7, 7), as in round 1: the degree
  is fixed by the presentation's monomial support, not the planted decomposition.

### The flat degree does not mean flat cost

`D_max` plateaus, but the F4 matrix width at that degree keeps growing with
`|V| = 2^t`, and the growth exponent is the **same for both presentations**:

| m | isogeny width exponent | torus width exponent |
|--:|:--:|:--:|
| 2 | `|V|^1.32` (8 pts) | `|V|^1.30` (8 pts) |
| 3 | `|V|^2.46` (3 pts) | `|V|^2.47` (3 pts) |
| 4 | 2 clean points, no fit | 2 clean points, no fit |

(slope of `log2(max_cols_to_solution)` vs `t`, non-timed-out `tower`/random
cells.) The exponent grows with `m` (≈1.3 at m=2, ≈2.5 at m=3) but is
indistinguishable between the two arms at each `m`. So even in the regime where
the solving degree ties, the linear-algebra cost grows polynomially in `|V|`
identically for the two presentations — the auxiliary curve buys nothing in the
width exponent either.

## Why this hardens the obstruction

Round 1 showed the auxiliary presentation is never cheaper in solving degree at
m=2,3. Round 2 extends that to m=4 and adds two structural facts: the plateau is
a clean `m+3` law independent of presentation, and the cost at the plateau grows
with the same `|V|`-exponent for both arms. Together they say the Vélu
auxiliary-curve presentation and the plain `x^2-2` tower are the same instrument
up to a small-depth penalty that only the auxiliary side pays, and that shrinks
to nothing as arity grows. There is no regime, in anything measured, where the
auxiliary curve lowers the solving degree or the width exponent.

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
  proof. The `m+3` law and the width exponents are fits over few points
  (m=4 width has only 2 clean points, no fit).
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
     --budget 120 --seed 1347112276 --out data/m4_$kind.jsonl
done
```

Data: `data/m4_*.jsonl`, synthesis in `data/synthesis.json` (round-1 m=2,3 data
lives in `research/aux_curve_isogeny_dickson_conjugacy_20261219/data/`). Figure:
`figures/round2_synthesis.svg` / `.png`. Protocol frozen in `PROTOCOL.md`.
