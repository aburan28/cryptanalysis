# Protocol: auxiliary-curve 2-isogeny vs Dickson-conjugate solving degree

Frozen 2026-12-19, before the ladder runs. Stage diagnostic of the `solver`
axis (AGENTS.md); it prices no pipeline, reports no `S`, and decides nothing on
its own.

## Question
On the PKM/Semaev tower factor base, the T2 membership tower admits two
presentations of the same x-line Kummer tower:

- **isogeny** — the 2-isogeny Velu rational x-map chain on the supersingular
  auxiliary curve `y^2 = x^3 + x` (order `p+1`). Square rule per level
  `y_j^2 = y_j*y_{j+1} - xi*y_{j+1} + xi*y_j - tau` (cross term `a=1`).
- **torus / Dickson** — the trace presentation `D_2(x) = x^2 - 2` of the same
  norm-one `T2` group. Square rule `y_j^2 = y_{j+1} + 2` (`a=0`).

They are conjugate on the x-line. On the tower engine both are degree-2 square
rules `y_j^2 = a*y_j*y_{j+1} + b*y_{j+1} + c*y_j + d`: Vélu `(1,-xi,xi,-tau)`,
Dickson `(0,1,0,2)` — all four coefficients differ, so they are not a
one-coefficient edit. The Vélu rule's distinctive feature is the only new
monomial type, the product `y_j*y_{j+1}` (`a=1`), plus a same-variable linear
term (`c=xi`). H: the isogeny (rational) side
pays a fixed `+1` solving-degree penalty from small `t` that the thesaurus
reports "rejoining at the largest cells" — test whether the gap is constant,
grows, or closes with depth `t`.

## Fixed inputs
- Field `p = 2147483647` (M31). `p = 3 mod 4` so `y^2=x^3+x` is supersingular,
  `#E = p+1 = 2^31`; the T2 side carries depth up to `t = 29`.
- Instrument `suite/examples/pkm_tower_pilot.rs` (release), `--engine tower`
  (sparse `f4_fp_tower`), with a dense `--engine f4` cross-check.
- Arities `m = 2, 3`. Depth `t` swept from 2 upward until every target at a
  depth exceeds the per-system budget (20-30 s).
- Controls: `tower` (the real membership system) and `null` (S3 monomial
  support, random coefficients, planted zero, same tower) — the negative
  control. One planted and one random target per cell. Seed 1347112276.
- Metric: `solving_degree_max` (D_max) and `max_cols_to_solution`. Every tower,
  Velu map and planted decomposition is checked before measurement
  (`planted_violations = 0` required); a construction bug stops the run.

## Reads / stop
- Gap(t, m) = D_max(isogeny) - D_max(torus) at matched (m, t), tower control,
  non-timed-out cells. Timeouts are resource limits, never a degree.
- Validity control: the dense `f4` engine must reproduce the same gap, or the
  gap is a tower-engine artifact and the result is void.
- Outcome (either way) is the gap(t) curve. No `S`, no rho comparison, no
  improvement claim; everything `[pcc:unverified]`.

## Amendment 2026-12-19 (pre-outcome, after a tier-2 review of the first draft)

1. Corrected the structural claim: the two square rules differ in all four
   coefficients, not only the cross term (see above). The `y_j*y_{j+1}` product
   is the only new monomial type and the natural suspect for a degree change,
   but the arms are not otherwise identical.
2. Added an instance-robustness read: re-measure `D_max` over 8 seeds (m=2) /
   6 seeds (m=3), each {planted, random}, each a fresh target curve and point,
   so a ±1 effect sampled once per cell cannot be an instance artifact. Kill the
   presentation claim if `D_max` varies across seeds within a cell.
3. Clarified that the reported metric is `solving_degree_max` only (the
   framework solving degree); `last_productive_degree` and `degree_reached` are
   trailing/overshoot statistics and are not solving-degree proxies here.
