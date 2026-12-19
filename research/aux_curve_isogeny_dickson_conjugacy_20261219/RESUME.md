# Resume: cryptanalysis @ aburan28/gifted-volta-f8oqcl

## Goal
Auxiliary-curve (T2) tower factor base, solving-degree stage diagnostic. Measure
whether the 2-isogeny Velu rational-x-map presentation of the T2 membership tower
carries an F4 solving-degree penalty against its conjugate Dickson (x^2-2 / torus)
presentation, and whether any penalty grows with depth t. Both presentations are
the SAME T2 Kummer tower on the x-line; on the sparse tower engine (f4_fp_tower)
they differ only in the square-rule cross term (Velu a=1 vs Dickson a=0).

## Instrument / spec
suite/examples/pkm_tower_pilot.rs, --engine tower. Field p = 2147483647 (M31),
p = 3 mod 4 so y^2=x^3+x is supersingular with order p+1 = 2^31 (deep t on the
T2 side). kinds: isogeny (--aux-supersingular) vs torus. controls: tower + null
(negative control). arities m = 2,3,4. Read solving_degree_max (Dmax) and
max_cols_to_solution per cell.

## State
- ca-icx and pkm_tower_pilot built (release).
- Smoke m=2 t=2: isogeny Dmax=5 vs torus Dmax=4 (+1 penalty); null == tower on
  both sides. kummer m=2 t=1 Dmax=3. planted_violations=0 (constructions check).
- Next: sweep t for both kinds at m=2,3,4; tabulate the gap vs t.

## Stop / success
Diagnostic only; no S, no rho claim, no improvement claim. Everything
[pcc:unverified]. Outcome = the measured gap(t) curve: constant gap => the
isogeny presentation is strictly dominated by its Dickson conjugate and the
auxiliary curve adds nothing over the x^2-2 tower; growing gap would be the
only way the aux presentation could matter (and it would be a penalty, not a gain).
