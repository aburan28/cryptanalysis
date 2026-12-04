# Prime-field trace rank audit (Lean)

Date: 2026-12-03. Status: kernel-checked rank lemmas plus a concrete
`[pcc:unverified]` toy replay. This is a structural proof about the Dickson
trace factor base, **not** a sub-rho algorithm.

## What is proved

`lean/TraceTensorGate.lean` proves, in Lean 4.35.0 / Mathlib:

1. `linearIndependent_of_private_column` — rows with a private nonzero column
   where every other row vanishes are linearly independent. This is the exact
   rank form of the disjoint three-column Dickson trace orbits.
2. `not_mem_span_of_block_separated` — if every spanning row is supported in
   one block, distinct rows occupy distinct blocks, and each row has at least
   two nonzero columns in its block, then a nonzero row meeting each block in
   at most one nonzero column lies outside the span. This proves the note's
   support claim: a seven-term row taking at most one column from each trace
   orbit cannot be a linear combination of the free horizontal orbit rows.
   Such a row therefore **adds rank** if it exists.
3. The `mu_8190` arithmetic `2092 - 1 - 698 = 1393`.
4. `tensor_beta_gate`: `alpha < 1/2` with `beta = alpha/(2-alpha)` forces
   `beta < 1/3`.
5. `six_term_budget`: `B = p^(1/5)` and a quadratic locator give `B^2 =
   p^(2/5)`.
6. `seven_term_budget`: `B = p^(1/6)` gives `B^2 = p^(1/3)` and `B^4 =
   p^(2/3)`.

The file contains no `sorry`, `native_decide`, or user axiom.

## Build receipt

Checked locally with the pinned Kaarelson v2 project, which uses the same
toolchain and Mathlib revision:

```
$ lake env lean TraceTensorGate.lean      # exit 0
$ #print axioms
linearIndependent_of_private_column : [propext, Classical.choice, Quot.sound]
not_mem_span_of_block_separated     : [propext, Classical.choice, Quot.sound]
tensor_beta_gate                    : [propext, Classical.choice, Quot.sound]
six_term_budget                     : [propext, Classical.choice, Quot.sound]
seven_term_budget                   : [propext, Classical.choice, Quot.sound]
```

Toolchain `leanprover/lean4:v4.35.0`, Mathlib rev
`56a005855ea17e0b0958f73ec801ae140b0a1679` (`v4.35.0`).

## Fresh toy replay

The independent native probes in
`research/m61_root_relation_20261126` were re-run on 2026-12-03 and reproduced
their frozen outputs exactly.

`trace_template` (`p=131071`, `r=3541`, `mu_771`):

```
projected_columns=174 admissible_pairs=5544 unique_seven_orbit_supports=1386
verified_zero_rows=25 rank=25
uniform_zero_expectation=25.050551 control_zero_mean=25.875
```

The `O(m^2)` two-parameter trace template finds genuine independent
cross-orbit rows, but only at the uniform random-support rate and only 25 of
the 173 rank dimensions required on that base.

`toy_relation_rank` (`p=131071`, `r=3541`):

```
B=20 root triples=9120 quartets=77520 unique_rows=1380 rank=19
trace_order=102 B=21 free_rank=7 seven_unique_rows=2037 seven_rank=20
orbit_distinct_rows=44 orbit_distinct_rank=20
trace_toy_log_recovered=1777
trace_toy_six_orbit_coverage=3541 min_decompositions=67 max_decompositions=117
```

The `3+4` meet-in-the-middle collector does reach rank `B-1` on the toy trace
base, and the recovered toy log is exact. Its time is `Theta(B^4)` and its
memory is `Theta(B^3)`.

## Resume extension (2026-12-04)

Two more kernel-checked declarations:

- `relation_term_exponent`: an `m`-term relation at `B=p^(1/(m-1))` with a
  `B^c` oracle has relation-term exponent `1 + (c-(m-1))/(m-1) = c/(m-1)`.
- `m6_six_term_cost_gate`: `c/5 <= 2/5` iff `c <= 2`. A six-term IC reaches
  `p^(2/5)` only if the decomposition oracle is at most quadratic.

Measured sparse-PKM scaling (`semaev-dreg-opt-20261203`): `(6,2)` at `B=4`
costs `1.911e10` field ops; `(6,3)` at `B=8` costs `5.0758e11` (a `26.56x`
increase for doubling `B`, so `c ~= 4.73` and the total exponent is about
`0.95`). `(6,4)` times out at 180 s across all ten tested encodings/weights. The only exact `O(B^2)` solver law in
that campaign is `m=2`, which is below the arity gate.

## What is not proved

- Existence of the 1,393 M61 cross-orbit rank dimensions.
- Any `O~(B^2)` witness locator for six- or seven-term relations.
- Any measured candidate beating negation-map rho.

The budget arithmetic says why these are the binding gaps: with a quadratic
locator, six-term supply at `B=p^(1/5)` gives `p^(2/5)`, while the known
seven-term `3+4` collector is `B^4=p^(2/3)`. The rank theorem removes one
algebraic obstruction but does not supply the locator.
