# ZS-1a result: the common-weight table length is Θ(B^h) up to the paper's Θ(hB²) ceiling; the short-table lever is dead at the exponent level, alive at the constant level

Study `zhang-zs1a`, run 2026-12-16 from the protocol frozen in commit
`c71fcb560` (`PROTOCOL.md`). Instrument
`suite/src/cryptanalysis/zhang_weight_tables.rs`, runner
`suite/examples/zhang_weight_tables.rs`, exact computation (modular rank
over two 61-bit primes, both agreeing on every cell). Raw data
`results.jsonl` (27 cells, SHA-256
`11941e909b087a65adf4a535f5bed42794ad7b71ec98b8d84c2c7177eda04d24`). Bench
record `20261216T2047Z-zhang-zs1a-weight-tables`. `[pcc:unverified]`: one
session, one host, no independent validator yet. Trunk model
`docs/decompositions/zhang-sphere-sum`, option `nodes.tuples.short-weight-tables`.

## Reading, by the preregistered rule

| `h` | cells (`B ≥ 17`) | fitted `H_min ∝ B^e` | `e` on `B ≥ 65` only | `H_min / B^h` at the largest `B` | verdict |
|---:|---:|---|---|---|---|
| 1 | 15 | `e = 1.19 ± 0.03` (slope SE) | 1.27 | 0.73 at `B = 1025` | far below the paper's quadratic bound; one coordinate per level has a table of length `O(B^1.2)` |
| 2 | 7 | `e = 1.84 ± 0.03` | **1.97** | 0.0223 at `B = 257`, constant from `B = 65` on | **≥ 1.8: lever killed at the exponent level** |
| 3 | 2 | `e ≈ 2.1` (two cells) | | 0.0032 at `B = 37` | consistent with `B^3 / 300` |

The table length tracks the number of distinct rows, `B^h / (4^h h!)`
(orbits of `(Z/B)^h` under the coordinatewise multiplication by `i` on the
cosets of `(A + i) ⊂ Z[i]` and coordinate permutations): `rank_at_min`
equals the row count or the row count minus one on every cell with `h ≥ 2`.
The rows are linearly independent until the paper's dimension ceiling
`H_h = ⌊h(4B)²/12⌋` is reached, which none of these cells does (the smallest
`B` at which `B^h/(4^h h!)` exceeds `1.33 h B²` is about `1536` for `h = 3`).
In the algorithm a level groups every active coordinate, `h = Θ(√n)`, so
the ceiling `Θ(hB²)` governs: the per-level Fourier period of Proposition
8.1 is `Θ(B²)` and the frequency-tuple count stays `(B²)^{2g} = Y⁴`.

**Consequence for the constant.** `tuple_exponent = 2 × levels` is
structural; `e_node = 6` cannot fall through shorter weight tables. The
remaining exponent routes are the level count (option `fewer-levels`), the
node degree (`linear-degree-weight`) and the smoothing scales (`smooth-cutoffs`,
κ), exactly as the model's `alpha-tradeoff` coupling says.

**Constant-level gain (prefactor regime).** At `h = 2` the minimal table is
`H_paper / H_min ≈ 110 to 120` times shorter than the paper's bound from
`B = 65` on (`98` against `11266` at `B = 65`; `1472` against `176130` at
`B = 257`); at `h = 1` the gain is `190` to `1880`. Since the Fourier period
is `8h(H + 1)` per level and there are two levels per node, this is a
constant factor of order `10⁴` in the frequency-tuple count of a node in
the small-`h` regime, directly relevant to the owner's goal (2); in the
large-`h` regime the gain is bounded by the ratio of the true rank to
`1.33 h B²`, not measured here.

## Full ladder

| A | B | h | rows | H_min | rank at H_min | H_paper | H_paper/H_min | H_min/B^h | wall s |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 5 | 1 | 2 | 1 | 2 | 33 | 33.0 | 0.2000 | 0.0 |
| 4 | 17 | 1 | 5 | 5 | 5 | 385 | 77.0 | 0.2941 | 0.0 |
| 6 | 37 | 1 | 10 | 13 | 9 | 1825 | 140.4 | 0.3514 | 0.0 |
| 8 | 65 | 1 | 17 | 29 | 16 | 5633 | 194.2 | 0.4462 | 0.0 |
| 10 | 101 | 1 | 26 | 41 | 22 | 13601 | 331.7 | 0.4059 | 0.0 |
| 12 | 145 | 1 | 37 | 73 | 33 | 28033 | 384.0 | 0.5034 | 0.0 |
| 14 | 197 | 1 | 50 | 97 | 42 | 51745 | 533.5 | 0.4924 | 0.0 |
| 16 | 257 | 1 | 65 | 136 | 57 | 88065 | 647.5 | 0.5292 | 0.0 |
| 18 | 325 | 1 | 82 | 180 | 73 | 140833 | 782.4 | 0.5538 | 0.0 |
| 20 | 401 | 1 | 101 | 218 | 85 | 214401 | 983.5 | 0.5436 | 0.0 |
| 22 | 485 | 1 | 122 | 274 | 105 | 313633 | 1144.6 | 0.5649 | 0.0 |
| 24 | 577 | 1 | 145 | 338 | 125 | 443905 | 1313.3 | 0.5858 | 0.0 |
| 26 | 677 | 1 | 170 | 373 | 138 | 611105 | 1638.4 | 0.5510 | 0.0 |
| 28 | 785 | 1 | 197 | 521 | 180 | 821633 | 1577.0 | 0.6637 | 0.0 |
| 30 | 901 | 1 | 226 | 596 | 208 | 1082401 | 1816.1 | 0.6615 | 0.0 |
| 32 | 1025 | 1 | 257 | 745 | 246 | 1400833 | 1880.3 | 0.7268 | 0.0 |
| 2 | 5 | 2 | 3 | 2 | 3 | 66 | 33.0 | 0.0800 | 0.0 |
| 4 | 17 | 2 | 15 | 10 | 11 | 770 | 77.0 | 0.0346 | 0.0 |
| 6 | 37 | 2 | 55 | 40 | 41 | 3650 | 91.2 | 0.0292 | 0.0 |
| 8 | 65 | 2 | 153 | 98 | 99 | 11266 | 115.0 | 0.0232 | 0.0 |
| 10 | 101 | 2 | 351 | 248 | 249 | 27202 | 109.7 | 0.0243 | 0.1 |
| 12 | 145 | 2 | 703 | 466 | 467 | 56066 | 120.3 | 0.0222 | 0.5 |
| 14 | 197 | 2 | 1275 | 878 | 879 | 103490 | 117.9 | 0.0226 | 3.2 |
| 16 | 257 | 2 | 2145 | 1472 | 1471 | 176130 | 119.7 | 0.0223 | 15.6 |
| 2 | 5 | 3 | 4 | 3 | 4 | 100 | 33.3 | 0.0240 | 0.0 |
| 4 | 17 | 3 | 35 | 31 | 32 | 1156 | 37.3 | 0.0063 | 0.0 |
| 6 | 37 | 3 | 220 | 163 | 164 | 5476 | 33.6 | 0.0032 | 0.0 |

`rows` is the number of orbit rows; `rank at H_min` the rank of the
column space when the all-ones vector first enters it. In the `h = 1`
cells the rank is below the row count because some orbit rows coincide
(theta functions of distinct cosets that agree), which is why `H_min`
exceeds `rows` there. Example 6.2 (`A = 2`, `h = 2`, `H = 66`) is
reproduced by the fixture; its minimal length is `2`, not `66`: the
paper's example is far from minimal, as its bound is.

## Scope and caveats

- Exact computation; no statistical claim. The fitted exponents are
  descriptive summaries of an exact table; the `B ≥ 65` plateau of
  `H_min / B²` is the primary evidence for the `h = 2` exponent.
- Measured only in the small-`h` regime where rows are independent. The
  algorithm's levels have `h = Θ(√n)` coordinates, where the paper's
  ceiling `Θ(hB²)` binds; a direct measurement of the rank near that
  ceiling (large `h`, moderate `B`) would need a sparse or structured
  elimination and is not done here.
- Nothing here changes the exponent conclusion of the assessment or Stage A;
  it closes one of the four exponent levers of the model and quantifies a
  constant-level gain for the other goal.

## Next

`fewer-levels` (can the two digit systems share one quadratic test per
level?), `smooth-cutoffs` (κ), `linear-degree-weight` (node count): see
the model's ranking. For the prefactor goal, the measured `H_min` replaces
`H_h` in the period count of any Stage B implementation.
