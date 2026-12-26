# ZS-1a protocol: minimal common-weight table length H_min(B, h)

Study `zhang-zs1a`, frozen 2026-12-16 before any ladder data, in the commit
that adds this file. Goal: trunk `docs/ACTIVE.md` ("Zhang's sphere-sum
ECDLP algorithm: asymptotic constant strictly below √6 ..."), model
`docs/decompositions/zhang-sphere-sum/model.json`, option
`nodes.tuples.short-weight-tables`. Tracking: cryptanalysis PR #2969.
`[pcc:unverified]` throughout.

## Claim class and question

**Exact computation** (controlled-experiment skill, class "exact
computation": deterministic, reproducible, no control arms needed; the
result is a table of integers). Question: for `B = A² + 1` (`A` even) and
`h` coordinates per digit level, what is the least truncation `H` such that
Lemma 6.1 of the paper admits rational weights `c_0..c_H` with
`Σ_j c_j a_j(z) = 1` for every `z ∈ (Z/B)^h`, where `a_j(z)` counts
`(v, w) ∈ Z^{2h}` with `v + A w ≡ z (mod B)` and `|v|² + |w|² = j`? How does
`H_min` scale with `B` at fixed `h`, against the paper's sufficient
`H_h = ⌊h (4B)² / 12⌋`?

Why it matters for the constant: Proposition 8.1 charges one finite-Fourier
period `8h(H + 1)` per digit level, and the product over the `2g` levels is
the frequency-tuple count `Y⁴` that binds `c = √12`. `H_min = Θ(B²)` keeps
the tuple exponent at `2 × levels`; `H_min = O(B)` would halve it.

## Instrument

`suite/src/cryptanalysis/zhang_weight_tables.rs` and
`suite/examples/zhang_weight_tables.rs`. Rows are the orbits of `(Z/B)^h`
under the coordinatewise `z → A z` (multiplication by `i` on the cosets of
the ideal `(A + i) ⊂ Z[i]`, which preserves the counts) and under
coordinate permutations; `a_j(z)` on a row is the `h`-fold convolution of
the per-coordinate counts. Solvability is tested as "the all-ones vector
lies in the column space of `[a_j(z)]_{z, j ≤ H}`" by incremental Gaussian
elimination modulo the two primes `2^61 − 1` and `4611686018427387847`; a
cell is reported only when both primes agree. The search cap grows by
doubling from the number of rows to the paper's bound.

Fixtures (unit tests committed before the run): Example 6.2 of the paper
(`A = 2`, `h = 2`: weights `1, −15, 1/3` at `j = 0, 2, 66` satisfy the
identity and a two-term truncation does not); the coset orbits have size 4
except `z = 0`; at the paper's bound the identity is solvable and
`H_min ≤ H_h` on five small cells.

## Ladder

`h = 1`: `A = 2, 4, ..., 32` (`B` up to 1025). `h = 2`: `A = 2, ..., 16`
(`B` up to 257). `h = 3`: `A = 2, 4, 6` (`B` up to 37). Cells whose search
exceeds the paper bound are reported as unsolved below the cap.

## Preregistered expectation and reading rule

Expectation (not a prediction that can be "falsified", since the quantity
is exact; stated so the reading is fixed before the data): the number of
rows is `≈ B^h / (4^h h!)`, and `H_min` is at least the rank of the row
space, so `H_min` is expected to grow like `B^h` up to a constant, i.e. for
`h = 2` like `B²` but with a constant far below the paper's `16h/12 = 2.67`.

Reading rule, fixed now:
- fitted exponent of `H_min` in `B` at `h = 2` **≥ 1.8**: the lever
  `short-weight-tables` is **killed at the exponent level** (status
  `killed` in the model, with this file as evidence); the constant-level
  gain `H_h / H_min` is recorded for the prefactor regime.
- fitted exponent **≤ 1.2**: the lever is **confirmed**; the model's
  `tuple_exponent` reading becomes `1 × levels` pending the Section 6.3
  level count.
- in between: **inconclusive**, extend the ladder.

## Replay

```
cd suite
cargo run --release --example zhang_weight_tables -- --h1 2:32 --h2 2:16 --h3 2:6 \
  --commit <head> --out ../ecdlp-ideas/zhang-l-half-sphere-sums-20261216/zs1a-weight-tables/results.jsonl
```
