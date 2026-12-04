# `Mod192`: three-limb Montgomery linear algebra for C155

The JMS 2001 genus-31 curve **C155** (over `F_{2^5}`) has a 155-bit prime
subgroup `r`. Index calculus solves its relation matrix modulo `N = r`.
Before this change, 155-bit moduli did not fit the two-limb Montgomery ring
`Mod128` (which requires `N < 2^127`) and fell through to the four-limb,
heap-backed `ModWide` (`Fp`/`Fe`, the 256-bit path). `Mod192` adds a
three-limb (192-bit, `R = 2^192`, CIOS) Montgomery ring for odd primes
`2^127 ≤ N < 2^191`, and the solver routes to it. It is the linear-algebra
ring C155 now uses, as `Mod128` is for C124. `[pcc:unverified]`.

This is an implementation speedup of the solver's field ring: it recovers
the same logarithm, by the same elimination and Wiedemann path. It is not a
change to the index-calculus cost `S` and not a comparison against rho.

## A/B measurement

`suite/src/highgenus/sparse.rs`, test `mod192_vs_modwide_bench` (ignored by
default). On identical planted systems modulo the C155 subgroup prime, it
solves with `Mod192` and with `ModWide` and checks that both recover the
same `x` with the same `mulmods` count. The structured-elimination path is
fixed by the sparsity pattern, not by the field values, so both rings
execute the same operations and the wall-time ratio is the ring speedup
alone.

```
cargo test --release --lib mod192_vs_modwide -- --ignored --nocapture
```

One 4-core x86-64 container, `rustc 1.97.0`, commit `2773a242d` (plus this
change), seeds fixed in the test (`900 + fb`). Raw output in `ab-raw.txt`:

| factor base | solver path | mulmods (both rings) | `Mod192` | `ModWide` | speedup |
|--:|:--|--:|--:|--:|--:|
| 400 | elimination only | 51,734 | 0.005 s | 0.007 s | 1.4× |
| 3,000 | Wiedemann dim 779 | 77,754,810 | 1.10 s | 2.62 s | 2.4× |
| 8,000 | Wiedemann dim 1,965 | 565,831,968 | 5.54 s | 13.84 s | 2.5× |

C155's factor base has 273,056 columns, far above the 20,000-column
iterative threshold, so its linear algebra is the Wiedemann regime — the
~2.4–2.5× rows. The mulmod counts are identical between the rings, which is
the check that the two arms ran the same computation. The small-system
elimination row (1.4×) is the lower bound, dominated by setup rather than
field multiplies.

For reference, C124's linear algebra (124-bit, `Mod128`, 30,204 unknowns)
took 1,694 s; C155's system is larger and 155-bit, so the ring speedup over
the wide path matters for keeping its solve in hours rather than longer.
The full C155 relation search (about 1.5–1.9·10¹¹ trials, measured in
`ic-hec-jms-20261203/`) still needs remote compute and is not run here.

## Correctness

`suite/src/highgenus/sparse.rs` tests, all passing:

- `mod192_agrees_with_the_wide_ring`: `Mod192` matches `ModWide` on add,
  sub, neg, mul and inverse over 200 random pairs, and on a planted
  `solve_core`, for a 128-bit prime, the C155 `r` (155 bits) and a 190-bit
  prime; and `Mod128::new` rejects every modulus in `Mod192`'s range (the
  ranges do not overlap).
- `recovers_planted_logs_modulo_wide_primes`: the public `solve_log_sparse`
  recovers the planted `x` modulo the C155 `r`, i.e. the dispatch routes a
  155-bit prime to `Mod192`.
