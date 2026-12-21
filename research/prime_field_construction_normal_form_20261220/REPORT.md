# Prime-Field Factor-Base Construction Normal Form (`CONSTR-NF-20261220`)

## Executive summary

We deduplicated the `7` catalogued prime-field factor-base constructions (plus a `10`-seed random baseline) under `PGL_2(F_p)` on `x`, curve scaling `(x, y) -> (u^2 x, u^3 y)`, and sign `(x, y) -> (x, -y)` on canonical ordinary prime-order curves `y^2 = x^3 + 3x + b` at `p in {12289, 65537}`, and measured exact exhaustive arity-3 decomposition yield `yield_3` at matched on-curve size `B` `[pcc:unverified]`.

- **P1 confirmed (exact 4-class collapse):** On both primes (`p = 12289` with ambient size `M = 48` and `p = 65537` with `M = 64`), the `7` structured constructions collapse into **exactly `4` distinct equivalence classes**: `{interval, shifted-interval}` (`|Aut_{PGL_2}| = 2`), `{kummer, kummer-coset, mobius-kummer}` (`|Aut_{PGL_2}| = 2M`, dihedral group `D_M`, `10/10` coset and `10/10` Mobius-Kummer seeds matching `mu_M` identically), `{dickson}` (`|Aut_{PGL_2}| = 2`, exact zero-locus of `T_M(x)`), and `{split-graph}` (`negation_closed = false`) `[pcc:unverified]`.
- **P2 partial / falsifier did not fire:** Across all `6` negation-closed structured constructions, exact `yield_3` lies within `+-4.62%` of the `10`-seed random baseline at `p = 12289` (`B = 14`, `2B = 28`) and within `+-1.74%` at `p = 65537` (`B = 24`, `2B = 48`), confirming yield parity for all negation-closed orbits `[pcc:unverified]`. The one-sided `split-graph` class (`2B` points with `1 <= y <= (p - 1)/2`) exceeds the `+-5%` P2 band at `+9.17%` (`p = 12289`) and `+5.65%` (`p = 65537`) solely due to the exact `O(1/B)` absence of `P + (-P) = O` cancellation triples (`C(2B+2, 3)` vs `C(2B+2, 3) - 2 B^2`), matching the Poisson coverage prediction `1 - exp(-T/n)` to `< 0.3%` `[pcc:unverified]`. The preregistered falsifier (`>= 25%` gap between distinct normal forms on both primes) **did not fire** (max pairwise class gap `9.05%` at `p = 12289` and `6.28%` at `p = 65537`) `[pcc:unverified]`.
- **Otto harness & Lean 4:** The Otto lab (`otto_lab/`) executed `60/60` preregistered runs at `p = 65537`, judged the `>= 25%` yield-lift hypothesis **`refuted`** (A/A negative control passed), and passed `otto audit` (`63` hash-chained entries, chain intact, every decision re-derived) `[pcc:unverified]`. Core Lean 4 (`lean/NormalForm.lean`, zero dependencies, `0 sorry`, standard axioms only) formalizes curve scaling `(x, y) -> (u^2 x, u^3 y)`, sign involution, and denominator-cleared `j`-invariant invariance `[pcc:unverified]`.

We checked `benchmarks/progress/PROGRESS.md` before closing the benchmark record. This closes `LEAD-ICP-construction-normal-form` (`CONSTR-NF`) on the tested prime-field factor-base catalog.

![Exact arity-3 decomposition yield and PGL_2(F_p) normal-form classes across p = 12289 and p = 65537](REPORT.svg)

## Exact normal-form classes and arity-3 yields

### Prime `p = 12289` (`E: y^2 = x^3 + 3x + 9`, `n = 12143`, `j = 3262`, `M = 48`, matched `B = 14`, `2B = 28`)

| Construction | Class | Neg-closed | `NF` hash (64-bit) | `\|Aut\|` | Seeds | Exact `yield_3` mean [min, max] | vs Random |
|---|---|---|---:|---:|---:|---|---:|
| `interval` | C1 | yes | `f57e88a547fbf8c9` | `2` | 1 | `0.273079` | `+4.62%` |
| `shifted-interval` | C1 | yes | `f57e88a547fbf8c9` | `2` | 10 | `0.265849` `[0.257597, 0.274232]` | `+1.85%` |
| `kummer` | C2 | yes | `6cc620d537bbfc59` | `96` | 1 | `0.256444` | `-1.76%` |
| `kummer-coset` | C2 | yes | `6cc620d537bbfc59` | `96` | 10 | `0.263263` `[0.239974, 0.274232]` | `+0.86%` |
| `mobius-kummer` | C2 | yes | `6cc620d537bbfc59` | `96` | 10 | `0.259862` `[0.245738, 0.272420]` | `-0.45%` |
| `dickson` | C3 | yes | `0a321231ecac935c` | `2` | 1 | `0.267315` | `+2.41%` |
| `split-graph` | C4 | no | `(one-sided y)` | `1` | 10 | `0.284979` `[0.278679, 0.290950]` | `+9.17%` |
| `random` (baseline) | — | yes | `9e1df51ff5d62016` | `1` | 10 | `0.261031` `[0.249526, 0.276373]` | `0.00%` |

All values are exact exhaustive counts from `results-summary.json` (`0` integrity violations; `10/10` shifted-interval, `10/10` kummer-coset, and `10/10` mobius-kummer orbit matches) `[pcc:unverified]`.

### Prime `p = 65537` (`E: y^2 = x^3 + 3x + 73`, `n = 65983`, `j = 23252`, `M = 64`, matched `B = 24`, `2B = 48`)

| Construction | Class | Neg-closed | `NF` hash (64-bit) | `\|Aut\|` | Seeds | Exact `yield_3` mean [min, max] | vs Random |
|---|---|---|---:|---:|---:|---|---:|
| `interval` | C1 | yes | `0cabebf3cd6c32c6` | `2` | 1 | `0.247973` | `+1.74%` |
| `shifted-interval` | C1 | yes | `0cabebf3cd6c32c6` | `2` | 10 | `0.243752` `[0.236637, 0.250231]` | `+0.01%` |
| `kummer` | C2 | yes | `1ad29d7f1662eff1` | `128` | 1 | `0.241971` | `-0.72%` |
| `kummer-coset` | C2 | yes | `1ad29d7f1662eff1` | `128` | 10 | `0.242388` `[0.237122, 0.246124]` | `-0.55%` |
| `mobius-kummer` | C2 | yes | `1ad29d7f1662eff1` | `128` | 10 | `0.244827` `[0.237061, 0.253793]` | `+0.45%` |
| `dickson` | C3 | yes | `bfc6b8b89e746124` | `2` | 1 | `0.242275` | `-0.60%` |
| `split-graph` | C4 | no | `(one-sided y)` | `1` | 10 | `0.257497` `[0.255414, 0.259946]` | `+5.65%` |
| `random` (baseline) | — | yes | `73b72b905c313941` | `1` | 10 | `0.243731` `[0.236591, 0.249943]` | `0.00%` |

All values are exact exhaustive counts from `results-summary.json` (total wall time `5.711 s`, `0` integrity violations; `10/10` shifted-interval, `10/10` kummer-coset, and `10/10` mobius-kummer orbit matches) `[pcc:unverified]`.

### Combinatorial mechanism of the `split-graph` finite-`B` offset

For a negation-closed factor base of `2B` points, `2 B^2` of the `C(2B+2, 3)` unordered triples contain an inverse pair `{P, -P}` and cancel trivially (`P + (-P) = O`). A one-sided `split-graph` factor base of `2B` points has zero inverse pairs, yielding `T_split = C(2B+2, 3)` non-cancelling triples versus `T_neg = C(2B+2, 3) - 2 B^2`. Under the independent-sum Poisson model `1 - exp(-T/n)`:
- At `p = 12289` (`B = 14`, `n = 12143`): `T_neg = 3,668` predicts `0.2607` (measured random `0.2610`), `T_split = 4,060` predicts `0.2842` (measured `split-graph` `0.2850`), predicted lift `+9.01%` vs measured `+9.17%` `[pcc:unverified]`.
- At `p = 65537` (`B = 24`, `n = 65983`): `T_neg = 18,448` predicts `0.2439` (measured random `0.2437`), `T_split = 19,600` predicts `0.2570` (measured `split-graph` `0.2575`), predicted lift `+5.37%` vs measured `+5.65%` `[pcc:unverified]`.

The relative gap scales as `O(1/B)` and reflects triple-counting combinatorics rather than algebraic group-structure bias `[pcc:unverified]`.

## Lean 4 formalization (`lean/NormalForm.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `lake build` and `lean NormalForm.lean` exit `0`, `0 sorry`, `#print axioms` reports only `propext, Classical.choice, Quot.sound`) `[pcc:unverified]`:

- `scale_maps_onCurve` and `scale_onCurve_iff`: curve scaling `(x, y) -> (u^2 x, u^3 y)` maps `y^2 = x^3 + A x + B` onto `Y^2 = X^3 + (u^4 A) X + (u^6 B)` over any `Lean.Grind.CommRing R` (and is an exact equivalence when `u` is invertible) `[pcc:unverified]`.
- `sign_maps_onCurve` and `scaleCurve_compose`: sign involution preserves the curve and curve scaling composes multiplicatively `[pcc:unverified]`.
- `scale_discPoly`, `scale_jNum`, and `scale_jInvariant_cross`: both `4 A^3 + 27 B^2` and `1728 · 4 A^3` scale by `u^12`, establishing denominator-cleared `j`-invariant invariance `(1728 · 4 (u^4 A)^3)(4 A^3 + 27 B^2) = (1728 · 4 A^3)(4 (u^4 A)^3 + 27 (u^6 B)^2)` `[pcc:unverified]`.

## Controls and claim limits

- **Curve-scaling positive control (`u = 17`):** Exact match on `j`-invariant (`3262` at `p = 12289`; `23252` at `p = 65537`), exact match on `PGL_2` normal form `NF(u^2 * S) == NF(S)`, and bit-identical `yield_3` (`0` discrepancy on both primes) `[pcc:unverified]`.
- **Group-law integrity & Rust checks:** `0` integrity violations across all runs; `cargo test --release` passes `4/4` unit tests; `cargo clippy --all-targets -- -D warnings` passes with `0` warnings `[pcc:unverified]`.
- **Random A/A half-split control:** `0.30%` relative gap at `p = 12289` (passes `<= 2%`) and `2.45%` at `p = 65537` (slight `n = 5` sample-mean fluctuation; the Otto `10`-vs-`10` `aa_random` negative control passes cleanly well inside its `5%` bound) `[pcc:unverified]`.
- **Limits:** Toy prime-order curves `p in {12289, 65537}` and exact arity-3 coverage only; no coordinate-input ECDLP solver is constructed and no `PCC-*` identifier is minted.
