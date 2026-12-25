# Box Transport by Translation (`L5-BOX-TRANSPORT-20261220`)

## Executive summary

We tested whether translating the small-`x` factor base `V = {P in E(F_p) : 0 <= x(P) < floor(p^{1/3})}` (size `B`) by any non-identity group element `S in E(F_p)` yields an interval-like abscissa set `X(S) = {x(P + S) : P in V, P + S != O}` on ordinary prime-order curves `y^2 = x^3 + 3x + b` for `p in {100003, 131071, 199999}` (`j != 0, 1728`, `#E(F_p)` prime) `[pcc:unverified]`. Across all `660` non-identity translations (`200` random + `20` structured small-`x` per prime) and all controls, **no translation produces interval-like structure; every pre-registered prediction P1–P3 passes and the falsifier (`c_1(S) <= 0.10`) did not fire** `[pcc:unverified]`.

- **P1 confirmed (`min_S c_1(S) >= 0.50`):** The global minimum exact cyclic `W_1`-interval cover ratio across all `660` non-identity translations is **`0.9048`** (`38 / 42` intervals at `p = 100003` and `p = 131071`; `0.9219` at `p = 199999`), nearly `2x` above the `0.50` P1 floor and `9x` above the `0.10` falsifier threshold `[pcc:unverified]`.
- **P2 confirmed (null match within `+-5%`):** Median `c_1(S)` sits in `[0.9762, 1.0000]` for random translations and `[0.9524, 0.9762]` for small-`x` translations, matching the size-matched random-subset null medians (`0.9762`, `0.9762`, `0.9844`) within `0.00%–2.44%` on every prime `[pcc:unverified]`. The tiny `~1 / B` (`1.6%–2.4%`) downward offset of the small-`x` arm is structural: whenever `S in V` (`x(S) < 40 < W_1`), the point `-S in V` satisfies `(-S) + S = O`, reducing the affine set `|X(S)|` from `B` to `B - 1` `[pcc:unverified]`.
- **P3 confirmed (all controls pass):** The identity positive control `S = O` achieves `cov_1 = 1` (`c_1(O) = 0.0238, 0.0238, 0.0156`), A/A null median gap is `0.0000` on all three primes, and negation symmetry `X(S) == X(-S)` holds with `0 / 660` violations `[pcc:unverified]`.
- **Otto harness verdict:** `otto_lab` executed `80 / 80` seeded runs at `p = 100003` (`null`, `null_aa`, `random`, `small_x`), passed the `null_aa` negative control (`-0.36%`), **refuted** the interval-compression hypothesis (`random` `-0.73%`, `small_x` `+3.03%`, both killed below the `5%` kill line), and passed `otto audit` (`83` ledger entries, chain intact, every decision re-derived) `[pcc:unverified]`.
- **Lean 4 formalization:** `lean/BoxTransport.lean` (core Lean 4, zero dependencies, `leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only) proves the short-Weierstrass addition abscissa formula and the exact degree-2 Kummer-line rational sum and product identities for `x(P + S)` and `x((-P) + S)` as functions of `x_P` alone, explaining why translation by `S != O` acts as a degree-2 rational map with a double pole at `x_P = x_S` that shatters `[0, W_1)` across `F_p` `[pcc:unverified]`.

We checked `benchmarks/progress/PROGRESS.md` before closing the benchmark record. This closes experiment L5 on the tested prime-order curves.

![Exact cyclic interval cover ratio c1(S) across all three primes and arms](REPORT.svg)

## Exact measurements across all three primes

| Prime `p` | Curve (`b`, order `r`, `j`) | `W_1` / `B` | Random `c_1` min / med / mean | Small-`x` (`<40`: `20/20`) `c_1` min / med | Null `c_1` med (A/A) | Rel. diff (rand / small-`x`) | `S = O` control `c_1` |
|---:|---|---:|---|---|---|---:|---:|
| `100,003` | `b=13`, `r=100,519`, `j=56,111` | `46` / `42` | `0.9048 / 0.9762 / 0.9825` | `0.9048 / 0.9524` | `0.9762 (0.9762)` | `0.00% / 2.44%` | `0.0238` (`1/42`) |
| `131,071` | `b=2`, `r=131,321`, `j=864` | `50` / `42` | `0.9048 / 1.0000 / 0.9849` | `0.9286 / 0.9762` | `0.9762 (0.9762)` | `2.44% / 0.00%` | `0.0238` (`1/42`) |
| `199,999` | `b=11`, `r=199,621`, `j=59,255` | `58` / `64` | `0.9375 / 0.9844 / 0.9805` | `0.9219 / 0.9688` | `0.9844 (0.9844)` | `0.00% / 1.59%` | `0.0156` (`1/64`) |

All numbers are exact cyclic minimum interval covers from `results-summary.json` (total runtime `0.243 s`, `0 / 660` negation-symmetry violations) `[pcc:unverified]`.

### Secondary metrics (`W_2 = 2 W_1` and gap-based cover `c_gap`)

| Prime `p` | Random `c_2` min / med | Small-`x` `c_2` min / med | Null `c_2` med | Random `c_gap` min / med | Small-`x` `c_gap` min / med | Null `c_gap` med |
|---:|---|---|---|---|---|---|
| `100,003` | `0.8810 / 0.9762` | `0.8810 / 0.9286` | `0.9524` | `0.9048 / 0.9762` | `0.9048 / 0.9524` | `0.9762` |
| `131,071` | `0.8571 / 0.9762` | `0.9048 / 0.9524` | `0.9762` | `0.9048 / 1.0000` | `0.9286 / 0.9762` | `0.9762` |
| `199,999` | `0.9063 / 0.9688` | `0.8906 / 0.9375` | `0.9688` | `0.9375 / 0.9844` | `0.9219 / 0.9688` | `0.9844` |

Doubling the interval width to `W_2 = 2 W_1` or relaxing to the gap-component count `c_gap` leaves every translation indistinguishable from the size-matched random-subset null (`c_2 >= 0.8571`, `c_gap >= 0.9048`) `[pcc:unverified]`.

## Lean 4 formalization (`lean/BoxTransport.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `lake build` and `lean BoxTransport.lean` exit `0`, `0 sorry`, `#print axioms` reports only `[propext, Classical.choice, Quot.sound]`):

- `BoxTransport.addAbscissa_mul_sq`: proves `x(P + S) * (x_P - x_S)^2 = (y_P - y_S)^2 - (x_P + x_S) * (x_P - x_S)^2` over any `Lean.Grind.CommRing R` `[pcc:unverified]`.
- `BoxTransport.signFlip_sum_rational`: proves `(x(P + S) + x((-P) + S)) * (x_P - x_S)^2 = 2 * ((x_P + x_S) * (x_P * x_S + a) + 2 * b)`, expressing the sign-flip sum as a rational function of `x_P` alone (eliminating `y_P` and `y_S`) `[pcc:unverified]`.
- `BoxTransport.signFlip_prod_rational`: proves the companion Kummer-line product identity `x(P + S) * x((-P) + S) * (x_P - x_S)^2 = (x_P * x_S - a)^2 - 4 * b * (x_P + x_S)` `[pcc:unverified]`.

## Controls, reproducibility, and limits

- **Rust crate (`native/`):** `#![forbid(unsafe_code)]`, zero external dependencies, `cargo test --release` (`4/4` unit tests including group law, sign-flip algebraic identity, wrap-around cyclic cover, and negation symmetry) and `cargo clippy --all-targets -- -D warnings` pass cleanly `[pcc:unverified]`.
- **Limits:** Toy prime-order curves `p in {100003, 131071, 199999}` and `220` sampled translations per prime (`200` random + `20` small-`x`), not an exhaustive scan of all `r - 1` translations. No coordinate-input ECDLP solver is constructed; no `PCC-*` claim is minted.
